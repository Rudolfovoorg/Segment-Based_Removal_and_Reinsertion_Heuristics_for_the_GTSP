#include "experiment_common.h"

#include <algorithm>
#include <atomic>
#include <cctype>
#include <chrono>
#include <ctime>
#include <exception>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <mutex>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <system_error>
#include <thread>
#include <utility>

namespace {

// A pair job identifies one instance and heuristic variant combination.
struct PairJob {
    std::size_t sequence;
    std::size_t instance_index;
    Variant variant;
};

struct SeedJob {
    std::size_t pair_index;
    uint32_t seed;
};

// Metadata required for ordering instances before their full data is loaded.
struct InstanceEntry {
    std::filesystem::path path;
    int cluster_count = 0;
};

// Shared state for all seeded repetitions of one instance/variant pair.
struct PairRunState {
    PairJob job{};
    std::filesystem::path instance_path;
    int cluster_count = 0;
    int n_vertices = 0;
    int max_cluster_size = 0;
    unsigned long long max_iter = std::numeric_limits<unsigned long long>::max();
    unsigned long long insert_vertex_limit =
        std::numeric_limits<unsigned long long>::max();
    long long official_best = 0;
    bool has_official_best = false;
    std::string official_best_error;
    std::filesystem::path out_path;
    std::filesystem::path temp_dir;
    std::vector<std::filesystem::path> temp_paths;
    std::vector<int> results;
    std::atomic<uint32_t> remaining{0};
    std::atomic<bool> started{false};
};

std::tm make_local_time(std::time_t value) {
    // Use the platform-specific thread-safe local-time conversion.
    std::tm result{};
#if defined(_WIN32)
    localtime_s(&result, &value);
#else
    localtime_r(&value, &result);
#endif
    return result;
}

bool validate_solution_vertices(const std::vector<int>& solution,
                                const ExperimentInstanceData& inst,
                                std::string& error) {
    // A valid GTSP solution selects exactly one vertex for each set.
    if (static_cast<int>(solution.size()) != inst.n_sets) {
        error = "Solution size does not match number of sets";
        return false;
    }

    // Confirm that every selected vertex exists and belongs to a distinct set.
    std::vector<bool> seen_set(inst.n_sets, false);
    for (int v : solution) {
        if (v < 0 || v >= inst.n_vertices) {
            error = "Solution vertex out of range";
            return false;
        }

        const int set_idx = inst.vertex_to_set_map[v];
        if (set_idx < 0 || set_idx >= inst.n_sets) {
            error = "Solution vertex without set";
            return false;
        }
        if (seen_set[set_idx]) {
            error = "Multiple vertices from the same set";
            return false;
        }
        seen_set[set_idx] = true;
    }

    for (bool seen : seen_set) {
        if (!seen) {
            error = "Solution does not cover all sets";
            return false;
        }
    }
    return true;
}

const char* instance_processing_order_name(InstanceProcessingOrder order) {
    switch (order) {
        case InstanceProcessingOrder::AscendingByClusters:
            return "ascending by clusters";
        case InstanceProcessingOrder::DescendingByClusters:
            return "descending by clusters";
    }
    return "unknown";
}

int load_cluster_count_or_throw(const ExperimentConfig& config,
                                const std::filesystem::path& instance_path) {
    int cluster_count = 0;
    std::string error;
    if (config.load_cluster_count) {
        // Prefer the lightweight metadata loader when the experiment provides one.
        if (!config.load_cluster_count(instance_path, cluster_count, error)) {
            throw std::runtime_error("Failed to read cluster count for " +
                                     instance_path.string() + ": " + error);
        }
    } else {
        // Fall back to loading the complete instance to obtain its set count.
        ExperimentInstanceData inst;
        if (!config.load_instance(instance_path, inst, error)) {
            throw std::runtime_error("Failed to read instance metadata for " +
                                     instance_path.string() + ": " + error);
        }
        cluster_count = inst.n_sets;
    }

    if (cluster_count <= 0) {
        throw std::runtime_error("Invalid cluster count for " +
                                 instance_path.string() + ".");
    }
    return cluster_count;
}

int max_cluster_size_or_throw(const ExperimentInstanceData& inst,
                              const std::filesystem::path& instance_path) {
    // Derive s directly from the number of vertices assigned to each set.
    int max_cluster_size = 0;
    for (const dbs_t& vertices : inst.set_to_vertices_map) {
        max_cluster_size = std::max(
            max_cluster_size,
            static_cast<int>(vertices.count()));
    }
    if (max_cluster_size <= 0) {
        throw std::runtime_error(
            "Failed to compute maximum cluster size for instance " +
            instance_path.filename().string() + ".");
    }
    return max_cluster_size;
}

long long compute_distance(const std::vector<int>& solution,
                           const ExperimentInstanceData& inst) {
    // Include the closing edge from the final representative to the first one.
    long long total = 0;
    for (int i = 0; i < inst.n_sets; ++i) {
        const int from = solution[i];
        const int to = solution[(i + 1) % inst.n_sets];
        total += static_cast<long long>(inst.distances[from][to]);
    }
    return total;
}

bool run_test(const ExperimentInstanceData& inst,
              Variant variant,
              uint32_t seed,
              unsigned long long max_iter,
              double max_seconds,
              unsigned long long insert_vertex_limit,
              const std::filesystem::path& output_path,
              std::vector<int>& solution,
              int& heuristic_distance,
              std::string& error) {
    // Construct independent algorithm data for one seeded repetition.
    GTSPData data(
        inst.distances,
        inst.set_to_vertices_map,
        inst.vertex_to_set_map,
        inst.n_sets,
        inst.n_vertices,
        variant,
        seed,
        output_path);

    try {
        std::pair<std::vector<int>, int> result =
            gtsp_heuristic(data, max_iter, max_seconds, insert_vertex_limit);
        solution = std::move(result.first);
        heuristic_distance = result.second;
    } catch (const std::exception& ex) {
        error = ex.what();
        return false;
    }

    return true;
}

void validate_run_or_throw(const std::vector<int>& solution,
                           int heuristic_distance,
                           const ExperimentInstanceData& inst,
                           const std::filesystem::path& instance_path,
                           Variant variant,
                           uint32_t seed) {
    // Validate both GTSP feasibility and the distance reported by the heuristic.
    std::string error;
    if (!validate_solution_vertices(solution, inst, error)) {
        throw std::runtime_error(
            "Invalid solution for instance " + instance_path.filename().string() +
            ", variant " + std::string(variant_name(variant)) +
            ", seed " + std::to_string(seed) + ": " + error);
    }

    const long long recomputed_distance = compute_distance(solution, inst);
    if (recomputed_distance != static_cast<long long>(heuristic_distance)) {
        throw std::runtime_error(
            "Distance mismatch for instance " + instance_path.filename().string() +
            ", variant " + std::string(variant_name(variant)) +
            ", seed " + std::to_string(seed) +
            " (reported=" + std::to_string(heuristic_distance) +
            ", recomputed=" + std::to_string(recomputed_distance) + ")");
    }
}

} // namespace

const char* variant_name(Variant variant) {
    switch (variant) {
        case WEIGHTED_SINGLE_REINSERT: return "WEIGHTED_SINGLE_REINSERT";
        case WEIGHTED_SINGLE_NO_REINSERT: return "WEIGHTED_SINGLE_NO_REINSERT";
        case WEIGHTED_ALL_REINSERT: return "WEIGHTED_ALL_REINSERT";
        case WEIGHTED_ALL_NO_REINSERT: return "WEIGHTED_ALL_NO_REINSERT";
        case UNIFORM_SINGLE_REINSERT: return "UNIFORM_SINGLE_REINSERT";
        case UNIFORM_SINGLE_NO_REINSERT: return "UNIFORM_SINGLE_NO_REINSERT";
        case UNIFORM_ALL_REINSERT: return "UNIFORM_ALL_REINSERT";
        case UNIFORM_ALL_NO_REINSERT: return "UNIFORM_ALL_NO_REINSERT";
        default: return "UNKNOWN";
    }
}

bool natural_filename_less(const std::filesystem::path& lhs,
                           const std::filesystem::path& rhs) {
    const std::string a = lhs.filename().string();
    const std::string b = rhs.filename().string();

    std::size_t i = 0;
    std::size_t j = 0;
    // Compare digit runs numerically while comparing other characters directly.
    while (i < a.size() && j < b.size()) {
        const unsigned char ca = static_cast<unsigned char>(a[i]);
        const unsigned char cb = static_cast<unsigned char>(b[j]);
        const bool a_digit = std::isdigit(ca) != 0;
        const bool b_digit = std::isdigit(cb) != 0;

        if (a_digit && b_digit) {
            const std::size_t a_start = i;
            const std::size_t b_start = j;

            while (i < a.size() && a[i] == '0') ++i;
            while (j < b.size() && b[j] == '0') ++j;

            // Number length avoids integer conversion and handles arbitrarily long runs.
            std::size_t a_end = i;
            std::size_t b_end = j;
            while (a_end < a.size() &&
                   std::isdigit(static_cast<unsigned char>(a[a_end])) != 0) {
                ++a_end;
            }
            while (b_end < b.size() &&
                   std::isdigit(static_cast<unsigned char>(b[b_end])) != 0) {
                ++b_end;
            }

            const std::size_t a_len = a_end - i;
            const std::size_t b_len = b_end - j;
            if (a_len != b_len) return a_len < b_len;

            const int cmp = a.compare(i, a_len, b, j, b_len);
            if (cmp != 0) return cmp < 0;

            // For equal numeric values, place the representation with fewer zeros first.
            const std::size_t a_total_digits = a_end - a_start;
            const std::size_t b_total_digits = b_end - b_start;
            if (a_total_digits != b_total_digits) {
                return a_total_digits < b_total_digits;
            }

            i = a_end;
            j = b_end;
            continue;
        }

        if (ca != cb) return ca < cb;
        ++i;
        ++j;
    }

    return a.size() < b.size();
}

void run_experiment(const ExperimentConfig& config,
                    int first_instance,
                    int last_instance) {
    // Reject invalid configurations before creating directories or worker threads.
    if (config.processors == 0) {
        throw std::runtime_error("processors must be >= 1.");
    }
    if (config.max_seconds < 0.0) {
        throw std::runtime_error("max_seconds must be >= 0.");
    }
    if (config.runs_per_variant == 0) {
        throw std::runtime_error("runs_per_variant must be >= 1.");
    }
    if (config.variants.empty()) {
        throw std::runtime_error("At least one variant must be configured.");
    }
    if (!config.load_instance) {
        throw std::runtime_error("No instance loader configured.");
    }

    const bool use_time_limit = config.max_seconds > 0.0;
    const bool use_iter_limit = static_cast<bool>(config.max_iter);
    const bool use_insert_vertex_limit =
        static_cast<bool>(config.insert_vertex_limit);

    // At least one stopping criterion must place a finite bound on each run.
    if (!use_time_limit && !use_iter_limit && !use_insert_vertex_limit) {
        throw std::runtime_error(
            "At least one of max_seconds, max_iter, or insert_vertex_limit must be set.");
    }

    const double heuristic_max_seconds =
        use_time_limit ? config.max_seconds : std::numeric_limits<double>::max();

    // Encode active limits and repetition count in the result directory name.
    std::ostringstream results_dir_name;
    results_dir_name << "experiment_results_";
    bool has_limit_name = false;
    auto append_limit_separator = [&]() {
        if (has_limit_name) {
            results_dir_name << "_";
        }
        has_limit_name = true;
    };
    if (use_iter_limit) {
        append_limit_separator();
        results_dir_name << "max_iter";
    }
    if (use_insert_vertex_limit) {
        append_limit_separator();
        results_dir_name << "insert_vertex_limit";
    }
    if (use_time_limit) {
        append_limit_separator();
        results_dir_name << std::fixed << std::setprecision(1)
                         << config.max_seconds << "s";
    }
    results_dir_name << "_" << config.runs_per_variant << "runs";
    const std::filesystem::path results_dir =
        config.data_dir / results_dir_name.str();

    // Require confirmation before lazily replacing files in an existing result tree.
    if (std::filesystem::exists(results_dir)) {
        std::cout << "Folder \"" << results_dir.string()
                  << "\" already exists. Existing result files will be overwritten lazily.\n"
                  << "Continue? (y/n): ";
        std::string response;
        if (!(std::cin >> response)) {
            throw std::runtime_error("Failed to read user response. Experiment aborted.");
        }
        for (char& c : response) {
            c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
        }
        if (!(response == "y" || response == "yes")) {
            throw std::runtime_error("Experiment aborted by user.");
        }
    }

    std::filesystem::create_directories(results_dir);
    for (Variant variant : config.variants) {
        std::filesystem::create_directories(results_dir / variant_name(variant));
    }

    // Discover matching instances and load only the metadata needed for sorting.
    std::vector<InstanceEntry> instances;
    for (const auto& entry : std::filesystem::directory_iterator(config.instances_dir)) {
        if (entry.is_regular_file() &&
            entry.path().extension() == config.instance_extension) {
            instances.push_back({
                entry.path(),
                load_cluster_count_or_throw(config, entry.path())
            });
        }
    }
    std::sort(instances.begin(),
              instances.end(),
              [&](const InstanceEntry& lhs, const InstanceEntry& rhs) {
                  // Cluster count is primary; natural filename order breaks ties.
                  if (lhs.cluster_count != rhs.cluster_count) {
                      return config.instance_processing_order ==
                                     InstanceProcessingOrder::DescendingByClusters
                                 ? lhs.cluster_count > rhs.cluster_count
                                 : lhs.cluster_count < rhs.cluster_count;
                  }
                  return natural_filename_less(lhs.path, rhs.path);
              });

    if (instances.empty()) {
        throw std::runtime_error("No instance files found in: " +
                                 config.instances_dir.string());
    }

    const int available_instances = static_cast<int>(instances.size());
    if (first_instance < 1 || last_instance < 1) {
        throw std::runtime_error("Instance bounds must be >= 1.");
    }
    if (first_instance > last_instance) {
        throw std::runtime_error("Invalid instance bounds: n1 must be <= n2.");
    }
    if (last_instance > available_instances) {
        throw std::runtime_error(
            "Invalid instance bounds: n2 exceeds number of instances (" +
            std::to_string(available_instances) + ").");
    }

    // User-facing instance bounds are one-based and inclusive.
    const auto selected_begin = instances.begin() + (first_instance - 1);
    const auto selected_end = instances.begin() + last_instance;
    const std::vector<InstanceEntry> selected_instances(
        selected_begin,
        selected_end);

    // Expand selected instances and variants into deterministically ordered pair jobs.
    std::vector<PairJob> jobs;
    jobs.reserve(selected_instances.size() * config.variants.size());
    for (std::size_t instance_index = 0;
         instance_index < selected_instances.size();
         ++instance_index) {
        for (std::size_t variant_index = 0;
             variant_index < config.variants.size();
             ++variant_index) {
            jobs.push_back({
                jobs.size() + 1,
                instance_index,
                config.variants[variant_index]
            });
        }
    }

    const std::size_t total_pairs = jobs.size();
    const std::size_t total_repetition_jobs =
        total_pairs * static_cast<std::size_t>(config.runs_per_variant);
    const std::size_t worker_count =
        std::min<std::size_t>(config.processors, total_repetition_jobs);

    std::cout << "Running instances " << first_instance << "..." << last_instance
              << " (total selected: " << selected_instances.size() << ")\n"
              << "Instance processing order: "
              << instance_processing_order_name(config.instance_processing_order)
              << ".\n"
              << "Running " << total_pairs << " instance/variant pairs and "
              << total_repetition_jobs << " repetitions with "
              << worker_count << " worker threads.\n";

    if (jobs.empty()) {
        return;
    }

    // Load invariant instance metadata once before repetitions run in parallel.
    std::vector<int> selected_n_vertices(selected_instances.size(), 0);
    std::vector<int> selected_max_cluster_size(selected_instances.size(), 0);
    std::vector<long long> selected_official_best(selected_instances.size(), 0);
    std::vector<bool> selected_has_official_best(selected_instances.size(), false);
    std::vector<std::string> selected_official_best_error(selected_instances.size());

    for (std::size_t instance_index = 0;
         instance_index < selected_instances.size();
         ++instance_index) {
        const InstanceEntry& instance =
            selected_instances[instance_index];
        const std::filesystem::path& instance_path = instance.path;

        ExperimentInstanceData metadata_inst;
        std::string load_error;
        if (!config.load_instance(instance_path, metadata_inst, load_error)) {
            throw std::runtime_error("Failed to read instance " +
                                     instance_path.string() + ": " + load_error);
        }
        if (metadata_inst.n_sets != instance.cluster_count) {
            throw std::runtime_error(
                "Cluster count mismatch for instance " +
                instance_path.filename().string() +
                " (metadata=" + std::to_string(instance.cluster_count) +
                ", loaded=" + std::to_string(metadata_inst.n_sets) + ").");
        }
        selected_n_vertices[instance_index] = metadata_inst.n_vertices;
        selected_max_cluster_size[instance_index] =
            max_cluster_size_or_throw(metadata_inst, instance_path);

        if (config.load_official_best) {
            std::string official_best_error;
            selected_has_official_best[instance_index] =
                config.load_official_best(instance_path,
                                          selected_official_best[instance_index],
                                          official_best_error);
            selected_official_best_error[instance_index] =
                std::move(official_best_error);
        } else {
            selected_official_best_error[instance_index] =
                "No official best loader configured";
        }
    }

    // Prepare output paths, limits, and per-seed storage for every pair.
    std::vector<std::unique_ptr<PairRunState>> pair_states;
    pair_states.reserve(jobs.size());
    for (const PairJob& job : jobs) {
        const InstanceEntry& instance =
            selected_instances[job.instance_index];
        const std::filesystem::path& instance_path = instance.path;
        const Variant variant = job.variant;

        auto state = std::make_unique<PairRunState>();
        state->job = job;
        state->instance_path = instance_path;
        state->cluster_count = instance.cluster_count;
        state->n_vertices = selected_n_vertices[job.instance_index];
        state->max_cluster_size =
            selected_max_cluster_size[job.instance_index];
        state->max_iter =
            use_iter_limit
                ? config.max_iter(state->cluster_count, state->n_vertices)
                : std::numeric_limits<unsigned long long>::max();
        state->insert_vertex_limit =
            use_insert_vertex_limit
                ? config.insert_vertex_limit(state->cluster_count,
                                             state->n_vertices,
                                             state->max_cluster_size)
                : std::numeric_limits<unsigned long long>::max();

        if (!use_time_limit && !use_insert_vertex_limit && state->max_iter == 0) {
            throw std::runtime_error(
                "max_iter evaluated to 0 for instance " +
                instance_path.filename().string() +
                " while no time limit is set.");
        }

        state->official_best = selected_official_best[job.instance_index];
        state->has_official_best =
            selected_has_official_best[job.instance_index];
        state->official_best_error =
            selected_official_best_error[job.instance_index];

        const std::filesystem::path variant_dir =
            results_dir / variant_name(variant);
        state->out_path =
            variant_dir / (instance_path.stem().string() + ".txt");
        state->temp_dir =
            variant_dir / (instance_path.stem().string() + ".tmp");

        // Final files are replaced only when their pair is selected for this run.
        if (std::filesystem::exists(state->out_path)) {
            if (!std::filesystem::remove(state->out_path)) {
                throw std::runtime_error(
                    "Failed to remove existing output file: " +
                    state->out_path.string());
            }
        }

        std::error_code temp_remove_error;
        std::filesystem::remove_all(state->temp_dir, temp_remove_error);
        if (temp_remove_error) {
            throw std::runtime_error("Failed to remove stale temporary files: " +
                                     state->temp_dir.string() + ": " +
                                     temp_remove_error.message());
        }

        std::filesystem::create_directories(state->temp_dir);

        state->results.assign(config.runs_per_variant, 0);
        state->temp_paths.resize(config.runs_per_variant);
        for (uint32_t seed = 0; seed < config.runs_per_variant; ++seed) {
            state->temp_paths[seed] =
                state->temp_dir / ("seed_" + std::to_string(seed) + ".txt");
        }
        state->remaining.store(config.runs_per_variant);

        pair_states.push_back(std::move(state));
    }

    // Flatten pair repetitions into independent seed jobs for dynamic scheduling.
    std::vector<SeedJob> seed_jobs;
    seed_jobs.reserve(total_repetition_jobs);
    for (std::size_t pair_index = 0;
         pair_index < pair_states.size();
         ++pair_index) {
        for (uint32_t seed = 0; seed < config.runs_per_variant; ++seed) {
            seed_jobs.push_back({pair_index, seed});
        }
    }

    std::atomic<std::size_t> next_seed_job{0};
    std::atomic<bool> stop_requested{false};
    std::exception_ptr first_exception = nullptr;
    std::mutex exception_mutex;
    std::mutex cout_mutex;

    // Preserve the first worker failure and ask all workers to stop taking jobs.
    auto capture_exception = [&]() {
        {
            std::lock_guard<std::mutex> lock(exception_mutex);
            if (!first_exception) {
                first_exception = std::current_exception();
            }
        }
        stop_requested.store(true);
    };

    auto cleanup_temp_dirs = [&]() {
        for (const std::unique_ptr<PairRunState>& state : pair_states) {
            std::error_code cleanup_error;
            std::filesystem::remove_all(state->temp_dir, cleanup_error);
        }
    };

    auto report_pair_started = [&](PairRunState& state) {
        // Only the first seed reaching a pair prints its start message.
        bool expected = false;
        if (!state.started.compare_exchange_strong(expected, true)) {
            return;
        }

        const auto now = std::chrono::system_clock::now();
        const std::time_t now_t = std::chrono::system_clock::to_time_t(now);
        const std::tm now_tm = make_local_time(now_t);
        std::ostringstream start_message;
        start_message << "[" << std::put_time(&now_tm, "%Y-%m-%d %H:%M:%S") << "] "
                      << "Pair " << state.job.sequence << "/" << total_pairs << " "
                      << "Starting instance="
                      << state.instance_path.filename().string()
                      << ", clusters=" << state.cluster_count
                      << ", variant=" << variant_name(state.job.variant) << '\n';
        {
            std::lock_guard<std::mutex> lock(cout_mutex);
            std::cout << start_message.str();
        }
    };

    auto combine_pair = [&](PairRunState& state) {
        // Compute pair-level statistics after all seeded repetitions complete.
        std::vector<int> sorted_results = state.results;
        std::sort(sorted_results.begin(), sorted_results.end());

        const int best = sorted_results.front();
        const int worst = sorted_results.back();
        const double mean =
            std::accumulate(state.results.begin(), state.results.end(), 0.0) /
            static_cast<double>(state.results.size());

        const std::size_t count = sorted_results.size();
        const double median =
            count % 2 == 0
                ? (static_cast<double>(sorted_results[count / 2 - 1]) +
                   static_cast<double>(sorted_results[count / 2])) /
                      2.0
                : static_cast<double>(sorted_results[count / 2]);

        {
            // Merge deterministic seed-order traces followed by a summary.
            std::ofstream out(state.out_path, std::ios::trunc);
            if (!out) {
                throw std::runtime_error("Failed to open output file: " +
                                         state.out_path.string());
            }

            out << "Instance: " << state.instance_path.filename().string() << "\n";
            out << "Variant: " << variant_name(state.job.variant) << "\n";
            out << "MaxIterations: ";
            if (use_iter_limit) {
                out << state.max_iter;
            } else {
                out << "unlimited";
            }
            out << "\n";
            out << "InsertVertexLimit: ";
            if (use_insert_vertex_limit) {
                out << state.insert_vertex_limit;
            } else {
                out << "unlimited";
            }
            out << "\n";
            out << "TimeLimitSeconds: ";
            if (use_time_limit) {
                out << config.max_seconds;
            } else {
                out << "unlimited";
            }
            out << "\n";
            out << "Runs: " << config.runs_per_variant << "\n\n";

            for (uint32_t seed = 0; seed < config.runs_per_variant; ++seed) {
                std::ifstream seed_out(state.temp_paths[seed]);
                if (!seed_out) {
                    throw std::runtime_error(
                        "Failed to read temporary output file: " +
                        state.temp_paths[seed].string());
                }
                out << seed_out.rdbuf();
            }

            out << "\n=== Summary ===\n";
            out << "Best: " << best << "\n";
            out << "Worst: " << worst << "\n";
            out << "OfficialBest: ";
            if (state.has_official_best) {
                out << state.official_best;
            } else {
                out << "unavailable";
                if (!state.official_best_error.empty()) {
                    out << " (" << state.official_best_error << ")";
                }
            }
            out << "\n";
            out << std::fixed << std::setprecision(2);
            out << "Mean: " << mean << "\n";
            out << "Median: " << median << "\n";
        }

        // Temporary seed traces are no longer needed after a successful merge.
        std::error_code temp_cleanup_error;
        std::filesystem::remove_all(state.temp_dir, temp_cleanup_error);
        if (temp_cleanup_error) {
            throw std::runtime_error("Failed to remove temporary files: " +
                                     state.temp_dir.string() + ": " +
                                     temp_cleanup_error.message());
        }
    };

    auto run_seed = [&](const SeedJob& seed_job) {
        PairRunState& state = *pair_states[seed_job.pair_index];
        const uint32_t seed = seed_job.seed;
        report_pair_started(state);

        // Each worker loads its own instance copy to avoid shared mutable data.
        ExperimentInstanceData inst;
        std::string load_error;
        if (!config.load_instance(state.instance_path, inst, load_error)) {
            throw std::runtime_error("Failed to read instance " +
                                     state.instance_path.string() + ": " +
                                     load_error);
        }
        if (inst.n_sets != state.cluster_count ||
            inst.n_vertices != state.n_vertices) {
            throw std::runtime_error(
                "Instance metadata mismatch for " +
                state.instance_path.filename().string() +
                " (expected clusters=" + std::to_string(state.cluster_count) +
                ", vertices=" + std::to_string(state.n_vertices) +
                "; loaded clusters=" + std::to_string(inst.n_sets) +
                ", vertices=" + std::to_string(inst.n_vertices) + ").");
        }

        {
            std::ofstream out(state.temp_paths[seed], std::ios::trunc);
            if (!out) {
                throw std::runtime_error("Failed to open temporary output file: " +
                                         state.temp_paths[seed].string());
            }
            out << "=== Seed " << seed << " ===\n";
        }

        std::vector<int> solution;
        int heuristic_distance = 0;
        std::string error;
        if (!run_test(inst,
                      state.job.variant,
                      seed,
                      state.max_iter,
                      heuristic_max_seconds,
                      state.insert_vertex_limit,
                      state.temp_paths[seed],
                      solution,
                      heuristic_distance,
                      error)) {
            throw std::runtime_error(
                "Run failed for instance " +
                state.instance_path.filename().string() +
                ", variant " + std::string(variant_name(state.job.variant)) +
                ", seed " + std::to_string(seed) + ": " + error);
        }

        validate_run_or_throw(solution,
                              heuristic_distance,
                              inst,
                              state.instance_path,
                              state.job.variant,
                              seed);
        state.results[seed] = heuristic_distance;

        // The final finishing seed atomically claims responsibility for combining output.
        if (state.remaining.fetch_sub(1) == 1) {
            combine_pair(state);
        }
    };

    auto worker = [&]() {
        // Workers claim seed jobs through one atomic index until work ends or one fails.
        while (!stop_requested.load()) {
            const std::size_t seed_job_index = next_seed_job.fetch_add(1);
            if (seed_job_index >= seed_jobs.size()) {
                break;
            }

            try {
                run_seed(seed_jobs[seed_job_index]);
            } catch (...) {
                capture_exception();
                break;
            }
        }
    };

    std::vector<std::thread> workers;
    workers.reserve(worker_count);
    for (std::size_t i = 0; i < worker_count; ++i) {
        workers.emplace_back(worker);
    }
    for (std::thread& thread : workers) {
        thread.join();
    }

    // Remove partial traces before propagating a worker exception to the caller.
    if (first_exception) {
        cleanup_temp_dirs();
        std::rethrow_exception(first_exception);
    }
}
