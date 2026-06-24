#include "experiment_common.h"
#include "tsplib_gtsp_loader.h"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>

namespace {

// Compute the legacy iteration budget k^4 / n, with at least one iteration.
[[maybe_unused]] unsigned long long large_lib_max_iter(int k, int n) {
    if (n <= 0) {
        throw std::runtime_error(
            "Cannot compute max_iter for an instance with n <= 0.");
    }

    const long double clusters = static_cast<long double>(k);
    const long double vertices = static_cast<long double>(n);
    const long double iterations =
        clusters * clusters * clusters * clusters / vertices;
    return std::max(1ULL, static_cast<unsigned long long>(iterations));
}

std::string trim(std::string value) {
    // Normalize CSV fields before comparing names or parsing values.
    const std::size_t first = value.find_first_not_of(" \t\r\n");
    if (first == std::string::npos) {
        return {};
    }
    const std::size_t last = value.find_last_not_of(" \t\r\n");
    return value.substr(first, last - first + 1);
}

bool read_large_lib_official_best(const std::filesystem::path& instance_path,
                                  long long& official_best,
                                  std::string& error) {
    // Large-library best-known values are stored in one shared CSV file.
    const std::filesystem::path best_solutions_path =
        std::filesystem::path("data/large_lib") / "best_solutions.txt";

    std::ifstream in(best_solutions_path);
    if (!in) {
        error = "Best solutions file not found: " +
                best_solutions_path.string();
        return false;
    }

    const std::string target_name = instance_path.filename().string();
    std::string line;
    bool skipped_header = false;
    while (std::getline(in, line)) {
        // The first row contains column names rather than instance data.
        if (!skipped_header) {
            skipped_header = true;
            continue;
        }

        std::stringstream row(line);
        std::string instance_name;
        std::string best_value;
        if (!std::getline(row, instance_name, ',') ||
            !std::getline(row, best_value)) {
            continue;
        }

        if (trim(instance_name) != target_name) {
            continue;
        }

        // Require the complete value field to contain one valid integer.
        try {
            std::size_t pos = 0;
            const std::string clean_best = trim(best_value);
            official_best = std::stoll(clean_best, &pos);
            if (!trim(clean_best.substr(pos)).empty()) {
                error = "Invalid best solution value for: " + target_name;
                return false;
            }
            return true;
        } catch (const std::exception&) {
            error = "Invalid best solution value for: " + target_name;
            return false;
        }
    }

    error = "Best solution not found for: " + target_name;
    return false;
}

ExperimentConfig make_large_lib_config() {
    const std::filesystem::path data_dir = "data/large_lib";

    ExperimentConfig config;
    config.processors = 48;
    config.data_dir = data_dir;
    config.instances_dir = data_dir / "large_lib";
    config.instance_extension = ".gtsp";
    config.instance_processing_order =
        InstanceProcessingOrder::DescendingByClusters;
    config.max_seconds = 0.0;
    // Limit work by vertex insertions instead of iterations or wall-clock time.
    config.max_iter = {};
    //config.max_iter = large_lib_max_iter;
    config.insert_vertex_limit = [](int k, int n, int s) {
        if (n <= 0 || s <= 0 || k <= 0) {
            throw std::runtime_error(
                "Cannot compute insert_vertex_limit for an instance with n <= 0 or s <= 0 or k <= 0.");
        }
        const long double clusters = static_cast<long double>(k);
        const long double vertices = static_cast<long double>(n);
        const long double max_cluster_size = static_cast<long double>(s);
        // Large instances use the earlier n s k^2 insertion-budget snapshot.
        const long double limit =
            vertices * max_cluster_size * std::pow(clusters, 2L);
        return static_cast<unsigned long long>(limit);
    };
    config.runs_per_variant = 30;
    // Run only the three uniform variants selected for the large-library analysis.
    config.variants = {
        UNIFORM_SINGLE_REINSERT,
        UNIFORM_ALL_REINSERT,
        UNIFORM_ALL_NO_REINSERT
    };
    config.load_instance = read_tsplib_gtsp_instance;
    config.load_cluster_count = read_tsplib_gtsp_cluster_count;
    config.load_official_best = read_large_lib_official_best;
    return config;
}

} // namespace

void run_large_lib_experiment(int first_instance, int last_instance) {
    run_experiment(make_large_lib_config(), first_instance, last_instance);
}
