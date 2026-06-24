#include "experiment_common.h"
#include "tsplib_gtsp_loader.h"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <stdexcept>

namespace {

// Compute the legacy iteration budget k^4 / n, with at least one iteration.
[[maybe_unused]] unsigned long long baf_lib_max_iter(int k, int n) {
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

bool read_baf_lib_official_best(const std::filesystem::path& instance_path,
                                long long& official_best,
                                std::string& error) {
    // BAF best-known values are encoded in GLKH tour filenames.
    return read_glkh_tour_filename_best(
        std::filesystem::path("data/baf_lib") / "G-TOURS",
        instance_path,
        official_best,
        error);
}

ExperimentConfig make_baf_lib_config() {
    const std::filesystem::path data_dir = "data/baf_lib";

    ExperimentConfig config;
    config.processors = 48;
    config.data_dir = data_dir;
    config.instances_dir = data_dir / "INSTANCES";
    config.instance_extension = ".gtsp";
    config.instance_processing_order =
        InstanceProcessingOrder::DescendingByClusters;
    config.max_seconds = 0.0;
    // Limit work by vertex insertions instead of iterations or wall-clock time.
    config.max_iter = {};
    //config.max_iter = baf_lib_max_iter;
    config.insert_vertex_limit = [](int k, int n, int s) {
        if (n <= 0 || s <= 0 || k <= 0) {
            throw std::runtime_error(
                "Cannot compute insert_vertex_limit for an instance with n <= 0 or s <= 0 or k <= 0.");
        }
        const long double clusters = static_cast<long double>(k);
        const long double vertices = static_cast<long double>(n);
        const long double max_cluster_size = static_cast<long double>(s);
        // Use the n s k^2.5 insertion budget applied in the main experiments.
        const long double limit =
            vertices * max_cluster_size * std::pow(clusters, 2.5L);
        return static_cast<unsigned long long>(limit);
    };
    config.runs_per_variant = 100;
    // Evaluate every combination of selection, scope, and reinsertion strategy.
    config.variants = {
        WEIGHTED_SINGLE_REINSERT,
        WEIGHTED_SINGLE_NO_REINSERT,
        WEIGHTED_ALL_REINSERT,
        WEIGHTED_ALL_NO_REINSERT,
        UNIFORM_SINGLE_REINSERT,
        UNIFORM_SINGLE_NO_REINSERT,
        UNIFORM_ALL_REINSERT,
        UNIFORM_ALL_NO_REINSERT
    };
    config.load_instance = read_tsplib_gtsp_instance;
    config.load_cluster_count = read_tsplib_gtsp_cluster_count;
    config.load_official_best = read_baf_lib_official_best;
    return config;
}

} // namespace

void run_baf_lib_experiment(int first_instance, int last_instance) {
    run_experiment(make_baf_lib_config(), first_instance, last_instance);
}

// Preserve the original experiment entry point used by existing callers.
void run_baf_experiment1(int first_instance, int last_instance) {
    run_baf_lib_experiment(first_instance, last_instance);
}
