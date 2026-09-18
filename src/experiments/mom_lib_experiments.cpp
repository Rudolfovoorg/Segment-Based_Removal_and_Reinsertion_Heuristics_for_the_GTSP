#include "experiment_common.h"
#include "tsplib_gtsp_loader.h"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <stdexcept>

namespace {

unsigned long long mom_lib_max_iter(int k, int n) {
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

bool read_mom_lib_official_best(const std::filesystem::path& instance_path,
                                long long& official_best,
                                std::string& error) {
    return read_glkh_tour_filename_best(
        std::filesystem::path("data/mom_lib") / "G-TOURS",
        instance_path,
        official_best,
        error);
}

ExperimentConfig make_mom_lib_config() {
    const std::filesystem::path data_dir = "data/mom_lib";

    ExperimentConfig config;
    config.processors = 48;
    config.data_dir = data_dir;
    config.instances_dir = data_dir / "INSTANCES";
    config.instance_extension = ".gtsp";
    config.instance_stems = {
        "50i2000-603",
        "50i2500-707",
        "50i3000-802",
        "50kroA100",
        "50kroB100",
        "50lin105",
        "50lin318",
        "50nrw1379",
        "50pcb1173",
        "50pcb442",
        "50pr1002",
        "50pr439",
        "50rat783",
        "50rat99",
        "50vm1084",
        "72vm1084-8x9",
        "75lin105",
        "81vm1084-9x9",
        "100i1000-410",
        "100i1500-506",
        "100i2000-604",
        "100i2500-708",
        "100i3000-803",
        "100nrw1379",
        "100pcb1173",
        "100pr1002",
        "100prb1173-10x10",
        "100rat783",
        "100rat783-10x10",
        "100vm1084",
        "144pcb1173-12x12",
        "144rat783-12x12",
        "150i1000-411",
        "150i1500-507",
        "150i2000-605",
        "150i2500-709",
        "150i3000-804",
        "150nrw1379",
        "150pcb1173",
        "150pr1002",
        "150rat783",
        "150vm1084",
        "200i2000-606",
        "200i2500-710",
        "200i3000-805"
    };
    config.instance_processing_order =
        InstanceProcessingOrder::DescendingByClusters;
    config.max_seconds = 0.0;
    //config.max_iter = mom_lib_max_iter;
    config.max_iter = {};
    config.insert_vertex_limit = [](int k, int n, int s) {
        if (n <= 0 || s <= 0 || k <= 0) {
            throw std::runtime_error(
                "Cannot compute insert_vertex_limit for an instance with n <= 0 or s <= 0 or k <= 0.");
        }
        const long double clusters = static_cast<long double>(k);
        const long double vertices = static_cast<long double>(n);
        const long double max_cluster_size = static_cast<long double>(s);
        const long double limit =
            vertices * max_cluster_size * std::pow(clusters, 2.5L);
        return static_cast<unsigned long long>(limit);
    };
    config.runs_per_variant = 100;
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
    config.load_official_best = read_mom_lib_official_best;
    return config;
}

} // namespace

void run_mom_lib_experiment(int first_instance, int last_instance) {
    run_experiment(make_mom_lib_config(), first_instance, last_instance);
}

void run_mom_experiment1(int first_instance, int last_instance) {
    run_mom_lib_experiment(first_instance, last_instance);
}
