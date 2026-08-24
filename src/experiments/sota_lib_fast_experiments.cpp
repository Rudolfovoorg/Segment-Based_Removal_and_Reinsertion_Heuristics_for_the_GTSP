#include "experiment_common.h"
#include "tsplib_gtsp_loader.h"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>

namespace {

constexpr int gtsp_instance_count = 88;
constexpr int baf_instance_count = 56;

unsigned long long insertion_limit(int k, int n, int s) {
    if(n <= 0 || s <= 0 || k <= 0) {
        throw std::runtime_error(
            "Cannot compute insert_vertex_limit for an instance with n <= 0 or s <= 0 or k <= 0.");
    }
    const long double clusters = static_cast<long double>(k);
    const long double vertices = static_cast<long double>(n);
    const long double max_cluster_size = static_cast<long double>(s);
    const long double limit =
        vertices * max_cluster_size * std::pow(clusters, 2.5L);
    return static_cast<unsigned long long>(limit);
}

void configure_fast_experiment(ExperimentConfig& config) {
    config.processors = 5;
    config.results_directory_prefix = "experiment_fast_results";
    config.instance_processing_order =
        InstanceProcessingOrder::DescendingByClusters;
    config.max_seconds = 0.0;
    config.max_iter = {};
    config.insert_vertex_limit = insertion_limit;
    config.runs_per_variant = 10;
    config.variants = {
        UNIFORM_SINGLE_REINSERT_FAST,
        UNIFORM_ALL_REINSERT_FAST,
        UNIFORM_ALL_NO_REINSERT_FAST
    };
}

bool read_gtsp_lib_instance_text(const std::filesystem::path& path,
                                 ExperimentInstanceData& instance,
                                 std::string& error) {
    std::ifstream input(path);
    if(!input) {
        error = "Failed to open instance file: " + path.string();
        return false;
    }

    std::string label;
    if(!(input >> label >> instance.n_vertices) || label != "N:") {
        error = "Failed to read N";
        return false;
    }
    if(!(input >> label >> instance.n_sets) || label != "M:") {
        error = "Failed to read M";
        return false;
    }
    std::string symmetric;
    if(!(input >> label >> symmetric) || label != "Symmetric:") {
        error = "Failed to read Symmetric";
        return false;
    }
    std::string triangle;
    if(!(input >> label >> triangle) || label != "Triangle:") {
        error = "Failed to read Triangle";
        return false;
    }

    instance.vertex_to_set_map.assign(instance.n_vertices, -1);
    instance.set_to_vertices_map.assign(
        instance.n_sets, dbs_t(instance.n_vertices));
    for(int set = 0; set < instance.n_sets; ++set) {
        int count = 0;
        if(!(input >> count)) {
            error = "Failed to read cluster size";
            return false;
        }
        for(int member = 0; member < count; ++member) {
            int one_based_vertex = 0;
            if(!(input >> one_based_vertex)) {
                error = "Failed to read cluster node";
                return false;
            }
            const int vertex = one_based_vertex - 1;
            if(vertex < 0 || vertex >= instance.n_vertices) {
                error = "Cluster node out of range";
                return false;
            }
            instance.vertex_to_set_map[vertex] = set;
            instance.set_to_vertices_map[set].set(vertex);
        }
    }

    instance.distances.assign(
        instance.n_vertices,
        std::vector<double>(instance.n_vertices, 0.0));
    for(int from = 0; from < instance.n_vertices; ++from) {
        for(int to = 0; to < instance.n_vertices; ++to) {
            int weight = 0;
            if(!(input >> weight)) {
                error = "Failed to read distance matrix";
                return false;
            }
            instance.distances[from][to] = static_cast<double>(weight);
        }
    }
    return true;
}

bool read_gtsp_lib_cluster_count(const std::filesystem::path& path,
                                 int& cluster_count,
                                 std::string& error) {
    std::ifstream input(path);
    if(!input) {
        error = "Failed to open instance file: " + path.string();
        return false;
    }

    std::string label;
    int n_vertices = 0;
    if(!(input >> label >> n_vertices) || label != "N:") {
        error = "Failed to read N";
        return false;
    }
    if(n_vertices <= 0) {
        error = "N must be positive";
        return false;
    }
    if(!(input >> label >> cluster_count) || label != "M:") {
        error = "Failed to read M";
        return false;
    }
    if(cluster_count <= 0) {
        error = "M must be positive";
        return false;
    }
    return true;
}

bool read_gtsp_lib_official_best(const std::filesystem::path& instance_path,
                                 long long& official_best,
                                 std::string& error) {
    const std::filesystem::path solution_path =
        std::filesystem::path("data/gtsp_lib") / "SolutionsText" /
        (instance_path.stem().string() + ".txt");
    std::ifstream input(solution_path);
    if(!input) {
        error = "Official solution file not found: " + solution_path.string();
        return false;
    }

    long long solution_size = 0;
    if(!(input >> solution_size >> official_best)) {
        error = "Failed to read official solution value from: " +
                solution_path.string();
        return false;
    }
    return true;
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

bool read_baf_lib_official_best(const std::filesystem::path& instance_path,
                                long long& official_best,
                                std::string& error) {
    return read_glkh_tour_filename_best(
        std::filesystem::path("data/baf_lib") / "G-TOURS",
        instance_path,
        official_best,
        error);
}

ExperimentConfig make_gtsp_lib_fast_config() {
    const std::filesystem::path data_dir = "data/gtsp_lib";
    ExperimentConfig config;
    configure_fast_experiment(config);
    config.data_dir = data_dir;
    config.instances_dir = data_dir / "InstancesText";
    config.instance_extension = ".txt";
    config.load_instance = read_gtsp_lib_instance_text;
    config.load_cluster_count = read_gtsp_lib_cluster_count;
    config.load_official_best = read_gtsp_lib_official_best;
    return config;
}

ExperimentConfig make_mom_lib_fast_config() {
    const std::filesystem::path data_dir = "data/mom_lib";
    ExperimentConfig config;
    configure_fast_experiment(config);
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
    config.load_instance = read_tsplib_gtsp_instance;
    config.load_cluster_count = read_tsplib_gtsp_cluster_count;
    config.load_official_best = read_mom_lib_official_best;
    return config;
}

ExperimentConfig make_baf_lib_fast_config() {
    const std::filesystem::path data_dir = "data/baf_lib";
    ExperimentConfig config;
    configure_fast_experiment(config);
    config.data_dir = data_dir;
    config.instances_dir = data_dir / "INSTANCES";
    config.instance_extension = ".gtsp";
    config.load_instance = read_tsplib_gtsp_instance;
    config.load_cluster_count = read_tsplib_gtsp_cluster_count;
    config.load_official_best = read_baf_lib_official_best;
    return config;
}

} // namespace

void run_sota_lib_fast_experiments() {
    const ExperimentConfig gtsp_config = make_gtsp_lib_fast_config();
    run_experiment(gtsp_config, 1, gtsp_instance_count);

    const ExperimentConfig mom_config = make_mom_lib_fast_config();
    run_experiment(
        mom_config, 1, static_cast<int>(mom_config.instance_stems.size()));

    const ExperimentConfig baf_config = make_baf_lib_fast_config();
    run_experiment(baf_config, 1, baf_instance_count);
}
