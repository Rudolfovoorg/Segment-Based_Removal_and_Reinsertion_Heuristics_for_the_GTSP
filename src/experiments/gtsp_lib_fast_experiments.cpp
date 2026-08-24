#include "experiment_common.h"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>

namespace {

bool read_gtsp_lib_instance_text_fast(const std::filesystem::path& path,
                                      ExperimentInstanceData& inst,
                                      std::string& error) {
    std::ifstream in(path);
    if (!in) {
        error = "Failed to open instance file: " + path.string();
        return false;
    }

    std::string label;
    if (!(in >> label >> inst.n_vertices) || label != "N:") {
        error = "Failed to read N";
        return false;
    }
    if (!(in >> label >> inst.n_sets) || label != "M:") {
        error = "Failed to read M";
        return false;
    }
    std::string symmetric;
    if (!(in >> label >> symmetric) || label != "Symmetric:") {
        error = "Failed to read Symmetric";
        return false;
    }
    std::string triangle;
    if (!(in >> label >> triangle) || label != "Triangle:") {
        error = "Failed to read Triangle";
        return false;
    }

    inst.vertex_to_set_map.assign(inst.n_vertices, -1);
    inst.set_to_vertices_map.assign(inst.n_sets, dbs_t(inst.n_vertices));

    for (int set_idx = 0; set_idx < inst.n_sets; ++set_idx) {
        int count = 0;
        if (!(in >> count)) {
            error = "Failed to read cluster size";
            return false;
        }
        for (int i = 0; i < count; ++i) {
            int node = 0;
            if (!(in >> node)) {
                error = "Failed to read cluster node";
                return false;
            }
            const int vertex = node - 1;
            if (vertex < 0 || vertex >= inst.n_vertices) {
                error = "Cluster node out of range";
                return false;
            }
            inst.vertex_to_set_map[vertex] = set_idx;
            inst.set_to_vertices_map[set_idx].set(vertex);
        }
    }

    inst.distances.assign(inst.n_vertices,
                          std::vector<double>(inst.n_vertices, 0.0));
    for (int from = 0; from < inst.n_vertices; ++from) {
        for (int to = 0; to < inst.n_vertices; ++to) {
            int weight = 0;
            if (!(in >> weight)) {
                error = "Failed to read distance matrix";
                return false;
            }
            inst.distances[from][to] = static_cast<double>(weight);
        }
    }

    return true;
}

bool read_gtsp_lib_cluster_count_fast(const std::filesystem::path& path,
                                      int& cluster_count,
                                      std::string& error) {
    std::ifstream in(path);
    if (!in) {
        error = "Failed to open instance file: " + path.string();
        return false;
    }

    std::string label;
    int n_vertices = 0;
    if (!(in >> label >> n_vertices) || label != "N:") {
        error = "Failed to read N";
        return false;
    }
    if (n_vertices <= 0) {
        error = "N must be positive";
        return false;
    }
    if (!(in >> label >> cluster_count) || label != "M:") {
        error = "Failed to read M";
        return false;
    }
    if (cluster_count <= 0) {
        error = "M must be positive";
        return false;
    }

    return true;
}

bool read_gtsp_lib_official_best_fast(const std::filesystem::path& instance_path,
                                      long long& official_best,
                                      std::string& error) {
    const std::filesystem::path solution_path =
        std::filesystem::path("data/gtsp_lib") / "SolutionsText" /
        (instance_path.stem().string() + ".txt");

    std::ifstream in(solution_path);
    if (!in) {
        error = "Official solution file not found: " + solution_path.string();
        return false;
    }

    long long solution_size = 0;
    if (!(in >> solution_size >> official_best)) {
        error = "Failed to read official solution value from: " +
                solution_path.string();
        return false;
    }

    return true;
}

ExperimentConfig make_gtsp_lib_fast_config() {
    const std::filesystem::path data_dir = "data/gtsp_lib";

    ExperimentConfig config;
    config.processors = 5;
    config.data_dir = data_dir;
    config.results_directory_prefix = "experiment_fast_results";
    config.instances_dir = data_dir / "InstancesText";
    config.instance_extension = ".txt";
    config.instance_stems = {
        "217vm1084",
        "212u1060",
        "207si1032",
        "201pr1002",
        "200dsj1000",
        "157rat783",
        "145u724",
        "134gr666"
    };
    config.instance_processing_order =
        InstanceProcessingOrder::DescendingByClusters;
    config.max_seconds = 0.0;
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
    config.runs_per_variant = 10;
    config.variants = {
        UNIFORM_SINGLE_REINSERT_FAST,
        UNIFORM_ALL_REINSERT_FAST,
        UNIFORM_ALL_NO_REINSERT_FAST
    };
    config.load_instance = read_gtsp_lib_instance_text_fast;
    config.load_cluster_count = read_gtsp_lib_cluster_count_fast;
    config.load_official_best = read_gtsp_lib_official_best_fast;
    return config;
}

} // namespace

void run_gtsp_lib_fast_experiment(int first_instance, int last_instance) {
    run_experiment(make_gtsp_lib_fast_config(), first_instance, last_instance);
}
