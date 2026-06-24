#include "experiment_common.h"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <string>

namespace {

bool read_gtsp_lib_instance_text(const std::filesystem::path& path,
                                 ExperimentInstanceData& inst,
                                 std::string& error) {
    // GTSP-LIB text instances begin with N, M, symmetry, and triangle fields.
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

    // Build both set mappings while converting file vertices from one-based indexing.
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
            const int v = node - 1;
            if (v < 0 || v >= inst.n_vertices) {
                error = "Cluster node out of range";
                return false;
            }
            inst.vertex_to_set_map[v] = set_idx;
            inst.set_to_vertices_map[set_idx].set(v);
        }
    }

    // The remainder of the file is a dense n-by-n distance matrix.
    inst.distances.assign(inst.n_vertices,
                          std::vector<double>(inst.n_vertices, 0.0));
    for (int i = 0; i < inst.n_vertices; ++i) {
        for (int j = 0; j < inst.n_vertices; ++j) {
            int w = 0;
            if (!(in >> w)) {
                error = "Failed to read distance matrix";
                return false;
            }
            inst.distances[i][j] = static_cast<double>(w);
        }
    }

    return true;
}

bool read_gtsp_lib_cluster_count(const std::filesystem::path& path,
                                 int& cluster_count,
                                 std::string& error) {
    // Read only the first two fields when full instance data is unnecessary.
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

bool read_gtsp_lib_official_best(const std::filesystem::path& instance_path,
                                 long long& official_best,
                                 std::string& error) {
    // Official values are stored in a matching SolutionsText file.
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

unsigned long long gtsp_lib_max_iter(int k, int n) {
    if (n <= 0) {
        throw std::runtime_error(
            "Cannot compute max_iter for an instance with n <= 0.");
    }

    const long double clusters = static_cast<long double>(k);
    const long double vertices = static_cast<long double>(n);
    // Preserve the legacy k^4 / n iteration-budget formula.
    const long double iterations =
        clusters * clusters * clusters * clusters / vertices;
    return static_cast<unsigned long long>(iterations);
}

ExperimentConfig make_gtsp_lib_config() {
    const std::filesystem::path data_dir = "data/gtsp_lib";

    ExperimentConfig config;
    config.processors = 48;
    config.data_dir = data_dir;
    config.instances_dir = data_dir / "InstancesText";
    config.instance_extension = ".txt";
    config.instance_processing_order =
        InstanceProcessingOrder::DescendingByClusters;
    config.max_seconds = 0.0;
    // Limit work by vertex insertions instead of iterations or wall-clock time.
    config.max_iter = {};
    //config.max_iter = gtsp_lib_max_iter;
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
    config.load_instance = read_gtsp_lib_instance_text;
    config.load_cluster_count = read_gtsp_lib_cluster_count;
    config.load_official_best = read_gtsp_lib_official_best;
    return config;
}

} // namespace

void run_gtsp_lib_experiment(int first_instance, int last_instance) {
    run_experiment(make_gtsp_lib_config(), first_instance, last_instance);
}

// Preserve the original experiment entry point used by existing callers.
void run_experiment1(int first_instance, int last_instance) {
    run_gtsp_lib_experiment(first_instance, last_instance);
}
