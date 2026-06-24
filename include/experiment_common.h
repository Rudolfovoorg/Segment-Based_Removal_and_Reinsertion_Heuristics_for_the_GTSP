#pragma once

#include "gtsp.h"

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <functional>
#include <string>
#include <vector>

// Common in-memory representation produced by all benchmark-library loaders.
struct ExperimentInstanceData {
    std::vector<std::vector<double>> distances;
    std::vector<int> vertex_to_set_map;
    std::vector<dbs_t> set_to_vertices_map;
    int n_sets = 0;
    int n_vertices = 0;
};

// Loader callbacks return false and describe parsing failures through the error string.
using ExperimentInstanceLoader = std::function<bool(
    const std::filesystem::path&,
    ExperimentInstanceData&,
    std::string&)>;

using OfficialBestLoader = std::function<bool(
    const std::filesystem::path&,
    long long&,
    std::string&)>;

using ClusterCountLoader = std::function<bool(
    const std::filesystem::path&,
    int&,
    std::string&)>;

// Instance ranges are applied after sorting by cluster count in this direction.
enum class InstanceProcessingOrder {
    AscendingByClusters,
    DescendingByClusters
};

// Complete configuration required by the shared parallel experiment runner.
struct ExperimentConfig {
    std::size_t processors = 1;
    std::filesystem::path data_dir;
    std::filesystem::path instances_dir;
    std::string instance_extension;
    InstanceProcessingOrder instance_processing_order =
        InstanceProcessingOrder::AscendingByClusters;
    double max_seconds = 0.0;
    // Limit callbacks receive (k, n) or (k, n, s), where s is maximum cluster size.
    std::function<unsigned long long(int, int)> max_iter;
    std::function<unsigned long long(int, int, int)> insert_vertex_limit;
    uint32_t runs_per_variant = 1;
    std::vector<Variant> variants;
    ExperimentInstanceLoader load_instance;
    ClusterCountLoader load_cluster_count;
    OfficialBestLoader load_official_best;
};

const char* variant_name(Variant variant);
// Compare filenames naturally so numeric fragments are ordered by value.
bool natural_filename_less(const std::filesystem::path& lhs,
                           const std::filesystem::path& rhs);
// Run the inclusive, one-based instance range using the supplied configuration.
void run_experiment(const ExperimentConfig& config,
                    int first_instance,
                    int last_instance);
