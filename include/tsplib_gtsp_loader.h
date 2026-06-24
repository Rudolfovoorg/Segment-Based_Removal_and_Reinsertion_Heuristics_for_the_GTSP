#pragma once

#include "experiment_common.h"

#include <filesystem>
#include <string>

// Load a complete TSPLIB GTSP instance, including distances and set membership.
bool read_tsplib_gtsp_instance(const std::filesystem::path& path,
                               ExperimentInstanceData& inst,
                               std::string& error);

// Read only GTSP_SETS when full instance loading is unnecessary.
bool read_tsplib_gtsp_cluster_count(const std::filesystem::path& path,
                                    int& cluster_count,
                                    std::string& error);

// Extract the smallest objective encoded by matching GLKH tour filenames.
bool read_glkh_tour_filename_best(const std::filesystem::path& tours_dir,
                                  const std::filesystem::path& instance_path,
                                  long long& official_best,
                                  std::string& error);
