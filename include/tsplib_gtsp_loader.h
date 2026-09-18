#pragma once

#include "experiment_common.h"

#include <filesystem>
#include <string>

bool read_tsplib_gtsp_instance(const std::filesystem::path& path,
                               ExperimentInstanceData& inst,
                               std::string& error);

bool read_tsplib_gtsp_cluster_count(const std::filesystem::path& path,
                                    int& cluster_count,
                                    std::string& error);

bool read_glkh_tour_filename_best(const std::filesystem::path& tours_dir,
                                  const std::filesystem::path& instance_path,
                                  long long& official_best,
                                  std::string& error);
