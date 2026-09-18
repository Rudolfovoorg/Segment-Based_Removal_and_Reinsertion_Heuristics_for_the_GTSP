#pragma once

#include <filesystem>
#include <limits>

#include <boost/dynamic_bitset.hpp>
#include <cstdint>
#include <random>
#include <utility>
#include <vector>

using dbs_t = boost::dynamic_bitset<>;

constexpr bool DEBUG_CHECKING = false;
constexpr bool PRINT_VERTICES_IN_OUTPUT = false;
constexpr bool RUN_TESTS = false;

enum Variant {
	WEIGHTED_SINGLE_REINSERT,
	WEIGHTED_SINGLE_NO_REINSERT,
	WEIGHTED_ALL_REINSERT,
	WEIGHTED_ALL_NO_REINSERT,
	UNIFORM_SINGLE_REINSERT,
	UNIFORM_SINGLE_NO_REINSERT,
	UNIFORM_ALL_REINSERT,
	UNIFORM_ALL_NO_REINSERT,
	UNIFORM_SINGLE_REINSERT_FAST,
	UNIFORM_ALL_REINSERT_FAST,
	UNIFORM_ALL_NO_REINSERT_FAST
};

enum DistributionVertices {
    ACTIVE,
    ALL
};

enum Distribution {
    UNIFORM,
    WEIGHTED,
    INVERSE_WEIGHTED
};


struct GTSPData {
    GTSPData(const std::vector<std::vector<double>>& distances_,
             const std::vector<dbs_t>& set_to_vertices_map_,
             const std::vector<int>& vertex_to_set_map_,
             int n_set_,
             int n_vertices_,
             Variant variant_,
             uint32_t seed_,
             std::filesystem::path output_path_ = {})
        : distances(distances_),
          vertex_to_set_map(vertex_to_set_map_),
          set_to_vertices_map(set_to_vertices_map_),
          n_sets(n_set_),
          n_vertices(n_vertices_),
          variant(variant_),
          seed(seed_),
          output_path(std::move(output_path_)) {}

    // We make object uncopiable after initialization, this prevents accidental large copies
    GTSPData(const GTSPData&) = delete;
    GTSPData& operator=(const GTSPData&) = delete;
    GTSPData(GTSPData&&) = delete;
    GTSPData& operator=(GTSPData&&) = delete;

    // Problem data
    const std::vector<std::vector<double>> distances;
    const std::vector<int> vertex_to_set_map;
    const std::vector<dbs_t> set_to_vertices_map;
    const int n_sets;
    const int n_vertices;

    // Algorithm parameters
    const Variant variant;
    const uint32_t seed;
    const std::filesystem::path output_path;
    mutable unsigned long long insert_vertex_count = 0;
};

struct Solution {
    Solution()
         : cycle(),
           set_repres(),
           cycle_start(-1),
           distance(-1) {}

    explicit Solution(int n_sets)
         : cycle(n_sets, std::make_pair(-1, -1)),
           set_repres(n_sets, -1),
           cycle_start(-1),
           distance(-1) {}
    /*
    Solution(std::vector<std::pair<int, int>> cycle_,
             int cycle_start_,
             std::vector<int> set_repres_,
             int distance_)
         : cycle(std::move(cycle_)),
           set_repres(std::move(set_repres_)),
           cycle_start(cycle_start_),
           distance(distance_) {}
    */
    std::vector<std::pair<int, int>> cycle;
    std::vector<int> set_repres;
    int cycle_start;
    int distance;
};

struct State {
	State(int n_sets,
		  int n_vertices)
	  : available_vertices(n_vertices),
	    solution(n_sets) {
            available_vertices.set();
        }

	// We make object uncopiable between function calls, safeguard for potential bugs
	State(const State&) = delete;
	State(State&&) = delete;

    dbs_t available_vertices;
    Solution solution;
	std::mt19937 rng;
};

void insert_available_weighted_single_reinsert(State& st, const GTSPData& data);
void insert_available_weighted_single_no_reinsert(State& st, const GTSPData& data);
void insert_available_weighted_all_reinsert(State& st, const GTSPData& data);
void insert_available_weighted_all_no_reinsert(State& st, const GTSPData& data);
void insert_available_uniform_single_reinsert(State& st, const GTSPData& data);
void insert_available_uniform_single_no_reinsert(State& st, const GTSPData& data);
void insert_available_uniform_all_reinsert(State& st, const GTSPData& data);
void insert_available_uniform_all_no_reinsert(State& st, const GTSPData& data);

std::pair<std::vector<int>, int> gtsp_heuristic(
    GTSPData& data,
    unsigned long long max_iter = std::numeric_limits<unsigned long long>::max(),
    double max_seconds = std::numeric_limits<double>::max(),
    unsigned long long insert_vertex_limit =
        std::numeric_limits<unsigned long long>::max());

std::pair<std::vector<int>, int> gtsp_heuristic_fast(
    GTSPData& data,
    unsigned long long max_iter = std::numeric_limits<unsigned long long>::max(),
    double max_seconds = std::numeric_limits<double>::max(),
    unsigned long long insert_vertex_limit =
        std::numeric_limits<unsigned long long>::max());
