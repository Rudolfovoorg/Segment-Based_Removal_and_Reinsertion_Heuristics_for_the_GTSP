#include "gtsp.h"

#include <boost/dynamic_bitset.hpp>
#include <chrono>
#include <ctime>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <sstream>
#include <utility>
#include <random>
#include <string>
#include <vector>

namespace {

std::tm make_local_time(std::time_t value) {
    std::tm result{};
#if defined(_WIN32)
    localtime_s(&result, &value);
#else
    localtime_r(&value, &result);
#endif
    return result;
}

std::string format_elapsed_time(std::chrono::steady_clock::duration elapsed) {
    // Use microseconds as the common unit because it is the smallest displayed unit.
    const long long total_us = std::chrono::duration_cast<std::chrono::microseconds>(elapsed).count();

    constexpr long long us_per_ms = 1000;
    constexpr long long us_per_second = 1000 * us_per_ms;
    constexpr long long us_per_minute = 60 * us_per_second;
    constexpr long long us_per_hour = 60 * us_per_minute;
    constexpr long long us_per_day = 24 * us_per_hour;

    // Decompose the duration from the largest unit to the smallest.
    long long remaining = total_us;
    const long long days = remaining / us_per_day;
    remaining %= us_per_day;
    const long long hours = remaining / us_per_hour;
    remaining %= us_per_hour;
    const long long minutes = remaining / us_per_minute;
    remaining %= us_per_minute;
    const long long seconds = remaining / us_per_second;
    remaining %= us_per_second;
    const long long milliseconds = remaining / us_per_ms;
    const long long microseconds = remaining % us_per_ms;

    std::ostringstream out;
    // Omit leading zero-valued units, but retain lower units after the first one.
    if (days > 0) out << days << "d ";
    if (hours > 0 || days > 0) out << hours << "h ";
    if (minutes > 0 || hours > 0 || days > 0) out << minutes << "m ";
    if (seconds > 0 || minutes > 0 || hours > 0 || days > 0) out << seconds << "s ";
    out << milliseconds << "ms "
        << microseconds << "us";
    return out.str();
}

std::string format_solution_output(const Solution& solution, std::chrono::steady_clock::duration elapsed) {
    std::ostringstream out;
    // Fixed-width fields keep successive progress lines aligned and easy to scan.
    out << "Time: " << std::left << std::setw(24) << format_elapsed_time(elapsed)
        << ", Size: " << std::right << std::setw(10) << solution.distance;

    // Remove vertex-list formatting entirely when detailed output is disabled.
    if constexpr (PRINT_VERTICES_IN_OUTPUT) {
        out << ", Vertices: [";

        if (!solution.cycle.empty() &&
            solution.cycle_start >= 0 &&
            solution.cycle_start < static_cast<int>(solution.cycle.size())) {
            int curr_set = solution.cycle_start;
            bool first = true;
            // The visit limit prevents an invalid cycle from causing an infinite loop.
            for (std::size_t visited = 0; visited < solution.cycle.size(); ++visited) {
                if (!first) out << ',';
                out << solution.set_repres[curr_set];
                first = false;

                curr_set = solution.cycle[curr_set].second;
                // Stop after closing the cycle or encountering an invalid successor.
                if (curr_set == solution.cycle_start ||
                    curr_set < 0 ||
                    curr_set >= static_cast<int>(solution.cycle.size())) {
                    break;
                }
            }
        }

        out << ']';
    }

    return out.str();
}

[[maybe_unused]] bool check_partial_solution(const Solution& solution) {
    const std::vector<std::pair<int, int>>& cycle = solution.cycle;
    const std::vector<int>& set_repres = solution.set_repres;
    const int n_sets = static_cast<int>(cycle.size());

    // Both arrays must describe the same set-indexed cycle structure.
    if (static_cast<int>(set_repres.size()) != n_sets) {
        return false;
    }

    // Verify that absent sets are detached and present sets have valid neighbors.
    int present_sets = 0;
    for (int set_idx = 0; set_idx < n_sets; ++set_idx) {
        const int prev = cycle[set_idx].first;
        const int next = cycle[set_idx].second;
        const bool has_representative = (set_repres[set_idx] != -1);

        if (!has_representative) {
            if (prev != -1 || next != -1) {
                return false;
            }
            continue;
        }

        ++present_sets;
        if (prev < 0 || prev >= n_sets || next < 0 || next >= n_sets) {
            return false;
        }
    }

    // An empty partial solution must not define a cycle starting point.
    if (present_sets == 0) {
        return solution.cycle_start == -1;
    }

    // A non-empty cycle must start at a set with a selected representative.
    if (solution.cycle_start < 0 || solution.cycle_start >= n_sets) {
        return false;
    }
    if (set_repres[solution.cycle_start] == -1) {
        return false;
    }

    std::vector<unsigned char> visited(static_cast<std::size_t>(n_sets), 0);
    int visited_sets = 0;
    int current = solution.cycle_start;
    // Traverse the cycle once, rejecting repeated sets before returning to the start.
    do {
        if (visited[static_cast<std::size_t>(current)] != 0) {
            return false;
        }
        visited[static_cast<std::size_t>(current)] = 1;
        ++visited_sets;

        const int prev = cycle[current].first;
        const int next = cycle[current].second;
        if (prev < 0 || prev >= n_sets || next < 0 || next >= n_sets) {
            return false;
        }
        if (set_repres[prev] == -1 || set_repres[next] == -1) {
            return false;
        }
        // Neighbor links must be consistent in both directions.
        if (cycle[prev].second != current || cycle[next].first != current) {
            return false;
        }

        current = next;
    } while (current != solution.cycle_start);

    // Every represented set must belong to this single connected cycle.
    return visited_sets == present_sets;
}

}  // namespace

int total_distance(const State& st, const GTSPData& data) {
    const std::vector<std::pair<int, int>>& cycle = st.solution.cycle;
    const std::vector<int>& set_repres = st.solution.set_repres;
    const int cycle_start = st.solution.cycle_start;

    // Return a sentinel value when the solution does not define a valid cycle start.
    if (cycle_start < 0 || cycle_start >= static_cast<int>(cycle.size())) {
        return -1;
    }

    // A one-set cycle contributes the representative's self-loop distance.
    if (cycle[cycle_start].second == cycle_start) {
        return data.distances[set_repres[cycle_start]][set_repres[cycle_start]];
    }

    // Follow successor links and include every edge, including the edge back to the start.
    int curr_pos = cycle_start;
    int distance_sum = 0;
    do {
        distance_sum += data.distances[set_repres[curr_pos]][set_repres[cycle[curr_pos].second]];
        curr_pos = cycle[curr_pos].second;
    } while (curr_pos != cycle_start);
    return distance_sum;
}

void insert_vertex(int random_vertex, Solution& solution_partial, const GTSPData& data) {
    if(RUN_TESTS && !check_partial_solution(solution_partial)) throw std::runtime_error("Partial solution is not correct!");
    std::vector<std::pair<int, int>>& cycle = solution_partial.cycle;
    int& cycle_start = solution_partial.cycle_start;
    std::vector<int>& set_repres = solution_partial.set_repres;
    int& distance = solution_partial.distance;

    // Get set of random vertex
    int random_vertex_set = data.vertex_to_set_map[random_vertex];
    // If this set is already in the cycle, delete it
    if(DEBUG_CHECKING && cycle[random_vertex_set].second != -1) throw std::runtime_error("Bug: Trying to insert vertex whose set is already in solution.");
    
    // Initialize start position and assume start position is the best and compute its distance
    int curr_pos = cycle_start;
    int best_pos = cycle_start;
    ++data.insert_vertex_count;
    int curr_repres = set_repres[curr_pos], next_repres = set_repres[cycle[curr_pos].second];
    int best_distance = distance
        - data.distances[curr_repres][next_repres]
        + data.distances[curr_repres][random_vertex]
        + data.distances[random_vertex][next_repres];
    // Iterate position by one place
    curr_pos = cycle[curr_pos].second;

    // While we don't achieve start position again, compute new distances, and if they improve solution, save them
    while (curr_pos != cycle_start) {
        ++data.insert_vertex_count;
        int curr_repres = set_repres[curr_pos], next_repres = set_repres[cycle[curr_pos].second];
        int new_distance = distance
            - data.distances[curr_repres][next_repres]
            + data.distances[curr_repres][random_vertex]
            + data.distances[random_vertex][next_repres];

        if (new_distance < best_distance) {
            best_distance = new_distance;
            best_pos = curr_pos;
        }

        curr_pos = cycle[curr_pos].second;
    }
    
    int prev = best_pos, next = cycle[best_pos].second;
    cycle[prev].second = random_vertex_set;
    cycle[next].first = random_vertex_set;
    cycle[random_vertex_set].first = prev;
    cycle[random_vertex_set].second = next;
    set_repres[random_vertex_set] = random_vertex;

    distance = best_distance;
    if(RUN_TESTS && !check_partial_solution(solution_partial)) throw std::runtime_error("Partial solution is not correct!");
}

void insert_or_replace_vertex(int vertex, Solution& solution_partial, const GTSPData& data) {
    std::vector<std::pair<int, int>>& cycle = solution_partial.cycle;
    int& cycle_start = solution_partial.cycle_start;
    std::vector<int>& set_repres = solution_partial.set_repres;
    int& distance = solution_partial.distance;

    const int vertex_set = data.vertex_to_set_map[vertex];
    // Insert directly when the vertex's set is not represented in the partial solution.
    if (set_repres[vertex_set] == -1) {
        insert_vertex(vertex, solution_partial, data);
        return;
    }

    // A self-loop indicates that this set is the only set currently in the cycle.
    if (vertex_set == cycle[vertex_set].first) {
        cycle[vertex_set] = {vertex_set, vertex_set};
        cycle_start = vertex_set;
        set_repres[vertex_set] = vertex;
        distance = data.distances[vertex][vertex];
        return;
    }

    // Remove the current representative's set and reconnect its two neighbors.
    const int prev = cycle[vertex_set].first;
    const int next = cycle[vertex_set].second;
    cycle[prev].second = next;
    cycle[next].first = prev;
    cycle[vertex_set] = {-1, -1};
    if (vertex_set == cycle_start) cycle_start = prev;

    // Replace the two incident edges with the direct edge between the neighbors.
    const int removed_repres = set_repres[vertex_set];
    distance = distance
        - data.distances[set_repres[prev]][removed_repres]
        - data.distances[removed_repres][set_repres[next]]
        + data.distances[set_repres[prev]][set_repres[next]];
    set_repres[vertex_set] = -1;

    // Reinsert the requested vertex at its best position in the shortened cycle.
    insert_vertex(vertex, solution_partial, data);
}

int pick_random_one(const dbs_t& available_vertices, std::mt19937& rng) {
    if (available_vertices.size() == 0) return -1;

    std::size_t size = available_vertices.count();
    if (size == 0) return -1;
    
    std::vector<std::size_t> ones;
    ones.reserve(size);
    for (auto pos = available_vertices.find_first(); pos != dbs_t::npos; pos = available_vertices.find_next(pos)) {
        ones.push_back(pos);
    }

    std::uniform_int_distribution<std::size_t> dist(0, ones.size() - 1);
    return static_cast<int>(ones[dist(rng)]);
}

std::pair<std::vector<int>, int> gtsp_heuristic(GTSPData& data,
                                                unsigned long long max_iter,
                                                double max_seconds,
                                                unsigned long long insert_vertex_limit) {
    if (max_iter == std::numeric_limits<unsigned long long>::max() &&
        max_seconds == std::numeric_limits<double>::max() &&
        insert_vertex_limit == std::numeric_limits<unsigned long long>::max()) {
        std::cout << "Warning: max_iter, max_seconds, and insert_vertex_limit are all unlimited. This may run indefinitely.\n";
        std::cout << "Type \"y\" to continue or \"n\" to abort: ";
        std::string confirmation;
        std::cin >> confirmation;
        if (confirmation != "y") {
            throw std::runtime_error("Execution aborted by user.");
        }
    }
    if(DEBUG_CHECKING) std::cout << "Computing with additional debug checkings. This might affect perfomance." << std::endl;

    //******************************* OUTPUT *******************************
    const auto wall_clock_now = std::chrono::system_clock::now();
    const std::time_t start_time_t = std::chrono::system_clock::to_time_t(wall_clock_now);
    const std::tm start_time_tm = make_local_time(start_time_t);
    std::ostringstream ts;
    ts << std::put_time(&start_time_tm, "%Y-%m-%d %H:%M:%S");
    const std::string timestamp = ts.str();
    std::ofstream out_file;
    std::ostream* out = &std::cout;
    if (!data.output_path.empty()) {
        out_file.open(data.output_path, std::ios::app);
        if (!out_file) {
            throw std::runtime_error("Failed to open output file: " + data.output_path.string());
        }
        out = &out_file;
    }
    *out << "Computation started at: " << timestamp << '\n';
    out->flush();
    //******************************* OUTPUT *******************************

    data.insert_vertex_count = 0;
    const bool time_limit = max_seconds != std::numeric_limits<double>::max();
    const auto start_time = std::chrono::steady_clock::now();

    State st(data.n_sets, data.n_vertices);
    st.rng.seed(data.seed);

    void (*insert_available_fn)(State&, const GTSPData&) = nullptr;
    switch(data.variant) {
        case WEIGHTED_SINGLE_REINSERT:
            insert_available_fn = insert_available_weighted_single_reinsert;
            break;
        case WEIGHTED_SINGLE_NO_REINSERT:
            insert_available_fn = insert_available_weighted_single_no_reinsert;
            break;
        case WEIGHTED_ALL_REINSERT:
            insert_available_fn = insert_available_weighted_all_reinsert;
            break;
        case WEIGHTED_ALL_NO_REINSERT:
            insert_available_fn = insert_available_weighted_all_no_reinsert;
            break;
        case UNIFORM_SINGLE_REINSERT:
            insert_available_fn = insert_available_uniform_single_reinsert;
            break;
        case UNIFORM_SINGLE_NO_REINSERT:
            insert_available_fn = insert_available_uniform_single_no_reinsert;
            break;
        case UNIFORM_ALL_REINSERT:
            insert_available_fn = insert_available_uniform_all_reinsert;
            break;
        case UNIFORM_ALL_NO_REINSERT:
            insert_available_fn = insert_available_uniform_all_no_reinsert;
            break;
        default:
            throw std::invalid_argument("Unknown GTSP variant");
    }

    // Insert all available vertices
    insert_available_fn(st, data);
    if(RUN_TESTS && !check_partial_solution(st.solution)) throw std::runtime_error("Partial solution is not correct!");
    Solution best_solution = st.solution;
    //******************************* OUTPUT *******************************
    if(RUN_TESTS) *out << "Tests are running, which impacts performance." << '\n';
    *out << format_solution_output(best_solution, std::chrono::steady_clock::now() - start_time)
         << ", Initial"
         << ", Vertex insertions: " << data.insert_vertex_count << '\n';
    out->flush();
    //******************************* OUTPUT *******************************

    // Now we will iterate and remove random section from the cycle, and then re-insert vertices in hope of improvement
    std::uniform_int_distribution<int> set_dist(0, data.n_sets - 1);
    std::uniform_int_distribution<int> count_dist(1, data.n_sets);
    for (unsigned long long iter = 0; iter < max_iter; iter++) {
        if (time_limit && (iter & 0x3Fu) == 0u) {
            const auto elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - start_time).count();
            if (elapsed >= max_seconds) break;
        }

        // Randomly generate two integers in [0, n_sets]. First will decide starting position,
        // and second one how many sets to remove from the cycle.
        int set_to_remove = set_dist(st.rng);
        int number_to_remove = count_dist(st.rng);

        
        // If we are not removing all of set
        if (number_to_remove != data.n_sets) {
            //new_solution = st.solution;

            // Save set to the left of first removed
            int prev = st.solution.cycle[set_to_remove].first;

            // Remove all sets except the last one in the loop
            for(; number_to_remove != 1; number_to_remove--) {
                int next_to_remove = st.solution.cycle[set_to_remove].second;
                st.solution.cycle[set_to_remove] = {-1, -1};
                st.solution.set_repres[set_to_remove] = -1;

                set_to_remove = next_to_remove;
            }

            // For the last one, save the set on the right, then delete it
            int next = st.solution.cycle[set_to_remove].second;
            st.solution.cycle[set_to_remove] = {-1, -1};
            st.solution.set_repres[set_to_remove] = -1;

            // Reconnect prev and next and just in case set cycle start to set we know exists
            st.solution.cycle[prev].second = next;
            st.solution.cycle[next].first = prev;
            st.solution.cycle_start = prev;

            // Only flag vertex as available if it belongs to a set that is not in the cycle
            st.available_vertices.reset();
            for(std::size_t i = 0; i < st.available_vertices.size(); i++) {
                if(st.solution.cycle[data.vertex_to_set_map[i]].first == -1) {
                    st.available_vertices.set(i);
                }
            }

            st.solution.distance = total_distance(st, data);
        }
        // Edge case when we are removing all the sets
        else {
            st.solution = Solution(data.n_sets);
            st.available_vertices.set();
        }

        // Compute new distance
        insert_available_fn(st, data);
        if (data.insert_vertex_count > insert_vertex_limit) {
            break;
        }

        // If it is better, replace it
        if(RUN_TESTS && !check_partial_solution(st.solution)) throw std::runtime_error("Partial solution is not correct!");
        if(st.solution.distance < best_solution.distance) {
            best_solution = st.solution;
            //******************************* OUTPUT *******************************
            *out << format_solution_output(best_solution, std::chrono::steady_clock::now() - start_time)
                 << ", Iteration: " << iter
                 << ", Vertex insertions: " << data.insert_vertex_count << '\n';
            out->flush();
            //******************************* OUTPUT *******************************
        }
        else {
            st.solution = best_solution;
        }
    }

    // Convert solution to directed vector
    std::vector<int> solution;
    solution.reserve(data.n_sets);
    int curr_set = best_solution.cycle_start;
    solution.push_back(best_solution.set_repres[curr_set]);
    curr_set = best_solution.cycle[curr_set].second;
    while(curr_set != best_solution.cycle_start) {
        solution.push_back(best_solution.set_repres[curr_set]);
        curr_set = best_solution.cycle[curr_set].second;
    }

    return std::make_pair(solution, best_solution.distance);
}
