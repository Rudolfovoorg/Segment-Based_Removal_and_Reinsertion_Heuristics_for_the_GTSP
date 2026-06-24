#include "gtsp.h"

#include <stdexcept>

void insert_vertex(int random_vertex, Solution& solution_partial, const GTSPData& data);
void insert_or_replace_vertex(int vertex, Solution& solution_partial, const GTSPData& data);
int pick_random_one(const dbs_t& available_vertices, std::mt19937& rng);

void insert_available_weighted_single_reinsert(State& st, const GTSPData& data) {
    dbs_t& available_vertices = st.available_vertices;
    std::vector<std::pair<int, int>>& cycle = st.solution.cycle;
    int& cycle_start = st.solution.cycle_start;
    std::vector<int>& set_repres = st.solution.set_repres;
    int& distance = st.solution.distance;

    // Seed an empty solution by sampling uniformly from all available vertices.
    if(cycle_start == -1) {
        int random_vertex = pick_random_one(available_vertices, st.rng);
        int random_vertex_set = data.vertex_to_set_map[random_vertex];

        // Makes the choosen vertex unavailable
        available_vertices.reset(random_vertex);

        // Set initial solution
        cycle[random_vertex_set] = {random_vertex_set, random_vertex_set};
        cycle_start = random_vertex_set;
        set_repres[random_vertex_set] = random_vertex;
        distance = data.distances[random_vertex][random_vertex];
    }

    while (true) {
        // Pick one of the available vertices if it exist, otherwise return
        int random_vertex = pick_random_one(available_vertices, st.rng);
        if (random_vertex == -1) return;
        int random_vertex_set = data.vertex_to_set_map[random_vertex];

        available_vertices.reset(random_vertex);

        // If set that picked vertex belongs to does not have representitive yet, just add in vertex directly
        if(set_repres[random_vertex_set] == -1) {
            insert_vertex(random_vertex, st.solution, data);
        }
        // Else we create a new copy of solution, insert vertex to a copy, and compare the solution at the end
        else {
            Solution new_solution = st.solution;
            std::vector<std::pair<int, int>>& new_cycle = new_solution.cycle;
            int& new_cycle_start = new_solution.cycle_start;
            std::vector<int>& new_set_repres = new_solution.set_repres;
            int& new_distance = new_solution.distance;

            // The edge case where we are deleting the only set in the cycle
            if(random_vertex_set == new_cycle[random_vertex_set].first) {
                new_cycle[random_vertex_set].first = random_vertex_set;
                new_cycle[random_vertex_set].second = random_vertex_set;
                new_cycle_start = random_vertex_set;
                new_set_repres[random_vertex_set] = random_vertex;
                new_distance = data.distances[random_vertex][random_vertex];
            }
            else {
                // Connect previous and next vertex together
                int prev = new_cycle[random_vertex_set].first, next = new_cycle[random_vertex_set].second;
                new_cycle[prev].second = next;
                new_cycle[next].first = prev;

                // Delete set from the cycle
                new_cycle[random_vertex_set] = {-1, -1};

                // In case we deleted cycle start, start on previous
                if(random_vertex_set == new_cycle_start) new_cycle_start = prev;

                const int removed_repres = new_set_repres[random_vertex_set];
                new_distance = new_distance
                    - data.distances[new_set_repres[prev]][removed_repres]
                    - data.distances[removed_repres][new_set_repres[next]]
                    + data.distances[new_set_repres[prev]][new_set_repres[next]];
                new_set_repres[random_vertex_set] = -1;

                insert_vertex(random_vertex, new_solution, data);
            }

            if(new_distance < distance) {
                st.solution = new_solution;
            }
        }
    }
}

void insert_available_weighted_single_no_reinsert(State& st, const GTSPData& data) {
    dbs_t& available_vertices = st.available_vertices;
    std::vector<std::pair<int, int>>& cycle = st.solution.cycle;
    int& cycle_start = st.solution.cycle_start;
    std::vector<int>& set_repres = st.solution.set_repres;
    int& distance = st.solution.distance;

    // Seed an empty solution by sampling uniformly from all available vertices.
    if(cycle_start == -1) {
        int random_vertex = pick_random_one(available_vertices, st.rng);
        int random_vertex_set = data.vertex_to_set_map[random_vertex];

        // Consuming a set makes all its vertices unavailable for later rounds.
        available_vertices = available_vertices & ~(data.set_to_vertices_map[random_vertex_set]);

        // Represent the initial one-set solution as a self-loop.
        cycle[random_vertex_set] = {random_vertex_set, random_vertex_set};
        cycle_start = random_vertex_set;
        set_repres[random_vertex_set] = random_vertex;
        distance = data.distances[random_vertex][random_vertex];
    }

    while (true) {
        // Vertex sampling weights each unprocessed set by its available members.
        int random_vertex = pick_random_one(available_vertices, st.rng);
        if (random_vertex == -1) return;
        int random_vertex_set = data.vertex_to_set_map[random_vertex];

        available_vertices = available_vertices & ~(data.set_to_vertices_map[random_vertex_set]);

        // If set that picked vertex belongs to does not have representitive yet, just add in vertex directly
        insert_vertex(random_vertex, st.solution, data);
    }
}

void insert_available_weighted_all_reinsert(State& st, const GTSPData& data) {
    dbs_t& available_vertices = st.available_vertices;
    std::vector<std::pair<int, int>>& cycle = st.solution.cycle;
    int& cycle_start = st.solution.cycle_start;
    std::vector<int>& set_repres = st.solution.set_repres;
    int& distance = st.solution.distance;

    if(cycle_start == -1) {
        int random_vertex = pick_random_one(available_vertices, st.rng);
        int random_vertex_set = data.vertex_to_set_map[random_vertex];

        available_vertices.reset(random_vertex);

        // Represent the initial one-set solution as a self-loop.
        cycle[random_vertex_set] = {random_vertex_set, random_vertex_set};
        cycle_start = random_vertex_set;
        set_repres[random_vertex_set] = random_vertex;
        distance = data.distances[random_vertex][random_vertex];
    }

    while (true) {
        // Selecting a vertex weights each set by its number of available members.
        int random_vertex = pick_random_one(available_vertices, st.rng);
        if (random_vertex == -1) return;
        int random_vertex_set = data.vertex_to_set_map[random_vertex];

        dbs_t vertices_to_test = available_vertices & data.set_to_vertices_map[random_vertex_set];

        // Evaluate every available member of the selected set on a solution copy.
        Solution best_solution = st.solution;
        int best_vertex = -1;
        bool found_candidate = false;

        for (std::size_t vertex = vertices_to_test.find_first();
             vertex != dbs_t::npos;
             vertex = vertices_to_test.find_next(vertex)) {
            Solution new_solution = st.solution;
            insert_or_replace_vertex(static_cast<int>(vertex), new_solution, data);

            if(!found_candidate || new_solution.distance < best_solution.distance) {
                best_solution = new_solution;
                best_vertex = static_cast<int>(vertex);
                found_candidate = true;
            }
        }

        // This guard handles an unexpectedly empty selected set in debug builds.
        if(best_vertex == -1) {
            if(DEBUG_CHECKING) throw std::runtime_error("The set has less than 1 available member");
            continue;
        }

        const bool missing_set = set_repres[random_vertex_set] == -1;
        // Consume only the best candidate; other members remain available for later rounds.
        available_vertices.reset(best_vertex);
        // Missing sets must be inserted; represented sets are replaced only on improvement.
        if(missing_set || best_solution.distance < distance) {
            st.solution = best_solution;
        }
    }
}

void insert_available_weighted_all_no_reinsert(State& st, const GTSPData& data) {
    dbs_t& available_vertices = st.available_vertices;
    std::vector<std::pair<int, int>>& cycle = st.solution.cycle;
    int& cycle_start = st.solution.cycle_start;
    std::vector<int>& set_repres = st.solution.set_repres;
    int& distance = st.solution.distance;

    if(cycle_start == -1) {
        int random_vertex = pick_random_one(available_vertices, st.rng);
        int random_vertex_set = data.vertex_to_set_map[random_vertex];

        // Makes all the rest of vertices from the random_vertex_set unavailable
        available_vertices = available_vertices & ~(data.set_to_vertices_map[random_vertex_set]);

        // Set initial solution
        cycle[random_vertex_set] = {random_vertex_set, random_vertex_set};
        cycle_start = random_vertex_set;
        set_repres[random_vertex_set] = random_vertex;
        distance = data.distances[random_vertex][random_vertex];
    }

    while (true) {
        // Pick one of the available vertices if it exist, otherwise return
        int random_vertex = pick_random_one(available_vertices, st.rng);
        if (random_vertex == -1) return;
        int random_vertex_set = data.vertex_to_set_map[random_vertex];

        dbs_t vertices_to_test = data.set_to_vertices_map[random_vertex_set];

        // The no-reinsert variant processes the selected set exactly once.
        available_vertices = available_vertices & ~(data.set_to_vertices_map[random_vertex_set]);

        // Evaluate every member of the selected set and retain its cheapest insertion.
        Solution best_solution = st.solution;
        std::size_t vertex = vertices_to_test.find_first(); if (DEBUG_CHECKING && vertex == dbs_t::npos) throw std::runtime_error("The set has less than 1 members");
        insert_vertex(vertex, best_solution, data);
        for (vertex = vertices_to_test.find_next(vertex); vertex != dbs_t::npos; vertex = vertices_to_test.find_next(vertex)) {
            Solution new_solution = st.solution;

            insert_vertex(vertex, new_solution, data);

            if(new_solution.distance < best_solution.distance) best_solution = new_solution;
        }
        // The selected set is missing, so its best representative is always inserted.
        st.solution = best_solution;
    }
}
