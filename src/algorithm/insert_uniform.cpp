#include "gtsp.h"

#include <stdexcept>

void insert_vertex(int random_vertex, Solution& solution_partial, const GTSPData& data);
void insert_or_replace_vertex(int vertex, Solution& solution_partial, const GTSPData& data);
int pick_random_one(const dbs_t& available_vertices, std::mt19937& rng);

void insert_available_uniform_single_reinsert(State& st, const GTSPData& data) {
    dbs_t& available_vertices = st.available_vertices;
    std::vector<std::pair<int, int>>& cycle = st.solution.cycle;
    int& cycle_start = st.solution.cycle_start;
    std::vector<int>& set_repres = st.solution.set_repres;
    int& distance = st.solution.distance;

    // Track sets that still contain at least one available vertex.
    dbs_t available_sets(data.n_sets);
    for(int i = 0; i < data.n_sets; i++) {
        if(set_repres[i] == -1) {
            available_sets.set(i);
        }
    }

    // Seed an empty partial solution with a uniformly selected set and vertex.
    if(cycle_start == -1) {
        int random_vertex_set = pick_random_one(available_sets, st.rng);

        int random_vertex = pick_random_one(available_vertices & data.set_to_vertices_map[random_vertex_set], st.rng);
        //int random_vertex_set = data.vertex_to_set_map[random_vertex];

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
        int random_vertex_set = -1;
        int random_vertex = -1;
        while(random_vertex == -1){
            random_vertex_set = pick_random_one(available_sets, st.rng);
            if(random_vertex_set == -1) return;
            random_vertex = pick_random_one(available_vertices & data.set_to_vertices_map[random_vertex_set], st.rng);
            if(random_vertex == -1) available_sets.reset(random_vertex_set);
        }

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

void insert_available_uniform_single_no_reinsert(State& st, const GTSPData& data) {
    dbs_t& available_vertices = st.available_vertices;
    std::vector<std::pair<int, int>>& cycle = st.solution.cycle;
    int& cycle_start = st.solution.cycle_start;
    std::vector<int>& set_repres = st.solution.set_repres;
    int& distance = st.solution.distance;

    // In the no-reinsert variant, only currently unrepresented sets are eligible.
    dbs_t available_sets(data.n_sets);
    for(int i = 0; i < data.n_sets; i++) {
        if(set_repres[i] == -1) {
            available_sets.set(i);
        }
    }

    // Seed an empty partial solution with a random eligible set and vertex.
    if(cycle_start == -1) {
        //int random_vertex = pick_random_one(available_vertices, st.rng);
        //int random_vertex_set = data.vertex_to_set_map[random_vertex];
        int random_vertex_set = pick_random_one(available_sets, st.rng);
        int random_vertex = pick_random_one(available_vertices & data.set_to_vertices_map[random_vertex_set], st.rng);

        // Consuming a set makes all its remaining vertices unavailable.
        available_sets.reset(random_vertex_set);
        available_vertices = available_vertices & ~(data.set_to_vertices_map[random_vertex_set]);

        // Represent the initial one-set solution as a self-loop.
        cycle[random_vertex_set] = {random_vertex_set, random_vertex_set};
        cycle_start = random_vertex_set;
        set_repres[random_vertex_set] = random_vertex;
        distance = data.distances[random_vertex][random_vertex];
    }

    while (true) {
        // Pick one of the available vertices if it exist, otherwise return
        int random_vertex_set = pick_random_one(available_sets, st.rng);
        if (random_vertex_set == -1) return;
        int random_vertex = pick_random_one(available_vertices & data.set_to_vertices_map[random_vertex_set], st.rng);

        available_sets.reset(random_vertex_set);
        available_vertices = available_vertices & ~(data.set_to_vertices_map[random_vertex_set]);

        // If set that picked vertex belongs to does not have representitive yet, just add in vertex directly
        insert_vertex(random_vertex, st.solution, data);
    }
}

void insert_available_uniform_all_reinsert(State& st, const GTSPData& data) {
    dbs_t& available_vertices = st.available_vertices;
    std::vector<std::pair<int, int>>& cycle = st.solution.cycle;
    int& cycle_start = st.solution.cycle_start;
    std::vector<int>& set_repres = st.solution.set_repres;
    int& distance = st.solution.distance;

    dbs_t available_sets(data.n_sets);
    for(int i = 0; i < data.n_sets; i++) {
        if((available_vertices & data.set_to_vertices_map[i]).any()) {
            available_sets.set(i);
        }
    }

    if(cycle_start == -1) {
        int random_vertex_set = pick_random_one(available_sets, st.rng);
        int random_vertex = pick_random_one(available_vertices & data.set_to_vertices_map[random_vertex_set], st.rng);

        available_vertices.reset(random_vertex);
        if(!(available_vertices & data.set_to_vertices_map[random_vertex_set]).any()) {
            available_sets.reset(random_vertex_set);
        }

        // Set initial solution
        cycle[random_vertex_set] = {random_vertex_set, random_vertex_set};
        cycle_start = random_vertex_set;
        set_repres[random_vertex_set] = random_vertex;
        distance = data.distances[random_vertex][random_vertex];
    }

    while (true) {
        int random_vertex_set = pick_random_one(available_sets, st.rng);
        if (random_vertex_set == -1) return;

        dbs_t vertices_to_test = available_vertices & data.set_to_vertices_map[random_vertex_set];
        if(!vertices_to_test.any()) {
            available_sets.reset(random_vertex_set);
            continue;
        }

        // Test every available vertex from the selected set on a copy of the solution.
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

        // This guard handles an inconsistent available-set mask in debug builds.
        if(best_vertex == -1) {
            if(DEBUG_CHECKING) throw std::runtime_error("The set has less than 1 available member");
            available_sets.reset(random_vertex_set);
            continue;
        }

        const bool missing_set = set_repres[random_vertex_set] == -1;
        // Each selected vertex is consumed even when its candidate solution is rejected.
        available_vertices.reset(best_vertex);
        if(!(available_vertices & data.set_to_vertices_map[random_vertex_set]).any()) {
            available_sets.reset(random_vertex_set);
        }

        // Missing sets must be inserted; represented sets are replaced only on improvement.
        if(missing_set || best_solution.distance < distance) {
            st.solution = best_solution;
        }
    }
}


void insert_available_uniform_all_no_reinsert(State& st, const GTSPData& data) {
    dbs_t& available_vertices = st.available_vertices;
    std::vector<std::pair<int, int>>& cycle = st.solution.cycle;
    int& cycle_start = st.solution.cycle_start;
    std::vector<int>& set_repres = st.solution.set_repres;
    int& distance = st.solution.distance;

    dbs_t available_sets(data.n_sets);
    for(int i = 0; i < data.n_sets; i++) {
        if(set_repres[i] == -1) {
            available_sets.set(i);
        }
    }

    if(cycle_start == -1) {
        int random_vertex_set = pick_random_one(available_sets, st.rng);
        int random_vertex = pick_random_one(available_vertices & data.set_to_vertices_map[random_vertex_set], st.rng);

        // Makes all the rest of vertices from the random_vertex_set unavailable
        available_sets.reset(random_vertex_set);
        available_vertices = available_vertices & ~(data.set_to_vertices_map[random_vertex_set]);

        // Set initial solution
        cycle[random_vertex_set] = {random_vertex_set, random_vertex_set};
        cycle_start = random_vertex_set;
        set_repres[random_vertex_set] = random_vertex;
        distance = data.distances[random_vertex][random_vertex];
    }

    while (true) {
        int random_vertex_set = pick_random_one(available_sets, st.rng);
        if (random_vertex_set == -1) return;

        // A selected set is processed exactly once in this variant.
        available_sets.reset(random_vertex_set);
        available_vertices = available_vertices & ~(data.set_to_vertices_map[random_vertex_set]);

        dbs_t vertices_to_test = data.set_to_vertices_map[random_vertex_set];

        // Evaluate every member of the selected set and retain its cheapest insertion.
        Solution best_solution = st.solution;
        std::size_t vertex = vertices_to_test.find_first(); if (DEBUG_CHECKING && vertex == dbs_t::npos) throw std::runtime_error("The set has less than 1 members");
        insert_vertex(vertex, best_solution, data);
        for (vertex = vertices_to_test.find_next(vertex); vertex != dbs_t::npos; vertex = vertices_to_test.find_next(vertex)) {
            Solution new_solution = st.solution;

            insert_vertex(vertex, new_solution, data);

            if(new_solution.distance < best_solution.distance) best_solution = new_solution;
        }
        // The set is missing, so its best candidate is always added to the solution.
        st.solution = best_solution;
    }
}
