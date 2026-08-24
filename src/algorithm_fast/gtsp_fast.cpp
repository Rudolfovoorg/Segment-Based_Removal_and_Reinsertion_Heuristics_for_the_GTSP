#include "gtsp.h"

#include <algorithm>
#include <chrono>
#include <cstddef>
#include <ctime>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

struct FastData {
    explicit FastData(const GTSPData& source)
        : n_sets(source.n_sets),
          n_vertices(source.n_vertices),
          distances(static_cast<std::size_t>(n_vertices) * n_vertices),
          incoming_distances(static_cast<std::size_t>(n_vertices) * n_vertices),
          set_offsets(static_cast<std::size_t>(n_sets) + 1, 0) {
        for(int from = 0; from < n_vertices; ++from) {
            for(int to = 0; to < n_vertices; ++to) {
                const int value = static_cast<int>(source.distances[from][to]);
                distances[index(from, to)] = value;
                incoming_distances[index(to, from)] = value;
            }
        }

        for(int set = 0; set < n_sets; ++set) {
            set_offsets[static_cast<std::size_t>(set) + 1] =
                set_offsets[set] + source.set_to_vertices_map[set].count();
        }
        set_vertices.resize(set_offsets.back());
        for(int set = 0; set < n_sets; ++set) {
            std::size_t output = set_offsets[set];
            for(std::size_t vertex = source.set_to_vertices_map[set].find_first();
                vertex != dbs_t::npos;
                vertex = source.set_to_vertices_map[set].find_next(vertex)) {
                set_vertices[output++] = static_cast<int>(vertex);
            }
        }
    }

    std::size_t index(int row, int column) const {
        return static_cast<std::size_t>(row) * n_vertices + column;
    }

    int distance(int from, int to) const {
        return distances[index(from, to)];
    }

    const int* outgoing_row(int vertex) const {
        return distances.data() + static_cast<std::size_t>(vertex) * n_vertices;
    }

    const int* incoming_row(int vertex) const {
        return incoming_distances.data() +
               static_cast<std::size_t>(vertex) * n_vertices;
    }

    std::size_t set_begin(int set) const {
        return set_offsets[set];
    }

    int set_size(int set) const {
        return static_cast<int>(set_offsets[static_cast<std::size_t>(set) + 1] -
                                set_offsets[set]);
    }

    int n_sets;
    int n_vertices;
    std::vector<int> distances;
    std::vector<int> incoming_distances;
    std::vector<std::size_t> set_offsets;
    std::vector<int> set_vertices;
};

struct FastSolution {
    explicit FastSolution(int n_sets)
        : previous(n_sets, -1),
          next(n_sets, -1),
          representative(n_sets, -1),
          outgoing_edge_cost(n_sets, 0) {}

    void reset() {
        std::fill(previous.begin(), previous.end(), -1);
        std::fill(next.begin(), next.end(), -1);
        std::fill(representative.begin(), representative.end(), -1);
        std::fill(outgoing_edge_cost.begin(), outgoing_edge_cost.end(), 0);
        start = -1;
        size = 0;
        distance = -1;
    }

    std::vector<int> previous;
    std::vector<int> next;
    std::vector<int> representative;
    std::vector<int> outgoing_edge_cost;
    int start = -1;
    int size = 0;
    int distance = -1;
};

struct FastState {
    FastState(int n_sets, std::size_t pooled_vertices)
        : solution(n_sets),
          best_solution(n_sets),
          vertex_pool(pooled_vertices),
          remaining_count(n_sets, 0) {
        active_sets.reserve(n_sets);
        removed_sets.reserve(n_sets);
    }

    FastSolution solution;
    FastSolution best_solution;
    std::vector<int> active_sets;
    std::vector<int> removed_sets;
    std::vector<int> vertex_pool;
    std::vector<int> remaining_count;
    std::mt19937 rng;
};

struct InsertionContext {
    int set = -1;
    int base_distance = -1;
    int start = -1;
    int edge_count = 0;
    int bridge_previous = -1;
    int bridge_next = -1;
    int bridge_cost = 0;
    bool replacing = false;
    bool singleton_replacement = false;
};

struct InsertionEvaluation {
    int distance = -1;
    int previous_set = -1;
};

bool is_fast_variant(Variant variant) {
    return variant == UNIFORM_SINGLE_REINSERT_FAST ||
           variant == UNIFORM_ALL_REINSERT_FAST ||
           variant == UNIFORM_ALL_NO_REINSERT_FAST;
}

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
    const long long total_us =
        std::chrono::duration_cast<std::chrono::microseconds>(elapsed).count();

    constexpr long long us_per_ms = 1000;
    constexpr long long us_per_second = 1000 * us_per_ms;
    constexpr long long us_per_minute = 60 * us_per_second;
    constexpr long long us_per_hour = 60 * us_per_minute;
    constexpr long long us_per_day = 24 * us_per_hour;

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
    if(days > 0) out << days << "d ";
    if(hours > 0 || days > 0) out << hours << "h ";
    if(minutes > 0 || hours > 0 || days > 0) out << minutes << "m ";
    if(seconds > 0 || minutes > 0 || hours > 0 || days > 0) {
        out << seconds << "s ";
    }
    out << milliseconds << "ms " << microseconds << "us";
    return out.str();
}

std::string format_solution_output(const FastSolution& solution,
                                   std::chrono::steady_clock::duration elapsed) {
    std::ostringstream out;
    out << "Time: " << std::left << std::setw(24) << format_elapsed_time(elapsed)
        << ", Size: " << std::right << std::setw(10) << solution.distance;

    if constexpr (PRINT_VERTICES_IN_OUTPUT) {
        out << ", Vertices: [";
        if(solution.start >= 0) {
            int current = solution.start;
            for(int visited = 0; visited < solution.size; ++visited) {
                if(visited != 0) out << ',';
                out << solution.representative[current];
                current = solution.next[current];
            }
        }
        out << ']';
    }
    return out.str();
}

std::size_t random_index(std::mt19937& rng, std::size_t size) {
    std::uniform_int_distribution<std::size_t> distribution(0, size - 1);
    return distribution(rng);
}

void remove_active_set(std::vector<int>& active_sets, std::size_t index) {
    active_sets[index] = active_sets.back();
    active_sets.pop_back();
}

void prepare_active_sets(FastState& state,
                         const FastData& data,
                         bool prepare_vertices) {
    state.active_sets.assign(state.removed_sets.begin(), state.removed_sets.end());
    if(!prepare_vertices) return;

    for(int set : state.active_sets) {
        const std::size_t begin = data.set_begin(set);
        const int count = data.set_size(set);
        state.remaining_count[set] = count;
        std::copy_n(data.set_vertices.begin() + static_cast<std::ptrdiff_t>(begin),
                    count,
                    state.vertex_pool.begin() + static_cast<std::ptrdiff_t>(begin));
    }
}

int take_vertex(FastState& state,
                const FastData& data,
                int set,
                std::size_t local_index) {
    const std::size_t begin = data.set_begin(set);
    int& count = state.remaining_count[set];
    const int vertex = state.vertex_pool[begin + local_index];
    state.vertex_pool[begin + local_index] = state.vertex_pool[begin + count - 1];
    --count;
    return vertex;
}

void make_singleton(FastSolution& solution,
                    const FastData& data,
                    int set,
                    int vertex) {
    solution.previous[set] = set;
    solution.next[set] = set;
    solution.representative[set] = vertex;
    solution.outgoing_edge_cost[set] = data.distance(vertex, vertex);
    solution.start = set;
    solution.size = 1;
    solution.distance = static_cast<int>(data.distance(vertex, vertex));
}

InsertionContext make_insertion_context(const FastSolution& solution,
                                        const FastData& data,
                                        int set) {
    InsertionContext context;
    context.set = set;

    if(solution.representative[set] == -1) {
        context.base_distance = solution.distance;
        context.start = solution.start;
        context.edge_count = solution.size;
        return context;
    }

    context.replacing = true;
    if(solution.size == 1) {
        context.singleton_replacement = true;
        return context;
    }

    context.bridge_previous = solution.previous[set];
    context.bridge_next = solution.next[set];
    context.bridge_cost = data.distance(
        solution.representative[context.bridge_previous],
        solution.representative[context.bridge_next]);
    context.base_distance = static_cast<int>(
        solution.distance
        - solution.outgoing_edge_cost[context.bridge_previous]
        - solution.outgoing_edge_cost[set]
        + context.bridge_cost);
    context.start = solution.start == set
        ? context.bridge_previous
        : solution.start;
    context.edge_count = solution.size - 1;
    return context;
}

InsertionEvaluation evaluate_insertion(const FastSolution& solution,
                                       const FastData& data,
                                       const InsertionContext& context,
                                       int vertex,
                                       unsigned long long& insertion_count) {
    if(context.singleton_replacement) {
        return {
            static_cast<int>(data.distance(vertex, vertex)),
            context.set
        };
    }

    const int* outgoing = data.outgoing_row(vertex);
    const int* incoming = data.incoming_row(vertex);
    const int* representatives = solution.representative.data();
    const int* next_sets = solution.next.data();
    const int* edge_costs = solution.outgoing_edge_cost.data();
    int current = context.start;
    InsertionEvaluation best;
    best.previous_set = current;

    if(!context.replacing) {
        for(int tested = 0; tested < context.edge_count; ++tested) {
            const int next = next_sets[current];
            const int candidate_distance =
                context.base_distance
                - edge_costs[current]
                + incoming[representatives[current]]
                + outgoing[representatives[next]];
            if(tested == 0 || candidate_distance < best.distance) {
                best.distance = candidate_distance;
                best.previous_set = current;
            }
            current = next;
        }
    }
    else {
        for(int tested = 0; tested < context.edge_count; ++tested) {
            const bool bridge_edge = current == context.bridge_previous;
            const int next = bridge_edge ? context.bridge_next : next_sets[current];
            const int removed_edge = bridge_edge
                ? context.bridge_cost
                : edge_costs[current];
            const int candidate_distance =
                context.base_distance
                - removed_edge
                + incoming[representatives[current]]
                + outgoing[representatives[next]];
            if(tested == 0 || candidate_distance < best.distance) {
                best.distance = candidate_distance;
                best.previous_set = current;
            }
            current = next;
        }
    }

    insertion_count += static_cast<unsigned long long>(context.edge_count);
    return best;
}

void apply_insertion(FastSolution& solution,
                     const FastData& data,
                     const InsertionContext& context,
                     int vertex,
                     const InsertionEvaluation& evaluation) {
    const int set = context.set;
    if(context.singleton_replacement) {
        solution.representative[set] = vertex;
        solution.outgoing_edge_cost[set] = data.distance(vertex, vertex);
        solution.distance = evaluation.distance;
        return;
    }

    if(context.replacing) {
        solution.next[context.bridge_previous] = context.bridge_next;
        solution.previous[context.bridge_next] = context.bridge_previous;
        solution.outgoing_edge_cost[context.bridge_previous] = context.bridge_cost;
        solution.previous[set] = -1;
        solution.next[set] = -1;
        solution.representative[set] = -1;
        solution.outgoing_edge_cost[set] = 0;
        if(solution.start == set) solution.start = context.bridge_previous;
        --solution.size;
    }

    const int previous = evaluation.previous_set;
    const int next = solution.next[previous];
    solution.next[previous] = set;
    solution.previous[next] = set;
    solution.previous[set] = previous;
    solution.next[set] = next;
    solution.representative[set] = vertex;
    solution.outgoing_edge_cost[previous] = data.distance(
        solution.representative[previous], vertex);
    solution.outgoing_edge_cost[set] = data.distance(
        vertex, solution.representative[next]);
    ++solution.size;
    solution.distance = evaluation.distance;
}

void insert_available_uniform_single_reinsert_fast(FastState& state,
                                                   const FastData& data,
                                                   GTSPData& source) {
    prepare_active_sets(state, data, true);

    if(state.solution.size == 0) {
        if(state.active_sets.empty()) return;
        const std::size_t set_index = random_index(state.rng, state.active_sets.size());
        const int set = state.active_sets[set_index];
        const std::size_t vertex_index = random_index(
            state.rng, static_cast<std::size_t>(state.remaining_count[set]));
        const int vertex = take_vertex(state, data, set, vertex_index);
        if(state.remaining_count[set] == 0) remove_active_set(state.active_sets, set_index);
        make_singleton(state.solution, data, set, vertex);
    }

    while(!state.active_sets.empty()) {
        const std::size_t set_index = random_index(state.rng, state.active_sets.size());
        const int set = state.active_sets[set_index];
        const std::size_t vertex_index = random_index(
            state.rng, static_cast<std::size_t>(state.remaining_count[set]));
        const int vertex = take_vertex(state, data, set, vertex_index);
        if(state.remaining_count[set] == 0) remove_active_set(state.active_sets, set_index);

        const InsertionContext context =
            make_insertion_context(state.solution, data, set);
        const InsertionEvaluation evaluation = evaluate_insertion(
            state.solution, data, context, vertex, source.insert_vertex_count);
        if(!context.replacing || evaluation.distance < state.solution.distance) {
            apply_insertion(state.solution, data, context, vertex, evaluation);
        }
    }
}

void insert_available_uniform_all_reinsert_fast(FastState& state,
                                                const FastData& data,
                                                GTSPData& source) {
    prepare_active_sets(state, data, true);

    if(state.solution.size == 0) {
        if(state.active_sets.empty()) return;
        const std::size_t set_index = random_index(state.rng, state.active_sets.size());
        const int set = state.active_sets[set_index];
        const std::size_t vertex_index = random_index(
            state.rng, static_cast<std::size_t>(state.remaining_count[set]));
        const int vertex = take_vertex(state, data, set, vertex_index);
        if(state.remaining_count[set] == 0) remove_active_set(state.active_sets, set_index);
        make_singleton(state.solution, data, set, vertex);
    }

    while(!state.active_sets.empty()) {
        const std::size_t set_index = random_index(state.rng, state.active_sets.size());
        const int set = state.active_sets[set_index];
        const InsertionContext context =
            make_insertion_context(state.solution, data, set);
        const std::size_t begin = data.set_begin(set);
        const int candidate_count = state.remaining_count[set];

        int best_vertex = -1;
        int best_vertex_index = -1;
        InsertionEvaluation best_evaluation;
        for(int candidate_index = 0; candidate_index < candidate_count; ++candidate_index) {
            const int vertex = state.vertex_pool[begin + candidate_index];
            const InsertionEvaluation evaluation = evaluate_insertion(
                state.solution, data, context, vertex, source.insert_vertex_count);
            if(best_vertex == -1
               || evaluation.distance < best_evaluation.distance
               || (evaluation.distance == best_evaluation.distance && vertex < best_vertex)) {
                best_vertex = vertex;
                best_vertex_index = candidate_index;
                best_evaluation = evaluation;
            }
        }

        if(best_vertex == -1) {
            if(DEBUG_CHECKING) {
                throw std::runtime_error("The set has less than 1 available member");
            }
            remove_active_set(state.active_sets, set_index);
            continue;
        }

        take_vertex(state, data, set, static_cast<std::size_t>(best_vertex_index));
        if(state.remaining_count[set] == 0) remove_active_set(state.active_sets, set_index);
        if(!context.replacing || best_evaluation.distance < state.solution.distance) {
            apply_insertion(state.solution, data, context, best_vertex, best_evaluation);
        }
    }
}

void insert_available_uniform_all_no_reinsert_fast(FastState& state,
                                                   const FastData& data,
                                                   GTSPData& source) {
    prepare_active_sets(state, data, false);

    if(state.solution.size == 0) {
        if(state.active_sets.empty()) return;
        const std::size_t set_index = random_index(state.rng, state.active_sets.size());
        const int set = state.active_sets[set_index];
        remove_active_set(state.active_sets, set_index);
        const int count = data.set_size(set);
        const int vertex = data.set_vertices[
            data.set_begin(set) + random_index(state.rng, static_cast<std::size_t>(count))];
        make_singleton(state.solution, data, set, vertex);
    }

    while(!state.active_sets.empty()) {
        const std::size_t set_index = random_index(state.rng, state.active_sets.size());
        const int set = state.active_sets[set_index];
        remove_active_set(state.active_sets, set_index);
        const InsertionContext context =
            make_insertion_context(state.solution, data, set);
        const std::size_t begin = data.set_begin(set);
        const int candidate_count = data.set_size(set);

        int best_vertex = -1;
        InsertionEvaluation best_evaluation;
        for(int candidate_index = 0; candidate_index < candidate_count; ++candidate_index) {
            const int vertex = data.set_vertices[begin + candidate_index];
            const InsertionEvaluation evaluation = evaluate_insertion(
                state.solution, data, context, vertex, source.insert_vertex_count);
            if(best_vertex == -1
               || evaluation.distance < best_evaluation.distance
               || (evaluation.distance == best_evaluation.distance && vertex < best_vertex)) {
                best_vertex = vertex;
                best_evaluation = evaluation;
            }
        }

        if(best_vertex == -1) {
            if(DEBUG_CHECKING) throw std::runtime_error("The set has less than 1 member");
            continue;
        }
        apply_insertion(state.solution, data, context, best_vertex, best_evaluation);
    }
}

void insert_available(FastState& state,
                      const FastData& data,
                      GTSPData& source) {
    switch(source.variant) {
        case UNIFORM_SINGLE_REINSERT_FAST:
            insert_available_uniform_single_reinsert_fast(state, data, source);
            return;
        case UNIFORM_ALL_REINSERT_FAST:
            insert_available_uniform_all_reinsert_fast(state, data, source);
            return;
        case UNIFORM_ALL_NO_REINSERT_FAST:
            insert_available_uniform_all_no_reinsert_fast(state, data, source);
            return;
        default:
            throw std::invalid_argument("gtsp_heuristic_fast received a non-fast variant");
    }
}

void remove_segment(FastState& state,
                    const FastData& data,
                    int first_set,
                    int number_to_remove) {
    FastSolution& solution = state.solution;
    state.removed_sets.clear();

    if(number_to_remove == data.n_sets) {
        for(int set = 0; set < data.n_sets; ++set) {
            state.removed_sets.push_back(set);
        }
        solution.reset();
        return;
    }

    const int previous = solution.previous[first_set];
    int current = first_set;
    int removed_path_cost = solution.outgoing_edge_cost[previous];
    for(int removed = 0; removed < number_to_remove; ++removed) {
        state.removed_sets.push_back(current);
        removed_path_cost += solution.outgoing_edge_cost[current];
        current = solution.next[current];
    }
    const int next = current;
    const int bridge_cost = data.distance(
        solution.representative[previous],
        solution.representative[next]);
    solution.distance = static_cast<int>(
        solution.distance - removed_path_cost + bridge_cost);

    solution.next[previous] = next;
    solution.previous[next] = previous;
    solution.outgoing_edge_cost[previous] = bridge_cost;
    for(int set : state.removed_sets) {
        solution.previous[set] = -1;
        solution.next[set] = -1;
        solution.representative[set] = -1;
        solution.outgoing_edge_cost[set] = 0;
    }
    solution.start = previous;
    solution.size -= number_to_remove;
}

[[maybe_unused]] bool check_solution(const FastSolution& solution,
                                     const FastData& data) {
    if(solution.size == 0) return solution.start == -1;
    if(solution.start < 0 || solution.start >= data.n_sets) return false;

    std::vector<unsigned char> visited(static_cast<std::size_t>(data.n_sets), 0);
    int current = solution.start;
    int calculated_distance = 0;
    for(int count = 0; count < solution.size; ++count) {
        if(current < 0 || current >= data.n_sets || visited[current] != 0) return false;
        visited[current] = 1;
        const int next = solution.next[current];
        if(next < 0 || next >= data.n_sets || solution.previous[next] != current) return false;
        if(solution.representative[current] < 0 || solution.representative[next] < 0) {
            return false;
        }
        calculated_distance += data.distance(
            solution.representative[current],
            solution.representative[next]);
        current = next;
    }
    return current == solution.start && calculated_distance == solution.distance;
}

} // namespace

std::pair<std::vector<int>, int> gtsp_heuristic_fast(
    GTSPData& data,
    unsigned long long max_iter,
    double max_seconds,
    unsigned long long insert_vertex_limit) {
    if(!is_fast_variant(data.variant)) {
        throw std::invalid_argument("gtsp_heuristic_fast requires a _FAST variant");
    }
    if(max_iter == std::numeric_limits<unsigned long long>::max() &&
       max_seconds == std::numeric_limits<double>::max() &&
       insert_vertex_limit == std::numeric_limits<unsigned long long>::max()) {
        std::cout << "Warning: max_iter, max_seconds, and insert_vertex_limit are all unlimited. This may run indefinitely.\n";
        std::cout << "Type \"y\" to continue or \"n\" to abort: ";
        std::string confirmation;
        std::cin >> confirmation;
        if(confirmation != "y") throw std::runtime_error("Execution aborted by user.");
    }

    const auto wall_clock_now = std::chrono::system_clock::now();
    const std::time_t start_time_t =
        std::chrono::system_clock::to_time_t(wall_clock_now);
    const std::tm start_time_tm = make_local_time(start_time_t);
    std::ostringstream timestamp_stream;
    timestamp_stream << std::put_time(&start_time_tm, "%Y-%m-%d %H:%M:%S");

    std::ofstream output_file;
    std::ostream* output = &std::cout;
    if(!data.output_path.empty()) {
        output_file.open(data.output_path, std::ios::app);
        if(!output_file) {
            throw std::runtime_error(
                "Failed to open output file: " + data.output_path.string());
        }
        output = &output_file;
    }
    *output << "Computation started at: " << timestamp_stream.str() << '\n';
    output->flush();

    data.insert_vertex_count = 0;
    const bool time_limit =
        max_seconds != std::numeric_limits<double>::max();
    const auto start_time = std::chrono::steady_clock::now();

    const FastData fast_data(data);
    FastState state(data.n_sets, fast_data.set_vertices.size());
    state.rng.seed(data.seed);
    for(int set = 0; set < data.n_sets; ++set) state.removed_sets.push_back(set);

    insert_available(state, fast_data, data);
    if(RUN_TESTS && !check_solution(state.solution, fast_data)) {
        throw std::runtime_error("Fast initial solution is not correct");
    }
    state.best_solution = state.solution;
    *output << format_solution_output(
                   state.best_solution,
                   std::chrono::steady_clock::now() - start_time)
            << ", Initial"
            << ", Vertex insertions: " << data.insert_vertex_count << '\n';
    output->flush();

    std::uniform_int_distribution<int> set_distribution(0, data.n_sets - 1);
    std::uniform_int_distribution<int> count_distribution(1, data.n_sets);
    for(unsigned long long iteration = 0; iteration < max_iter; ++iteration) {
        if(time_limit && (iteration & 0x3Fu) == 0u) {
            const double elapsed = std::chrono::duration<double>(
                std::chrono::steady_clock::now() - start_time).count();
            if(elapsed >= max_seconds) break;
        }

        const int first_set = set_distribution(state.rng);
        const int number_to_remove = count_distribution(state.rng);
        remove_segment(state, fast_data, first_set, number_to_remove);
        insert_available(state, fast_data, data);
        if(data.insert_vertex_count > insert_vertex_limit) break;

        if(RUN_TESTS && !check_solution(state.solution, fast_data)) {
            throw std::runtime_error("Fast reconstructed solution is not correct");
        }
        if(state.solution.distance < state.best_solution.distance) {
            state.best_solution = state.solution;
            *output << format_solution_output(
                           state.best_solution,
                           std::chrono::steady_clock::now() - start_time)
                    << ", Iteration: " << iteration
                    << ", Vertex insertions: " << data.insert_vertex_count << '\n';
            output->flush();
        }
        else {
            state.solution = state.best_solution;
        }
    }

    std::vector<int> solution;
    solution.reserve(data.n_sets);
    int current = state.best_solution.start;
    for(int visited = 0; visited < state.best_solution.size; ++visited) {
        solution.push_back(state.best_solution.representative[current]);
        current = state.best_solution.next[current];
    }
    return {std::move(solution), state.best_solution.distance};
}
