#include "tsplib_gtsp_loader.h"

#include <boost/multiprecision/cpp_int.hpp>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <exception>
#include <filesystem>
#include <fstream>
#include <limits>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>

namespace {

struct Coordinate {
    long double x = 0.0L;
    long double y = 0.0L;
    long long x_scaled = 0;
    long long y_scaled = 0;
    long long scale = 1;
};

struct ExactDecimal {
    long long numerator = 0;
    long long denominator = 1;
};

using wide_int = boost::multiprecision::int128_t;

std::string trim(const std::string& value) {
    const std::size_t first = value.find_first_not_of(" \t\r\n");
    if (first == std::string::npos) {
        return {};
    }
    const std::size_t last = value.find_last_not_of(" \t\r\n");
    return value.substr(first, last - first + 1);
}

std::string to_upper(std::string value) {
    for (char& c : value) {
        c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
    }
    return value;
}

std::string normalize_token(std::string value) {
    value = to_upper(trim(value));
    while (!value.empty() && value.back() == ':') {
        value.pop_back();
    }
    return trim(value);
}

bool parse_int_value(const std::string& raw, int& value) {
    try {
        std::size_t pos = 0;
        const int parsed = std::stoi(raw, &pos);
        if (trim(raw.substr(pos)).empty()) {
            value = parsed;
            return true;
        }
    } catch (const std::exception&) {
    }
    return false;
}

bool checked_pow10(int exponent, long long& value) {
    if (exponent < 0) {
        return false;
    }

    value = 1;
    for (int i = 0; i < exponent; ++i) {
        if (value > std::numeric_limits<long long>::max() / 10) {
            return false;
        }
        value *= 10;
    }
    return true;
}

bool checked_long_long(wide_int value, long long& out) {
    if (value < std::numeric_limits<long long>::min() ||
        value > std::numeric_limits<long long>::max()) {
        return false;
    }
    out = value.convert_to<long long>();
    return true;
}

bool parse_exact_decimal(const std::string& raw,
                         ExactDecimal& exact,
                         std::string& error) {
    std::string value = trim(raw);
    if (value.empty()) {
        error = "Empty coordinate value";
        return false;
    }

    bool negative = false;
    if (value.front() == '+' || value.front() == '-') {
        negative = value.front() == '-';
        value.erase(value.begin());
    }
    if (value.empty()) {
        error = "Invalid coordinate value: " + raw;
        return false;
    }

    const std::size_t exp_pos = value.find_first_of("eE");
    std::string mantissa = value.substr(0, exp_pos);
    int exponent = 0;
    if (exp_pos != std::string::npos) {
        const std::string exponent_raw = value.substr(exp_pos + 1);
        if (exponent_raw.empty()) {
            error = "Invalid coordinate exponent: " + raw;
            return false;
        }
        try {
            std::size_t pos = 0;
            exponent = std::stoi(exponent_raw, &pos);
            if (pos != exponent_raw.size()) {
                error = "Invalid coordinate exponent: " + raw;
                return false;
            }
        } catch (const std::exception&) {
            error = "Invalid coordinate exponent: " + raw;
            return false;
        }
    }

    const std::size_t decimal_pos = mantissa.find('.');
    int fractional_digits = 0;
    if (decimal_pos != std::string::npos) {
        fractional_digits =
            static_cast<int>(mantissa.size() - decimal_pos - 1);
        mantissa.erase(decimal_pos, 1);
    }

    if (mantissa.empty()) {
        error = "Invalid coordinate mantissa: " + raw;
        return false;
    }

    wide_int numerator = 0;
    bool has_digit = false;
    for (char c : mantissa) {
        if (std::isdigit(static_cast<unsigned char>(c)) == 0) {
            error = "Invalid coordinate mantissa: " + raw;
            return false;
        }
        has_digit = true;
        numerator = numerator * 10 + (c - '0');
        if (numerator > std::numeric_limits<long long>::max()) {
            error = "Coordinate numerator is too large: " + raw;
            return false;
        }
    }
    if (!has_digit) {
        error = "Invalid coordinate mantissa: " + raw;
        return false;
    }

    long long denominator = 1;
    if (exponent >= fractional_digits) {
        long long multiplier = 1;
        if (!checked_pow10(exponent - fractional_digits, multiplier)) {
            error = "Coordinate scale is too large: " + raw;
            return false;
        }
        numerator *= multiplier;
        denominator = 1;
    } else {
        if (!checked_pow10(fractional_digits - exponent, denominator)) {
            error = "Coordinate scale is too large: " + raw;
            return false;
        }
    }

    if (negative) {
        numerator = -numerator;
    }

    long long reduced_numerator = 0;
    if (!checked_long_long(numerator, reduced_numerator)) {
        error = "Coordinate numerator is too large: " + raw;
        return false;
    }

    const long long divisor = std::gcd(
        reduced_numerator < 0 ? -reduced_numerator : reduced_numerator,
        denominator);
    exact.numerator = reduced_numerator / divisor;
    exact.denominator = denominator / divisor;
    return true;
}

bool checked_lcm(long long lhs, long long rhs, long long& out) {
    const long long divisor = std::gcd(lhs, rhs);
    const long long reduced = lhs / divisor;
    if (reduced > std::numeric_limits<long long>::max() / rhs) {
        return false;
    }
    out = reduced * rhs;
    return true;
}

bool scale_coordinate(ExactDecimal exact,
                      long long scale,
                      long long& scaled_value) {
    const long long multiplier = scale / exact.denominator;
    return checked_long_long(
        static_cast<wide_int>(exact.numerator) * multiplier,
        scaled_value);
}

int exact_euc_2d_distance(const Coordinate& lhs, const Coordinate& rhs) {
    const long long scale = lhs.scale;
    const wide_int dx =
        static_cast<wide_int>(lhs.x_scaled) - rhs.x_scaled;
    const wide_int dy =
        static_cast<wide_int>(lhs.y_scaled) - rhs.y_scaled;
    const wide_int squared_distance = dx * dx + dy * dy;
    const wide_int scaled_square = static_cast<wide_int>(scale) * scale;

    const long double floating_distance =
        std::sqrt(squared_distance.convert_to<long double>()) /
        static_cast<long double>(scale);
    long long rounded =
        static_cast<long long>(std::floor(floating_distance + 0.5L));

    auto below_lower_boundary = [&](long long value) {
        if (value <= 0) {
            return false;
        }
        const wide_int boundary = 2 * static_cast<wide_int>(value) - 1;
        return 4 * squared_distance < scaled_square * boundary * boundary;
    };
    auto at_or_above_upper_boundary = [&](long long value) {
        const wide_int boundary = 2 * static_cast<wide_int>(value) + 1;
        return 4 * squared_distance >= scaled_square * boundary * boundary;
    };

    while (below_lower_boundary(rounded)) {
        --rounded;
    }
    while (at_or_above_upper_boundary(rounded)) {
        ++rounded;
    }

    return static_cast<int>(rounded);
}

int euc_2d_distance(const Coordinate& lhs, const Coordinate& rhs) {
    return exact_euc_2d_distance(lhs, rhs);
}

int ceil_2d_distance(const Coordinate& lhs, const Coordinate& rhs) {
    const long double dx = lhs.x - rhs.x;
    const long double dy = lhs.y - rhs.y;
    return static_cast<int>(std::ceil(std::sqrt(dx * dx + dy * dy)));
}

int att_distance(const Coordinate& lhs, const Coordinate& rhs) {
    const long double dx = lhs.x - rhs.x;
    const long double dy = lhs.y - rhs.y;
    const long double rij = std::sqrt((dx * dx + dy * dy) / 10.0L);
    const int tij = static_cast<int>(std::floor(rij + 0.5L));
    return tij < rij ? tij + 1 : tij;
}

long double geo_to_radians(long double value) {
    constexpr long double pi =
        3.141592653589793238462643383279502884L;
    const int degrees = static_cast<int>(value);
    const long double minutes = value - static_cast<long double>(degrees);
    return pi * (static_cast<long double>(degrees) + 5.0L * minutes / 3.0L) /
           180.0L;
}

int geo_distance(const Coordinate& lhs, const Coordinate& rhs) {
    constexpr long double earth_radius = 6378.388L;

    const long double lat_lhs = geo_to_radians(lhs.x);
    const long double lon_lhs = geo_to_radians(lhs.y);
    const long double lat_rhs = geo_to_radians(rhs.x);
    const long double lon_rhs = geo_to_radians(rhs.y);

    const long double q1 = std::cos(lon_lhs - lon_rhs);
    const long double q2 = std::cos(lat_lhs - lat_rhs);
    const long double q3 = std::cos(lat_lhs + lat_rhs);
    const long double arg =
        std::clamp(0.5L * ((1.0L + q1) * q2 - (1.0L - q1) * q3),
                   -1.0L,
                   1.0L);

    return static_cast<int>(earth_radius * std::acos(arg) + 1.0L);
}

bool read_coordinates(std::istream& in,
                      int n_vertices,
                      std::vector<Coordinate>& coordinates,
                      std::string& error) {
    coordinates.assign(n_vertices, {});
    std::vector<ExactDecimal> exact_x(n_vertices);
    std::vector<ExactDecimal> exact_y(n_vertices);
    std::vector<bool> seen_coordinate(n_vertices, false);

    for (int i = 0; i < n_vertices; ++i) {
        int node = 0;
        std::string raw_x;
        std::string raw_y;
        Coordinate coord;
        if (!(in >> node >> raw_x >> raw_y)) {
            error = "Failed to read node coordinate";
            return false;
        }
        try {
            std::size_t pos = 0;
            coord.x = std::stold(raw_x, &pos);
            if (pos != raw_x.size()) {
                error = "Invalid x-coordinate value";
                return false;
            }
            pos = 0;
            coord.y = std::stold(raw_y, &pos);
            if (pos != raw_y.size()) {
                error = "Invalid y-coordinate value";
                return false;
            }
        } catch (const std::exception&) {
            error = "Invalid node coordinate value";
            return false;
        }

        const int v = node - 1;
        if (v < 0 || v >= n_vertices) {
            error = "Node coordinate id out of range";
            return false;
        }
        if (seen_coordinate[v]) {
            error = "Duplicate node coordinate id";
            return false;
        }

        if (!parse_exact_decimal(raw_x, exact_x[v], error) ||
            !parse_exact_decimal(raw_y, exact_y[v], error)) {
            return false;
        }

        coordinates[v] = coord;
        seen_coordinate[v] = true;
    }

    for (bool seen : seen_coordinate) {
        if (!seen) {
            error = "Missing coordinate for at least one node";
            return false;
        }
    }

    long long common_scale = 1;
    for (int v = 0; v < n_vertices; ++v) {
        if (!checked_lcm(common_scale, exact_x[v].denominator, common_scale) ||
            !checked_lcm(common_scale, exact_y[v].denominator, common_scale)) {
            error = "Coordinate common scale is too large";
            return false;
        }
    }

    for (int v = 0; v < n_vertices; ++v) {
        coordinates[v].scale = common_scale;
        if (!scale_coordinate(exact_x[v],
                              common_scale,
                              coordinates[v].x_scaled) ||
            !scale_coordinate(exact_y[v],
                              common_scale,
                              coordinates[v].y_scaled)) {
            error = "Scaled coordinate value is too large";
            return false;
        }
    }

    return true;
}

bool build_coordinate_distance_matrix(const std::vector<Coordinate>& coordinates,
                                      const std::string& edge_weight_type,
                                      ExperimentInstanceData& inst,
                                      std::string& error) {
    int (*distance_fn)(const Coordinate&, const Coordinate&) = nullptr;
    if (edge_weight_type == "EUC_2D") {
        distance_fn = euc_2d_distance;
    } else if (edge_weight_type == "CEIL_2D") {
        distance_fn = ceil_2d_distance;
    } else if (edge_weight_type == "GEO") {
        distance_fn = geo_distance;
    } else if (edge_weight_type == "ATT") {
        distance_fn = att_distance;
    } else {
        error = "Unsupported EDGE_WEIGHT_TYPE for coordinates: " + edge_weight_type;
        return false;
    }

    inst.distances.assign(inst.n_vertices,
                          std::vector<double>(inst.n_vertices, 0.0));
    for (int i = 0; i < inst.n_vertices; ++i) {
        for (int j = 0; j < inst.n_vertices; ++j) {
            if (i == j) {
                inst.distances[i][j] = 0.0;
            } else {
                inst.distances[i][j] =
                    static_cast<double>(distance_fn(coordinates[i],
                                                    coordinates[j]));
            }
        }
    }
    return true;
}

bool read_weight(std::istream& in, double& value, std::string& error) {
    if (!(in >> value)) {
        error = "Failed to read explicit edge weight";
        return false;
    }
    return true;
}

bool read_explicit_distance_matrix(std::istream& in,
                                   const std::string& edge_weight_format,
                                   ExperimentInstanceData& inst,
                                   std::string& error) {
    const std::string format = normalize_token(edge_weight_format);
    inst.distances.assign(inst.n_vertices,
                          std::vector<double>(inst.n_vertices, 0.0));

    if (format == "FULL_MATRIX") {
        for (int i = 0; i < inst.n_vertices; ++i) {
            for (int j = 0; j < inst.n_vertices; ++j) {
                if (!read_weight(in, inst.distances[i][j], error)) {
                    return false;
                }
            }
        }
        return true;
    }

    if (format == "UPPER_ROW") {
        for (int i = 0; i < inst.n_vertices - 1; ++i) {
            for (int j = i + 1; j < inst.n_vertices; ++j) {
                double value = 0.0;
                if (!read_weight(in, value, error)) {
                    return false;
                }
                inst.distances[i][j] = value;
                inst.distances[j][i] = value;
            }
        }
        return true;
    }

    if (format == "LOWER_ROW") {
        for (int i = 1; i < inst.n_vertices; ++i) {
            for (int j = 0; j < i; ++j) {
                double value = 0.0;
                if (!read_weight(in, value, error)) {
                    return false;
                }
                inst.distances[i][j] = value;
                inst.distances[j][i] = value;
            }
        }
        return true;
    }

    if (format == "UPPER_DIAG_ROW") {
        for (int i = 0; i < inst.n_vertices; ++i) {
            for (int j = i; j < inst.n_vertices; ++j) {
                double value = 0.0;
                if (!read_weight(in, value, error)) {
                    return false;
                }
                inst.distances[i][j] = value;
                inst.distances[j][i] = value;
            }
        }
        return true;
    }

    if (format == "LOWER_DIAG_ROW") {
        for (int i = 0; i < inst.n_vertices; ++i) {
            for (int j = 0; j <= i; ++j) {
                double value = 0.0;
                if (!read_weight(in, value, error)) {
                    return false;
                }
                inst.distances[i][j] = value;
                inst.distances[j][i] = value;
            }
        }
        return true;
    }

    error = "Unsupported EDGE_WEIGHT_FORMAT: " + edge_weight_format;
    return false;
}

bool skip_to_set_section(std::istream& in, std::string& error) {
    std::string token;
    while (in >> token) {
        if (normalize_token(token) == "GTSP_SET_SECTION") {
            return true;
        }
    }

    error = "Failed to find GTSP_SET_SECTION";
    return false;
}

bool read_set_section(std::istream& in,
                      ExperimentInstanceData& inst,
                      std::string& error) {
    inst.vertex_to_set_map.assign(inst.n_vertices, -1);
    inst.set_to_vertices_map.assign(inst.n_sets, dbs_t(inst.n_vertices));
    std::vector<bool> seen_set(inst.n_sets, false);

    for (int read_sets = 0; read_sets < inst.n_sets; ++read_sets) {
        int raw_set_idx = 0;
        if (!(in >> raw_set_idx)) {
            error = "Failed to read GTSP set id";
            return false;
        }

        const int set_idx = raw_set_idx - 1;
        if (set_idx < 0 || set_idx >= inst.n_sets) {
            error = "GTSP set id out of range";
            return false;
        }
        if (seen_set[set_idx]) {
            error = "Duplicate GTSP set id";
            return false;
        }
        seen_set[set_idx] = true;

        bool has_vertex = false;
        for (;;) {
            int node = 0;
            if (!(in >> node)) {
                error = "Failed to read GTSP set node";
                return false;
            }
            if (node == -1) {
                break;
            }

            const int v = node - 1;
            if (v < 0 || v >= inst.n_vertices) {
                error = "GTSP set node out of range";
                return false;
            }
            if (inst.vertex_to_set_map[v] != -1) {
                error = "Node appears in more than one GTSP set";
                return false;
            }

            inst.vertex_to_set_map[v] = set_idx;
            inst.set_to_vertices_map[set_idx].set(v);
            has_vertex = true;
        }

        if (!has_vertex) {
            error = "GTSP set has no vertices";
            return false;
        }
    }

    for (bool seen : seen_set) {
        if (!seen) {
            error = "Missing GTSP set";
            return false;
        }
    }
    for (int set_idx : inst.vertex_to_set_map) {
        if (set_idx < 0) {
            error = "At least one node is not assigned to a GTSP set";
            return false;
        }
    }

    return true;
}

} // namespace

bool read_tsplib_gtsp_instance(const std::filesystem::path& path,
                               ExperimentInstanceData& inst,
                               std::string& error) {
    std::ifstream in(path);
    if (!in) {
        error = "Failed to open instance file: " + path.string();
        return false;
    }

    std::string edge_weight_type;
    std::string edge_weight_format;
    std::string first_section;
    std::string line;
    while (std::getline(in, line)) {
        const std::string clean = trim(line);
        if (clean.empty()) {
            continue;
        }

        const std::string normalized = normalize_token(clean);
        if (normalized == "NODE_COORD_SECTION" ||
            normalized == "EDGE_WEIGHT_SECTION") {
            first_section = normalized;
            break;
        }

        const std::size_t colon = clean.find(':');
        if (colon == std::string::npos) {
            continue;
        }

        const std::string key = normalize_token(clean.substr(0, colon));
        const std::string value = trim(clean.substr(colon + 1));
        if (key == "DIMENSION") {
            if (!parse_int_value(value, inst.n_vertices)) {
                error = "Invalid DIMENSION value";
                return false;
            }
        } else if (key == "GTSP_SETS") {
            if (!parse_int_value(value, inst.n_sets)) {
                error = "Invalid GTSP_SETS value";
                return false;
            }
        } else if (key == "EDGE_WEIGHT_TYPE") {
            edge_weight_type = normalize_token(value);
        } else if (key == "EDGE_WEIGHT_FORMAT") {
            edge_weight_format = normalize_token(value);
        }
    }

    if (first_section.empty()) {
        error = "Failed to find NODE_COORD_SECTION or EDGE_WEIGHT_SECTION";
        return false;
    }
    if (inst.n_vertices <= 0) {
        error = "DIMENSION must be positive";
        return false;
    }
    if (inst.n_sets <= 0) {
        error = "GTSP_SETS must be positive";
        return false;
    }
    if (edge_weight_type.empty()) {
        error = "Missing EDGE_WEIGHT_TYPE";
        return false;
    }

    if (first_section == "NODE_COORD_SECTION") {
        std::vector<Coordinate> coordinates;
        if (!read_coordinates(in, inst.n_vertices, coordinates, error)) {
            return false;
        }
        if (!build_coordinate_distance_matrix(coordinates,
                                              edge_weight_type,
                                              inst,
                                              error)) {
            return false;
        }
    } else {
        if (edge_weight_type != "EXPLICIT") {
            error = "EDGE_WEIGHT_SECTION is only supported with EXPLICIT weights";
            return false;
        }
        if (edge_weight_format.empty()) {
            error = "Missing EDGE_WEIGHT_FORMAT for EXPLICIT weights";
            return false;
        }
        if (!read_explicit_distance_matrix(in, edge_weight_format, inst, error)) {
            return false;
        }
    }

    if (!skip_to_set_section(in, error)) {
        return false;
    }

    return read_set_section(in, inst, error);
}

bool read_tsplib_gtsp_cluster_count(const std::filesystem::path& path,
                                    int& cluster_count,
                                    std::string& error) {
    std::ifstream in(path);
    if (!in) {
        error = "Failed to open instance file: " + path.string();
        return false;
    }

    cluster_count = 0;
    std::string line;
    while (std::getline(in, line)) {
        const std::string clean = trim(line);
        if (clean.empty()) {
            continue;
        }

        const std::string normalized = normalize_token(clean);
        if (normalized == "NODE_COORD_SECTION" ||
            normalized == "EDGE_WEIGHT_SECTION" ||
            normalized == "GTSP_SET_SECTION") {
            break;
        }

        const std::size_t colon = clean.find(':');
        if (colon == std::string::npos) {
            continue;
        }

        const std::string key = normalize_token(clean.substr(0, colon));
        const std::string value = trim(clean.substr(colon + 1));
        if (key == "GTSP_SETS") {
            if (!parse_int_value(value, cluster_count)) {
                error = "Invalid GTSP_SETS value";
                return false;
            }
            break;
        }
    }

    if (cluster_count <= 0) {
        error = "GTSP_SETS must be positive";
        return false;
    }

    return true;
}

bool read_glkh_tour_filename_best(const std::filesystem::path& tours_dir,
                                  const std::filesystem::path& instance_path,
                                  long long& official_best,
                                  std::string& error) {
    const std::string prefix = instance_path.stem().string() + ".";
    const std::string suffix = ".tour";

    if (!std::filesystem::exists(tours_dir)) {
        error = "Official tour directory not found: " + tours_dir.string();
        return false;
    }

    bool found = false;
    long long best = std::numeric_limits<long long>::max();
    for (const auto& entry : std::filesystem::directory_iterator(tours_dir)) {
        if (!entry.is_regular_file()) {
            continue;
        }

        const std::string filename = entry.path().filename().string();
        if (filename.size() <= prefix.size() + suffix.size()) {
            continue;
        }
        if (filename.compare(0, prefix.size(), prefix) != 0) {
            continue;
        }
        if (filename.compare(filename.size() - suffix.size(),
                             suffix.size(),
                             suffix) != 0) {
            continue;
        }

        const std::string raw_value =
            filename.substr(prefix.size(),
                            filename.size() - prefix.size() - suffix.size());
        if (raw_value.empty()) {
            continue;
        }

        bool all_digits = true;
        for (char c : raw_value) {
            if (std::isdigit(static_cast<unsigned char>(c)) == 0) {
                all_digits = false;
                break;
            }
        }
        if (!all_digits) {
            continue;
        }

        try {
            const long long value = std::stoll(raw_value);
            best = std::min(best, value);
            found = true;
        } catch (const std::exception&) {
            continue;
        }
    }

    if (!found) {
        error = "Official tour file not found in: " + tours_dir.string();
        return false;
    }

    official_best = best;
    return true;
}
