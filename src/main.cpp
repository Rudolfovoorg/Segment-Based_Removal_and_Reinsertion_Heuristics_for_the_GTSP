#include <exception>
#include <iostream>
#include <string>

void run_gtsp_lib_experiment(int first_instance, int last_instance);
void run_mom_lib_experiment(int first_instance, int last_instance);
void run_baf_lib_experiment(int first_instance, int last_instance);
void run_large_lib_experiment(int first_instance, int last_instance);

namespace {

// Identify the benchmark library selected on the command line.
enum class Experiment {
    GtspLib,
    MomLib,
    BafLib,
    LargeLib
};

int default_last_instance(Experiment experiment) {
    // Defaults cover every known instance in the selected library.
    switch (experiment) {
        case Experiment::GtspLib: return 88;
        case Experiment::MomLib: return 253;
        case Experiment::BafLib: return 56;
        case Experiment::LargeLib: return 33;
    }
    return 88;
}

} // namespace

int main(int argc, char* argv[]) {
    Experiment experiment = Experiment::GtspLib;
    int arg_index = 1;
    // An optional library name precedes the numeric instance bounds.
    if (argc >= 2) {
        const std::string candidate(argv[1]);
        if (candidate == "gtsp") {
            experiment = Experiment::GtspLib;
            arg_index = 2;
        } else if (candidate == "mom") {
            experiment = Experiment::MomLib;
            arg_index = 2;
        } else if (candidate == "baf") {
            experiment = Experiment::BafLib;
            arg_index = 2;
        } else if (candidate == "large") {
            experiment = Experiment::LargeLib;
            arg_index = 2;
        }
    }

    int n1 = 1;
    int n2 = default_last_instance(experiment);

    // Require the complete argument to be a valid integer without trailing text.
    auto parse_int_arg = [](const char* raw, const char* arg_name, int& out_value) -> bool {
        try {
            const std::string value(raw);
            std::size_t pos = 0;
            const int parsed = std::stoi(value, &pos);
            if (pos != value.size()) {
                std::cerr << "Invalid " << arg_name << ": " << value << "\n";
                return false;
            }
            out_value = parsed;
            return true;
        } catch (const std::exception&) {
            std::cerr << "Invalid " << arg_name << ": " << raw << "\n";
            return false;
        }
    };

    // After the optional library, accept at most the inclusive bounds n1 and n2.
    if (argc - arg_index > 2) {
        std::cerr << "Usage: ./main [gtsp|mom|baf|large] [n1] [n2]\n";
        return 1;
    }
    if (argc > arg_index && !parse_int_arg(argv[arg_index], "n1", n1)) {
        return 1;
    }
    if (argc > arg_index + 1 && !parse_int_arg(argv[arg_index + 1], "n2", n2)) {
        return 1;
    }

    // Dispatch to the selected library-specific experiment configuration.
    switch (experiment) {
        case Experiment::GtspLib:
            run_gtsp_lib_experiment(n1, n2);
            break;
        case Experiment::MomLib:
            run_mom_lib_experiment(n1, n2);
            break;
        case Experiment::BafLib:
            run_baf_lib_experiment(n1, n2);
            break;
        case Experiment::LargeLib:
            run_large_lib_experiment(n1, n2);
            break;
    }
    return 0;
}
