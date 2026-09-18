# Segment-Based Removal and Reinsertion Heuristics for the GTSP

This repository contains a C++17 implementation of randomized segment-removal and reinsertion heuristics for the Generalized Traveling Salesman Problem (GTSP). It also contains an optimized implementation of the selected uniform variants, experiment runners, benchmark loaders, precomputed results, and Python scripts used to generate the analysis figures and tables.

The program supports the GTSP-LIB, MOM-LIB, BAF-LIB, and large-instance benchmark libraries. The main experiments compare eight heuristic variants formed from three design choices:

| Choice | Variants |
| --- | --- |
| Selection | uniform or weighted |
| Candidate scope | single vertex or all vertices from the selected set |
| Reinsertion | allow or disallow another representative from an already processed set |

Uniform selection samples an eligible set uniformly. Weighted selection samples an available vertex uniformly, so sets with more available vertices are selected more often. The `single` variants evaluate one sampled vertex, while the `all` variants evaluate every candidate vertex from the selected set and retain the best insertion. With reinsertion, the remaining vertices of a processed set stay available, allowing its current representative to be replaced later during reconstruction. Without reinsertion, selecting a representative consumes the entire set, so that choice is not reconsidered during the same reconstruction step.

The optimized implementation provides fast versions of uniform single with reinsertion, uniform all with reinsertion, and uniform all without reinsertion. These versions use a compact array-based solution representation and flattened distance and set data while retaining the corresponding heuristic choices.

## Algorithm overview

The heuristic first constructs a complete GTSP solution by selecting one representative vertex from each set and inserting it at its best cycle position. It then repeatedly:

1. selects a random contiguous segment of sets;
2. removes the segment from the current cycle;
3. reconstructs the missing part with the configured insertion variant; and
4. accepts the reconstructed solution only if it improves the best solution.

Runs can be limited by iteration count, elapsed time, or the number of evaluated vertex insertions. The provided experiment configurations use vertex-insertion limits.

## Repository layout

```text
include/                    C++ interfaces and shared data structures
src/algorithm/              GTSP heuristic and insertion variants
src/algorithm_fast/         optimized uniform heuristic variants
src/experiments/            benchmark loaders and parallel experiment runner
scripts/                    plotting and TeX-generation scripts
scripts/generated/          generated figures, tables, and comparison reports
data/*.zip                  per-library benchmark archives and precomputed results
Makefile                    C++ build configuration
```

## Requirements

For the C++ program:

- a C++17 compiler, such as GCC or Clang;
- GNU Make;
- Boost headers (`dynamic_bitset` and `multiprecision`); and
- an `unzip` utility for the supplied data archives.

For the analysis scripts:

- Python 3; and
- NumPy and SciPy for `generate_optimized_variant_statistics.py`.

Depending on the output, the generated TeX fragments use TikZ/PGFPlots, `graphicx`, `booktabs`, and `adjustbox`. These files are intended for inclusion in a larger document and are not standalone documents.

## Setup and build

Run all commands from the repository root because the experiment configurations use repository-relative data paths.

Extract the benchmark libraries and precomputed results. To extract all supplied libraries, run:

```bash
unzip data/gtsp_lib.zip -d data
unzip data/mom_lib.zip -d data
unzip data/baf_lib.zip -d data
unzip data/large_lib.zip -d data
```

This creates the following main directories:

```text
data/gtsp_lib/
data/mom_lib/
data/baf_lib/
data/large_lib/
```

Build the executable:

```bash
make -j
```

The resulting binary is `bin/main`. To remove compiled files, run:

```bash
make clean
```

## Running experiments

The range-based command-line interface is:

```text
./bin/main <gtsp|mom|baf|large> [first_instance] [last_instance]
```

Instance bounds are one-based and inclusive. Instances are first sorted by descending number of clusters, with natural filename ordering used to break ties. For `mom`, the bounds apply within the configured 45-instance subset. The combined optimized comparison has a separate command and does not accept instance bounds:

```text
./bin/main sota-fast
```

Running `./bin/main` without arguments currently selects `sota-fast`. Because this is a substantial experiment, specifying an explicit mode and a small range is recommended for initial checks.

Examples:

```bash
# Run the first GTSP-LIB instance.
./bin/main gtsp 1 1

# Run MOM-LIB instances 10 through 20.
./bin/main mom 10 20

# Run all BAF-LIB instances.
./bin/main baf

# Run first two large-library instances.
./bin/main large 1 2

# Run the optimized comparison on GTSP-LIB, the selected MOM-LIB subset, and BAF-LIB.
./bin/main sota-fast
```

The configured experiment defaults are:

| Mode | Instance coverage | Runs per variant | Variants | Vertex-insertion limit | Workers |
| --- | --- | ---: | ---: | --- | ---: |
| `gtsp` | 88 GTSP-LIB instances | 100 | 8 | `n s k^2.5` | 48 |
| `mom` | 45 selected MOM-LIB instances | 100 | 8 | `n s k^2.5` | 48 |
| `baf` | 56 BAF-LIB instances | 100 | 8 | `n s k^2.5` | 48 |
| `large` | 33 large-library instances | 30 | 3 uniform variants | `n s k^2` | 48 |
| `sota-fast` | 88 GTSP-LIB, 45 selected MOM-LIB, and 56 BAF-LIB instances | 10 | 3 fast uniform variants | `n s k^2.5` | 5 |

The MOM-LIB archive contains 253 instance files, but both the `mom` and `sota-fast` configurations use the same fixed 45-instance subset selected for the revised experiments.

Here, `n` is the number of vertices, `k` is the number of sets, and `s` is the maximum set size. The three fast variants are `UNIFORM_SINGLE_REINSERT_FAST`, `UNIFORM_ALL_REINSERT_FAST`, and `UNIFORM_ALL_NO_REINSERT_FAST`. The experiments can require substantial CPU time and storage.

The runner uses deterministic seeds from `0` to `runs_per_variant - 1`. Results are written below the corresponding dataset directory, for example:

```text
data/gtsp_lib/experiment_results_insert_vertex_limit_100runs/
data/large_lib/experiment_results_insert_vertex_limit_30runs/
data/gtsp_lib/experiment_fast_results_insert_vertex_limit_10runs/
```

The supplied GTSP-LIB, MOM-LIB, and BAF-LIB archives include the revised ten-run fast results. Each variant has a separate subdirectory. Each instance file contains per-seed progress traces and a summary with the best, worst, mean, median, and official best-known value when available. If a result directory already exists, the program asks for confirmation before replacing selected result files.

## Regenerating the analyses

The extracted archives already contain the experiment results expected by the scripts. The following commands regenerate the publication-oriented TeX outputs and the uniform-versus-weighted Markdown report:

```bash
python3 scripts/generate_gap_w_time.py
python3 scripts/generate_gap_w_cluster_size_combined.py \
  --output scripts/generated/gap_w_cluster_size_combined.tex
python3 scripts/generate_gap_distribution_w_cluster_size_combined.py \
  --output scripts/generated/gap_distribution_w_cluster_size_combined.tex
python3 scripts/generate_large_all_combined.py \
  --output scripts/generated/large_all_combined.tex
python3 scripts/generate_average_error_table_with_limits.py 5
python3 scripts/generate_average_error_boxplots.py --time-limit 5
python3 scripts/generate_efficiency_comparison_table.py
python3 scripts/generate_optimized_variant_statistics.py \
  --output-directory scripts/generated
python3 scripts/generate_stopping_time_error_runtime_plot.py \
  --output scripts/generated/stopping_time_error_runtime.tex
python3 scripts/generate_vertex_insertion_timing_table.py
python3 scripts/analyze_uniform_weighted_gap.py \
  --plots-dir scripts/generated \
  --output scripts/generated/uniform_weighted_gap_comparison.md
```

The average-error table, box plots, and optimized-variant statistics shown above apply a retrospective stopping rule to the stored optimized-result traces: a run is evaluated after five consecutive seconds without an improvement. The efficiency command shown above is unrestricted; its generator also accepts one common limit, separate limits for the three optimized methods, or `--standard-comparisons` to produce the standard 0.5-second and 5-second comparisons.

The reference-method values in the average-error and efficiency comparisons are embedded in the corresponding generators. The published box-plot statistics are approximate values digitized from the source figures, while the efficiency and stopping-time analyses apply the configured processor-time multiplier of `1.474` to the proposed-method runtimes.

The commands above write the following outputs to `scripts/generated/`:

| Output | Description |
| --- | --- |
| `gap_w_time.tex` | Dataset-balanced mean median gap by vertex-insertion budget |
| `gap_w_cluster_size_combined.tex` | Smoothed and raw mean median gap by number of clusters at the `n s k^2.5` budget |
| `gap_distribution_w_cluster_size_combined.tex` | Smoothed and raw run-gap distributions by number of clusters |
| `large_all_combined.tex` | Smoothed and raw runtime, cluster-count, and distribution plots for the large library |
| `average_error_table_with_limits.tex` | Average percentage-error comparison between reference methods and the three optimized variants under optional stopping limits |
| `average_error_boxplots.tex` | Per-instance error distributions for the reference methods and the three optimized variants |
| `efficiency_comparison_table.tex` | Accuracy and processor-normalized runtime comparison on eight large GTSP-LIB instances |
| `optimized_variant_instance_statistics.tex` | Per-instance statistics for each optimized variant |
| `optimized_variant_aggregate_statistics.tex` | Library-level gaps, bootstrap confidence intervals, and success rates for the optimized variants |
| `optimized_variant_paired_comparisons.tex` | Paired optimized-variant comparisons with bootstrap intervals and Wilcoxon tests |
| `stopping_time_error_runtime.tex` | Dataset-balanced error and processor-normalized runtime by non-improving-time limit |
| `vertex_insertion_timing_table.tex` | Mean time per vertex insertion and relative speed for the eight original variants |
| `uniform_weighted_gap_comparison.md` | Pointwise uniform-versus-weighted comparison parsed from generated TeX curves |

The publication-oriented generators compute gaps relative to official best-known solutions. Multi-library plots first compute library-level statistics and then give GTSP-LIB, MOM-LIB, and BAF-LIB equal weight. The optimized analyses use all 88 GTSP-LIB instances, all 56 BAF-LIB instances, and the selected 45 MOM-LIB instances. Lower gap values are better.

All generator scripts accept `--help`. Where applicable, their data-root, output-path, results-directory, run-count, and stopping-limit options can be used with a different data layout or analysis configuration.

## Supported input formats

GTSP-LIB uses its native text format. MOM-LIB, BAF-LIB, and the large library use TSPLIB-style GTSP instances. The TSPLIB loader supports:

- coordinate distances: `EUC_2D`, `CEIL_2D`, `GEO`, and `ATT`;
- explicit weights: `FULL_MATRIX`, `UPPER_ROW`, `LOWER_ROW`, `UPPER_DIAG_ROW`, and `LOWER_DIAG_ROW`; and
- `GTSP_SET_SECTION` membership data.

For `EUC_2D`, decimal coordinates are also represented with scaled integers so that TSPLIB nearest-integer rounding can be checked exactly.

Official best-known values are read from GTSP-LIB solution files, GLKH tour filenames for MOM-LIB and BAF-LIB, and `data/large_lib/best_solutions.txt` for the large library.
