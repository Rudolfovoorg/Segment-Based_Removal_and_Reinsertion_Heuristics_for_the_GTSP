#!/usr/bin/env python3

from __future__ import annotations

import argparse
import math
import re
import sys
from pathlib import Path

import generate_gap_distribution_w_cluster_size as gap_distribution
import generate_gap_w_cluster_size as gap_cluster
import generate_gap_w_time as gap_time
import plot_insert_vertex_limit_results as plotter


DATASET = "large"
DATASET_DIR_NAME = "large_lib"
INSTANCE_DIR_NAME = "large_lib"
DATASET_TITLE = "Large library"
OUTPUT_FILENAME = "large_all.tex"
RESULTS_DIR_NAME = "experiment_results_insert_vertex_limit_30runs"
OFFICIAL_BEST_RE = re.compile(r"^\s*OfficialBest\s*:\s*(-?\d+(?:\.\d+)?)\s*$")
SNAPSHOT_EXPONENT = 2.0
# Large-instance experiments stop earlier, so later runtime points are excluded.
RUNTIME_PLOT_EXPONENTS = tuple(
    exponent
    for exponent in plotter.RUNTIME_PLOT_EXPONENTS
    if exponent <= SNAPSHOT_EXPONENT
)
RUNTIME_MAJOR_EXPONENTS = tuple(
    exponent
    for exponent in plotter.RUNTIME_MAJOR_EXPONENTS
    if exponent <= SNAPSHOT_EXPONENT
)
# Only methods available in the large-library experiment are rendered.
METHOD_NAMES = (
    "UNIFORM_SINGLE_REINSERT",
    "UNIFORM_ALL_REINSERT",
    "UNIFORM_ALL_NO_REINSERT",
)


def format_number(value: float) -> str:
    if math.isfinite(value) and float(value).is_integer():
        return str(int(value))
    return f"{value:.6f}".rstrip("0").rstrip(".")


def color_name(method: plotter.MethodKey) -> str:
    return f"largeall{method.name.lower().replace('_', '')}"


def latex_escape(text: str) -> str:
    # Escape method labels before inserting them into generated TeX commands.
    replacements = {
        "\\": r"\textbackslash{}",
        "&": r"\&",
        "%": r"\%",
        "$": r"\$",
        "#": r"\#",
        "_": r"\_",
        "{": r"\{",
        "}": r"\}",
    }
    return "".join(replacements.get(char, char) for char in text)


def ordered_methods(
    methods: list[plotter.MethodKey] | set[plotter.MethodKey],
) -> list[plotter.MethodKey]:
    # Preserve the configured order while omitting unavailable methods.
    method_by_name = {method.name: method for method in methods}
    return [method_by_name[name] for name in METHOD_NAMES if name in method_by_name]


def y_axis_max(values: list[float], pad_ratio: float = 0.08) -> float:
    # Ignore missing values and leave a small margin above the largest gap.
    finite_values = [value for value in values if math.isfinite(value)]
    if not finite_values:
        return 1.0

    maximum = max(finite_values)
    if maximum <= 0:
        return 1.0
    return maximum * (1.0 + pad_ratio)


def runtime_axis_bounds() -> tuple[float, float]:
    return (
        plotter.runtime_axis_position(RUNTIME_PLOT_EXPONENTS[0]),
        plotter.runtime_axis_position(RUNTIME_PLOT_EXPONENTS[-1]),
    )


def runtime_axis_ticks() -> list[str]:
    # Major runtime points receive readable budget expressions as labels.
    ticks = ",".join(
        format_number(plotter.runtime_axis_position(exponent))
        for exponent in RUNTIME_MAJOR_EXPONENTS
    )
    labels = ",".join(
        plotter.runtime_label(exponent)
        for exponent in RUNTIME_MAJOR_EXPONENTS
    )
    return [
        f"    xtick={{{ticks}}},",
        f"    xticklabels={{{labels}}},",
    ]


def runtime_coordinates(values: list[float]) -> str:
    # Pair values with the truncated runtime sequence used by this figure.
    points = [
        (
            f"({format_number(plotter.runtime_axis_position(exponent))},"
            f"{format_number(value)})"
        )
        for exponent, value in zip(RUNTIME_PLOT_EXPONENTS, values)
        if math.isfinite(value)
    ]
    return " ".join(points)


def cluster_coordinates(points: list[tuple[int, float]]) -> str:
    return " ".join(
        f"({cluster_count},{format_number(gap)})"
        for cluster_count, gap in points
        if math.isfinite(gap)
    )


def x_axis_bounds(
    series: dict[plotter.MethodKey, list[tuple[int, float]]],
) -> tuple[int, int]:
    # Share the complete observed cluster-count range across all method curves.
    cluster_counts = [
        cluster_count
        for points in series.values()
        for cluster_count, _gap in points
    ]
    if not cluster_counts:
        return 0, 1
    return min(cluster_counts), max(cluster_counts)


def distribution_x_axis_bounds(
    distributions: dict[plotter.MethodKey, list[gap_distribution.DistributionPoint]],
) -> tuple[int, int]:
    # Derive shared bounds only from methods selected for the lower row.
    cluster_counts = [
        point.cluster_count
        for method in ordered_methods(set(distributions))
        for point in distributions.get(method, [])
    ]
    if not cluster_counts:
        return 0, 1
    return min(cluster_counts), max(cluster_counts)


def distribution_y_axis_max(
    distributions: dict[plotter.MethodKey, list[gap_distribution.DistributionPoint]],
) -> float:
    # Include whiskers and quartiles when sizing the distribution axes.
    values = [
        value
        for method in ordered_methods(set(distributions))
        for point in distributions.get(method, [])
        for value in (
            point.whisker_min,
            point.q25,
            point.q50,
            point.q75,
            point.whisker_max,
        )
        if math.isfinite(value)
    ]
    return y_axis_max(values)


def parse_large_metadata(path: Path) -> tuple[int, int, int]:
    vertex_count: int | None = None
    cluster_count: int | None = None
    max_cluster_size: int | None = None
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()

    # The first pass reads scalar metadata accepted under common GTSP key names.
    for raw_line in lines:
        match = plotter.METADATA_RE.match(raw_line)
        if match is None:
            continue

        key = match.group(1).upper()
        value = int(match.group(2))
        if key in {"N", "DIMENSION"}:
            vertex_count = value
        elif key in {"M", "GTSP_SETS"}:
            cluster_count = value

    if vertex_count is None or cluster_count is None:
        raise ValueError(f"missing vertex or cluster count in {path}")

    # The second pass derives cluster sizes from the GTSP set definitions.
    for index, raw_line in enumerate(lines):
        section_name = raw_line.strip().rstrip(":").upper()
        if section_name != "GTSP_SET_SECTION":
            continue

        cluster_sizes: list[int] = []
        for set_line in lines[index + 1:]:
            stripped = set_line.strip()
            if not stripped:
                continue
            if stripped.upper() == "EOF":
                break

            values = [int(part) for part in stripped.split()]
            # The first value is the set identifier and -1 terminates the set.
            cluster_sizes.append(sum(1 for value in values[1:] if value != -1))
            if len(cluster_sizes) == cluster_count:
                break

        if cluster_sizes:
            max_cluster_size = max(cluster_sizes)
        break

    if max_cluster_size is None or max_cluster_size <= 0:
        raise ValueError(f"missing maximum cluster size in {path}")

    return vertex_count, cluster_count, max_cluster_size


def find_large_metadata(data_dir: Path, instance_name: str) -> tuple[int, int, int]:
    # Support nested and flat layouts with either .gtsp or .txt instance files.
    candidates = [
        data_dir / INSTANCE_DIR_NAME / f"{instance_name}.gtsp",
        data_dir / INSTANCE_DIR_NAME / f"{instance_name}.txt",
        data_dir / f"{instance_name}.gtsp",
        data_dir / f"{instance_name}.txt",
    ]

    for candidate in candidates:
        if not candidate.is_file():
            continue
        try:
            return parse_large_metadata(candidate)
        except ValueError as exc:
            print(f"Warning: {exc}", file=sys.stderr)

    # Filename-based metadata is a last resort when no usable instance file exists.
    return plotter.fallback_metadata_from_name(instance_name)


def parse_large_result_file(
    path: Path,
    data_dir: Path,
    method: plotter.MethodKey,
) -> plotter.InstanceResult:
    insert_vertex_limit: int | None = None
    summary_best: float | None = None
    official_best: float | None = None
    runs: list[list[tuple[int, float]]] = []
    current_run: list[tuple[int, float]] | None = None

    # Parse summary fields and per-seed progress traces in a single pass.
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for raw_line in handle:
            if match := plotter.INSERT_VERTEX_LIMIT_RE.match(raw_line):
                insert_vertex_limit = int(match.group(1))
                continue

            if match := plotter.SUMMARY_BEST_RE.match(raw_line):
                summary_best = float(match.group(1))
                continue

            if match := OFFICIAL_BEST_RE.match(raw_line):
                official_best = float(match.group(1))
                continue

            if plotter.SEED_RE.match(raw_line):
                # A seed marker closes the previous run and starts a new trace.
                if current_run is not None:
                    runs.append(current_run)
                current_run = []
                continue

            if current_run is None:
                continue

            size_match = plotter.SIZE_RE.search(raw_line)
            insertions_match = plotter.VERTEX_INSERTIONS_RE.search(raw_line)
            if size_match is None or insertions_match is None:
                continue

            current_run.append(
                (int(insertions_match.group(1)), float(size_match.group(1)))
            )

    if current_run is not None:
        runs.append(current_run)

    # Sort each trace by insertion count and discard seeds without measurements.
    cleaned_runs = [tuple(sorted(run, key=lambda point: point[0])) for run in runs if run]
    if not cleaned_runs:
        raise ValueError("missing seed traces")

    vertex_count, cluster_count, max_cluster_size = find_large_metadata(data_dir, path.stem)
    return plotter.InstanceResult(
        dataset=DATASET,
        instance_name=path.stem,
        method=method,
        vertex_count=vertex_count,
        cluster_count=cluster_count,
        max_cluster_size=max_cluster_size,
        insert_vertex_limit=insert_vertex_limit,
        summary_best=summary_best,
        official_best=official_best,
        runs=tuple(cleaned_runs),
    )


def official_best_from_result_file(path: Path) -> float | None:
    # Only the first positive official baseline is needed from each result file.
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for raw_line in handle:
            match = OFFICIAL_BEST_RE.match(raw_line)
            if match is None:
                continue

            value = float(match.group(1))
            return value if value > 0 else None
    return None


def load_large_dataset(
    data_root: Path,
    results_dir_name: str,
) -> tuple[list[plotter.InstanceResult], list[tuple[Path, str]]]:
    data_dir = data_root / DATASET_DIR_NAME
    if not data_dir.is_dir():
        return [], [(data_dir, "dataset directory not found")]

    results_dir = data_dir / results_dir_name
    if not results_dir.is_dir():
        return [], [(results_dir, "results directory not found")]

    results: list[plotter.InstanceResult] = []
    skipped: list[tuple[Path, str]] = []
    # Traverse only the three configured method directories in publication order.
    for method_name in METHOD_NAMES:
        method_dir = results_dir / method_name
        if not method_dir.is_dir():
            skipped.append((method_dir, "method directory not found"))
            continue

        method = plotter.MethodKey(method_name)
        result_files = sorted(
            method_dir.glob("*.txt"),
            key=lambda path: plotter.natural_key(path.name),
        )
        # Invalid files are reported without preventing other instances from loading.
        for result_file in result_files:
            try:
                results.append(parse_large_result_file(result_file, data_dir, method))
            except ValueError as exc:
                skipped.append((result_file, str(exc)))

    return results, skipped


def load_official_baselines(
    data_root: Path,
    results_dir_name: str,
) -> tuple[dict[tuple[str, str], float], list[tuple[Path, str]]]:
    data_dir = data_root / DATASET_DIR_NAME
    results_dir = data_dir / results_dir_name
    baselines: dict[tuple[str, str], float] = {}
    skipped: list[tuple[Path, str]] = []

    if not results_dir.is_dir():
        return baselines, [(results_dir, "results directory not found")]

    # Baselines are scanned independently so a malformed trace can still supply a value.
    for method_name in METHOD_NAMES:
        method_dir = results_dir / method_name
        if not method_dir.is_dir():
            skipped.append((method_dir, "method directory not found"))
            continue

        result_files = sorted(
            method_dir.glob("*.txt"),
            key=lambda path: plotter.natural_key(path.name),
        )
        for result_file in result_files:
            official_best = official_best_from_result_file(result_file)
            if official_best is None:
                skipped.append((result_file, "missing positive OfficialBest value"))
                continue

            key = (DATASET, result_file.stem)
            # Repeated method files should agree; retain the smallest positive value.
            baselines[key] = min(official_best, baselines.get(key, official_best))

    return baselines, skipped


def render_line_addplots(
    series: dict[plotter.MethodKey, list[float] | list[tuple[int, float]]],
    coordinate_renderer,
) -> list[str]:
    lines: list[str] = []
    # One renderer handles both runtime and cluster-count coordinate formats.
    for method in ordered_methods(set(series)):
        lines.append(
            f"\\addplot[color={color_name(method)}, mark=none, thick, solid] "
            f"coordinates {{{coordinate_renderer(series[method])}}};"
        )
    return lines


def render_runtime_axis(series: dict[plotter.MethodKey, list[float]]) -> list[str]:
    xmin, xmax = runtime_axis_bounds()
    # Ignore any values beyond the large-experiment runtime horizon when scaling.
    ymax = y_axis_max([
        value
        for values in series.values()
        for value in values[:len(RUNTIME_PLOT_EXPONENTS)]
    ])
    return [
        "\\begin{minipage}{0.49\\linewidth}",
        "\\centering",
        "\\resizebox{\\linewidth}{!}{%",
        "\\begin{tikzpicture}",
        "\\begin{axis}[",
        "    width=\\linewidth,",
        "    height=0.76\\linewidth,",
        f"    xmin={format_number(xmin)}, xmax={format_number(xmax)},",
        "    ymin=0,",
        f"    ymax={format_number(ymax)},",
        *runtime_axis_ticks(),
        "    xlabel={Vertex insertion budget},",
        "    ylabel={Mean median gap to official best-known (\\%)},",
        "    title={Gap by vertex-insertion budget},",
        "    grid=major,",
        "    tick label style={font=\\scriptsize},",
        "    title style={font=\\small},",
        "]",
        *render_line_addplots(series, runtime_coordinates),
        "\\end{axis}",
        "\\end{tikzpicture}",
        "}%",
        "\\end{minipage}%",
    ]


def render_cluster_axis(
    series: dict[plotter.MethodKey, list[tuple[int, float]]],
) -> list[str]:
    # Reuse the cluster-count generator's y-scaling rule for visual consistency.
    xmin, xmax = x_axis_bounds(series)
    ymax = gap_cluster.y_axis_max(series)
    return [
        "\\begin{minipage}{0.49\\linewidth}",
        "\\centering",
        "\\resizebox{\\linewidth}{!}{%",
        "\\begin{tikzpicture}",
        "\\begin{axis}[",
        "    width=\\linewidth,",
        "    height=0.76\\linewidth,",
        f"    xmin={format_number(float(xmin))}, xmax={format_number(float(xmax))},",
        "    ymin=0,",
        f"    ymax={format_number(ymax)},",
        "    xlabel={Number of clusters},",
        "    ylabel={Mean median gap to official best-known (\\%)},",
        "    title={Gap by number of clusters},",
        "    grid=major,",
        "    tick label style={font=\\scriptsize},",
        "    title style={font=\\small},",
        "]",
        *render_line_addplots(series, cluster_coordinates),
        "\\end{axis}",
        "\\end{tikzpicture}",
        "}%",
        "\\end{minipage}%",
    ]


def render_distribution_plot(
    method: plotter.MethodKey,
    points: list[gap_distribution.DistributionPoint],
) -> list[str]:
    color = color_name(method)
    # The filled quartile band, dashed whiskers, and median form one distribution plot.
    return [
        f"\\addplot[color={color}, fill={color}, fill opacity=0.40, draw=none, forget plot] "
        f"coordinates {{{gap_distribution.band_coordinates(points)}}} \\closedcycle;",
        f"\\addplot[color={color}, mark=none, semithick, dashed, forget plot] "
        f"coordinates {{{gap_distribution.whisker_min_coordinates(points)}}};",
        f"\\addplot[color={color}, mark=none, semithick, dashed, forget plot] "
        f"coordinates {{{gap_distribution.whisker_max_coordinates(points)}}};",
        f"\\addplot[color={color}, mark=none, thick, solid] "
        f"coordinates {{{gap_distribution.median_coordinates(points)}}};",
    ]


def render_distribution_axis(
    method: plotter.MethodKey,
    points: list[gap_distribution.DistributionPoint],
    xmin: int,
    xmax: int,
    ymax: float,
    *,
    show_y_label: bool,
) -> list[str]:
    options = [
        "    width=\\linewidth,",
        "    height=0.92\\linewidth,",
        f"    xmin={format_number(float(xmin))}, xmax={format_number(float(xmax))},",
        "    ymin=-0.25,",
        f"    ymax={format_number(ymax)},",
        f"    ytick={{{gap_distribution.y_ticks(ymax)}}},",
        "    xlabel={Number of clusters},",
        f"    title={{{latex_escape(method.label)}}},",
        "    grid=major,",
        "    tick label style={font=\\scriptsize},",
        "    title style={font=\\small},",
    ]
    if show_y_label:
        # Only the first lower panel carries the shared y-axis description.
        options.append("    ylabel={Run gap to official best-known (\\%)},")
        options.append("    ylabel style={overlay},")

    return [
        "\\begin{minipage}{0.33\\linewidth}",
        "\\centering",
        "\\resizebox{\\linewidth}{!}{%",
        "\\begin{tikzpicture}",
        "\\begin{axis}[",
        *options,
        "]",
        *render_distribution_plot(method, points),
        "\\end{axis}",
        "\\end{tikzpicture}",
        "}%",
        "\\end{minipage}%",
    ]


def render_legend(methods: list[plotter.MethodKey]) -> list[str]:
    # A hidden zero-sized axis provides one legend for all five visible panels.
    lines = [
        "\\par\\vspace{0.4em}",
        "\\begin{tikzpicture}",
        "\\begin{axis}[",
        "    hide axis,",
        "    scale only axis,",
        "    width=0pt,",
        "    height=0pt,",
        "    xmin=0, xmax=1,",
        "    ymin=0, ymax=1,",
        "    legend columns=3,",
        "    legend style={at={(0.5,0)}, anchor=north, draw=none, font=\\footnotesize},",
        "]",
    ]
    for method in methods:
        lines.extend(
            [
                f"\\addlegendimage{{color={color_name(method)}, mark=none, thick, solid}}",
                f"\\addlegendentry{{{latex_escape(method.label)}}}",
            ]
        )
    lines.extend(
        [
            "\\end{axis}",
            "\\end{tikzpicture}%",
        ]
    )
    return lines


def render_tex(
    runtime_series: dict[plotter.MethodKey, list[float]],
    cluster_series: dict[plotter.MethodKey, list[tuple[int, float]]],
    distributions: dict[plotter.MethodKey, list[gap_distribution.DistributionPoint]],
) -> str:
    # Use the union of methods present in any analysis when defining colors and legend entries.
    methods = ordered_methods(set(runtime_series) | set(cluster_series) | set(distributions))
    distribution_methods = ordered_methods(set(distributions))
    distribution_xmin, distribution_xmax = distribution_x_axis_bounds(distributions)
    distribution_ymax = distribution_y_axis_max(distributions)
    snapshot_label = plotter.runtime_label(SNAPSHOT_EXPONENT)
    color_lines = [
        f"\\definecolor{{{color_name(method)}}}{{HTML}}{{{method.color.removeprefix('#')}}}"
        for method in methods
    ]

    lines = [
        "% Generated by scripts/generate_large_all.py.",
        "% Requires \\usepackage{pgfplots} and \\usepackage{graphicx}.",
        f"% The lower row shows run-gap quartiles at the {snapshot_label} vertex-insertion budget.",
        "% Gaps are computed relative to the official best-known solution.",
        "% The cluster-count curves use a centered seven-point rolling mean.",
        *color_lines,
        "",
        "\\begin{figure}[htbp]",
        "\\centering",
        f"{{\\small {DATASET_TITLE}}}\\par\\vspace{{0.4em}}",
        "\\noindent",
        *render_runtime_axis(runtime_series),
        "\\hfill%",
        *render_cluster_axis(cluster_series),
        "\\par\\vspace{0.8em}",
        "\\noindent",
    ]

    # Render one lower distribution panel for each available large-library method.
    for index, method in enumerate(distribution_methods):
        lines.extend(
            render_distribution_axis(
                method,
                distributions[method],
                distribution_xmin,
                distribution_xmax,
                distribution_ymax,
                show_y_label=index == 0,
            )
        )
        if index < len(distribution_methods) - 1:
            lines.append("\\hfill%")

    lines.extend(
        [
            *render_legend(methods),
            "\\vspace{0.6em}",
            (
                "\\caption{Large-library insert-vertex-limit results. "
                "The upper panels show mean median solution gap by insertion budget "
                "and by number of clusters. The lower panels show the run-gap median, "
                "the 25th--75th percentile band, and boxplot whisker curves at the "
                f"{snapshot_label} vertex-insertion budget. All gaps are computed "
                "relative to the official best-known solution.}"
            ),
            "\\label{fig:large-all}",
            "\\end{figure}",
            "",
        ]
    )

    return "\n".join(lines)


def parse_args() -> argparse.Namespace:
    # Repository-relative defaults are independent of the caller's working directory.
    script_dir = Path(__file__).resolve().parent
    default_data_root = script_dir.parent / "data"
    default_output = script_dir / "generated" / OUTPUT_FILENAME

    parser = argparse.ArgumentParser(
        description="Generate a PGFPlots TeX figure for all large-library analyses."
    )
    parser.add_argument(
        "--data-root",
        type=Path,
        default=default_data_root,
        help=f"Directory containing {DATASET_DIR_NAME} (default: {default_data_root})",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=default_output,
        help=f"Output .tex path (default: {default_output})",
    )
    parser.add_argument(
        "--results-dir-name",
        default=RESULTS_DIR_NAME,
        help=f"Results directory name inside {DATASET_DIR_NAME} (default: {RESULTS_DIR_NAME})",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    data_root = args.data_root.expanduser().resolve()

    # Load full traces first; malformed inputs remain visible through skipped diagnostics.
    results, skipped = load_large_dataset(data_root, args.results_dir_name)
    if skipped:
        print(f"Skipped or missing inputs: {len(skipped)}", file=sys.stderr)
        for path, reason in skipped[:20]:
            print(f"  {path}: {reason}", file=sys.stderr)
        if len(skipped) > 20:
            print(f"  ... {len(skipped) - 20} more", file=sys.stderr)

    if not results:
        raise SystemExit("No large-library experiment result files could be loaded.")

    # Scan baselines separately from trace parsing to maximize usable coverage.
    baselines, baseline_skipped = load_official_baselines(data_root, args.results_dir_name)
    if baseline_skipped:
        print(f"Skipped official baselines: {len(baseline_skipped)}", file=sys.stderr)
        for path, reason in baseline_skipped[:20]:
            print(f"  {path}: {reason}", file=sys.stderr)
        if len(baseline_skipped) > 20:
            print(f"  ... {len(baseline_skipped) - 20} more", file=sys.stderr)

    if not baselines:
        raise SystemExit("No positive official best-known baselines could be loaded.")

    # Reuse the same aggregation and smoothing functions as the main-library figures.
    runtime_series = gap_time.aggregate_bucket_balanced_runtime_series(results, baselines)
    cluster_series = gap_cluster.aggregate_cluster_count_series(
        results,
        baselines,
        SNAPSHOT_EXPONENT,
    )
    cluster_series = gap_cluster.smooth_series(cluster_series)
    distributions = gap_distribution.aggregate_cluster_distributions(
        results,
        baselines,
        SNAPSHOT_EXPONENT,
    )
    distributions = gap_distribution.smooth_distributions(distributions)

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        render_tex(runtime_series, cluster_series, distributions),
        encoding="utf-8",
    )

    print(f"Loaded result files: {len(results)}")
    print(f"Instances with official best-known baselines: {len(baselines)}")
    print(f"Snapshot budget: {plotter.runtime_label(SNAPSHOT_EXPONENT)}")
    print(f"Wrote: {args.output.resolve()}")


if __name__ == "__main__":
    main()
