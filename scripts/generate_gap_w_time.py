#!/usr/bin/env python3

from __future__ import annotations

import argparse
import math
import sys
from collections import defaultdict
from pathlib import Path

import plot_insert_vertex_limit_results as plotter


DATASETS = ("gtsp", "mom", "baf")
OUTPUT_FILENAME = "gap_w_time.tex"
CLUSTER_BUCKET_COUNT = 10
LARGE_Y_AXIS_MAX = 100.0
# Fixed limits keep corresponding dataset panels comparable between generated figures.
SMALL_Y_AXIS_MAX_BY_DATASET = {
    "gtsp": 5.0,
    "mom": 5.0,
    "baf": 45.0,
}
# This order alternates uniform and weighted variants in the shared legend.
LEGEND_METHOD_NAMES = (
    "UNIFORM_SINGLE_NO_REINSERT",
    "WEIGHTED_SINGLE_NO_REINSERT",
    "UNIFORM_SINGLE_REINSERT",
    "WEIGHTED_SINGLE_REINSERT",
    "UNIFORM_ALL_REINSERT",
    "WEIGHTED_ALL_REINSERT",
    "UNIFORM_ALL_NO_REINSERT",
    "WEIGHTED_ALL_NO_REINSERT",
)


def runtime_axis_bounds() -> tuple[float, float]:
    # Runtime exponents are mapped to evenly handled plotting positions by the plotter.
    return (
        plotter.runtime_axis_position(plotter.RUNTIME_PLOT_EXPONENTS[0]),
        plotter.runtime_axis_position(plotter.RUNTIME_PLOT_EXPONENTS[-1]),
    )


def format_number(value: float) -> str:
    if math.isfinite(value) and float(value).is_integer():
        return str(int(value))
    return f"{value:.6f}".rstrip("0").rstrip(".")


def color_name(method: plotter.MethodKey) -> str:
    return f"gapwtime{method.name.lower().replace('_', '')}"


def latex_escape(text: str) -> str:
    # Escape method labels before inserting them into generated TeX commands.
    return (
        text.replace("\\", r"\textbackslash{}")
        .replace("&", r"\&")
        .replace("%", r"\%")
        .replace("$", r"\$")
        .replace("#", r"\#")
        .replace("_", r"\_")
        .replace("{", r"\{")
        .replace("}", r"\}")
    )


def coordinates(values: list[float]) -> str:
    # Values and runtime exponents are positional pairs produced in the same order.
    points = [
        (
            f"({format_number(plotter.runtime_axis_position(exponent))},"
            f"{format_number(value)})"
        )
        for exponent, value in zip(plotter.RUNTIME_PLOT_EXPONENTS, values)
        if math.isfinite(value)
    ]
    return " ".join(points)


def cluster_bucket_index(
    cluster_count: int,
    min_cluster_count: int,
    max_cluster_count: int,
) -> int:
    if max_cluster_count <= min_cluster_count:
        return 0

    # Divide the observed cluster-count range into equal-width, zero-based buckets.
    bucket_width = (max_cluster_count - min_cluster_count + 1) / CLUSTER_BUCKET_COUNT
    index = int((cluster_count - min_cluster_count) / bucket_width)
    return min(CLUSTER_BUCKET_COUNT - 1, max(0, index))


def cluster_bucket_balanced_mean(
    dataset_bucket_values: dict[str, dict[int, list[float]]],
) -> float:
    dataset_means: list[float] = []
    # Average within buckets, then datasets, so dense buckets and libraries do not dominate.
    for bucket_values in dataset_bucket_values.values():
        bucket_means = [
            plotter.mean(values)
            for values in bucket_values.values()
            if values
        ]
        if bucket_means:
            dataset_means.append(plotter.mean(bucket_means))
    return plotter.mean(dataset_means)


def aggregate_bucket_balanced_runtime_series(
    results: list[plotter.InstanceResult],
    baselines: dict[tuple[str, str], float],
) -> dict[plotter.MethodKey, list[float]]:
    if not results:
        return {}

    min_cluster_count = min(result.cluster_count for result in results)
    max_cluster_count = max(result.cluster_count for result in results)
    # Store gaps by method, runtime, dataset, and cluster-count bucket.
    gaps_by_method: dict[
        plotter.MethodKey,
        dict[float, dict[str, dict[int, list[float]]]],
    ] = defaultdict(lambda: defaultdict(lambda: defaultdict(lambda: defaultdict(list))))

    for result in results:
        # Every result keeps the same bucket across all runtime snapshots.
        bucket = cluster_bucket_index(
            result.cluster_count,
            min_cluster_count,
            max_cluster_count,
        )
        for exponent in plotter.RUNTIME_PLOT_EXPONENTS:
            # Do not evaluate a method before its first meaningful runtime point.
            if not plotter.method_is_active_at_runtime_point(result.method, exponent):
                continue
            gap = plotter.median_gap_at_budget(result, exponent, baselines)
            if gap is not None:
                gaps_by_method[result.method][exponent][result.dataset][bucket].append(gap)

    return {
        method: [
            cluster_bucket_balanced_mean(exponent_gaps.get(exponent, {}))
            for exponent in plotter.RUNTIME_PLOT_EXPONENTS
        ]
        for method, exponent_gaps in gaps_by_method.items()
    }


def render_addplots(series: dict[plotter.MethodKey, list[float]]) -> list[str]:
    lines: list[str] = []
    # Stable method ordering makes the generated TeX reproducible.
    for method in sorted(series, key=plotter.method_sort_key):
        lines.append(
            f"\\addplot[color={color_name(method)}, mark=none, thick, solid] "
            f"coordinates {{{coordinates(series[method])}}};"
        )
    return lines


def legend_methods(methods: list[plotter.MethodKey]) -> list[plotter.MethodKey]:
    # Omit configured entries for methods absent from the loaded results.
    method_by_id = {method.name: method for method in methods}
    return [method_by_id[name] for name in LEGEND_METHOD_NAMES if name in method_by_id]


def render_legend_entries(methods: list[plotter.MethodKey]) -> list[str]:
    lines: list[str] = []
    for method in legend_methods(methods):
        lines.append(f"\\addlegendimage{{color={color_name(method)}, mark=none, thick, solid}}")
        lines.append(f"\\addlegendentry{{{latex_escape(method.label)}}}")
    return lines


def axis_ticks(*, show_labels: bool = True) -> list[str]:
    # Major ticks use readable budget labels while curves retain all runtime points.
    ticks = ",".join(
        format_number(plotter.runtime_axis_position(exponent))
        for exponent in plotter.RUNTIME_MAJOR_EXPONENTS
    )
    lines = [f"    xtick={{{ticks}}},"]
    if show_labels:
        labels = ",".join(
            plotter.runtime_label(exponent)
            for exponent in plotter.RUNTIME_MAJOR_EXPONENTS
        )
        lines.append(f"    xticklabels={{{labels}}},")
    else:
        lines.append("    xticklabel=\\empty,")
    return lines


def render_top_axis(
    series: dict[plotter.MethodKey, list[float]],
    ymax: float,
    methods: list[plotter.MethodKey],
) -> list[str]:
    xmin, xmax = runtime_axis_bounds()
    # The combined panel also owns the shared x-axis label and legend.
    return [
        "\\resizebox{\\linewidth}{!}{%",
        "\\begin{tikzpicture}",
        "\\begin{axis}[",
        "    width=\\linewidth,",
        "    height=0.43\\linewidth,",
        f"    xmin={format_number(xmin)}, xmax={format_number(xmax)},",
        "    ymin=0,",
        f"    ymax={format_number(ymax)},",
        *axis_ticks(),
        "    xlabel={Vertex insertion budget},",
        "    title={GTSP + MOM + BAF},",
        "    grid=major,",
        "    legend columns=2,",
        "    legend style={at={(0.5,-0.24)}, anchor=north, draw=none, font=\\footnotesize},",
        "]",
        *render_addplots(series),
        *render_legend_entries(methods),
        "\\end{axis}",
        "\\end{tikzpicture}",
        "}%",
    ]


def render_small_axis(
    dataset: str,
    series: dict[plotter.MethodKey, list[float]],
    ymax: float,
    *,
    show_ytick_labels: bool,
) -> list[str]:
    xmin, xmax = runtime_axis_bounds()
    axis_options = [
        "    width=\\linewidth,",
        "    height=0.92\\linewidth,",
        f"    xmin={format_number(xmin)}, xmax={format_number(xmax)},",
        "    ymin=0,",
        f"    ymax={format_number(ymax)},",
        *axis_ticks(show_labels=False),
        f"    title={{{dataset.upper()}}},",
        "    grid=major,",
        "    tick label style={font=\\scriptsize},",
        "    title style={font=\\small},",
    ]
    # Hidden labels preserve aligned plot widths across adjacent small panels.
    if not show_ytick_labels:
        axis_options.append("    yticklabel style={text opacity=0},")

    return [
        "\\begin{minipage}{0.33\\linewidth}",
        "\\centering",
        "\\resizebox{\\linewidth}{!}{%",
        "\\begin{tikzpicture}",
        "\\begin{axis}[",
        *axis_options,
        "]",
        *render_addplots(series),
        "\\end{axis}",
        "\\end{tikzpicture}",
        "}%",
        "\\end{minipage}%",
    ]


def render_tex(
    combined_series: dict[plotter.MethodKey, list[float]],
    per_dataset_series: dict[str, dict[plotter.MethodKey, list[float]]],
) -> str:
    methods = sorted(combined_series, key=plotter.method_sort_key)
    large_ymax = LARGE_Y_AXIS_MAX
    # Define the complete configured palette even if a method has no plotted series.
    color_methods = sorted(
        (plotter.MethodKey(name) for name in plotter.METHOD_COLORS),
        key=plotter.method_sort_key,
    )
    color_lines = [
        f"\\definecolor{{{color_name(method)}}}{{HTML}}{{{method.color.removeprefix('#')}}}"
        for method in color_methods
    ]

    lines = [
        "% Generated by scripts/generate_gap_w_time.py.",
        "% Requires \\usepackage{pgfplots} and \\usepackage{graphicx}.",
        "% Gaps are computed relative to the official best-known solution.",
        "% Each axis first averages ten equal-width cluster-count buckets so non-empty buckets have equal weight.",
        "% The large axis then averages library-level means so GTSP, MOM, and BAF have equal weight.",
        "% The small axes show the same bucket-balanced statistic for each library separately.",
        *color_lines,
        "",
        "\\begin{figure}[htbp]",
        "\\centering",
        "\\noindent",
    ]

    # Render the three dataset-specific panels in one upper row.
    for index, dataset in enumerate(DATASETS):
        lines.extend(
            render_small_axis(
                dataset,
                per_dataset_series[dataset],
                SMALL_Y_AXIS_MAX_BY_DATASET[dataset],
                show_ytick_labels=True,
            )
        )
        if index < len(DATASETS) - 1:
            lines.append("\\hfill%")

    # The lower panel combines all datasets with equal library weight.
    lines.extend(
        [
            "\\par\\vspace{0.8em}",
            "\\noindent",
            "\\makebox[\\linewidth][l]{%",
            "    \\hspace{-2.4em}%",
            "    \\raisebox{-0.5\\height}[0pt][0pt]{%",
            "        \\rotatebox{90}{\\small \\shortstack{Dataset-balanced mean median gap\\\\to official best-known (\\%)}}}}%",
            "\\par\\vspace{0.4em}",
            *render_top_axis(combined_series, large_ymax, methods),
            "\\vspace{0.6em}",
            "\\caption{Mean median solution gap to the official best-known solution by vertex-insertion budget. "
            "Each curve is balanced over ten equal-width cluster-count buckets. "
            "The three upper panels show each library separately; "
            "the lower panel combines GTSP, MOM, and BAF with equal library weight.}",
            "\\label{fig:gap-w-time}",
            "\\end{figure}",
            "",
        ]
    )
    return "\n".join(lines)


def parse_args() -> argparse.Namespace:
    # Resolve defaults relative to the repository rather than the working directory.
    default_data_root = Path(__file__).resolve().parents[1] / "data"
    default_output = Path(__file__).resolve().parent / "generated" / OUTPUT_FILENAME

    parser = argparse.ArgumentParser(
        description="Generate a PGFPlots TeX figure for gap by vertex-insertion budget."
    )
    parser.add_argument(
        "--data-root",
        type=Path,
        default=default_data_root,
        help="Root directory containing gtsp_lib, mom_lib, and baf_lib.",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=default_output,
        help=f"Output TeX file. Defaults to scripts/generated/{OUTPUT_FILENAME}.",
    )
    parser.add_argument(
        "--results-dir-name",
        default=plotter.RESULTS_DIR_NAME,
        help=(
            "Experiment result directory name inside each dataset folder. "
            f"Defaults to {plotter.RESULTS_DIR_NAME}."
        ),
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    data_root = args.data_root.resolve()

    all_results: list[plotter.InstanceResult] = []
    per_dataset_results: dict[str, list[plotter.InstanceResult]] = {}
    skipped: list[tuple[Path, str]] = []

    # Retain separate and combined collections for the two panel levels.
    for dataset in DATASETS:
        results, dataset_skipped = plotter.load_dataset(
            data_root,
            dataset,
            args.results_dir_name,
        )
        if not results:
            raise SystemExit(f"No experiment result files could be loaded for {dataset}.")
        per_dataset_results[dataset] = results
        all_results.extend(results)
        skipped.extend(dataset_skipped)

    if skipped:
        print(f"Skipped or missing inputs: {len(skipped)}", file=sys.stderr)
        for path, reason in skipped[:20]:
            print(f"  {path}: {reason}", file=sys.stderr)
        if len(skipped) > 20:
            print(f"  ... {len(skipped) - 20} more", file=sys.stderr)

    if not all_results:
        raise SystemExit("No experiment result files could be loaded.")

    baselines = plotter.compute_official_baselines(all_results)
    if not baselines:
        raise SystemExit("No positive official best-known baseline values could be loaded.")

    # Apply the same bucket-balanced aggregation to combined and per-dataset results.
    combined_series = aggregate_bucket_balanced_runtime_series(all_results, baselines)
    per_dataset_series = {
        dataset: aggregate_bucket_balanced_runtime_series(results, baselines)
        for dataset, results in per_dataset_results.items()
    }

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        render_tex(combined_series, per_dataset_series),
        encoding="utf-8",
    )

    print(f"Loaded result files: {len(all_results)}")
    print(f"Instances with official best-known baselines: {len(baselines)}")
    print(f"Wrote: {args.output.resolve()}")


if __name__ == "__main__":
    main()
