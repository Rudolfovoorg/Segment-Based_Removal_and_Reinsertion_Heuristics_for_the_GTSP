#!/usr/bin/env python3

from __future__ import annotations

import argparse
import math
import sys
from collections import defaultdict
from pathlib import Path

import plot_insert_vertex_limit_results as plotter


DATASETS = ("gtsp", "mom", "baf")
OUTPUT_FILENAME = "gap_w_cluster_size.tex"
SNAPSHOT_EXPONENT = 2.5
SMOOTHING_RADIUS = 3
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


def format_number(value: float) -> str:
    if math.isfinite(value) and float(value).is_integer():
        return str(int(value))
    return f"{value:.6f}".rstrip("0").rstrip(".")


def color_name(method: plotter.MethodKey) -> str:
    return f"gapwclustersize{method.name.lower().replace('_', '')}"


def latex_escape(text: str) -> str:
    # Method labels may contain characters with a special meaning in TeX.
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


def axis_bounds(series_by_dataset: dict[str, dict[plotter.MethodKey, list[tuple[int, float]]]]) -> tuple[int, int]:
    # Use one cluster-count range for all panels to keep their x-axes comparable.
    x_values = [
        cluster_count
        for series in series_by_dataset.values()
        for points in series.values()
        for cluster_count, _gap in points
    ]
    if not x_values:
        return 0, 1
    return min(x_values), max(x_values)


def y_axis_max(
    series: dict[plotter.MethodKey, list[tuple[int, float]]],
    pad_ratio: float = 0.08,
) -> float:
    # Derive the scale from all finite curves and leave a small visual margin.
    values = [
        gap
        for points in series.values()
        for _cluster_count, gap in points
        if math.isfinite(gap)
    ]
    if not values:
        return 1.0

    max_value = max(values)
    if max_value <= 0:
        return 1.0
    return max_value * (1.0 + pad_ratio)


def smooth_points(points: list[tuple[int, float]]) -> list[tuple[int, float]]:
    smoothed: list[tuple[int, float]] = []
    for index, (cluster_count, _gap) in enumerate(points):
        # The centered seven-point window shrinks naturally near both boundaries.
        window = points[
            max(0, index - SMOOTHING_RADIUS):
            min(len(points), index + SMOOTHING_RADIUS + 1)
        ]
        smoothed.append(
            (
                cluster_count,
                plotter.mean([gap for _window_cluster_count, gap in window]),
            )
        )
    return smoothed


def smooth_series(
    series: dict[plotter.MethodKey, list[tuple[int, float]]],
) -> dict[plotter.MethodKey, list[tuple[int, float]]]:
    return {
        method: smooth_points(points)
        for method, points in series.items()
    }


def coordinates(points: list[tuple[int, float]]) -> str:
    # Non-finite gaps are omitted because PGFPlots cannot draw valid coordinates for them.
    return " ".join(
        f"({cluster_count},{format_number(gap)})"
        for cluster_count, gap in points
        if math.isfinite(gap)
    )


def render_addplots(series: dict[plotter.MethodKey, list[tuple[int, float]]]) -> list[str]:
    lines: list[str] = []
    # Stable method ordering keeps plot and legend output reproducible.
    for method in sorted(series, key=plotter.method_sort_key):
        lines.append(
            f"\\addplot[color={color_name(method)}, mark=none, thick, solid] "
            f"coordinates {{{coordinates(series[method])}}};"
        )
    return lines


def legend_methods(methods: list[plotter.MethodKey]) -> list[plotter.MethodKey]:
    # Ignore configured legend entries for methods absent from the loaded results.
    method_by_id = {method.name: method for method in methods}
    return [method_by_id[name] for name in LEGEND_METHOD_NAMES if name in method_by_id]


def render_legend_entries(methods: list[plotter.MethodKey]) -> list[str]:
    lines: list[str] = []
    for method in legend_methods(methods):
        lines.append(f"\\addlegendimage{{color={color_name(method)}, mark=none, thick, solid}}")
        lines.append(f"\\addlegendentry{{{latex_escape(method.label)}}}")
    return lines


def aggregate_cluster_count_series(
    results: list[plotter.InstanceResult],
    baselines: dict[tuple[str, str], float],
    exponent: float,
) -> dict[plotter.MethodKey, list[tuple[int, float]]]:
    # Group median gaps by method, cluster count, and library before averaging.
    grouped: dict[plotter.MethodKey, dict[int, dict[str, list[float]]]] = defaultdict(
        lambda: defaultdict(lambda: defaultdict(list))
    )

    for result in results:
        # Exclude methods that have not reached the selected runtime snapshot.
        if not plotter.method_is_active_at_runtime_point(result.method, exponent):
            continue
        gap = plotter.median_gap_at_budget(result, exponent, baselines)
        if gap is None:
            continue
        grouped[result.method][result.cluster_count][result.dataset].append(gap)

    return {
        method: [
            # Average library-level values so libraries with more instances have no extra weight.
            (cluster_count, plotter.dataset_balanced_mean(dataset_values))
            for cluster_count, dataset_values in sorted(cluster_groups.items())
        ]
        for method, cluster_groups in grouped.items()
    }


def render_axis(
    title: str,
    series: dict[plotter.MethodKey, list[tuple[int, float]]],
    xmin: int,
    xmax: int,
    ymax: float,
    *,
    show_x_label: bool,
    include_legend: bool,
    methods: list[plotter.MethodKey],
) -> list[str]:
    # The combined panel is shorter to reserve space for its external legend.
    axis_options = [
        "    width=\\linewidth,",
        "    height=0.43\\linewidth," if include_legend else "    height=0.92\\linewidth,",
        f"    xmin={format_number(xmin)}, xmax={format_number(xmax)},",
        "    ymin=0,",
        f"    ymax={format_number(ymax)},",
        f"    title={{{title}}},",
        "    grid=major,",
        "    tick label style={font=\\scriptsize},",
        "    title style={font=\\small},",
    ]
    if show_x_label:
        axis_options.append("    xlabel={Number of clusters},")
    if include_legend:
        # Place the legend below the plotting area in two columns.
        axis_options.extend(
            [
                "    legend columns=2,",
                "    legend style={at={(0.5,-0.24)}, anchor=north, draw=none, font=\\footnotesize},",
            ]
        )
    legend_lines = render_legend_entries(methods) if include_legend else []

    return [
        "\\resizebox{\\linewidth}{!}{%",
        "\\begin{tikzpicture}",
        "\\begin{axis}[",
        *axis_options,
        "]",
        *render_addplots(series),
        *legend_lines,
        "\\end{axis}",
        "\\end{tikzpicture}",
        "}%",
    ]


def render_small_axis(
    dataset: str,
    series: dict[plotter.MethodKey, list[tuple[int, float]]],
    xmin: int,
    xmax: int,
    ymax: float,
) -> list[str]:
    # Small panels omit repeated labels and use the combined panel's shared legend.
    return [
        "\\begin{minipage}{0.33\\linewidth}",
        "\\centering",
        *render_axis(
            dataset.upper(),
            series,
            xmin,
            xmax,
            ymax,
            show_x_label=False,
            include_legend=False,
            methods=[],
        ),
        "\\end{minipage}%",
    ]


def render_tex(
    combined_series: dict[plotter.MethodKey, list[tuple[int, float]]],
    per_dataset_series: dict[str, dict[plotter.MethodKey, list[tuple[int, float]]]],
) -> str:
    methods = sorted(combined_series, key=plotter.method_sort_key)
    xmin, xmax = axis_bounds({"combined": combined_series, **per_dataset_series})
    # Define the complete configured palette even when some methods have no series.
    color_methods = sorted(
        (plotter.MethodKey(name) for name in plotter.METHOD_COLORS),
        key=plotter.method_sort_key,
    )
    color_lines = [
        f"\\definecolor{{{color_name(method)}}}{{HTML}}{{{method.color.removeprefix('#')}}}"
        for method in color_methods
    ]
    snapshot_label = plotter.runtime_label(SNAPSHOT_EXPONENT)

    lines = [
        "% Generated by scripts/generate_gap_w_cluster_size.py.",
        "% Requires \\usepackage{pgfplots} and \\usepackage{graphicx}.",
        "% Gaps are computed relative to the official best-known solution.",
        f"% The figure shows a snapshot at the {snapshot_label} vertex-insertion budget.",
        "% The large axis averages library-level means so GTSP, MOM, and BAF have equal weight.",
        "% The small axes show the same statistic for each library separately.",
        *color_lines,
        "",
        "\\begin{figure}[htbp]",
        "\\centering",
        "\\noindent",
    ]

    # Render the three library-specific panels in a single upper row.
    for index, dataset in enumerate(DATASETS):
        lines.extend(
            render_small_axis(
                dataset,
                per_dataset_series[dataset],
                xmin,
                xmax,
                y_axis_max(per_dataset_series[dataset]),
            )
        )
        if index < len(DATASETS) - 1:
            lines.append("\\hfill%")

    # The lower panel combines all libraries and carries the labels for the figure.
    lines.extend(
        [
            "\\par\\vspace{0.8em}",
            "\\noindent",
            "\\makebox[\\linewidth][l]{%",
            "    \\hspace{-2.4em}%",
            "    \\raisebox{-0.5\\height}[0pt][0pt]{%",
            "        \\rotatebox{90}{\\small \\shortstack{Dataset-balanced mean median gap\\\\to official best-known (\\%)}}}}%",
            "\\par\\vspace{0.4em}",
            *render_axis(
                "GTSP + MOM + BAF",
                combined_series,
                xmin,
                xmax,
                y_axis_max(combined_series),
                show_x_label=True,
                include_legend=True,
                methods=methods,
            ),
            "\\vspace{0.6em}",
            "\\caption{Smoothed mean median solution gap to the official best-known solution by number of clusters at the "
            f"{snapshot_label} vertex-insertion budget. "
            "Each plotted point is replaced by a centered seven-point rolling mean; "
            "boundary points use the available neighboring points. "
            "The three upper panels show each library separately; "
            "the lower panel combines GTSP, MOM, and BAF with equal library weight.}",
            "\\label{fig:gap-w-cluster-size}",
            "\\end{figure}",
            "",
        ]
    )
    return "\n".join(lines)


def parse_args() -> argparse.Namespace:
    # Resolve defaults relative to the repository instead of the working directory.
    default_data_root = Path(__file__).resolve().parents[1] / "data"
    default_output = Path(__file__).resolve().parent / "generated" / OUTPUT_FILENAME

    parser = argparse.ArgumentParser(
        description=(
            "Generate a PGFPlots TeX figure for gap by cluster count at the "
            f"{plotter.runtime_label(SNAPSHOT_EXPONENT)} insertion budget."
        )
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

    # Load each library separately for the upper panels and retain a combined collection.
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

    combined_series = aggregate_cluster_count_series(
        all_results,
        baselines,
        SNAPSHOT_EXPONENT,
    )
    per_dataset_series = {
        dataset: aggregate_cluster_count_series(results, baselines, SNAPSHOT_EXPONENT)
        for dataset, results in per_dataset_results.items()
    }
    # Smooth after aggregation so each plotted point represents a balanced statistic.
    combined_series = smooth_series(combined_series)
    per_dataset_series = {
        dataset: smooth_series(series)
        for dataset, series in per_dataset_series.items()
    }

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        render_tex(combined_series, per_dataset_series),
        encoding="utf-8",
    )

    print(f"Loaded result files: {len(all_results)}")
    print(f"Instances with official best-known baselines: {len(baselines)}")
    print(f"Snapshot budget: {plotter.runtime_label(SNAPSHOT_EXPONENT)}")
    print(f"Wrote: {args.output.resolve()}")


if __name__ == "__main__":
    main()
