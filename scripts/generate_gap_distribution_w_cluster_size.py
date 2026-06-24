#!/usr/bin/env python3

from __future__ import annotations

import argparse
import math
import sys
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

import plot_insert_vertex_limit_results as plotter


DATASETS = ("gtsp", "mom", "baf")
OUTPUT_FILENAME = "gap_distribution_w_cluster_size.tex"
SNAPSHOT_EXPONENT = 2.5
SMOOTHING_RADIUS = 3
# Rows separate uniform and weighted removal; columns separate insertion variants.
GRID_METHOD_NAMES = (
    (
        "UNIFORM_SINGLE_REINSERT",
        "UNIFORM_ALL_REINSERT",
        "UNIFORM_ALL_NO_REINSERT",
    ),
    (
        "WEIGHTED_SINGLE_REINSERT",
        "WEIGHTED_ALL_REINSERT",
        "WEIGHTED_ALL_NO_REINSERT",
    ),
)
LEGEND_METHOD_NAMES = (
    "UNIFORM_SINGLE_REINSERT",
    "WEIGHTED_SINGLE_REINSERT",
    "UNIFORM_ALL_REINSERT",
    "WEIGHTED_ALL_REINSERT",
    "UNIFORM_ALL_NO_REINSERT",
    "WEIGHTED_ALL_NO_REINSERT",
)


# Each point contains the five statistics drawn for one cluster count.
@dataclass(frozen=True)
class DistributionPoint:
    cluster_count: int
    whisker_min: float
    q25: float
    q50: float
    q75: float
    whisker_max: float


def format_number(value: float) -> str:
    if math.isfinite(value) and float(value).is_integer():
        return str(int(value))
    return f"{value:.6f}".rstrip("0").rstrip(".")


def color_name(method: plotter.Method) -> str:
    return f"gapdistwclustersize{method.name.lower().replace('_', '')}"


def html_color(method: plotter.Method) -> str:
    return method.color.lstrip("#")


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


def coordinates(points: list[tuple[int, float]]) -> str:
    return " ".join(
        f"({format_number(float(x))},{format_number(y)})" for x, y in points
    )


def band_coordinates(points: list[DistributionPoint]) -> str:
    # Traverse the upper edge forward and the lower edge backward to form a polygon.
    upper = [(point.cluster_count, point.q75) for point in points]
    lower = [(point.cluster_count, point.q25) for point in reversed(points)]
    return coordinates(upper + lower)


def median_coordinates(points: list[DistributionPoint]) -> str:
    return coordinates([(point.cluster_count, point.q50) for point in points])


def whisker_min_coordinates(points: list[DistributionPoint]) -> str:
    return coordinates([(point.cluster_count, point.whisker_min) for point in points])


def whisker_max_coordinates(points: list[DistributionPoint]) -> str:
    return coordinates([(point.cluster_count, point.whisker_max) for point in points])


def boxplot_whiskers(values: list[float]) -> tuple[float, float]:
    if not values:
        return math.nan, math.nan

    q1 = plotter.percentile(values, 0.25)
    q3 = plotter.percentile(values, 0.75)
    iqr = q3 - q1
    # Use the conventional 1.5-IQR limits and return the extreme retained values.
    lower_bound = q1 - 1.5 * iqr
    upper_bound = q3 + 1.5 * iqr
    inliers = [
        value
        for value in values
        if lower_bound <= value <= upper_bound
    ]
    if not inliers:
        return math.nan, math.nan
    return min(inliers), max(inliers)


def dataset_balanced_boxplot_whiskers(
    values_by_dataset: dict[str, list[float]],
) -> tuple[float, float]:
    dataset_lows: list[float] = []
    dataset_highs: list[float] = []

    # Compute whiskers per dataset before averaging so large libraries do not dominate.
    for values in values_by_dataset.values():
        if not values:
            continue
        low, high = boxplot_whiskers(values)
        if math.isfinite(low) and math.isfinite(high):
            dataset_lows.append(low)
            dataset_highs.append(high)

    return plotter.mean(dataset_lows), plotter.mean(dataset_highs)


def smooth_points(points: list[DistributionPoint]) -> list[DistributionPoint]:
    if not points:
        return []

    smoothed: list[DistributionPoint] = []
    for index, point in enumerate(points):
        # Boundary windows use only the neighboring points that are available.
        start = max(0, index - SMOOTHING_RADIUS)
        end = min(len(points), index + SMOOTHING_RADIUS + 1)
        window = points[start:end]
        smoothed.append(
            DistributionPoint(
                cluster_count=point.cluster_count,
                whisker_min=plotter.mean(p.whisker_min for p in window),
                q25=plotter.mean(p.q25 for p in window),
                q50=plotter.mean(p.q50 for p in window),
                q75=plotter.mean(p.q75 for p in window),
                whisker_max=plotter.mean(p.whisker_max for p in window),
            )
        )
    return smoothed


def smooth_distributions(
    distributions: dict[plotter.Method, list[DistributionPoint]],
) -> dict[plotter.Method, list[DistributionPoint]]:
    return {
        method: smooth_points(points)
        for method, points in distributions.items()
    }


def aggregate_cluster_distributions(
    results: list[plotter.ResultRecord],
    baselines: dict[plotter.InstanceKey, float],
    exponent: float,
) -> dict[plotter.Method, list[DistributionPoint]]:
    # Group every run gap by method, cluster count, and source dataset.
    grouped: dict[
        plotter.Method,
        dict[int, dict[str, list[float]]],
    ] = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))

    for result in results:
        # A method contributes only if it has reached the selected runtime snapshot.
        if not plotter.method_is_active_at_runtime_point(result.method, exponent):
            continue
        gaps = plotter.run_gaps_at_budget(result, exponent, baselines)
        if not gaps:
            continue
        grouped[result.method][result.cluster_count][result.dataset].extend(gaps)

    distributions: dict[plotter.Method, list[DistributionPoint]] = {}
    for method, cluster_map in grouped.items():
        points: list[DistributionPoint] = []
        for cluster_count in sorted(cluster_map):
            dataset_values = cluster_map[cluster_count]
            # Dataset-balanced percentiles give GTSP, MOM, and BAF equal influence.
            whisker_min, whisker_max = dataset_balanced_boxplot_whiskers(dataset_values)
            points.append(
                DistributionPoint(
                    cluster_count=cluster_count,
                    whisker_min=whisker_min,
                    q25=plotter.dataset_balanced_percentile(dataset_values, 0.25),
                    q50=plotter.dataset_balanced_percentile(dataset_values, 0.50),
                    q75=plotter.dataset_balanced_percentile(dataset_values, 0.75),
                    whisker_max=whisker_max,
                )
            )
        distributions[method] = points

    return distributions


def grid_methods(
    distributions: dict[plotter.Method, list[DistributionPoint]],
) -> list[plotter.Method]:
    # Preserve the configured panel order while omitting unavailable methods.
    method_by_name = {method.name: method for method in distributions}
    return [
        method_by_name[method_name]
        for row in GRID_METHOD_NAMES
        for method_name in row
        if method_name in method_by_name
    ]


def axis_bounds(
    distributions: dict[plotter.Method, list[DistributionPoint]],
) -> tuple[int, int]:
    # All panels share the complete cluster-count range for direct comparison.
    cluster_counts = [
        point.cluster_count
        for method in grid_methods(distributions)
        for point in distributions.get(method, [])
    ]
    if not cluster_counts:
        return 0, 1
    return min(cluster_counts), max(cluster_counts)


def y_axis_max(points: list[DistributionPoint], pad_ratio: float = 0.08) -> float:
    # Include whiskers as well as quartiles when deriving an automatic upper bound.
    values = [
        value
        for point in points
        for value in (
            point.whisker_min,
            point.q25,
            point.q50,
            point.q75,
            point.whisker_max,
        )
        if math.isfinite(value)
    ]
    if not values:
        return 1.0
    maximum = max(values)
    if maximum <= 0:
        return 1.0
    return maximum * (1 + pad_ratio)


def y_ticks(ymax: float) -> str:
    # Select simple tick intervals that remain readable across different gap ranges.
    if ymax <= 4.5:
        step = 1
    elif ymax <= 10:
        step = 2
    elif ymax <= 25:
        step = 5
    elif ymax <= 50:
        step = 10
    else:
        step = 20

    tick_count = max(1, int(math.floor(ymax / step)))
    return ",".join(str(step * index) for index in range(tick_count + 1))


def render_method_plot(method: plotter.Method, points: list[DistributionPoint]) -> list[str]:
    color = color_name(method)
    # Only the median plot receives a legend entry; the other layers form its band.
    return [
        f"\\addplot[color={color}, fill={color}, fill opacity=0.40, draw=none, forget plot] "
        f"coordinates {{{band_coordinates(points)}}} \\closedcycle;",
        f"\\addplot[color={color}, mark=none, semithick, dashed, forget plot] "
        f"coordinates {{{whisker_min_coordinates(points)}}};",
        f"\\addplot[color={color}, mark=none, semithick, dashed, forget plot] "
        f"coordinates {{{whisker_max_coordinates(points)}}};",
        f"\\addplot[color={color}, mark=none, thick, solid] "
        f"coordinates {{{median_coordinates(points)}}};",
    ]


def render_axis(
    method: plotter.Method,
    points: list[DistributionPoint],
    xmin: int,
    xmax: int,
    ymax: float,
    *,
    show_x_tick_labels: bool,
    x_label: str | None,
    reserve_x_label: bool,
) -> list[str]:
    options = [
        "    width=\\linewidth,",
        "    height=0.92\\linewidth,",
        f"    xmin={format_number(float(xmin))}, xmax={format_number(float(xmax))},",
        "    ymin=-0.25,",
        f"    ymax={format_number(ymax)},",
        f"    ytick={{{y_ticks(ymax)}}},",
        "    grid=major,",
        "    tick label style={font=\\scriptsize},",
    ]
    # Suppress repeated labels while reserving equal vertical space in the bottom row.
    if not show_x_tick_labels:
        options.append("    xticklabel=\\empty,")
    if x_label is not None:
        options.append(f"    xlabel={{{latex_escape(x_label)}}},")
    elif reserve_x_label:
        options.append("    xlabel={\\strut},")

    lines = [
        "\\begin{minipage}{0.33\\linewidth}",
        "\\centering",
        "\\resizebox{\\linewidth}{!}{%",
        "\\begin{tikzpicture}",
        "\\begin{axis}[",
        *options,
        "]",
        *render_method_plot(method, points),
        "\\end{axis}",
        "\\end{tikzpicture}",
        "}%",
        "\\end{minipage}%",
    ]
    return lines


def render_legend(methods: list[plotter.Method]) -> list[str]:
    # A hidden zero-sized axis provides a standalone legend below the panel grid.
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
        "    legend columns=2,",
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


def render_tex(distributions: dict[plotter.Method, list[DistributionPoint]]) -> str:
    method_by_name = {method.name: method for method in distributions}
    xmin, xmax = axis_bounds(distributions)
    snapshot_label = plotter.runtime_label(SNAPSHOT_EXPONENT)

    # Define each method color once so all plot layers use an identical color.
    color_lines = [
        f"\\definecolor{{{color_name(method)}}}{{HTML}}{{{html_color(method)}}}"
        for method in sorted(grid_methods(distributions), key=plotter.method_sort_key)
    ]

    lines = [
        "% Generated by scripts/generate_gap_distribution_w_cluster_size.py.",
        "% Requires \\usepackage{pgfplots} and \\usepackage{graphicx}.",
        "% Gaps are computed relative to the official best-known solution.",
        f"% The figure shows run-gap quartiles at the {snapshot_label} vertex-insertion budget.",
        "% The percentiles and boxplot whiskers are computed per library and then averaged so GTSP, MOM, and BAF have equal weight.",
        "% The whisker, quartile, and median curves use a centered seven-point rolling mean.",
        "% The single no-reinsert methods are omitted.",
        *color_lines,
        "",
        "\\begin{figure}[htbp]",
        "\\centering",
        "{\\small GTSP + MOM + BAF}\\par\\vspace{0.4em}",
        "\\noindent",
    ]

    for row_index, row in enumerate(GRID_METHOD_NAMES):
        for column_index, method_name in enumerate(row):
            method = method_by_name.get(method_name)
            if method is None:
                continue

            points = distributions[method]
            x_label = (
                "Number of clusters"
                if row_index == len(GRID_METHOD_NAMES) - 1 and column_index == 1
                else None
            )
            # Related insertion variants share a fixed scale; the first column is adaptive.
            ymax = 6.25 if column_index in (1, 2) else y_axis_max(points)
            lines.extend(
                render_axis(
                    method,
                    points,
                    xmin,
                    xmax,
                    ymax,
                    show_x_tick_labels=row_index == len(GRID_METHOD_NAMES) - 1,
                    x_label=x_label,
                    reserve_x_label=(
                        row_index == len(GRID_METHOD_NAMES) - 1
                        and column_index != 1
                    ),
                )
            )
            if column_index < len(row) - 1:
                lines.append("\\hfill%")

        if row_index == 0:
            # Place one rotated y-axis title between the two rows of panels.
            lines.extend(
                [
                    "\\par\\vspace{0.8em}",
                    "\\noindent",
                    "\\makebox[\\linewidth][l]{%",
                    "    \\hspace{-2.4em}%",
                    "    \\raisebox{-0.5\\height}[0pt][0pt]{%",
                    "        \\rotatebox{90}{\\small Run gap to official best-known (\\%)}}}%",
                    "\\par\\vspace{0.4em}",
                    "\\noindent",
                ]
            )

    lines.extend(
        [
            *render_legend(
                [
                    method_by_name[method_name]
                    for method_name in LEGEND_METHOD_NAMES
                    if method_name in method_by_name
                ]
            ),
            "\\vspace{0.6em}",
            (
                "\\caption{Dataset-balanced run-gap median by number of clusters at the "
                f"{snapshot_label} vertex-insertion budget, relative to the official best-known solution. The shaded band shows the "
                "25th--75th percentile interval of run gaps. The dashed curves show the "
                "boxplot whisker range after removing values outside the interval "
                "$[Q_1-1.5\\mathrm{IQR}, Q_3+1.5\\mathrm{IQR}]$. Each whisker, quartile, "
                "and median curve is replaced by a centered seven-point rolling mean; boundary "
                "points use the available neighboring points. The single no-reinsert variant is omitted.}"
            ),
            "\\label{fig:gap-distribution-w-cluster-size}",
            "\\end{figure}",
            "",
        ]
    )

    return "\n".join(lines)


def parse_args() -> argparse.Namespace:
    # Repository-relative defaults work independently of the current directory.
    script_dir = Path(__file__).resolve().parent
    default_data_root = script_dir.parent / "data"
    default_output = script_dir / "generated" / OUTPUT_FILENAME

    parser = argparse.ArgumentParser(
        description=(
            "Generate a pgfplots figure of run-gap quartile bands by cluster count "
            "at the n s k^2.5 insertion budget."
        )
    )
    parser.add_argument(
        "--data-root",
        type=Path,
        default=default_data_root,
        help=f"Directory containing dataset subfolders (default: {default_data_root})",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=default_output,
        help=f"Output .tex path (default: {default_output})",
    )
    parser.add_argument(
        "--results-dir-name",
        default=plotter.RESULTS_DIR_NAME,
        help=f"Results directory name inside each dataset folder (default: {plotter.RESULTS_DIR_NAME})",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    data_root = args.data_root.expanduser().resolve()

    all_results: list[plotter.ResultRecord] = []
    # Load every library before computing baselines shared by all plot panels.
    for dataset in DATASETS:
        results, skipped = plotter.load_dataset(data_root, dataset, args.results_dir_name)
        all_results.extend(results)
        for path, reason in skipped[:20]:
            print(f"Skipped {path}: {reason}", file=sys.stderr)
        if len(skipped) > 20:
            print(
                f"Skipped {len(skipped) - 20} additional files for dataset {dataset}.",
                file=sys.stderr,
            )

    baselines = plotter.compute_official_baselines(all_results)
    if not baselines:
        raise SystemExit("No positive official best-known baseline values could be loaded.")

    distributions = aggregate_cluster_distributions(
        all_results, baselines, SNAPSHOT_EXPONENT
    )
    # Smooth only after calculating the dataset-balanced distribution statistics.
    distributions = smooth_distributions(distributions)

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(render_tex(distributions), encoding="utf-8")

    print(f"Loaded result files: {len(all_results)}")
    print(f"Instances with official best-known baselines: {len(baselines)}")
    print(f"Snapshot budget: {plotter.runtime_label(SNAPSHOT_EXPONENT)}")
    print(f"Wrote: {args.output.resolve()}")


if __name__ == "__main__":
    main()
