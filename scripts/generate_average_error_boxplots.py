#!/usr/bin/env python3

from __future__ import annotations

import argparse
import math
import sys
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

from generate_average_error_table_with_limits import (
    COMPUTED_METHODS,
    DATASETS,
    MOM_INCLUDED_INSTANCES,
    RESULTS_DIR_NAME,
    RUNS_TO_AVERAGE,
    SummaryRecord,
    natural_key,
    official_baselines,
    parse_positive_iteration_limit,
    parse_result,
    resolve_dataset_dir,
)


OUTPUT_FILENAME = "average_error_boxplots.tex"
DEFAULT_ITERATION_LIMIT = 5_000
DATASET_ORDER = ("gtsp", "baf", "mom")
DATASET_TITLES = {
    "gtsp": r"GTSP\_LIB --- Average percentage error",
    "mom": r"MOM\_LIB --- Average percentage error",
    "baf": r"BAF\_LIB --- Average percentage error",
}
PUBLISHED_METHODS = ("LNS", "LKH", "MA", "Basic ILS", "Refined ILS")


@dataclass(frozen=True)
class BoxplotStatistics:
    lower_whisker: float
    lower_quartile: float
    median: float
    upper_quartile: float
    upper_whisker: float
    outliers: tuple[float, ...]


# The survey provides Figures 5 and 6 as raster graphics and does not provide
# their underlying per-instance values. These prepared box-plot statistics were
# digitized from the axes of those two figures. Values are in percentage points
# and are therefore approximate. The original method order is preserved.
PUBLISHED_BOXPLOTS: dict[str, dict[str, BoxplotStatistics]] = {
    "gtsp": {
        "LNS": BoxplotStatistics(0.0, 0.0, 0.04, 0.07, 0.11, ()),
        "LKH": BoxplotStatistics(0.0, 0.0, 0.02, 0.04, 0.07, ()),
        "MA": BoxplotStatistics(0.0, 0.0, 0.015, 0.09, 0.14, ()),
        "Basic ILS": BoxplotStatistics(0.0, 0.02, 0.085, 0.14, 0.31, ()),
        "Refined ILS": BoxplotStatistics(0.0, 0.02, 0.04, 0.07, 0.08, (0.25,)),
    },
    "mom": {
        "LNS": BoxplotStatistics(
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            (0.03, 0.05, 0.07, 0.25, 0.35),
        ),
        "LKH": BoxplotStatistics(
            0.02,
            0.12,
            0.40,
            1.33,
            2.77,
            (3.21, 3.29, 3.47, 3.69, 4.84, 5.80),
        ),
        "MA": BoxplotStatistics(0.0, 0.0, 0.0, 0.09, 0.19, ()),
        "Basic ILS": BoxplotStatistics(0.0, 0.0, 0.03, 0.20, 0.49, (0.63,)),
        "Refined ILS": BoxplotStatistics(0.0, 0.0, 0.03, 0.20, 0.49, (0.63,)),
    },
    "baf": {
        "LNS": BoxplotStatistics(0.0, 0.0, 0.0, 0.0, 0.0, (0.10, 1.10, 1.75)),
        "LKH": BoxplotStatistics(
            0.0,
            2.43,
            5.79,
            15.50,
            28.29,
            (43.26, 52.15),
        ),
        "MA": BoxplotStatistics(
            0.0,
            0.0,
            0.04,
            0.42,
            0.97,
            (1.32, 1.62, 3.62),
        ),
        "Basic ILS": BoxplotStatistics(
            0.0,
            0.0,
            0.0,
            0.35,
            0.64,
            (1.43, 2.43),
        ),
        "Refined ILS": BoxplotStatistics(
            0.0,
            0.0,
            0.0,
            0.35,
            0.64,
            (1.43, 2.43),
        ),
    },
}


def percentile(values: list[float], fraction: float) -> float:
    if not values:
        raise ValueError("cannot calculate a percentile from an empty sample")
    if len(values) == 1:
        return values[0]

    ordered = sorted(values)
    position = (len(ordered) - 1) * fraction
    lower_index = math.floor(position)
    upper_index = math.ceil(position)
    if lower_index == upper_index:
        return ordered[lower_index]
    upper_weight = position - lower_index
    return (
        ordered[lower_index] * (1.0 - upper_weight)
        + ordered[upper_index] * upper_weight
    )


def boxplot_statistics(values: list[float]) -> BoxplotStatistics:
    if not values:
        raise ValueError("cannot calculate box-plot statistics from an empty sample")

    lower_quartile = percentile(values, 0.25)
    median = percentile(values, 0.50)
    upper_quartile = percentile(values, 0.75)
    interquartile_range = upper_quartile - lower_quartile
    lower_fence = lower_quartile - 1.5 * interquartile_range
    upper_fence = upper_quartile + 1.5 * interquartile_range
    inliers = [value for value in values if lower_fence <= value <= upper_fence]
    outliers = tuple(
        sorted(value for value in values if value < lower_fence or value > upper_fence)
    )
    return BoxplotStatistics(
        lower_whisker=min(inliers),
        lower_quartile=lower_quartile,
        median=median,
        upper_quartile=upper_quartile,
        upper_whisker=max(inliers),
        outliers=outliers,
    )


def collect_records(
    data_root: Path,
    results_dir_name: str,
    iteration_limit: int,
) -> tuple[list[SummaryRecord], list[tuple[Path, str]]]:
    records: list[SummaryRecord] = []
    skipped: list[tuple[Path, str]] = []

    for dataset_label, dataset_key, candidates in DATASETS:
        dataset_directory = resolve_dataset_dir(data_root, candidates)
        if dataset_directory is None:
            skipped.append((data_root / candidates[0], "dataset directory not found"))
            continue

        results_directory = dataset_directory / results_dir_name
        if not results_directory.is_dir():
            skipped.append((results_directory, "results directory not found"))
            continue

        for _method_label, method_name in COMPUTED_METHODS:
            method_directory = results_directory / method_name
            if not method_directory.is_dir():
                skipped.append((method_directory, "method directory not found"))
                continue

            result_files = sorted(
                method_directory.glob("*.txt"),
                key=lambda path: natural_key(path.name),
            )
            for result_file in result_files:
                if (
                    dataset_key == "mom"
                    and result_file.stem not in MOM_INCLUDED_INSTANCES
                ):
                    continue

                mean_solution, official_best = parse_result(
                    result_file,
                    iteration_limit,
                )
                if mean_solution is None:
                    skipped.append(
                        (
                            result_file,
                            f"missing {RUNS_TO_AVERAGE} complete positive run results",
                        )
                    )
                    continue
                records.append(
                    SummaryRecord(
                        dataset_label=dataset_label,
                        dataset_key=dataset_key,
                        instance_name=result_file.stem,
                        method_name=method_name,
                        mean_solution=mean_solution,
                        official_best=official_best,
                    )
                )

    return records, skipped


def errors_by_dataset_and_method(
    records: list[SummaryRecord],
) -> dict[tuple[str, str], list[float]]:
    baselines = official_baselines(records)
    errors: dict[tuple[str, str], list[float]] = defaultdict(list)

    for record in records:
        baseline = baselines.get(record.instance_key)
        if baseline is None or baseline <= 0:
            continue
        error = 100.0 * ((record.mean_solution - baseline) / baseline)
        errors[(record.dataset_key, record.method_name)].append(error)

    return dict(errors)


def format_number(value: float) -> str:
    if abs(value) < 5e-13:
        return "0"
    return f"{value:.8f}".rstrip("0").rstrip(".")


def format_latex_integer(value: int) -> str:
    return f"{value:,}".replace(",", r"{,}")


def nice_axis_maximum(values: list[float]) -> float:
    maximum = max(values, default=1.0)
    if maximum <= 0:
        return 1.0
    approximate_step = maximum / 5.0
    magnitude = 10.0 ** math.floor(math.log10(approximate_step))
    normalized_step = approximate_step / magnitude
    if normalized_step <= 1.0:
        step = magnitude
    elif normalized_step <= 2.0:
        step = 2.0 * magnitude
    elif normalized_step <= 5.0:
        step = 5.0 * magnitude
    else:
        step = 10.0 * magnitude
    return max(step, math.ceil(maximum / step) * step)


def render_boxplot(
    position: int,
    statistics_: BoxplotStatistics,
    proposed: bool,
) -> list[str]:
    box_left = position - 0.24
    box_right = position + 0.24
    cap_left = position - 0.13
    cap_right = position + 0.13
    number = format_number
    box_fill = (
        "averageerrorboxproposed" if proposed else "averageerrorboxpublished"
    )
    lines = [
        (
            r"\draw[averageerrorboxwhisker, dashed] "
            f"(axis cs:{position},{number(statistics_.lower_whisker)}) -- "
            f"(axis cs:{position},{number(statistics_.lower_quartile)});"
        ),
        (
            r"\draw[averageerrorboxwhisker, dashed] "
            f"(axis cs:{position},{number(statistics_.upper_quartile)}) -- "
            f"(axis cs:{position},{number(statistics_.upper_whisker)});"
        ),
        (
            r"\draw[averageerrorboxwhisker] "
            f"(axis cs:{number(cap_left)},{number(statistics_.lower_whisker)}) -- "
            f"(axis cs:{number(cap_right)},{number(statistics_.lower_whisker)});"
        ),
        (
            r"\draw[averageerrorboxwhisker] "
            f"(axis cs:{number(cap_left)},{number(statistics_.upper_whisker)}) -- "
            f"(axis cs:{number(cap_right)},{number(statistics_.upper_whisker)});"
        ),
        (
            rf"\draw[averageerrorboxoutline, {box_fill}] "
            f"(axis cs:{number(box_left)},{number(statistics_.lower_quartile)}) "
            f"rectangle (axis cs:{number(box_right)},{number(statistics_.upper_quartile)});"
        ),
        (
            r"\draw[averageerrorboxmedian] "
            f"(axis cs:{number(box_left)},{number(statistics_.median)}) -- "
            f"(axis cs:{number(box_right)},{number(statistics_.median)});"
        ),
    ]
    if statistics_.outliers:
        coordinates = " ".join(
            f"({position},{number(value)})" for value in statistics_.outliers
        )
        lines.append(
            r"\addplot[only marks, mark=+, mark size=1.6pt, "
            r"averageerrorboxoutlier, forget plot] coordinates {"
            f"{coordinates}"
            r"};"
        )
    return lines


def render_axis(
    dataset_key: str,
    errors: dict[tuple[str, str], list[float]],
) -> list[str]:
    method_statistics: list[tuple[str, BoxplotStatistics, bool]] = [
        (method_label, PUBLISHED_BOXPLOTS[dataset_key][method_label], False)
        for method_label in PUBLISHED_METHODS
    ]
    all_values: list[float] = []
    for _method_label, statistics_, _proposed in method_statistics:
        all_values.extend(
            (
                statistics_.lower_whisker,
                statistics_.upper_whisker,
                *statistics_.outliers,
            )
        )
    for method_label, method_name in COMPUTED_METHODS:
        values = errors.get((dataset_key, method_name), [])
        if not values:
            raise ValueError(f"no errors available for {dataset_key}/{method_name}")
        method_statistics.append((method_label, boxplot_statistics(values), True))
        all_values.extend(values)

    labels = ",".join(
        label for label, _statistics, _proposed in method_statistics
    )
    axis_maximum = nice_axis_maximum(all_values)
    lines = [
        r"\begin{tikzpicture}",
        r"\begin{axis}[",
        r"    width=0.92\linewidth,",
        r"    height=0.22\textheight,",
        r"    scale only axis,",
        r"    xmin=0.45, xmax=8.55,",
        r"    ymin=0,",
        f"    ymax={format_number(axis_maximum)},",
        r"    xtick={1,2,3,4,5,6,7,8},",
        f"    xticklabels={{{labels}}},",
        r"    ylabel={Average percentage error (\%)},",
        f"    title={{{DATASET_TITLES[dataset_key]}}},",
        r"    axis line style={averageerrorboxaxis},",
        r"    tick style={averageerrorboxaxis},",
        r"    tick label style={font=\scriptsize},",
        r"    xticklabel style={rotate=17, anchor=north east, yshift=-2pt},",
        r"    label style={font=\scriptsize},",
        r"    title style={font=\small},",
        r"    ymajorgrids=true,",
        r"    grid style={averageerrorboxgrid},",
        r"]",
        (
            r"\draw[averageerrorboxseparator] "
            f"(axis cs:5.5,0) -- "
            f"(axis cs:5.5,{format_number(axis_maximum)});"
        ),
    ]
    for position, (_method_label, statistics_, proposed) in enumerate(
        method_statistics,
        start=1,
    ):
        lines.extend(render_boxplot(position, statistics_, proposed))
    lines.extend([r"\end{axis}", r"\end{tikzpicture}"])
    return lines


def render_tex(
    errors: dict[tuple[str, str], list[float]],
    iteration_limit: int,
) -> str:
    method_labels = [
        *PUBLISHED_METHODS,
        *(label for label, _method_name in COMPUTED_METHODS),
    ]
    method_names = f"{', '.join(method_labels[:-1])}, and {method_labels[-1]}"
    formatted_iteration_limit = format_latex_integer(iteration_limit)
    lines = [
        "% Generated by scripts/generate_average_error_boxplots.py.",
        "% Requires \\usepackage{pgfplots}.",
        f"% Each proposed-method observation uses the mean solution from the first {RUNS_TO_AVERAGE} runs.",
        f"% Each run stops after {iteration_limit} consecutive iterations without improvement.",
        "% The whiskers are the most extreme observations within 1.5 IQR of the box.",
        "% The five published methods were digitized from Figures 5 and 6 of Pop et al. (2024).",
        r"\definecolor{averageerrorboxblue}{HTML}{4D5DFF}",
        r"\definecolor{averageerrorboxred}{HTML}{FF5A5A}",
        r"\definecolor{averageerrorboxgray}{HTML}{666666}",
        r"\definecolor{averageerrorboxgridgray}{HTML}{D9D9D9}",
        r"\tikzset{",
        r"    averageerrorboxoutline/.style={draw=averageerrorboxblue, line width=0.55pt},",
        r"    averageerrorboxmedian/.style={draw=averageerrorboxred, line width=0.55pt},",
        r"    averageerrorboxwhisker/.style={draw=averageerrorboxgray, line width=0.45pt},",
        r"    averageerrorboxoutlier/.style={draw=averageerrorboxred, line width=0.45pt},",
        r"    averageerrorboxpublished/.style={fill=white},",
        r"    averageerrorboxproposed/.style={fill=averageerrorboxblue!12},",
        r"    averageerrorboxseparator/.style={draw=averageerrorboxgray, densely dotted, line width=0.4pt},",
        r"    averageerrorboxaxis/.style={draw=averageerrorboxgray, line width=0.4pt},",
        r"    averageerrorboxgrid/.style={draw=averageerrorboxgridgray, line width=0.3pt},",
        r"}",
        "",
        r"\begin{figure}[p]",
        r"\centering",
    ]
    for index, dataset_key in enumerate(DATASET_ORDER):
        if index:
            lines.extend([r"\par\vspace{0.55em}", r"\noindent"])
        lines.extend(render_axis(dataset_key, errors))
    lines.extend(
        [
            (
                r"\caption{Box plots of the instance-level average percentage "
                rf"errors for {method_names} on GTSP\_LIB, MOM\_LIB, and BAF\_LIB. "
                f"For each proposed method and instance, the solution is the mean "
                f"of the first {RUNS_TO_AVERAGE} runs, and each run is stopped after "
                f"{formatted_iteration_limit} consecutive iterations without an improvement. "
                r"The statistics for LNS, LKH, MA, Basic ILS, and Refined ILS "
                r"were digitized from Figures~5 and~6 of~\cite{POP2024819}; "
                r"therefore, they are approximate. For the proposed methods, all "
                r"GTSP\_LIB and BAF\_LIB instances are included, while MOM\_LIB "
                r"uses the same 45 instances as Table~\ref{tab:average-error-comparison}.}"
            ),
            r"\label{fig:average-error-boxplots}",
            r"\end{figure}",
            "",
            "% Numbers of instance-level observations:",
        ]
    )
    for dataset_key in DATASET_ORDER:
        counts = ", ".join(
            f"{method_label}: {len(errors.get((dataset_key, method_name), []))}"
            for method_label, method_name in COMPUTED_METHODS
        )
        lines.append(f"% {dataset_key.upper()}_LIB: {counts}")
    return "\n".join(lines)


def parse_args() -> argparse.Namespace:
    script_directory = Path(__file__).resolve().parent
    default_data_root = script_directory.parent / "data"
    default_output = script_directory / "generated" / OUTPUT_FILENAME
    parser = argparse.ArgumentParser(
        description=(
            "Generate three stacked LaTeX box plots comparing the five survey "
            "methods with USWRf, UAWRf, and UANRf."
        )
    )
    parser.add_argument(
        "--iteration-limit",
        type=parse_positive_iteration_limit,
        default=DEFAULT_ITERATION_LIMIT,
        help=(
            "number of consecutive iterations without improvement before stopping "
            f"(default: {DEFAULT_ITERATION_LIMIT})"
        ),
    )
    parser.add_argument(
        "--data-root",
        type=Path,
        default=default_data_root,
        help=f"Directory containing dataset subfolders (default: {default_data_root})",
    )
    parser.add_argument(
        "--results-dir-name",
        default=RESULTS_DIR_NAME,
        help=(
            "Results directory name inside each dataset folder "
            f"(default: {RESULTS_DIR_NAME})"
        ),
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=default_output,
        help=f"Output .tex path (default: {default_output})",
    )
    parser.add_argument(
        "--skip-limit",
        type=int,
        default=20,
        help="Maximum number of skipped files to print.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    data_root = args.data_root.expanduser().resolve()
    if not data_root.is_dir():
        raise SystemExit(f"Data root not found: {data_root}")

    records, skipped = collect_records(
        data_root,
        args.results_dir_name,
        args.iteration_limit,
    )
    if not records:
        raise SystemExit("No result summaries could be parsed.")
    errors = errors_by_dataset_and_method(records)
    try:
        generated_tex = render_tex(errors, args.iteration_limit)
    except ValueError as exc:
        raise SystemExit(str(exc)) from exc

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(generated_tex, encoding="utf-8")

    print(f"Iteration limit: {args.iteration_limit}")
    print(f"Runs averaged per instance: {RUNS_TO_AVERAGE}")
    for dataset_key in DATASET_ORDER:
        counts = ", ".join(
            f"{method_label}={len(errors.get((dataset_key, method_name), []))}"
            for method_label, method_name in COMPUTED_METHODS
        )
        print(f"{dataset_key.upper()}_LIB instances: {counts}")
    print(f"Wrote: {args.output.resolve()}")

    if skipped:
        print(f"Skipped files/directories: {len(skipped)}", file=sys.stderr)
        for path, reason in skipped[: args.skip_limit]:
            print(f"Skipped {path}: {reason}", file=sys.stderr)
        if len(skipped) > args.skip_limit:
            print(
                f"Skipped {len(skipped) - args.skip_limit} additional entries.",
                file=sys.stderr,
            )


if __name__ == "__main__":
    main()
