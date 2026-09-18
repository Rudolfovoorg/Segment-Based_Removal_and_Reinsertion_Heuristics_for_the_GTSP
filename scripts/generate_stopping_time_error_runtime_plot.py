#!/usr/bin/env python3

from __future__ import annotations

import argparse
import math
import statistics
from pathlib import Path

from generate_average_error_table_with_limits import (
    COMPUTED_METHODS,
    DATASETS,
    MOM_INCLUDED_INSTANCES,
    RESULTS_DIR_NAME,
    natural_key,
    resolve_dataset_dir,
)
from generate_efficiency_comparison_table import (
    PROCESSOR_TIME_MULTIPLIER,
    ResultFile,
    RunMeasurement,
    measure_run,
    parse_result_file,
)


OUTPUT_FILENAME = "stopping_time_error_runtime.tex"
STOPPING_TIME_LIMITS = tuple(index / 10.0 for index in range(101))
METHOD_COLOURS = {
    "USWRf": ("stoppingtimeuswrf", "1b7f3a"),
    "UAWRf": ("stoppingtimeuawrf", "7b3294"),
    "UANRf": ("stoppingtimeuanrf", "d62728"),
}


ParsedResults = dict[str, dict[str, dict[str, ResultFile]]]


def measure_run_with_time_limit(
    result: ResultFile,
    run_index: int,
    stopping_time_limit: float,
) -> RunMeasurement:
    """Measure a run stopped after a time interval without improvement."""
    return measure_run(
        result.runs[run_index],
        early_stopping_time_limit=stopping_time_limit,
        insert_vertex_limit=result.insert_vertex_limit,
    )


def collect_results(data_root: Path, results_dir_name: str) -> ParsedResults:
    """Parse the result files used by the average-error comparison table."""
    parsed: ParsedResults = {}
    for _dataset_label, dataset_key, candidates in DATASETS:
        dataset_dir = resolve_dataset_dir(data_root, candidates)
        if dataset_dir is None:
            raise ValueError(
                f"dataset directory not found (tried {', '.join(candidates)})"
            )
        results_root = dataset_dir / results_dir_name
        if not results_root.is_dir():
            raise ValueError(f"results directory not found: {results_root}")

        parsed[dataset_key] = {}
        expected_instances: set[str] | None = None
        for method_label, method_name in COMPUTED_METHODS:
            method_dir = results_root / method_name
            if not method_dir.is_dir():
                raise ValueError(f"method directory not found: {method_dir}")

            result_paths = sorted(
                method_dir.glob("*.txt"), key=lambda path: natural_key(path.name)
            )
            if dataset_key == "mom":
                result_paths = [
                    path
                    for path in result_paths
                    if path.stem in MOM_INCLUDED_INSTANCES
                ]
            if not result_paths:
                raise ValueError(f"no result files found: {method_dir}")

            method_results = {
                path.stem: parse_result_file(path) for path in result_paths
            }
            instance_names = set(method_results)
            if expected_instances is None:
                expected_instances = instance_names
            elif instance_names != expected_instances:
                missing = sorted(expected_instances - instance_names, key=natural_key)
                extra = sorted(instance_names - expected_instances, key=natural_key)
                raise ValueError(
                    f"instance mismatch for {dataset_key}/{method_label}; "
                    f"missing={missing}, extra={extra}"
                )
            parsed[dataset_key][method_label] = method_results

        assert expected_instances is not None
        for instance_name in expected_instances:
            official_values = [
                parsed[dataset_key][method_label][instance_name].official_best
                for method_label, _method_name in COMPUTED_METHODS
            ]
            baseline = official_values[0]
            if any(
                not math.isclose(value, baseline, rel_tol=1e-12, abs_tol=1e-12)
                for value in official_values[1:]
            ):
                raise ValueError(
                    f"inconsistent OfficialBest values for "
                    f"{dataset_key}/{instance_name}: {official_values}"
                )
    return parsed


def calculate_curves(
    parsed: ParsedResults,
) -> tuple[dict[str, list[float]], dict[str, list[float]]]:
    """Return equally library-weighted error and per-run time curves."""
    error_curves = {
        method_label: [] for method_label, _method_name in COMPUTED_METHODS
    }
    time_curves = {
        method_label: [] for method_label, _method_name in COMPUTED_METHODS
    }

    for stopping_time_limit in STOPPING_TIME_LIMITS:
        for method_label, _method_name in COMPUTED_METHODS:
            library_errors: list[float] = []
            library_times: list[float] = []
            for _dataset_label, dataset_key, _candidates in DATASETS:
                instance_errors: list[float] = []
                instance_times: list[float] = []
                for instance_name, result in parsed[dataset_key][method_label].items():
                    measurements: list[RunMeasurement] = []
                    for run_index, _run in enumerate(result.runs):
                        try:
                            measurement = measure_run_with_time_limit(
                                result,
                                run_index,
                                stopping_time_limit,
                            )
                        except ValueError as error:
                            raise ValueError(
                                f"{dataset_key}/{method_label}/{instance_name}, "
                                f"run {run_index}, stopping-time limit "
                                f"{stopping_time_limit:g} s: {error}"
                            ) from error
                        measurements.append(measurement)
                    mean_solution = statistics.fmean(
                        measurement.solution for measurement in measurements
                    )
                    instance_errors.append(
                        100.0
                        * (mean_solution - result.official_best)
                        / result.official_best
                    )
                    instance_times.append(
                        statistics.fmean(
                            measurement.adjusted_time_seconds
                            for measurement in measurements
                        )
                    )
                library_errors.append(statistics.fmean(instance_errors))
                library_times.append(statistics.fmean(instance_times))

            # Averaging the three library means gives each library equal weight.
            error_curves[method_label].append(statistics.fmean(library_errors))
            time_curves[method_label].append(statistics.fmean(library_times))

    return error_curves, time_curves


def format_number(value: float) -> str:
    if math.isfinite(value) and float(value).is_integer():
        return str(int(value))
    return f"{value:.8f}".rstrip("0").rstrip(".")


def coordinates(values: list[float]) -> str:
    return " ".join(
        f"({format_number(stopping_time_limit)},{format_number(value)})"
        for stopping_time_limit, value in zip(
            STOPPING_TIME_LIMITS, values, strict=True
        )
    )


def render_addplots(
    curves: dict[str, list[float]], include_legend: bool
) -> list[str]:
    lines: list[str] = []
    for method_label, _method_name in COMPUTED_METHODS:
        colour_name, _html_value = METHOD_COLOURS[method_label]
        lines.append(
            f"\\addplot[color={colour_name}, mark=none, thick, solid] "
            f"coordinates {{{coordinates(curves[method_label])}}};"
        )
        if include_legend:
            lines.append(f"\\addlegendentry{{{method_label}}}")
    return lines


def render_tex(
    error_curves: dict[str, list[float]],
    time_curves: dict[str, list[float]],
) -> str:
    lines = [
        "% Generated by scripts/generate_stopping_time_error_runtime_plot.py.",
        "% Requires \\usepackage{pgfplots} and \\usepgfplotslibrary{groupplots}.",
        "% Curves use stopping-time limits from 0 to 10 seconds in increments of 0.1 seconds.",
        "% Each curve first averages instances within a library and then gives each of GTSP_LIB, BAF_LIB, and MOM_LIB weight 1/3.",
        "% Times are per-run averages and use the same processor-normalisation factor as the efficiency table.",
    ]
    for _method_label, (colour_name, html_value) in METHOD_COLOURS.items():
        lines.append(f"\\definecolor{{{colour_name}}}{{HTML}}{{{html_value}}}")
    lines.extend(
        [
            r"\definecolor{stoppingtimegridgray}{HTML}{D9D9D9}",
            "",
            r"\begin{figure}[htbp]",
            r"\centering",
            r"\begin{tikzpicture}",
            r"\begin{groupplot}[",
            r"    group style={group size=2 by 1, horizontal sep=1.0cm},",
            r"    width=0.34\textwidth,",
            r"    height=0.27\textwidth,",
            r"    xmin=0, xmax=10,",
            r"    ymin=0,",
            r"    xtick={0,2,4,6,8,10},",
            r"    scaled x ticks=false,",
            r"    minor x tick num=3,",
            r"    major tick length=2.5pt,",
            r"    minor tick length=1.4pt,",
            r"    xlabel={Consecutive time without improvement (s)},",
            r"    tick label style={font=\scriptsize},",
            r"    label style={font=\scriptsize},",
            r"    ymajorgrids=true,",
            r"    grid style={color=stoppingtimegridgray, line width=0.3pt},",
            r"    legend columns=3,",
            r"    legend style={draw=none, font=\scriptsize, column sep=1.2em},",
            r"]",
            r"\nextgroupplot[",
            r"    ymax=10,",
            r"    legend to name=stoppingtimeerrorlegend,",
            r"]",
        ]
    )
    lines.extend(render_addplots(error_curves, include_legend=True))
    lines.extend(
        [
            r"\nextgroupplot[",
            r"    axis y line*=box,",
            r"    ytick pos=right,",
            r"    yticklabel pos=right,",
            r"]",
        ]
    )
    lines.extend(render_addplots(time_curves, include_legend=False))
    lines.extend(
        [
            r"\end{groupplot}",
            r"\node[rotate=90, font=\scriptsize] at ([xshift=-7mm]group c1r1.west) {Average error, $e$ (\%)};",
            r"\node[rotate=90, font=\scriptsize] at ([xshift=7mm]group c2r1.east) {Average time per run (s)};",
            r"\node[anchor=south] at ([yshift=1.5mm]current bounding box.north) {\pgfplotslegendfromname{stoppingtimeerrorlegend}};",
            r"\end{tikzpicture}",
            r"\caption{Effect of the consecutive-time stopping limit on solution quality and execution time for USWRf, UAWRf, and UANRf. A run is stopped when the selected amount of elapsed time passes without an improvement. Each point uses the first 10 runs for every instance. The values are first averaged across instances within each benchmark library and then across GTSP\_LIB, BAF\_LIB, and MOM\_LIB, giving each library equal weight. The reported execution times are averages per run, include the final interval without improvement, and are multiplied by $1.474$ to account for the processor-speed difference.}",
            r"\label{fig:stopping-time-error-runtime}",
            r"\end{figure}",
            "",
        ]
    )
    return "\n".join(lines)


def parse_args() -> argparse.Namespace:
    script_dir = Path(__file__).resolve().parent
    repository_root = script_dir.parent
    default_data_root = repository_root / "data"
    default_output = repository_root / "paper" / "plots" / OUTPUT_FILENAME
    parser = argparse.ArgumentParser(
        description=(
            "Plot equally library-weighted error and average per-run time "
            "against the consecutive-time stopping limit."
        )
    )
    parser.add_argument(
        "--data-root",
        type=Path,
        default=default_data_root,
        help=f"Directory containing the benchmark libraries (default: {default_data_root})",
    )
    parser.add_argument(
        "--results-dir-name",
        default=RESULTS_DIR_NAME,
        help=(
            "Results directory inside each benchmark library "
            f"(default: {RESULTS_DIR_NAME})"
        ),
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=default_output,
        help=f"Output figure path (default: {default_output})",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    data_root = args.data_root.expanduser().resolve()
    output_path = args.output.expanduser().resolve()
    if not data_root.is_dir():
        raise SystemExit(f"Data root not found: {data_root}")
    if output_path.suffix.lower() != ".tex":
        raise SystemExit("Output path must use the .tex extension")

    try:
        parsed = collect_results(data_root, args.results_dir_name)
        error_curves, time_curves = calculate_curves(parsed)
        output_path.parent.mkdir(parents=True, exist_ok=True)
        output_path.write_text(
            render_tex(error_curves, time_curves), encoding="utf-8"
        )
    except (OSError, ValueError) as error:
        raise SystemExit(f"Error: {error}") from error

    counts = {
        dataset_key: len(next(iter(method_results.values())))
        for dataset_key, method_results in parsed.items()
    }
    print(f"Wrote {output_path}")
    print(
        "Used "
        + ", ".join(f"{dataset_key.upper()}={count}" for dataset_key, count in counts.items())
        + " instances per method; each library has weight 1/3."
    )
    print(
        "Times are per-run averages and include the final interval without "
        f"improvement and the {PROCESSOR_TIME_MULTIPLIER:g} processor factor."
    )


if __name__ == "__main__":
    main()
