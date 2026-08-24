#!/usr/bin/env python3

from __future__ import annotations

import argparse
import math
import re
import statistics
from dataclasses import dataclass
from pathlib import Path

from generate_average_error_table_with_limits import (
    parse_positive_iteration_limit,
)


RESULTS_DIR_NAME = "experiment_fast_results_insert_vertex_limit_10runs"
OUTPUT_FILENAME = "efficiency_comparison_table.tex"
RUNS_TO_AVERAGE = 10
PROCESSOR_TIME_MULTIPLIER = 1.474
COMPUTED_METHODS = (
    ("USWR", "UNIFORM_SINGLE_REINSERT_FAST"),
    ("UAWR", "UNIFORM_ALL_REINSERT_FAST"),
    ("UANR", "UNIFORM_ALL_NO_REINSERT_FAST"),
)
FLOAT_PATTERN = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?"
INSERT_VERTEX_LIMIT_RE = re.compile(
    r"^\s*InsertVertexLimit\s*:\s*(\d+)\s*$"
)
SEED_RE = re.compile(r"^\s*===\s*Seed\s+\d+\s*===\s*$")
OFFICIAL_BEST_RE = re.compile(r"^\s*OfficialBest\s*:\s*(\S+)\s*$")
INITIAL_RE = re.compile(r"\bInitial\b")
ITERATION_RE = re.compile(r"\bIteration:\s*(\d+)")
TRACE_RE = re.compile(
    rf"^\s*Time:\s*(?P<time>.*?)\s*,\s*"
    rf"Size:\s*(?P<size>{FLOAT_PATTERN}).*?"
    r"Vertex insertions:\s*(?P<insertions>\d+)"
)
TIME_COMPONENT_RE = re.compile(r"(\d+)(d|h|ms|us|m|s)\b")
TIME_FACTORS = {
    "d": 86400.0,
    "h": 3600.0,
    "m": 60.0,
    "s": 1.0,
    "ms": 1e-3,
    "us": 1e-6,
}


@dataclass(frozen=True)
class SurveyEntry:
    number: int
    instance_name: str
    published_values: tuple[str, ...]


SURVEY_ENTRIES = (
    SurveyEntry(
        1,
        "134gr666",
        ("0", "162.3", "0.09", "182", "0.38", "22", "1.17", "1", "0.11", "6.5"),
    ),
    SurveyEntry(
        2,
        "145u724",
        ("0", "145.4", "0.02", "321", "0.06", "34", "0.96", "1", "0.14", "5.2"),
    ),
    SurveyEntry(
        3,
        "157rat783",
        ("0.03", "764.4", "0.08", "471", "0.17", "43", "1.6", "2", "0.11", "6.9"),
    ),
    SurveyEntry(
        4,
        "200dsj1000",
        ("0", "794.4", "0.01", "1091", "0.1", "102", "2.2", "5", "0.12", "22.5"),
    ),
    SurveyEntry(
        5,
        "201pr1002",
        ("0", "164.8", "0", "846", "0.04", "78", "1.73", "5", "0.14", "15.6"),
    ),
    SurveyEntry(
        6,
        "207si1032",
        ("0", "1202.5", "0.06", "963", "0.11", "98", "0.94", "5", "0.03", "17.2"),
    ),
    SurveyEntry(
        7,
        "212u1060",
        ("0.02", "2054.9", "0.07", "1048", "0.19", "120", "2.24", "5", "0.27", "20.1"),
    ),
    SurveyEntry(
        8,
        "217vm1084",
        ("0", "209", "0.04", "1167", "0.09", "126", "1.72", "5", "0.19", "26.8"),
    ),
)
PUBLISHED_AVERAGE_ERRORS = ("0.006", "0.046", "0.142", "1.57", "0.139")


@dataclass(frozen=True)
class TracePoint:
    elapsed_seconds: float
    solution: float
    iteration: int
    vertex_insertions: int


@dataclass(frozen=True)
class ResultFile:
    official_best: float
    insert_vertex_limit: int
    runs: tuple[tuple[TracePoint, ...], ...]


@dataclass(frozen=True)
class RunMeasurement:
    solution: float
    adjusted_time_seconds: float


@dataclass(frozen=True)
class MethodStatistics:
    average_error: float
    average_time_seconds: float


def parse_float(raw_value: str) -> float | None:
    try:
        value = float(raw_value)
    except ValueError:
        return None
    return value if math.isfinite(value) else None


def parse_elapsed_seconds(raw_value: str) -> float | None:
    components = TIME_COMPONENT_RE.findall(raw_value)
    if not components:
        return None
    return sum(int(value) * TIME_FACTORS[unit] for value, unit in components)


def parse_result_file(path: Path) -> ResultFile:
    insert_vertex_limit: int | None = None
    official_best: float | None = None
    runs: list[tuple[TracePoint, ...]] = []
    current_run: list[TracePoint] | None = None

    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if match := INSERT_VERTEX_LIMIT_RE.match(line):
                insert_vertex_limit = int(match.group(1))
                continue

            if match := OFFICIAL_BEST_RE.match(line):
                official_best = parse_float(match.group(1))
                continue

            if SEED_RE.match(line) is not None:
                if current_run is not None:
                    runs.append(tuple(current_run))
                current_run = [] if len(runs) < RUNS_TO_AVERAGE else None
                continue

            if current_run is None:
                continue

            trace_match = TRACE_RE.match(line)
            if trace_match is None:
                continue
            elapsed_seconds = parse_elapsed_seconds(trace_match.group("time"))
            solution = parse_float(trace_match.group("size"))
            if elapsed_seconds is None or solution is None:
                continue
            iteration_match = ITERATION_RE.search(line)
            if iteration_match is not None:
                iteration = int(iteration_match.group(1))
            elif INITIAL_RE.search(line) is not None:
                iteration = -1
            else:
                continue
            current_run.append(
                TracePoint(
                    elapsed_seconds=elapsed_seconds,
                    solution=solution,
                    iteration=iteration,
                    vertex_insertions=int(trace_match.group("insertions")),
                )
            )

    if current_run is not None:
        runs.append(tuple(current_run))

    if insert_vertex_limit is None or insert_vertex_limit <= 0:
        raise ValueError("missing positive InsertVertexLimit")
    if official_best is None or official_best <= 0:
        raise ValueError("missing positive OfficialBest")
    if len(runs) != RUNS_TO_AVERAGE:
        raise ValueError(
            f"expected {RUNS_TO_AVERAGE} runs, parsed {len(runs)}"
        )

    for run_index, run in enumerate(runs):
        if not run:
            raise ValueError(f"run {run_index} has no improvement trace")
        for previous, current in zip(run, run[1:]):
            if current.iteration < previous.iteration:
                raise ValueError(f"run {run_index} has decreasing iteration numbers")
            if current.vertex_insertions < previous.vertex_insertions:
                raise ValueError(
                    f"run {run_index} has decreasing vertex-insertion counts"
                )
            if current.elapsed_seconds < previous.elapsed_seconds:
                raise ValueError(f"run {run_index} has decreasing elapsed times")

    return ResultFile(
        official_best=official_best,
        insert_vertex_limit=insert_vertex_limit,
        runs=tuple(runs),
    )


def average_insertion_speed(run: tuple[TracePoint, ...]) -> float:
    last_measured = next(
        (
            point
            for point in reversed(run)
            if point.elapsed_seconds > 0 and point.vertex_insertions > 0
        ),
        None,
    )
    if last_measured is None:
        raise ValueError("cannot estimate vertex-insertion speed")
    return last_measured.vertex_insertions / last_measured.elapsed_seconds


def estimate_insertion_budget_time(
    run: tuple[TracePoint, ...],
    selected_index: int,
    stopping_insertions: float,
) -> float:
    selected = run[selected_index]
    if stopping_insertions <= selected.vertex_insertions:
        return selected.elapsed_seconds

    if selected_index + 1 < len(run):
        following = run[selected_index + 1]
        insertion_span = following.vertex_insertions - selected.vertex_insertions
        time_span = following.elapsed_seconds - selected.elapsed_seconds
        if insertion_span > 0 and time_span >= 0 and stopping_insertions <= following.vertex_insertions:
            fraction = (
                (stopping_insertions - selected.vertex_insertions) / insertion_span
            )
            return selected.elapsed_seconds + fraction * time_span

    speed = average_insertion_speed(run)
    remaining_insertions = stopping_insertions - selected.vertex_insertions
    return selected.elapsed_seconds + remaining_insertions / speed


def average_iteration_speed(run: tuple[TracePoint, ...]) -> float:
    last_measured = next(
        (point for point in reversed(run) if point.iteration >= 0),
        None,
    )
    if last_measured is None:
        raise ValueError("cannot estimate iteration speed")

    initial = run[0]
    iteration_span = last_measured.iteration - initial.iteration
    time_span = last_measured.elapsed_seconds - initial.elapsed_seconds
    if iteration_span > 0 and time_span > 0:
        return iteration_span / time_span
    if last_measured.elapsed_seconds > 0:
        return (last_measured.iteration + 1) / last_measured.elapsed_seconds
    raise ValueError("cannot estimate iteration speed")


def estimate_iteration_stopping_time(
    run: tuple[TracePoint, ...],
    selected_index: int,
    stopping_iteration: int,
) -> float:
    selected = run[selected_index]
    if stopping_iteration <= selected.iteration:
        return selected.elapsed_seconds

    if selected_index + 1 < len(run):
        following = run[selected_index + 1]
        iteration_span = following.iteration - selected.iteration
        time_span = following.elapsed_seconds - selected.elapsed_seconds
        if (
            iteration_span > 0
            and time_span >= 0
            and stopping_iteration <= following.iteration
        ):
            fraction = (
                (stopping_iteration - selected.iteration) / iteration_span
            )
            return selected.elapsed_seconds + fraction * time_span

    speed = average_iteration_speed(run)
    remaining_iterations = stopping_iteration - selected.iteration
    return selected.elapsed_seconds + remaining_iterations / speed


def measure_run(
    run: tuple[TracePoint, ...],
    early_stopping_limit: int | None,
    insert_vertex_limit: int,
) -> RunMeasurement:
    selected_index = len(run) - 1
    full_budget_time = estimate_insertion_budget_time(
        run,
        selected_index,
        float(insert_vertex_limit),
    )
    estimated_time = full_budget_time

    if early_stopping_limit is not None:
        selected_index = 0
        for candidate_index in range(1, len(run)):
            previous = run[selected_index]
            candidate = run[candidate_index]
            iteration_gap = candidate.iteration - previous.iteration
            if iteration_gap > early_stopping_limit:
                break
            selected_index = candidate_index

        stopping_iteration = (
            run[selected_index].iteration + early_stopping_limit
        )
        estimated_time = min(
            estimate_iteration_stopping_time(
                run,
                selected_index,
                stopping_iteration,
            ),
            full_budget_time,
        )
    return RunMeasurement(
        solution=run[selected_index].solution,
        adjusted_time_seconds=estimated_time * PROCESSOR_TIME_MULTIPLIER,
    )


def calculate_statistics(
    result: ResultFile,
    early_stopping_limit: int | None,
) -> MethodStatistics:
    measurements = [
        measure_run(run, early_stopping_limit, result.insert_vertex_limit)
        for run in result.runs
    ]
    mean_solution = statistics.fmean(
        measurement.solution for measurement in measurements
    )
    average_error = 100.0 * (
        (mean_solution - result.official_best) / result.official_best
    )
    average_time = statistics.fmean(
        measurement.adjusted_time_seconds for measurement in measurements
    )
    return MethodStatistics(
        average_error=average_error,
        average_time_seconds=average_time,
    )


def resolve_method_limits(
    positional_limits: list[int],
) -> dict[str, int | None]:
    method_names = [method_name for _header, method_name in COMPUTED_METHODS]
    if not positional_limits:
        return dict.fromkeys(method_names)
    if len(positional_limits) == 1:
        return dict.fromkeys(method_names, positional_limits[0])
    if len(positional_limits) == len(method_names):
        return dict(zip(method_names, positional_limits, strict=True))
    raise ValueError("expected zero, one, or three iteration limits")


def collect_statistics(
    data_root: Path,
    results_dir_name: str,
    method_limits: dict[str, int | None],
) -> dict[tuple[str, str], MethodStatistics]:
    results_root = data_root / "gtsp_lib" / results_dir_name
    if not results_root.is_dir():
        raise ValueError(f"results directory not found: {results_root}")

    statistics_by_instance: dict[tuple[str, str], MethodStatistics] = {}
    for _header, method_name in COMPUTED_METHODS:
        method_directory = results_root / method_name
        if not method_directory.is_dir():
            raise ValueError(f"method directory not found: {method_directory}")

        for entry in SURVEY_ENTRIES:
            result_path = method_directory / f"{entry.instance_name}.txt"
            if not result_path.is_file():
                raise ValueError(f"result file not found: {result_path}")
            result = parse_result_file(result_path)
            statistics_by_instance[(entry.instance_name, method_name)] = (
                calculate_statistics(result, method_limits[method_name])
            )

    return statistics_by_instance


def format_error(value: float) -> str:
    return f"{value:.4f}"


def format_time(value: float) -> str:
    return f"{value:.2f}"


def format_limit(value: int) -> str:
    return str(value)


def limit_description(method_limits: dict[str, int | None]) -> str:
    limits = [method_limits[method_name] for _header, method_name in COMPUTED_METHODS]
    if all(limit is None for limit in limits):
        return "No early-stopping limit is applied."
    if len(set(limits)) == 1:
        return (
            "For all three proposed methods, a run is stopped after "
            f"{format_limit(limits[0])} consecutive iterations without "
            "an improvement."
        )
    assignments = ", ".join(
        f"{header}: {format_limit(method_limits[method_name])}"
        for header, method_name in COMPUTED_METHODS
    )
    return (
        "The method-specific limits on consecutive iterations without "
        f"an improvement are {assignments}."
    )


def render_tex(
    statistics_by_instance: dict[tuple[str, str], MethodStatistics],
    method_limits: dict[str, int | None],
) -> str:
    lines = [
        "% Generated by scripts/generate_efficiency_comparison_table.py.",
        "% Published values are transcribed from Table 5 of Pop et al. (2024).",
        f"% Proposed-method values are means of the first {RUNS_TO_AVERAGE} runs.",
        "% A limited run stops after the specified number of consecutive top-level iterations without improvement.",
        "% Its runtime includes the unsuccessful iterations up to the stopping limit.",
        "% Runtime is interpolated when the stopping iteration is bracketed by logged improvements; otherwise it is extrapolated using that run's average iteration speed.",
        f"% Proposed-method runtimes are multiplied by {PROCESSOR_TIME_MULTIPLIER} for processor-speed normalization.",
        f"% {limit_description(method_limits)}",
        r"\begin{table}[htbp]",
        r"\centering",
        r"\scriptsize",
        r"\setlength{\tabcolsep}{2pt}",
        r"\begin{adjustbox}{max width=\textwidth}",
        r"\begin{tabular}{@{}rlrrrrrrrrrrrrrrrr@{}}",
        r"\toprule",
        (
            r" & & \multicolumn{2}{c}{LKH} & \multicolumn{6}{c}{LNS} & "
            r"\multicolumn{2}{c}{MA} & \multicolumn{2}{c}{USWR} & "
            r"\multicolumn{2}{c}{UAWR} & \multicolumn{2}{c}{UANR} \\"
        ),
        (
            r"\cmidrule(lr){3-4}\cmidrule(lr){5-10}\cmidrule(lr){11-12}"
            r"\cmidrule(lr){13-14}\cmidrule(lr){15-16}\cmidrule(lr){17-18}"
        ),
        (
            r" & & & & \multicolumn{2}{c}{Slow} & \multicolumn{2}{c}{Medium} & "
            r"\multicolumn{2}{c}{Fast} & & & & & & & & \\"
        ),
        r"\cmidrule(lr){5-6}\cmidrule(lr){7-8}\cmidrule(lr){9-10}",
        (
            r"No. & Instance name & "
            + " & ".join([r"$\bar{e}$ (\%) & Time (s)"] * 8)
            + r" \\"
        ),
        r"\midrule",
    ]

    for entry in SURVEY_ENTRIES:
        row = [str(entry.number), entry.instance_name, *entry.published_values]
        for _header, method_name in COMPUTED_METHODS:
            method_statistics = statistics_by_instance[
                (entry.instance_name, method_name)
            ]
            row.extend(
                (
                    format_error(method_statistics.average_error),
                    format_time(method_statistics.average_time_seconds),
                )
            )
        lines.append(" & ".join(row) + r" \\")

    average_row = ["", "Averages"]
    for published_average in PUBLISHED_AVERAGE_ERRORS:
        average_row.extend((published_average, ""))
    for _header, method_name in COMPUTED_METHODS:
        method_average = statistics.fmean(
            statistics_by_instance[(entry.instance_name, method_name)].average_error
            for entry in SURVEY_ENTRIES
        )
        average_row.extend((format_error(method_average), ""))
    lines.append(r"\midrule")
    lines.append(" & ".join(average_row) + r" \\")

    lines.extend(
        [
            r"\bottomrule",
            r"\end{tabular}",
            r"\end{adjustbox}",
            (
                r"\caption{Efficiency comparison for LKH, LNS, MA, and the "
                r"fast implementations of the proposed methods. The LKH, LNS, and MA values are reproduced "
                r"from Table~5 of~\cite{POP2024819}. For each proposed method, "
                f"$\\bar{{e}}$ and time are averages over the first {RUNS_TO_AVERAGE} "
                r"runs. The reported times include the estimated unsuccessful "
                r"iterations before stopping and are multiplied by "
                f"${PROCESSOR_TIME_MULTIPLIER}$ to account for the processor-speed "
                f"difference. {limit_description(method_limits)}}}"
            ),
            r"\label{tab:efficiency-comparison-fast}",
            r"\end{table}",
            "",
        ]
    )
    return "\n".join(lines)


def parse_args() -> argparse.Namespace:
    script_directory = Path(__file__).resolve().parent
    default_data_root = script_directory.parent / "data"
    default_output = script_directory / "generated" / OUTPUT_FILENAME
    parser = argparse.ArgumentParser(
        description=(
            "Generate the survey efficiency table with USWR, UAWR, and UANR "
            "results and optional early-stopping limits."
        )
    )
    parser.add_argument(
        "limits",
        nargs="*",
        type=parse_positive_iteration_limit,
        metavar="Q",
        help=(
            "zero limits disable early stopping; one limit applies to all methods; "
            "three iteration limits apply to USWR, UAWR, and UANR, in that order"
        ),
    )
    parser.add_argument(
        "--data-root",
        type=Path,
        default=default_data_root,
        help=f"Directory containing gtsp_lib (default: {default_data_root})",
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
        help=(
            "Results directory name inside gtsp_lib "
            f"(default: {RESULTS_DIR_NAME})"
        ),
    )
    args = parser.parse_args()
    if len(args.limits) not in (0, 1, len(COMPUTED_METHODS)):
        parser.error("expected zero, one, or three iteration limits")
    return args


def main() -> None:
    args = parse_args()
    data_root = args.data_root.expanduser().resolve()
    if not data_root.is_dir():
        raise SystemExit(f"Data root not found: {data_root}")

    try:
        method_limits = resolve_method_limits(args.limits)
        statistics_by_instance = collect_statistics(
            data_root,
            args.results_dir_name,
            method_limits,
        )
    except ValueError as exc:
        raise SystemExit(str(exc)) from exc

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        render_tex(statistics_by_instance, method_limits),
        encoding="utf-8",
    )

    print(f"Instances: {len(SURVEY_ENTRIES)}")
    print(f"Runs per instance and method: {RUNS_TO_AVERAGE}")
    for header, method_name in COMPUTED_METHODS:
        limit = method_limits[method_name]
        limit_text = "unrestricted" if limit is None else format_limit(limit)
        print(f"{header} non-improving-iteration limit: {limit_text}")
    print(f"Processor time multiplier: {PROCESSOR_TIME_MULTIPLIER}")
    print(f"Wrote: {args.output.resolve()}")


if __name__ == "__main__":
    main()
