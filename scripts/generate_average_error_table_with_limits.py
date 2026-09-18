#!/usr/bin/env python3

from __future__ import annotations

import argparse
import math
import re
import statistics
import sys
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path


RESULTS_DIR_NAME = "experiment_fast_results_insert_vertex_limit_10runs"
OUTPUT_FILENAME = "average_error_table_with_limits.tex"
RUNS_TO_AVERAGE = 10
DATASETS = (
    ("GTSP\\_LIB", "gtsp", ("gtsp_lib", "gtsp")),
    ("BAF\\_LIB", "baf", ("baf_lib", "baf")),
    ("MOM\\_LIB", "mom", ("mom_lib", "mom")),
)
REFERENCE_ERRORS = {
    "GTSP\\_LIB": ("0.0105", "0.0065", "0.0108", "0.0253", "0.0148"),
    "BAF\\_LIB": ("0.07", "6.51", "0.29", "0.17", "0.17"),
    "MOM\\_LIB": ("0.02", "0.82", "0.03", "0.09", "0.09"),
}
REFERENCE_HEADERS = ("LNS", "LKH", "MA", "Basic ILS", "Refined ILS")
COMPUTED_METHODS = (
    ("USWRf", "UNIFORM_SINGLE_REINSERT_FAST"),
    ("UAWRf", "UNIFORM_ALL_REINSERT_FAST"),
    ("UANRf", "UNIFORM_ALL_NO_REINSERT_FAST"),
)
MOM_INCLUDED_INSTANCES = frozenset(
    {
        "50i2000-603",
        "50i2500-707",
        "50i3000-802",
        "50kroA100",
        "50kroB100",
        "50lin105",
        "50lin318",
        "50nrw1379",
        "50pcb1173",
        "50pcb442",
        "50pr1002",
        "50pr439",
        "50rat783",
        "50rat99",
        "50vm1084",
        "72vm1084-8x9",
        "75lin105",
        "81vm1084-9x9",
        "100i1000-410",
        "100i1500-506",
        "100i2000-604",
        "100i2500-708",
        "100i3000-803",
        "100nrw1379",
        "100pcb1173",
        "100pr1002",
        "100prb1173-10x10",
        "100rat783",
        "100rat783-10x10",
        "100vm1084",
        "144pcb1173-12x12",
        "144rat783-12x12",
        "150i1000-411",
        "150i1500-507",
        "150i2000-605",
        "150i2500-709",
        "150i3000-804",
        "150nrw1379",
        "150pcb1173",
        "150pr1002",
        "150rat783",
        "150vm1084",
        "200i2000-606",
        "200i2500-710",
        "200i3000-805",
    }
)
FLOAT_PATTERN = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?"
SEED_RE = re.compile(r"^\s*===\s*Seed\s+\d+\s*===\s*$")
SIZE_RE = re.compile(rf"\bSize:\s*({FLOAT_PATTERN})")
INITIAL_RE = re.compile(r"\bInitial\b")
ITERATION_RE = re.compile(r"\bIteration:\s*(\d+)")
OFFICIAL_BEST_RE = re.compile(r"^\s*OfficialBest\s*:\s*(\S+)\s*$")
TIME_RE = re.compile(r"^\s*Time:\s*(?P<time>.*?)\s*,\s*Size:")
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
class SummaryRecord:
    dataset_label: str
    dataset_key: str
    instance_name: str
    method_name: str
    mean_solution: float
    official_best: float | None

    @property
    def instance_key(self) -> tuple[str, str]:
        return self.dataset_key, self.instance_name


@dataclass(frozen=True)
class Improvement:
    solution: float
    elapsed_seconds: float


def natural_key(text: str) -> list[object]:
    return [
        int(part) if part.isdigit() else part.lower()
        for part in re.split(r"(\d+)", text)
    ]


def parse_float(raw_value: str) -> float | None:
    try:
        value = float(raw_value)
    except ValueError:
        return None
    return value if math.isfinite(value) else None


def parse_positive_time_limit(raw_value: str) -> float:
    value = parse_float(raw_value)
    if value is None or value <= 0:
        raise argparse.ArgumentTypeError(
            "time limit must be a positive number of seconds, with scientific "
            f"notation allowed; received {raw_value!r}"
        )
    return value


def parse_elapsed_seconds(raw_value: str) -> float | None:
    components = TIME_COMPONENT_RE.findall(raw_value)
    if not components:
        return None
    return sum(int(value) * TIME_FACTORS[unit] for value, unit in components)


def parse_improvement(line: str) -> Improvement | None:
    size_match = SIZE_RE.search(line)
    time_match = TIME_RE.match(line)
    if size_match is None or time_match is None:
        return None
    solution = parse_float(size_match.group(1))
    elapsed_seconds = parse_elapsed_seconds(time_match.group("time"))
    if solution is None or elapsed_seconds is None:
        return None
    if ITERATION_RE.search(line) is None and INITIAL_RE.search(line) is None:
        return None
    return Improvement(solution=solution, elapsed_seconds=elapsed_seconds)


def select_run_solution(
    improvements: list[Improvement],
    time_limit_seconds: float | None,
) -> float | None:
    if not improvements:
        return None
    if time_limit_seconds is None:
        return improvements[-1].solution

    selected = improvements[0]
    for improvement in improvements[1:]:
        elapsed_gap = improvement.elapsed_seconds - selected.elapsed_seconds
        if elapsed_gap < 0:
            return None
        if elapsed_gap > time_limit_seconds:
            break
        selected = improvement
    return selected.solution


def parse_result(
    path: Path,
    time_limit_seconds: float | None,
) -> tuple[float | None, float | None]:
    run_results: list[float | None] = []
    current_improvements: list[Improvement] = []
    current_last_solution: float | None = None
    reading_selected_run = False
    official_best: float | None = None

    def finish_run() -> None:
        if time_limit_seconds is None:
            run_results.append(current_last_solution)
        else:
            run_results.append(
                select_run_solution(current_improvements, time_limit_seconds)
            )

    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if SEED_RE.match(line) is not None:
                if reading_selected_run:
                    finish_run()
                reading_selected_run = len(run_results) < RUNS_TO_AVERAGE
                current_improvements = []
                current_last_solution = None
                continue

            if reading_selected_run:
                improvement = parse_improvement(line)
                if improvement is not None:
                    current_last_solution = improvement.solution
                    current_improvements.append(improvement)

            official_best_match = OFFICIAL_BEST_RE.match(line)
            if official_best_match is not None:
                official_best = parse_float(official_best_match.group(1))

    if reading_selected_run:
        finish_run()

    if (
        len(run_results) != RUNS_TO_AVERAGE
        or any(value is None or value <= 0 for value in run_results)
    ):
        return None, official_best

    mean_solution = statistics.fmean(
        value for value in run_results if value is not None
    )
    return mean_solution, official_best


def resolve_dataset_dir(data_root: Path, candidates: tuple[str, ...]) -> Path | None:
    for dirname in candidates:
        candidate = data_root / dirname
        if candidate.is_dir():
            return candidate
    return None


def collect_records(
    data_root: Path,
    results_dir_name: str,
    method_limits: dict[str, float | None],
) -> tuple[list[SummaryRecord], list[tuple[Path, str]]]:
    records: list[SummaryRecord] = []
    skipped: list[tuple[Path, str]] = []

    for dataset_label, dataset_key, candidates in DATASETS:
        dataset_dir = resolve_dataset_dir(data_root, candidates)
        if dataset_dir is None:
            skipped.append((data_root / candidates[0], "dataset directory not found"))
            continue

        results_dir = dataset_dir / results_dir_name
        if not results_dir.is_dir():
            skipped.append((results_dir, "results directory not found"))
            continue

        method_dirs = sorted(
            [path for path in results_dir.iterdir() if path.is_dir()],
            key=lambda path: natural_key(path.name),
        )
        for method_dir in method_dirs:
            result_files = sorted(
                method_dir.glob("*.txt"),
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
                    method_limits.get(method_dir.name),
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
                        method_name=method_dir.name,
                        mean_solution=mean_solution,
                        official_best=official_best,
                    )
                )

    return records, skipped


def official_baselines(records: list[SummaryRecord]) -> dict[tuple[str, str], float]:
    baselines: dict[tuple[str, str], float] = {}
    for record in records:
        if record.official_best is None or record.official_best <= 0:
            continue
        key = record.instance_key
        baselines[key] = min(
            record.official_best,
            baselines.get(key, record.official_best),
        )
    return baselines


def average_errors(
    records: list[SummaryRecord],
) -> tuple[dict[tuple[str, str], float], dict[tuple[str, str], int]]:
    official = official_baselines(records)
    values: dict[tuple[str, str], list[float]] = defaultdict(list)

    method_names = {method_name for _header, method_name in COMPUTED_METHODS}
    for record in records:
        if record.method_name not in method_names:
            continue

        baseline = official.get(record.instance_key)
        if baseline is None or baseline <= 0:
            continue

        error = 100.0 * ((record.mean_solution - baseline) / baseline)
        values[(record.dataset_label, record.method_name)].append(error)

    averages = {
        key: statistics.fmean(errors)
        for key, errors in values.items()
        if errors
    }
    counts = {key: len(errors) for key, errors in values.items()}
    return averages, counts


def format_error(value: float | None) -> str:
    if value is None or not math.isfinite(value):
        return "--"
    return f"{value:.4f}"


def emphasize(value: str, *, bold: bool, underline: bool) -> str:
    if bold:
        value = rf"\textbf{{{value}}}"
    if underline:
        value = rf"\underline{{{value}}}"
    return value


def format_limit(value: float) -> str:
    return f"{value:g}"


def limit_description(method_limits: dict[str, float | None]) -> str:
    limits = [method_limits[method_name] for _header, method_name in COMPUTED_METHODS]
    if all(limit is None for limit in limits):
        return "No early-stopping limit is applied."
    if len(set(limits)) == 1:
        return (
            "For all three variants, a run is stopped after "
            f"{format_limit(limits[0])} seconds without an improvement."
        )
    assignments = ", ".join(
        f"{header}: {format_limit(method_limits[method_name])}"
        for header, method_name in COMPUTED_METHODS
    )
    return (
        "The variant-specific limits on consecutive time without an "
        f"improvement are {assignments}."
    )


def caption(method_limits: dict[str, float | None]) -> str:
    return (
        "Average percentage error from the best solution for each benchmark "
        "library. For USWRf, UAWRf, and UANRf, the error is computed as "
        "$100((x-x^*)/x^*)$, where $x$ is the mean solution from the first "
        f"{RUNS_TO_AVERAGE} runs and $x^*$ is the official best-known solution. "
        f"\\AKrr{{{limit_description(method_limits)}}}"
    )


def render_tex(
    averages: dict[tuple[str, str], float],
    counts: dict[tuple[str, str], int],
    method_limits: dict[str, float | None],
) -> str:
    headers = ("Dataset", *REFERENCE_HEADERS, *(header for header, _ in COMPUTED_METHODS))
    column_format = "l|rrrrr|rrr"
    lines = [
        "% Generated by scripts/generate_average_error_table_with_limits.py.",
        f"% Computed columns use the mean solution from the first {RUNS_TO_AVERAGE} runs.",
        "% Error is 100*((mean_solution - best_solution)/best_solution).",
        "% USWRf = fast uniform single with reinsertions; UAWRf = fast uniform all with reinsertions; UANRf = fast uniform all no reinsertions.",
        f"% {limit_description(method_limits)}",
        "\\begin{table}[H]",
        "\\centering",
        "\\small",
        f"\\begin{{tabular}}{{{column_format}}}",
        "\\hline",
        " & ".join(headers) + r" \\",
        "\\hline",
    ]

    for dataset_label, _dataset_key, _candidates in DATASETS:
        reference_values = [float(value) for value in REFERENCE_ERRORS[dataset_label]]
        computed_values = [
            averages.get((dataset_label, method_name))
            for _header, method_name in COMPUTED_METHODS
        ]
        finite_computed_values = [
            value
            for value in computed_values
            if value is not None and math.isfinite(value)
        ]
        reference_minimum = min(reference_values)
        computed_minimum = min(finite_computed_values, default=math.inf)
        overall_minimum = min(reference_minimum, computed_minimum)
        row = [dataset_label]
        for raw_value, value in zip(
            REFERENCE_ERRORS[dataset_label], reference_values, strict=True
        ):
            row.append(
                emphasize(
                    raw_value,
                    bold=math.isclose(value, reference_minimum),
                    underline=math.isclose(value, overall_minimum),
                )
            )
        for _header, method_name in COMPUTED_METHODS:
            value = averages.get((dataset_label, method_name))
            formatted = format_error(value)
            row.append(
                emphasize(
                    formatted,
                    bold=(
                        value is not None
                        and math.isfinite(value)
                        and math.isclose(value, computed_minimum)
                    ),
                    underline=(
                        value is not None
                        and math.isfinite(value)
                        and math.isclose(value, overall_minimum)
                    ),
                )
            )
        lines.append(" & ".join(row) + r" \\")

    lines.extend(
        [
            "\\hline",
            "\\end{tabular}",
            f"\\caption{{{caption(method_limits)}}}",
            "\\label{tab:average-error-comparison}",
            "\\end{table}",
            "",
            "% Number of instances used for computed columns:",
        ]
    )
    for dataset_label, _dataset_key, _candidates in DATASETS:
        count_parts = [
            f"{header}: {counts.get((dataset_label, method_name), 0)}"
            for header, method_name in COMPUTED_METHODS
        ]
        lines.append(f"% {dataset_label}: " + ", ".join(count_parts))

    return "\n".join(lines)


def resolve_method_limits(
    positional_limits: list[float],
) -> dict[str, float | None]:
    method_names = [method_name for _header, method_name in COMPUTED_METHODS]
    if not positional_limits:
        return dict.fromkeys(method_names)
    if len(positional_limits) == 1:
        return dict.fromkeys(method_names, positional_limits[0])
    if len(positional_limits) == len(method_names):
        return dict(zip(method_names, positional_limits, strict=True))
    raise ValueError("expected zero, one, or three time limits")


def parse_args() -> argparse.Namespace:
    script_dir = Path(__file__).resolve().parent
    default_data_root = script_dir.parent / "data"
    default_output = script_dir / "generated" / OUTPUT_FILENAME

    parser = argparse.ArgumentParser(
        description=(
            "Generate a LaTeX table of average percentage errors using the "
            f"first {RUNS_TO_AVERAGE} runs and optional early-stopping limits."
        )
    )
    parser.add_argument(
        "limits",
        nargs="*",
        type=parse_positive_time_limit,
        metavar="SECONDS",
        help=(
            "zero limits disable early stopping; one limit applies to all variants; "
            "three time limits apply to USWRf, UAWRf, and UANRf, in that order"
        ),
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
        default=RESULTS_DIR_NAME,
        help=f"Results directory name inside each dataset folder (default: {RESULTS_DIR_NAME})",
    )
    parser.add_argument(
        "--skip-limit",
        type=int,
        default=20,
        help="Maximum number of skipped files to print.",
    )
    args = parser.parse_args()
    if len(args.limits) not in (0, 1, len(COMPUTED_METHODS)):
        parser.error("expected zero, one, or three time limits")
    return args


def main() -> None:
    args = parse_args()
    data_root = args.data_root.expanduser().resolve()
    if not data_root.is_dir():
        raise SystemExit(f"Data root not found: {data_root}")

    method_limits = resolve_method_limits(args.limits)
    records, skipped = collect_records(
        data_root,
        args.results_dir_name,
        method_limits,
    )
    if not records:
        raise SystemExit("No result summaries could be parsed.")

    averages, counts = average_errors(records)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        render_tex(averages, counts, method_limits),
        encoding="utf-8",
    )

    print(f"Parsed result files: {len(records)}")
    print(f"Solution mode: mean of first {RUNS_TO_AVERAGE} runs")
    for header, method_name in COMPUTED_METHODS:
        limit = method_limits[method_name]
        limit_text = "unrestricted" if limit is None else format_limit(limit)
        print(f"{header} non-improving-time limit: {limit_text} s")
    print("Baseline mode: official")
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
