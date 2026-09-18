#!/usr/bin/env python3

from __future__ import annotations

import argparse
import math
import re
import statistics
import sys
from dataclasses import dataclass
from pathlib import Path


OUTPUT_FILENAME = "vertex_insertion_timing_table.tex"
METHODS = (
    ("USNR", "UNIFORM_SINGLE_NO_REINSERT"),
    ("WSNR", "WEIGHTED_SINGLE_NO_REINSERT"),
    ("USWR", "UNIFORM_SINGLE_REINSERT"),
    ("WSWR", "WEIGHTED_SINGLE_REINSERT"),
    ("UAWR", "UNIFORM_ALL_REINSERT"),
    ("WAWR", "WEIGHTED_ALL_REINSERT"),
    ("UANR", "UNIFORM_ALL_NO_REINSERT"),
    ("WANR", "WEIGHTED_ALL_NO_REINSERT"),
)
METHOD_COLORS = {
    "UNIFORM_SINGLE_NO_REINSERT": "1f4e8c",
    "WEIGHTED_SINGLE_NO_REINSERT": "76b7eb",
    "UNIFORM_SINGLE_REINSERT": "1b7f3a",
    "WEIGHTED_SINGLE_REINSERT": "8bd17c",
    "UNIFORM_ALL_REINSERT": "7b3294",
    "WEIGHTED_ALL_REINSERT": "e377c2",
    "UNIFORM_ALL_NO_REINSERT": "d62728",
    "WEIGHTED_ALL_NO_REINSERT": "ff9f1a",
}
COMPARISON_DATASET_KEYS = ("gtsp", "baf", "mom")
FLOAT_PATTERN = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?"
RUNS_RE = re.compile(r"^\s*Runs\s*:\s*(\d+)\s*$")
SEED_RE = re.compile(r"^\s*===\s*Seed\s+(\d+)\s*===\s*$")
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
class DatasetConfig:
    key: str
    latex_label: str
    directory_name: str
    results_directory_name: str


DATASETS = (
    DatasetConfig(
        key="gtsp",
        latex_label=r"GTSP\_LIB",
        directory_name="gtsp_lib",
        results_directory_name="experiment_results_insert_vertex_limit_100runs",
    ),
    DatasetConfig(
        key="baf",
        latex_label=r"BAF\_LIB",
        directory_name="baf_lib",
        results_directory_name="experiment_results_insert_vertex_limit_100runs",
    ),
    DatasetConfig(
        key="mom",
        latex_label=r"MOM\_LIB",
        directory_name="mom_lib",
        results_directory_name="experiment_results_insert_vertex_limit_100runs",
    ),
    DatasetConfig(
        key="large",
        latex_label=r"LARGE\_LIB",
        directory_name="large_lib",
        results_directory_name="experiment_results_insert_vertex_limit_30runs",
    ),
)


@dataclass(frozen=True)
class RunEndpoint:
    elapsed_seconds: float
    vertex_insertions: int


@dataclass(frozen=True)
class TimingStatistics:
    elapsed_seconds: float
    vertex_insertions: int
    result_files: int
    runs: int

    @property
    def seconds_per_insertion(self) -> float:
        return self.elapsed_seconds / self.vertex_insertions


@dataclass(frozen=True)
class MethodTiming:
    abbreviation: str
    method_name: str
    by_dataset: dict[str, TimingStatistics]
    overall_seconds_per_insertion: float


def natural_key(text: str) -> list[object]:
    return [
        int(part) if part.isdigit() else part.lower()
        for part in re.split(r"(\d+)", text)
    ]


def parse_elapsed_seconds(raw_value: str) -> float | None:
    components = TIME_COMPONENT_RE.findall(raw_value)
    if not components:
        return None
    elapsed_seconds = sum(
        int(value) * TIME_FACTORS[unit] for value, unit in components
    )
    return elapsed_seconds if math.isfinite(elapsed_seconds) else None


def parse_result_file(path: Path) -> tuple[tuple[RunEndpoint, ...] | None, str | None]:
    declared_runs: int | None = None
    seed_numbers: list[int] = []
    run_endpoints: list[RunEndpoint] = []
    current_seed: int | None = None
    current_endpoint: RunEndpoint | None = None

    def finish_current_run() -> str | None:
        if current_seed is None:
            return None
        if current_endpoint is None:
            return f"seed {current_seed} has no timing trace"
        run_endpoints.append(current_endpoint)
        return None

    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if match := RUNS_RE.match(line):
                declared_runs = int(match.group(1))
                continue

            if match := SEED_RE.match(line):
                if reason := finish_current_run():
                    return None, reason
                current_seed = int(match.group(1))
                seed_numbers.append(current_seed)
                current_endpoint = None
                continue

            if current_seed is None:
                continue

            trace_match = TRACE_RE.match(line)
            if trace_match is None:
                continue

            elapsed_seconds = parse_elapsed_seconds(trace_match.group("time"))
            vertex_insertions = int(trace_match.group("insertions"))
            if elapsed_seconds is None or elapsed_seconds <= 0:
                return None, f"seed {current_seed} has a non-positive elapsed time"
            if vertex_insertions <= 0:
                return None, f"seed {current_seed} has no vertex insertions"
            if current_endpoint is not None:
                if elapsed_seconds < current_endpoint.elapsed_seconds:
                    return None, f"seed {current_seed} has decreasing elapsed times"
                if vertex_insertions < current_endpoint.vertex_insertions:
                    return None, f"seed {current_seed} has decreasing insertion counts"
            current_endpoint = RunEndpoint(elapsed_seconds, vertex_insertions)

    if reason := finish_current_run():
        return None, reason

    if not run_endpoints:
        return None, "no runs found"
    if len(seed_numbers) != len(set(seed_numbers)):
        return None, "duplicate seed numbers"
    if declared_runs is None:
        return None, "missing Runs value"
    if declared_runs != len(run_endpoints):
        return None, (
            f"declares {declared_runs} runs but contains {len(run_endpoints)}"
        )
    return tuple(run_endpoints), None


def collect_statistics(
    data_root: Path,
) -> tuple[dict[tuple[str, str], TimingStatistics], list[tuple[Path, str]]]:
    collected: dict[tuple[str, str], TimingStatistics] = {}
    skipped: list[tuple[Path, str]] = []

    for _abbreviation, method_name in METHODS:
        for dataset in DATASETS:
            method_directory = (
                data_root
                / dataset.directory_name
                / dataset.results_directory_name
                / method_name
            )
            if not method_directory.is_dir():
                if dataset.key in COMPARISON_DATASET_KEYS:
                    skipped.append(
                        (method_directory, "method results directory not found")
                    )
                continue

            elapsed_seconds = 0.0
            vertex_insertions = 0
            result_file_count = 0
            run_count = 0
            result_files = sorted(
                method_directory.glob("*.txt"),
                key=lambda path: natural_key(path.stem),
            )
            for result_file in result_files:
                endpoints, reason = parse_result_file(result_file)
                if endpoints is None:
                    skipped.append(
                        (result_file, reason or "could not parse result file")
                    )
                    continue
                elapsed_seconds += sum(
                    endpoint.elapsed_seconds for endpoint in endpoints
                )
                vertex_insertions += sum(
                    endpoint.vertex_insertions for endpoint in endpoints
                )
                result_file_count += 1
                run_count += len(endpoints)

            if result_file_count > 0 and vertex_insertions > 0:
                collected[(dataset.key, method_name)] = TimingStatistics(
                    elapsed_seconds=elapsed_seconds,
                    vertex_insertions=vertex_insertions,
                    result_files=result_file_count,
                    runs=run_count,
                )

    return collected, skipped


def calculate_method_timings(
    statistics_by_dataset: dict[tuple[str, str], TimingStatistics],
) -> list[MethodTiming]:
    method_timings: list[MethodTiming] = []
    for abbreviation, method_name in METHODS:
        missing_datasets = [
            dataset.latex_label
            for dataset in DATASETS
            if dataset.key in COMPARISON_DATASET_KEYS
            and (dataset.key, method_name) not in statistics_by_dataset
        ]
        if missing_datasets:
            raise ValueError(
                f"{method_name} has no valid results for: "
                + ", ".join(missing_datasets)
            )

        by_dataset = {
            dataset.key: statistics_by_dataset[(dataset.key, method_name)]
            for dataset in DATASETS
            if (dataset.key, method_name) in statistics_by_dataset
        }
        overall = statistics.fmean(
            by_dataset[dataset_key].seconds_per_insertion
            for dataset_key in COMPARISON_DATASET_KEYS
        )
        method_timings.append(
            MethodTiming(
                abbreviation=abbreviation,
                method_name=method_name,
                by_dataset=by_dataset,
                overall_seconds_per_insertion=overall,
            )
        )

    return sorted(
        method_timings,
        key=lambda timing: timing.overall_seconds_per_insertion,
        reverse=True,
    )


def format_nanoseconds(seconds: float) -> str:
    return f"{seconds * 1e9:.2f}"


def color_name(method_name: str) -> str:
    return "insertiontiming" + method_name.lower().replace("_", "")


def render_tex(method_timings: list[MethodTiming]) -> str:
    slowest_time = method_timings[0].overall_seconds_per_insertion
    column_timings = method_timings
    lines = [
        "% Generated by scripts/generate_vertex_insertion_timing_table.py.",
        "% For each run, the cumulative values at the last logged improvement are used.",
        "% Times and insertion counts are pooled within each library.",
        "% The overall mean gives equal weight to GTSP_LIB, BAF_LIB, and MOM_LIB.",
        "% LARGE_LIB is excluded from the overall mean because it contains only three variants.",
        "% Relative speed = slowest overall mean / variant overall mean.",
        *(
            f"\\definecolor{{{color_name(method_name)}}}{{HTML}}{{{METHOD_COLORS[method_name]}}}"
            for _abbreviation, method_name in METHODS
        ),
        r"\begin{table}[htbp]",
        r"\centering",
        r"\small",
        r"\begin{adjustbox}{max width=\linewidth}",
        r"\begin{tabular}{lrrrrrrrr}",
        r"\toprule",
        "Measure & "
        + " & ".join(
            (
                f"\\textcolor{{{color_name(timing.method_name)}}}"
                f"{{\\textbullet}}\\,{timing.abbreviation}"
            )
            for timing in column_timings
        )
        + r" \\",
        r"\midrule",
        "Overall time (ns) & "
        + " & ".join(
            format_nanoseconds(timing.overall_seconds_per_insertion)
            for timing in column_timings
        )
        + r" \\",
        "Relative speed & "
        + " & ".join(
            f"{slowest_time / timing.overall_seconds_per_insertion:.2f}"
            for timing in column_timings
        )
        + r" \\",
    ]

    lines.extend(
        [
            r"\bottomrule",
            r"\end{tabular}",
            r"\end{adjustbox}",
            r"\par",
            r"\vspace{0.5ex}",
            (
                r"\parbox{\linewidth}{\footnotesize\raggedright"
                r"\textit{Abbreviations:} U = uniform; W = weighted; S = single; "
                r"A = all; WR = with reinsertions; NR = no reinsertions.\par}"
            ),
            (
                r"\caption{Mean elapsed time per vertex insertion and relative "
                r"insertion speed for all eight \AKrr{variants}, ordered from the slowest "
                r"to the fastest. "
                r"For each run, the cumulative elapsed time and insertion count at "
                r"the last logged improvement are used. Times and counts are pooled "
                r"over all instances and runs within each library. The overall mean "
                r"assigns equal weight to GTSP\_LIB, BAF\_LIB, and MOM\_LIB, on "
                r"which all eight \AKrr{variants} were evaluated. LARGE\_LIB is excluded "
                r"from the overall mean because results are available only for USWR, "
                r"UAWR, and UANR. Relative speed "
                r"is computed with respect to the slowest \AKrr{variant}, whose speed is "
                r"normalised to $1$.}"
            ),
            r"\label{tab:vertex-insertion-timing}",
            r"\end{table}",
            "",
            "% Input coverage:",
        ]
    )
    for timing in method_timings:
        coverage = ", ".join(
            (
                f"{dataset.latex_label}: "
                f"{timing.by_dataset[dataset.key].result_files} instances, "
                f"{timing.by_dataset[dataset.key].runs} runs"
                if dataset.key in timing.by_dataset
                else f"{dataset.latex_label}: no results"
            )
            for dataset in DATASETS
        )
        lines.append(f"% {timing.abbreviation}: {coverage}")
    lines.extend(
        [
            "% Variant abbreviations:",
            "% USNR/WSNR = uniform/weighted single with no reinsertions.",
            "% USWR/WSWR = uniform/weighted single with reinsertions.",
            "% UAWR/WAWR = uniform/weighted all with reinsertions.",
            "% UANR/WANR = uniform/weighted all with no reinsertions.",
        ]
    )
    return "\n".join(lines)


def parse_args() -> argparse.Namespace:
    script_directory = Path(__file__).resolve().parent
    default_data_root = script_directory.parent / "data"
    default_output = script_directory / "generated" / OUTPUT_FILENAME
    parser = argparse.ArgumentParser(
        description=(
            "Generate a LaTeX table comparing the mean vertex-insertion time "
            "and relative speed of all eight variants."
        )
    )
    parser.add_argument(
        "--data-root",
        type=Path,
        default=default_data_root,
        help=f"Directory containing the four data libraries (default: {default_data_root})",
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
        help="Maximum number of skipped files or directories to print.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    data_root = args.data_root.expanduser().resolve()
    if not data_root.is_dir():
        raise SystemExit(f"Data root not found: {data_root}")

    statistics_by_dataset, skipped = collect_statistics(data_root)
    try:
        method_timings = calculate_method_timings(statistics_by_dataset)
    except ValueError as exc:
        raise SystemExit(str(exc)) from exc

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(render_tex(method_timings), encoding="utf-8")

    slowest_time = method_timings[0].overall_seconds_per_insertion
    for timing in method_timings:
        print(
            f"{timing.abbreviation}: "
            f"{format_nanoseconds(timing.overall_seconds_per_insertion)} ns/insertion, "
            f"relative speed {slowest_time / timing.overall_seconds_per_insertion:.2f}"
        )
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
