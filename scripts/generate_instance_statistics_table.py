#!/usr/bin/env python3

from __future__ import annotations

import argparse
import math
import re
import statistics
import sys
from dataclasses import dataclass
from pathlib import Path

from generate_average_error_table import MOM_INCLUDED_INSTANCES


OUTPUT_FILENAME = "instance_statistics_table.tex"
DEFAULT_METHOD = "UAWR"
PANEL_COUNT = 3
METHODS = {
    "USWR": ("UNIFORM_SINGLE_REINSERT", "uniform single with reinsertions"),
    "UAWR": ("UNIFORM_ALL_REINSERT", "uniform all with reinsertions"),
    "UANR": ("UNIFORM_ALL_NO_REINSERT", "uniform all without reinsertions"),
}
FLOAT_PATTERN = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?"
RUNS_RE = re.compile(r"^\s*Runs\s*:\s*(\d+)\s*$")
SEED_RE = re.compile(r"^\s*===\s*Seed\s+(\d+)\s*===\s*$")
SIZE_RE = re.compile(rf"\bSize:\s*({FLOAT_PATTERN})")
OFFICIAL_BEST_RE = re.compile(r"^\s*OfficialBest\s*:\s*(\S+)\s*$")


@dataclass(frozen=True)
class DatasetConfig:
    key: str
    label: str
    directory_name: str
    results_directory_name: str


DATASETS = (
    DatasetConfig(
        key="gtsp",
        label="GTSP",
        directory_name="gtsp_lib",
        results_directory_name="experiment_results_insert_vertex_limit_100runs",
    ),
    DatasetConfig(
        key="baf",
        label="BAF",
        directory_name="baf_lib",
        results_directory_name="experiment_results_insert_vertex_limit_100runs",
    ),
    DatasetConfig(
        key="mom",
        label="MOM",
        directory_name="mom_lib",
        results_directory_name="experiment_results_insert_vertex_limit_100runs",
    ),
    DatasetConfig(
        key="large",
        label="LARGE",
        directory_name="large_lib",
        results_directory_name="experiment_results_insert_vertex_limit_30runs",
    ),
)


@dataclass(frozen=True)
class ParsedResult:
    run_values: tuple[float, ...]
    official_best: float


@dataclass(frozen=True)
class InstanceStatistics:
    dataset_key: str
    dataset_label: str
    instance_name: str
    best_known_solution: float
    number_of_runs: int
    mean: float
    median: float
    best: float
    worst: float
    dispersion: float
    success_rate: float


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


def parse_result_file(path: Path) -> tuple[ParsedResult | None, str | None]:
    declared_runs: int | None = None
    official_best: float | None = None
    seed_numbers: list[int] = []
    run_values: list[float] = []
    current_seed: int | None = None
    current_run_value: float | None = None

    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            runs_match = RUNS_RE.match(line)
            if runs_match is not None:
                declared_runs = int(runs_match.group(1))
                continue

            seed_match = SEED_RE.match(line)
            if seed_match is not None:
                if current_seed is not None:
                    if current_run_value is None:
                        return None, f"seed {current_seed} has no Size value"
                    run_values.append(current_run_value)
                current_seed = int(seed_match.group(1))
                seed_numbers.append(current_seed)
                current_run_value = None
                continue

            if current_seed is not None:
                size_match = SIZE_RE.search(line)
                if size_match is not None:
                    current_run_value = parse_float(size_match.group(1))

            official_best_match = OFFICIAL_BEST_RE.match(line)
            if official_best_match is not None:
                official_best = parse_float(official_best_match.group(1))

    if current_seed is not None:
        if current_run_value is None:
            return None, f"seed {current_seed} has no Size value"
        run_values.append(current_run_value)

    if not run_values:
        return None, "no runs found"
    if len(seed_numbers) != len(set(seed_numbers)):
        return None, "duplicate seed numbers"
    if declared_runs is not None and declared_runs != len(run_values):
        return None, f"declares {declared_runs} runs but contains {len(run_values)}"
    if any(value <= 0 for value in run_values):
        return None, "contains a non-positive final solution value"
    if official_best is None or official_best <= 0:
        return None, "missing positive OfficialBest value"

    return ParsedResult(tuple(run_values), official_best), None


def calculate_statistics(
    dataset: DatasetConfig,
    instance_name: str,
    parsed: ParsedResult,
) -> InstanceStatistics:
    values = parsed.run_values
    successes = sum(value <= parsed.official_best for value in values)
    return InstanceStatistics(
        dataset_key=dataset.key,
        dataset_label=dataset.label,
        instance_name=instance_name,
        best_known_solution=parsed.official_best,
        number_of_runs=len(values),
        mean=statistics.fmean(values),
        median=statistics.median(values),
        best=min(values),
        worst=max(values),
        dispersion=statistics.pstdev(values),
        success_rate=100.0 * successes / len(values),
    )


def collect_statistics(
    data_root: Path,
    method_name: str,
) -> tuple[list[InstanceStatistics], list[tuple[Path, str]]]:
    records: list[InstanceStatistics] = []
    skipped: list[tuple[Path, str]] = []

    for dataset in DATASETS:
        method_directory = (
            data_root
            / dataset.directory_name
            / dataset.results_directory_name
            / method_name
        )
        if not method_directory.is_dir():
            skipped.append((method_directory, "method results directory not found"))
            continue

        result_files = sorted(
            method_directory.glob("*.txt"),
            key=lambda path: natural_key(path.stem),
        )
        for result_file in result_files:
            if (
                dataset.key == "mom"
                and result_file.stem not in MOM_INCLUDED_INSTANCES
            ):
                continue

            parsed, reason = parse_result_file(result_file)
            if parsed is None:
                skipped.append((result_file, reason or "could not parse result file"))
                continue
            records.append(
                calculate_statistics(dataset, result_file.stem, parsed)
            )

    return records, skipped


def latex_escape(text: str) -> str:
    replacements = {
        "\\": r"\textbackslash{}",
        "&": r"\&",
        "%": r"\%",
        "$": r"\$",
        "#": r"\#",
        "_": r"\_",
        "{": r"\{",
        "}": r"\}",
        "~": r"\textasciitilde{}",
        "^": r"\textasciicircum{}",
    }
    return "".join(replacements.get(character, character) for character in text)


def format_integer_value(value: float) -> str:
    if value.is_integer():
        return str(int(value))
    return f"{value:.2f}"


def format_decimal_value(value: float) -> str:
    return f"{value:.2f}"


def group_heading_count(records: list[InstanceStatistics]) -> int:
    return sum(
        index == 0 or record.dataset_key != records[index - 1].dataset_key
        for index, record in enumerate(records)
    )


def panel_display_height(records: list[InstanceStatistics]) -> int:
    return len(records) + group_heading_count(records)


def split_into_three_panels(
    records: list[InstanceStatistics],
) -> list[list[InstanceStatistics]]:
    if len(records) < PANEL_COUNT:
        raise ValueError(f"At least {PANEL_COUNT} records are required")

    best_cuts: tuple[int, int] | None = None
    best_score: tuple[int, int, int] | None = None
    for first_cut in range(1, len(records) - 1):
        first_panel = records[:first_cut]
        first_height = panel_display_height(first_panel)
        for second_cut in range(first_cut + 1, len(records)):
            heights = (
                first_height,
                panel_display_height(records[first_cut:second_cut]),
                panel_display_height(records[second_cut:]),
            )
            score = (
                max(heights),
                max(heights) - min(heights),
                sum(abs(height * PANEL_COUNT - sum(heights)) for height in heights),
            )
            if best_score is None or score < best_score:
                best_score = score
                best_cuts = (first_cut, second_cut)

    if best_cuts is None:
        raise RuntimeError("Could not divide records into table panels")
    first_cut, second_cut = best_cuts
    return [records[:first_cut], records[first_cut:second_cut], records[second_cut:]]


def render_record(record: InstanceStatistics) -> str:
    cells = (
        latex_escape(record.instance_name),
        format_integer_value(record.best_known_solution),
        str(record.number_of_runs),
        format_decimal_value(record.mean),
        format_decimal_value(record.median),
        format_integer_value(record.best),
        format_integer_value(record.worst),
        format_decimal_value(record.dispersion),
        f"{record.success_rate:.1f}",
    )
    return " & ".join(cells) + r" \\"


def render_panel(
    records: list[InstanceStatistics],
    previous_dataset_key: str | None,
) -> list[str]:
    lines = [
        r"\begin{minipage}[t]{0.332\textwidth}",
        r"\centering",
        r"\begin{adjustbox}{max width=\linewidth}",
        r"\begin{tabular}{@{}lrrrrrrrr@{}}",
        r"\toprule",
        r"Instance & BKS & $n$ & Mean & Med. & Best & Worst & SD & SR \\",
        r"\midrule",
    ]
    active_dataset_key: str | None = None
    for index, record in enumerate(records):
        if record.dataset_key != active_dataset_key:
            if active_dataset_key is not None:
                lines.append(r"\addlinespace[0.8pt]")
            continued = (
                index == 0
                and previous_dataset_key is not None
                and record.dataset_key == previous_dataset_key
            )
            suffix = " (continued)" if continued else ""
            lines.append(
                r"\multicolumn{9}{@{}l}{\textbf{"
                + latex_escape(record.dataset_label + suffix)
                + r"}} \\"
            )
            active_dataset_key = record.dataset_key
        lines.append(render_record(record))

    lines.extend(
        [
            r"\bottomrule",
            r"\end{tabular}",
            r"\end{adjustbox}",
            r"\end{minipage}%",
        ]
    )
    return lines


def render_tex(
    records: list[InstanceStatistics],
    method_alias: str,
) -> str:
    method_name, method_label = METHODS[method_alias]
    panels = split_into_three_panels(records)
    lines = [
        "% Generated by scripts/generate_instance_statistics_table.py.",
        "% Includable landscape table fragment for the MDPI document class.",
        "% The MDPI class provides \\startlandscape and \\finishlandscape.",
        "% Requires adjustbox and booktabs, which are already loaded by paper.tex.",
        "% Dispersion (SD) is the population standard deviation of final run costs.",
        (
            "% Success rate (SR) is the percentage of runs no worse than the "
            "best-known solution."
        ),
        r"\startlandscape",
        r"\begin{table}[H]",
        r"\centering",
        r"{\fontsize{5}{5.1}\selectfont",
        r"\setlength{\tabcolsep}{0.7pt}",
        r"\renewcommand{\arraystretch}{1}",
        r"\noindent",
    ]

    previous_dataset_key: str | None = None
    for panel_index, panel in enumerate(panels):
        if panel_index > 0:
            lines.append(r"\hfill%")
        lines.extend(render_panel(panel, previous_dataset_key))
        previous_dataset_key = panel[-1].dataset_key

    lines.extend(
        [
            r"}",
            r"\par\vspace{0.5mm}",
            (
                r"\caption{Per-instance solution statistics for "
                f"{latex_escape(method_alias)} ("
                f"\\texttt{{{latex_escape(method_name)}}}; "
                f"{latex_escape(method_label)}). "
                "BKS denotes the best-known solution, $n$ is the number of runs, "
                "SD is the population standard deviation of the final run costs, "
                "and SR is the percentage of runs whose final cost is no "
                "greater than BKS.}"
            ),
            r"\label{tab:instance-statistics}",
            r"\end{table}",
            r"\finishlandscape",
            "",
        ]
    )
    return "\n".join(lines)


def method_alias(raw_value: str) -> str:
    normalized = raw_value.strip().upper()
    if normalized in METHODS:
        return normalized
    for alias, (directory_name, _label) in METHODS.items():
        if normalized == directory_name:
            return alias
    supported = ", ".join(METHODS)
    raise argparse.ArgumentTypeError(f"unknown method {raw_value!r}; use {supported}")


def parse_args() -> argparse.Namespace:
    script_directory = Path(__file__).resolve().parent
    default_data_root = script_directory.parent / "data"
    default_output = script_directory / "generated" / OUTPUT_FILENAME
    parser = argparse.ArgumentParser(
        description=(
            "Generate an includable, one-page A4 landscape table of "
            "per-instance solution statistics."
        )
    )
    parser.add_argument(
        "--data-root",
        type=Path,
        default=default_data_root,
        help=(
            "Directory containing the benchmark libraries "
            f"(default: {default_data_root})"
        ),
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=default_output,
        help=f"Output .tex path (default: {default_output})",
    )
    parser.add_argument(
        "--method",
        type=method_alias,
        default=DEFAULT_METHOD,
        help="Method to report: USWR, UAWR, or UANR (default: UAWR)",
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

    directory_name, _method_label = METHODS[args.method]
    records, skipped = collect_statistics(data_root, directory_name)
    if not records:
        raise SystemExit("No result files could be parsed.")

    counts = {
        dataset.label: sum(
            record.dataset_key == dataset.key for record in records
        )
        for dataset in DATASETS
    }
    missing_datasets = [label for label, count in counts.items() if count == 0]
    if missing_datasets:
        raise SystemExit(
            "No records found for: " + ", ".join(missing_datasets)
        )

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(render_tex(records, args.method), encoding="utf-8")

    print(f"Method: {args.method} ({directory_name})")
    print(f"Instances: {len(records)}")
    print(
        "By library: "
        + ", ".join(f"{label}={count}" for label, count in counts.items())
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
