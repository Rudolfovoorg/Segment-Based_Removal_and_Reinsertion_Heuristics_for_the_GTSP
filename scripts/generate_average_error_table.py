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


RESULTS_DIR_NAME = "experiment_results_insert_vertex_limit_100runs"
OUTPUT_FILENAME = "average_error_table.tex"
# Labels are formatted for LaTeX, while keys and candidates identify directories.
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
    ("USWR", "UNIFORM_SINGLE_REINSERT"),
    ("UAWR", "UNIFORM_ALL_REINSERT"),
    ("UANR", "UNIFORM_ALL_NO_REINSERT"),
)
# The MOM comparison uses the same fixed subset of instances as the reference study.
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
SUMMARY_RE = re.compile(r"^\s*(Best|OfficialBest)\s*:\s*(\S+)\s*$")


# One record represents the result of one method on one benchmark instance.
@dataclass(frozen=True)
class SummaryRecord:
    dataset_label: str
    dataset_key: str
    instance_name: str
    method_name: str
    best: float
    official_best: float | None

    @property
    def instance_key(self) -> tuple[str, str]:
        return self.dataset_key, self.instance_name


def natural_key(text: str) -> list[object]:
    # Numeric fragments are compared as integers, for example instance2 before instance10.
    return [
        int(part) if part.isdigit() else part.lower()
        for part in re.split(r"(\d+)", text)
    ]


def parse_float(raw_value: str) -> float | None:
    try:
        return float(raw_value)
    except ValueError:
        return None


def parse_summary(path: Path) -> tuple[float | None, float | None]:
    best: float | None = None
    official_best: float | None = None

    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            # Other summary fields are irrelevant for the error calculation.
            match = SUMMARY_RE.match(line)
            if match is None:
                continue

            label, raw_value = match.groups()
            value = parse_float(raw_value)
            if label == "Best":
                best = value
            elif value is not None:
                official_best = value

    return best, official_best


def resolve_dataset_dir(data_root: Path, candidates: tuple[str, ...]) -> Path | None:
    # Candidate names support both the current and legacy dataset layouts.
    for dirname in candidates:
        candidate = data_root / dirname
        if candidate.is_dir():
            return candidate
    return None


def collect_records(
    data_root: Path,
    results_dir_name: str,
) -> tuple[list[SummaryRecord], list[tuple[Path, str]]]:
    records: list[SummaryRecord] = []
    skipped: list[tuple[Path, str]] = []

    # Keep missing directories and invalid files non-fatal so other datasets remain usable.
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
                # Exclude MOM instances that are not part of the selected comparison set.
                if (
                    dataset_key == "mom"
                    and result_file.stem not in MOM_INCLUDED_INSTANCES
                ):
                    continue

                best, official_best = parse_summary(result_file)
                if best is None or best <= 0:
                    skipped.append((result_file, "missing positive Best value"))
                    continue

                records.append(
                    SummaryRecord(
                        dataset_label=dataset_label,
                        dataset_key=dataset_key,
                        instance_name=result_file.stem,
                        method_name=method_dir.name,
                        best=best,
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
        # Repeated summaries should agree; taking the minimum is robust to stale values.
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

        # Express the relative excess over the official best value as a percentage.
        error = 100.0 * ((record.best - baseline) / baseline)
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


def caption() -> str:
    return (
        "Average percentage error from the best solution for each benchmark "
        "library. For USWR, UAWR, and UANR, the error is computed as "
        "$100((x-x^*)/x^*)$, where $x$ is the best solution found by the "
        "method and $x^*$ is the official best-known solution."
    )


def render_tex(
    averages: dict[tuple[str, str], float],
    counts: dict[tuple[str, str], int],
) -> str:
    # Reference values are fixed, while the final three columns come from result files.
    headers = ("Dataset", *REFERENCE_HEADERS, *(header for header, _ in COMPUTED_METHODS))
    column_format = "l" + "r" * (len(headers) - 1)
    lines = [
        "% Generated by scripts/generate_average_error_table.py.",
        "% Error is 100*((found_solution - best_solution)/best_solution).",
        "% USWR = uniform single with reinsertions; UAWR = uniform all with reinsertions; UANR = uniform all no reinsertions.",
        "\\begin{table}[htbp]",
        "\\centering",
        "\\small",
        f"\\begin{{tabular}}{{{column_format}}}",
        "\\hline",
        " & ".join(headers) + r" \\",
        "\\hline",
    ]

    for dataset_label, _dataset_key, _candidates in DATASETS:
        row = [dataset_label, *REFERENCE_ERRORS[dataset_label]]
        for _header, method_name in COMPUTED_METHODS:
            row.append(format_error(averages.get((dataset_label, method_name))))
        lines.append(" & ".join(row) + r" \\")

    lines.extend(
        [
            "\\hline",
            "\\end{tabular}",
            f"\\caption{{{caption()}}}",
            "\\label{tab:average-error-comparison}",
            "\\end{table}",
            "",
            "% Number of instances used for computed columns:",
        ]
    )
    # Store sample sizes as TeX comments without adding columns to the published table.
    for dataset_label, _dataset_key, _candidates in DATASETS:
        count_parts = [
            f"{header}: {counts.get((dataset_label, method_name), 0)}"
            for header, method_name in COMPUTED_METHODS
        ]
        lines.append(f"% {dataset_label}: " + ", ".join(count_parts))

    return "\n".join(lines)


def parse_args() -> argparse.Namespace:
    # Defaults are relative to the repository rather than the caller's working directory.
    script_dir = Path(__file__).resolve().parent
    default_data_root = script_dir.parent / "data"
    default_output = script_dir / "generated" / OUTPUT_FILENAME

    parser = argparse.ArgumentParser(
        description="Generate a LaTeX table of average percentage errors."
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
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    data_root = args.data_root.expanduser().resolve()
    if not data_root.is_dir():
        raise SystemExit(f"Data root not found: {data_root}")

    # Parse all available summaries before deriving shared official baselines.
    records, skipped = collect_records(
        data_root,
        args.results_dir_name,
    )
    if not records:
        raise SystemExit("No result summaries could be parsed.")

    averages, counts = average_errors(records)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(render_tex(averages, counts), encoding="utf-8")

    # Report skipped inputs separately because they may indicate incomplete experiments.
    print(f"Parsed result summaries: {len(records)}")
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
