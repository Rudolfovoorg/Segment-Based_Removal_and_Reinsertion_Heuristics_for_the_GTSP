#!/usr/bin/env python3

from __future__ import annotations

import argparse
import re
from dataclasses import dataclass
from decimal import Decimal, InvalidOperation
from pathlib import Path


SUMMARY_RE = re.compile(r"^\s*(Best|OfficialBest)\s*:\s*(\S+)\s*$")


@dataclass(frozen=True)
class ResultRecord:
    path: Path
    experiment_root: Path
    best: Decimal
    official_best: Decimal

    @property
    def method(self) -> str:
        try:
            return self.path.relative_to(self.experiment_root).parts[0]
        except (IndexError, ValueError):
            return ""

    @property
    def instance(self) -> str:
        return self.path.stem

    @property
    def improvement(self) -> Decimal:
        return self.official_best - self.best


def natural_key(text: str) -> list[object]:
    return [int(part) if part.isdigit() else part.lower() for part in re.split(r"(\d+)", text)]


def find_experiment_roots(root: Path) -> list[Path]:
    return sorted(
        [path for path in root.rglob("*") if path.is_dir() and path.name.startswith("experiment_results")],
        key=lambda path: natural_key(path.relative_to(root).as_posix()),
    )


def parse_summary_values(path: Path) -> tuple[Decimal | None, Decimal | None]:
    best: Decimal | None = None
    official_best: Decimal | None = None

    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            match = SUMMARY_RE.match(line)
            if not match:
                continue

            label, raw_value = match.groups()
            try:
                value = Decimal(raw_value)
            except InvalidOperation as exc:
                raise ValueError(f"Invalid {label} value: {raw_value}") from exc

            if label == "Best":
                best = value
            else:
                official_best = value

    return best, official_best


def collect_records(experiment_roots: list[Path]) -> tuple[list[ResultRecord], list[tuple[Path, str]], int]:
    records: list[ResultRecord] = []
    skipped: list[tuple[Path, str]] = []
    file_count = 0

    for experiment_root in experiment_roots:
        result_files = sorted(
            experiment_root.rglob("*.txt"),
            key=lambda path: natural_key(path.relative_to(experiment_root).as_posix()),
        )
        for result_file in result_files:
            file_count += 1
            try:
                best, official_best = parse_summary_values(result_file)
            except ValueError as exc:
                skipped.append((result_file, str(exc)))
                continue

            missing = []
            if best is None:
                missing.append("Best")
            if official_best is None:
                missing.append("OfficialBest")
            if missing:
                skipped.append((result_file, f"missing {', '.join(missing)}"))
                continue

            records.append(
                ResultRecord(
                    path=result_file,
                    experiment_root=experiment_root,
                    best=best,
                    official_best=official_best,
                )
            )

    return records, skipped, file_count


def format_decimal(value: Decimal) -> str:
    return format(value.normalize(), "f")


def print_surpassed(records: list[ResultRecord], root: Path) -> None:
    surpassed = sorted(
        [record for record in records if record.best < record.official_best],
        key=lambda record: (
            natural_key(record.experiment_root.relative_to(root).as_posix()),
            natural_key(record.method),
            natural_key(record.instance),
        ),
    )

    if not surpassed:
        print("No Best value surpassed OfficialBest.")
        return

    print(f"Best surpassed OfficialBest in {len(surpassed)} result file(s):")
    print(
        f"{'Experiment':36} {'Method':28} {'Instance':18} "
        f"{'Best':>14} {'OfficialBest':>14} {'Improvement':>14}"
    )
    print("-" * 132)
    for record in surpassed:
        print(
            f"{record.experiment_root.relative_to(root).as_posix():36} "
            f"{record.method:28} "
            f"{record.instance:18} "
            f"{format_decimal(record.best):>14} "
            f"{format_decimal(record.official_best):>14} "
            f"{format_decimal(record.improvement):>14}"
        )


def print_skipped(skipped: list[tuple[Path, str]], root: Path, limit: int) -> None:
    if not skipped:
        return

    print()
    print(f"Skipped {len(skipped)} file(s) because Best or OfficialBest could not be parsed:")
    for path, reason in skipped[:limit]:
        print(f"  {path.relative_to(root)}: {reason}")
    if len(skipped) > limit:
        print(f"  ... {len(skipped) - limit} more")


def main() -> None:
    default_root = Path(__file__).resolve().parent

    parser = argparse.ArgumentParser(
        description=(
            "Scan all experiment_results* folders under data and report cases where "
            "Best is lower than OfficialBest."
        )
    )
    parser.add_argument(
        "root",
        nargs="?",
        type=Path,
        default=default_root,
        help="Root directory to scan. Defaults to this script's data directory.",
    )
    parser.add_argument(
        "--skip-limit",
        type=int,
        default=20,
        help="Maximum number of skipped files to print.",
    )
    args = parser.parse_args()

    root = args.root.resolve()
    if not root.is_dir():
        raise SystemExit(f"Root directory not found: {root}")

    experiment_roots = find_experiment_roots(root)
    if not experiment_roots:
        raise SystemExit(f"No experiment_results* directories found under: {root}")

    records, skipped, file_count = collect_records(experiment_roots)

    print(f"Scanned root: {root}")
    print(f"Experiment result directories: {len(experiment_roots)}")
    for experiment_root in experiment_roots:
        print(f"  {experiment_root.relative_to(root)}")
    print(f"Text files scanned: {file_count}")
    print(f"Files with Best and OfficialBest: {len(records)}")
    print()
    print_surpassed(records, root)
    print_skipped(skipped, root, args.skip_limit)


if __name__ == "__main__":
    main()
