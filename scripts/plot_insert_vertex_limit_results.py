#!/usr/bin/env python3

from __future__ import annotations

import argparse
import math
import os
import re
import statistics
import sys
import tempfile
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "matplotlib-cache"))

try:
    import matplotlib.pyplot as plt
except ImportError as exc:  # pragma: no cover - exercised only when dependency is missing.
    raise SystemExit("matplotlib is required to run this script.") from exc


RESULTS_DIR_NAME = "experiment_results_insert_vertex_limit_100runs"
DATASET_DIRS = {
    "gtsp": ("gtsp_lib", "gtsp"),
    "mom": ("mom_lib", "mom"),
    "baf": ("baf_lib", "baf"),
}
RUNTIME_K_SQUARED_POINT = -1.0
RUNTIME_NK_POINT = 0.0
RUNTIME_NSK_POINT = 1.0
RUNTIME_MAJOR_EXPONENTS = (
    RUNTIME_K_SQUARED_POINT,
    RUNTIME_NK_POINT,
    RUNTIME_NSK_POINT,
    1.5,
    2.0,
    2.5,
)
RUNTIME_INTERVAL_STEPS = 10


def runtime_plot_points(
    major_points: tuple[float, ...],
    interval_steps: int,
) -> tuple[float, ...]:
    points: list[float] = []
    for start, end in zip(major_points, major_points[1:]):
        for step in range(interval_steps + 1):
            if points and step == 0:
                continue
            fraction = step / interval_steps
            points.append(round(start + (end - start) * fraction, 10))
    return tuple(points)


RUNTIME_PLOT_EXPONENTS = runtime_plot_points(
    RUNTIME_MAJOR_EXPONENTS,
    RUNTIME_INTERVAL_STEPS,
)
RUNTIME_LABELS = {
    RUNTIME_K_SQUARED_POINT: r"$k^2$",
    RUNTIME_NK_POINT: r"$n k$",
    1.0: r"$n s k$",
    1.5: r"$n s k^{1.5}$",
    2.0: r"$n s k^2$",
    2.5: r"$n s k^{2.5}$",
}
ROBUST_Y_LIMIT_PERCENTILE = 0.975
METHOD_ORDER = {
    "UNIFORM_SINGLE_NO_REINSERT": 0,
    "WEIGHTED_SINGLE_NO_REINSERT": 1,
    "UNIFORM_SINGLE_REINSERT": 2,
    "WEIGHTED_SINGLE_REINSERT": 3,
    "UNIFORM_ALL_REINSERT": 4,
    "WEIGHTED_ALL_REINSERT": 5,
    "UNIFORM_ALL_NO_REINSERT": 6,
    "WEIGHTED_ALL_NO_REINSERT": 7,
}
METHOD_COLORS = {
    "UNIFORM_SINGLE_NO_REINSERT": "#1f4e8c",   # dark blue
    "WEIGHTED_SINGLE_NO_REINSERT": "#76b7eb",  # light blue
    "UNIFORM_SINGLE_REINSERT": "#1b7f3a",      # dark green
    "WEIGHTED_SINGLE_REINSERT": "#8bd17c",     # light green
    "UNIFORM_ALL_REINSERT": "#7b3294",         # purple
    "WEIGHTED_ALL_REINSERT": "#e377c2",        # pink
    "UNIFORM_ALL_NO_REINSERT": "#d62728",                  # red
    "WEIGHTED_ALL_NO_REINSERT": "#ff9f1a",                 # orange
}
METHOD_LABELS = {
    "UNIFORM_SINGLE_NO_REINSERT": "Uniform single no reinsert",
    "WEIGHTED_SINGLE_NO_REINSERT": "Weighted single no reinsert",
    "UNIFORM_SINGLE_REINSERT": "Uniform single reinsert",
    "WEIGHTED_SINGLE_REINSERT": "Weighted single reinsert",
    "UNIFORM_ALL_REINSERT": "Uniform all reinsert",
    "WEIGHTED_ALL_REINSERT": "Weighted all reinsert",
    "UNIFORM_ALL_NO_REINSERT": "Uniform all no reinsert",
    "WEIGHTED_ALL_NO_REINSERT": "Weighted all no reinsert",
}
DISTRIBUTION_GRID_METHODS = (
    (
        "UNIFORM_SINGLE_NO_REINSERT",
        "UNIFORM_SINGLE_REINSERT",
        "UNIFORM_ALL_REINSERT",
        "UNIFORM_ALL_NO_REINSERT",
    ),
    (
        "WEIGHTED_SINGLE_NO_REINSERT",
        "WEIGHTED_SINGLE_REINSERT",
        "WEIGHTED_ALL_REINSERT",
        "WEIGHTED_ALL_NO_REINSERT",
    ),
)

INSERT_VERTEX_LIMIT_RE = re.compile(r"^\s*InsertVertexLimit\s*:\s*(\d+)\s*$")
SEED_RE = re.compile(r"^\s*=== Seed\s+\d+\s+===\s*$")
SIZE_RE = re.compile(r"\bSize:\s*(-?\d+(?:\.\d+)?)")
SUMMARY_BEST_RE = re.compile(r"^\s*Best\s*:\s*(-?\d+(?:\.\d+)?)\s*$")
OFFICIAL_BEST_RE = re.compile(r"^\s*OfficialBest\s*:\s*(-?\d+(?:\.\d+)?)\s*$")
VERTEX_INSERTIONS_RE = re.compile(r"\bVertex insertions:\s*(\d+)")
METADATA_RE = re.compile(r"^\s*(N|M|DIMENSION|GTSP_SETS)\s*:?\s*(\d+)\b", re.IGNORECASE)


@dataclass(frozen=True)
class MethodKey:
    name: str

    @property
    def label(self) -> str:
        return METHOD_LABELS.get(self.name, self.name.replace("_", " ").title())

    @property
    def color(self) -> str:
        return METHOD_COLORS.get(self.name, "black")


@dataclass(frozen=True)
class InstanceResult:
    dataset: str
    instance_name: str
    method: MethodKey
    vertex_count: int
    cluster_count: int
    max_cluster_size: int
    insert_vertex_limit: int | None
    summary_best: float | None
    official_best: float | None
    runs: tuple[tuple[tuple[int, float], ...], ...]

    @property
    def instance_key(self) -> tuple[str, str]:
        return (self.dataset, self.instance_name)


def natural_key(text: str) -> list[object]:
    return [int(part) if part.isdigit() else part.lower() for part in re.split(r"(\d+)", text)]


def mean(values: list[float]) -> float:
    return statistics.fmean(values) if values else math.nan


def percentile(values: list[float], pct: float) -> float:
    if not values:
        return math.nan
    if len(values) == 1:
        return values[0]

    ordered = sorted(values)
    position = (len(ordered) - 1) * pct
    lower = math.floor(position)
    upper = math.ceil(position)
    if lower == upper:
        return ordered[lower]

    fraction = position - lower
    return ordered[lower] * (1.0 - fraction) + ordered[upper] * fraction


def dataset_balanced_mean(values_by_dataset: dict[str, list[float]]) -> float:
    dataset_means = [mean(values) for values in values_by_dataset.values() if values]
    return mean(dataset_means)


def dataset_balanced_percentile(
    values_by_dataset: dict[str, list[float]],
    pct: float,
) -> float:
    dataset_percentiles = [
        percentile(values, pct)
        for values in values_by_dataset.values()
        if values
    ]
    return mean(dataset_percentiles)


def method_sort_key(method: MethodKey) -> tuple[object, ...]:
    return (METHOD_ORDER.get(method.name, 99), method.name)


def method_start_runtime_point(method: MethodKey) -> float:
    if method.name.endswith("_ALL_NO_REINSERT"):
        return RUNTIME_NK_POINT
    if method.name.endswith("_NO_REINSERT"):
        return RUNTIME_K_SQUARED_POINT
    if method.name.endswith("_SINGLE_REINSERT"):
        return RUNTIME_NK_POINT
    if method.name.endswith("_ALL_REINSERT"):
        return RUNTIME_NSK_POINT
    return RUNTIME_NSK_POINT


def method_is_active_at_runtime_point(method: MethodKey, runtime_point: float) -> bool:
    return runtime_point >= method_start_runtime_point(method)


def parse_method_name(name: str) -> MethodKey | None:
    if name in METHOD_ORDER:
        return MethodKey(name)
    return None


def parse_metadata(path: Path) -> tuple[int, int, int]:
    vertex_count: int | None = None
    cluster_count: int | None = None
    max_cluster_size: int | None = None
    lines: list[str] = []

    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for raw_line in handle:
            lines.append(raw_line)
            match = METADATA_RE.match(raw_line)
            if match is None:
                continue

            key = match.group(1).upper()
            value = int(match.group(2))
            if key in {"N", "DIMENSION"}:
                vertex_count = value
            elif key in {"M", "GTSP_SETS"}:
                cluster_count = value

    if vertex_count is None or cluster_count is None:
        raise ValueError(f"missing vertex or cluster count in {path}")

    for index, raw_line in enumerate(lines):
        section_name = raw_line.strip().rstrip(":").upper()
        if section_name != "GTSP_SET_SECTION":
            continue

        cluster_sizes: list[int] = []
        for set_line in lines[index + 1:]:
            stripped = set_line.strip()
            if not stripped or stripped.upper() == "EOF":
                continue
            values = [int(part) for part in stripped.split()]
            if not values:
                continue
            cluster_sizes.append(sum(1 for value in values[1:] if value != -1))

        if cluster_sizes:
            max_cluster_size = max(cluster_sizes)
        break

    if max_cluster_size is None:
        for index, raw_line in enumerate(lines):
            if not raw_line.strip().upper().startswith("TRIANGLE"):
                continue

            cluster_sizes = []
            for set_line in lines[index + 1:index + 1 + cluster_count]:
                values = [int(part) for part in set_line.strip().split()]
                if not values:
                    continue
                cluster_sizes.append(values[0])

            if len(cluster_sizes) == cluster_count:
                max_cluster_size = max(cluster_sizes)
            break

    if max_cluster_size is None or max_cluster_size <= 0:
        raise ValueError(f"missing maximum cluster size in {path}")

    return vertex_count, cluster_count, max_cluster_size


def fallback_metadata_from_name(instance_name: str) -> tuple[int, int, int]:
    cleaned = instance_name
    if cleaned.lower().startswith("baf"):
        cleaned = cleaned[3:]

    numbers = [int(part) for part in re.findall(r"\d+", cleaned)]
    if len(numbers) < 2:
        raise ValueError(f"could not infer metadata from instance name {instance_name!r}")

    cluster_count = numbers[0]
    vertex_count = max(numbers[1:])
    max_cluster_size = max(1, math.ceil(vertex_count / cluster_count))
    return vertex_count, cluster_count, max_cluster_size


def find_metadata(data_dir: Path, instance_name: str) -> tuple[int, int, int]:
    candidates = [
        data_dir / "InstancesText" / f"{instance_name}.txt",
        data_dir / "InstancesText" / f"{instance_name}.gtsp",
        data_dir / "INSTANCES" / f"{instance_name}.gtsp",
        data_dir / "INSTANCES" / f"{instance_name}.txt",
    ]

    for candidate in candidates:
        if not candidate.is_file():
            continue
        try:
            return parse_metadata(candidate)
        except ValueError as exc:
            print(f"Warning: {exc}", file=sys.stderr)

    return fallback_metadata_from_name(instance_name)


def parse_result_file(path: Path, dataset: str, data_dir: Path, method: MethodKey) -> InstanceResult:
    insert_vertex_limit: int | None = None
    summary_best: float | None = None
    official_best: float | None = None
    runs: list[list[tuple[int, float]]] = []
    current_run: list[tuple[int, float]] | None = None

    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for raw_line in handle:
            if match := INSERT_VERTEX_LIMIT_RE.match(raw_line):
                insert_vertex_limit = int(match.group(1))
                continue

            if match := SUMMARY_BEST_RE.match(raw_line):
                summary_best = float(match.group(1))
                continue

            if match := OFFICIAL_BEST_RE.match(raw_line):
                official_best = float(match.group(1))
                continue

            if SEED_RE.match(raw_line):
                if current_run is not None:
                    runs.append(current_run)
                current_run = []
                continue

            if current_run is None:
                continue

            size_match = SIZE_RE.search(raw_line)
            insertions_match = VERTEX_INSERTIONS_RE.search(raw_line)
            if size_match is None or insertions_match is None:
                continue

            current_run.append((int(insertions_match.group(1)), float(size_match.group(1))))

    if current_run is not None:
        runs.append(current_run)

    cleaned_runs = [tuple(sorted(run, key=lambda point: point[0])) for run in runs if run]
    if not cleaned_runs:
        raise ValueError("missing seed traces")

    vertex_count, cluster_count, max_cluster_size = find_metadata(data_dir, path.stem)
    return InstanceResult(
        dataset=dataset,
        instance_name=path.stem,
        method=method,
        vertex_count=vertex_count,
        cluster_count=cluster_count,
        max_cluster_size=max_cluster_size,
        insert_vertex_limit=insert_vertex_limit,
        summary_best=summary_best,
        official_best=official_best,
        runs=tuple(cleaned_runs),
    )


def resolve_dataset_dir(data_root: Path, dataset: str) -> Path | None:
    for dirname in DATASET_DIRS[dataset]:
        candidate = data_root / dirname
        if candidate.is_dir():
            return candidate
    return None


def load_dataset(
    data_root: Path,
    dataset: str,
    results_dir_name: str = RESULTS_DIR_NAME,
) -> tuple[list[InstanceResult], list[tuple[Path, str]]]:
    data_dir = resolve_dataset_dir(data_root, dataset)
    if data_dir is None:
        return [], [(data_root / DATASET_DIRS[dataset][0], "dataset directory not found")]

    results_dir = data_dir / results_dir_name
    if not results_dir.is_dir():
        return [], [(results_dir, "results directory not found")]

    results: list[InstanceResult] = []
    skipped: list[tuple[Path, str]] = []
    method_dirs = sorted([path for path in results_dir.iterdir() if path.is_dir()], key=lambda path: natural_key(path.name))

    for method_dir in method_dirs:
        method = parse_method_name(method_dir.name)
        if method is None:
            continue

        for result_file in sorted(method_dir.glob("*.txt"), key=lambda path: natural_key(path.name)):
            try:
                results.append(parse_result_file(result_file, dataset, data_dir, method))
            except ValueError as exc:
                skipped.append((result_file, str(exc)))

    return results, skipped


def best_run_value(run: tuple[tuple[int, float], ...]) -> float:
    return min(value for _insertions, value in run)


def final_best_value(result: InstanceResult) -> float:
    run_best = min(best_run_value(run) for run in result.runs)
    if result.summary_best is None:
        return run_best
    return min(result.summary_best, run_best)


def compute_baselines(results: list[InstanceResult]) -> dict[tuple[str, str], float]:
    baselines: dict[tuple[str, str], float] = {}
    for result in results:
        value = final_best_value(result)
        if value <= 0:
            continue
        key = result.instance_key
        baselines[key] = min(value, baselines.get(key, value))
    return baselines


def compute_official_baselines(results: list[InstanceResult]) -> dict[tuple[str, str], float]:
    baselines: dict[tuple[str, str], float] = {}
    for result in results:
        value = result.official_best
        if value is None or value <= 0:
            continue
        key = result.instance_key
        baselines[key] = min(value, baselines.get(key, value))
    return baselines


def insertion_budget(result: InstanceResult, exponent: float) -> int:
    if exponent == RUNTIME_K_SQUARED_POINT:
        budget = int(result.cluster_count ** 2)
    elif exponent == RUNTIME_NK_POINT:
        budget = int(result.vertex_count * result.cluster_count)
    elif exponent < RUNTIME_NK_POINT:
        lower_budget = result.cluster_count ** 2
        upper_budget = result.vertex_count * result.cluster_count
        fraction = (exponent - RUNTIME_K_SQUARED_POINT) / (
            RUNTIME_NK_POINT - RUNTIME_K_SQUARED_POINT
        )
        budget = int(lower_budget + (upper_budget - lower_budget) * fraction)
    elif exponent < RUNTIME_NSK_POINT:
        lower_budget = result.vertex_count * result.cluster_count
        upper_budget = (
            result.vertex_count
            * result.max_cluster_size
            * result.cluster_count
        )
        fraction = (exponent - RUNTIME_NK_POINT) / (
            RUNTIME_NSK_POINT - RUNTIME_NK_POINT
        )
        budget = int(lower_budget + (upper_budget - lower_budget) * fraction)
    else:
        budget = int(
            result.vertex_count
            * result.max_cluster_size
            * (result.cluster_count ** exponent)
        )
    if result.insert_vertex_limit is not None:
        budget = min(budget, result.insert_vertex_limit)
    return max(0, budget)


def best_so_far_at_budget(
    run: tuple[tuple[int, float], ...],
    budget: int,
) -> float | None:
    best = math.inf
    seen_at_or_before_budget = False

    for vertex_insertions, value in run:
        if vertex_insertions > budget:
            break
        best = min(best, value)
        seen_at_or_before_budget = True

    return best if seen_at_or_before_budget else None


def median_best_so_far(result: InstanceResult, exponent: float) -> float | None:
    budget = insertion_budget(result, exponent)
    values = [
        value
        for run in result.runs
        if (value := best_so_far_at_budget(run, budget)) is not None
    ]
    if not values:
        return None
    return statistics.median(values)


def run_gaps_at_budget(
    result: InstanceResult,
    exponent: float,
    baselines: dict[tuple[str, str], float],
) -> list[float]:
    baseline = baselines.get(result.instance_key)
    if baseline is None or baseline <= 0:
        return []

    budget = insertion_budget(result, exponent)
    gaps = []
    for run in result.runs:
        value = best_so_far_at_budget(run, budget)
        if value is not None:
            gaps.append(100.0 * ((value / baseline) - 1.0))
    return gaps


def median_gap_at_budget(
    result: InstanceResult,
    exponent: float,
    baselines: dict[tuple[str, str], float],
) -> float | None:
    baseline = baselines.get(result.instance_key)
    if baseline is None or baseline <= 0:
        return None

    value = median_best_so_far(result, exponent)
    if value is None:
        return None
    return 100.0 * ((value / baseline) - 1.0)


def aggregate_runtime_series(
    results: list[InstanceResult],
    baselines: dict[tuple[str, str], float],
) -> dict[MethodKey, list[float]]:
    gaps_by_method: dict[MethodKey, dict[float, dict[str, list[float]]]] = defaultdict(
        lambda: defaultdict(lambda: defaultdict(list))
    )

    for result in results:
        for exponent in RUNTIME_PLOT_EXPONENTS:
            if not method_is_active_at_runtime_point(result.method, exponent):
                continue
            gap = median_gap_at_budget(result, exponent, baselines)
            if gap is not None:
                gaps_by_method[result.method][exponent][result.dataset].append(gap)

    return {
        method: [
            dataset_balanced_mean(exponent_gaps[exponent])
            for exponent in RUNTIME_PLOT_EXPONENTS
        ]
        for method, exponent_gaps in gaps_by_method.items()
    }


def aggregate_cluster_series(
    results: list[InstanceResult],
    baselines: dict[tuple[str, str], float],
) -> dict[float, dict[MethodKey, list[tuple[int, float]]]]:
    grouped: dict[float, dict[MethodKey, dict[int, dict[str, list[float]]]]] = {
        exponent: defaultdict(lambda: defaultdict(lambda: defaultdict(list)))
        for exponent in RUNTIME_MAJOR_EXPONENTS
    }

    for result in results:
        for exponent in RUNTIME_MAJOR_EXPONENTS:
            if not method_is_active_at_runtime_point(result.method, exponent):
                continue
            gap = median_gap_at_budget(result, exponent, baselines)
            if gap is not None:
                grouped[exponent][result.method][result.cluster_count][
                    result.dataset
                ].append(gap)

    series: dict[float, dict[MethodKey, list[tuple[int, float]]]] = {}
    for exponent, method_groups in grouped.items():
        series[exponent] = {
            method: [
                (cluster_count, dataset_balanced_mean(dataset_values))
                for cluster_count, dataset_values in sorted(cluster_groups.items())
            ]
            for method, cluster_groups in method_groups.items()
        }
    return series


def aggregate_method_distribution(
    results: list[InstanceResult],
    baselines: dict[tuple[str, str], float],
) -> dict[MethodKey, dict[float, tuple[float, float, float]]]:
    values: dict[MethodKey, dict[float, dict[str, list[float]]]] = defaultdict(
        lambda: defaultdict(lambda: defaultdict(list))
    )
    for result in results:
        for exponent in RUNTIME_PLOT_EXPONENTS:
            if not method_is_active_at_runtime_point(result.method, exponent):
                continue
            values[result.method][exponent][result.dataset].extend(
                run_gaps_at_budget(result, exponent, baselines)
            )

    return {
        method: {
            exponent: (
                dataset_balanced_percentile(exponent_values[exponent], 0.25),
                dataset_balanced_percentile(exponent_values[exponent], 0.50),
                dataset_balanced_percentile(exponent_values[exponent], 0.75),
            )
            for exponent in RUNTIME_PLOT_EXPONENTS
        }
        for method, exponent_values in values.items()
    }


def selected_title(datasets: list[str]) -> str:
    return " + ".join(dataset.upper() for dataset in datasets)


def runtime_label(exponent: float) -> str:
    return RUNTIME_LABELS.get(exponent, rf"$n s k^{{{exponent:g}}}$")


def runtime_axis_position(exponent: float) -> float:
    if exponent <= RUNTIME_NSK_POINT:
        return exponent - RUNTIME_K_SQUARED_POINT
    return 2.0 + (exponent - RUNTIME_NSK_POINT) / 0.5


def runtime_axis_positions(exponents: tuple[float, ...]) -> list[float]:
    return [runtime_axis_position(exponent) for exponent in exponents]


def positive_y_limit(values: list[float], pad_ratio: float = 0.08) -> tuple[float, float]:
    finite = [value for value in values if math.isfinite(value)]
    if not finite:
        return 0.0, 1.0

    max_value = max(finite)
    if max_value <= 0:
        return 0.0, 1.0
    return 0.0, max_value * (1.0 + pad_ratio)


def robust_positive_y_limit(values: list[float], pad_ratio: float = 0.12) -> tuple[float, float]:
    finite = [value for value in values if math.isfinite(value)]
    if not finite:
        return 0.0, 1.0

    cap = percentile(finite, ROBUST_Y_LIMIT_PERCENTILE)
    if cap <= 0:
        return 0.0, 1.0
    return 0.0, cap * (1.0 + pad_ratio)


def plot_runtime_figure(
    runtime_series: dict[MethodKey, list[float]],
    datasets: list[str],
) -> None:
    fig, ax = plt.subplots(figsize=(10, 6))
    x_values = runtime_axis_positions(RUNTIME_PLOT_EXPONENTS)

    for method in sorted(runtime_series, key=method_sort_key):
        ax.plot(
            x_values,
            runtime_series[method],
            linewidth=2.0,
            color=method.color,
            label=method.label,
        )

    all_values = [value for values in runtime_series.values() for value in values]
    ax.set_ylim(*positive_y_limit(all_values))
    ax.set_xticks(
        runtime_axis_positions(RUNTIME_MAJOR_EXPONENTS),
        [runtime_label(exponent) for exponent in RUNTIME_MAJOR_EXPONENTS],
    )
    ax.set_xlim(
        runtime_axis_position(RUNTIME_PLOT_EXPONENTS[0]),
        runtime_axis_position(RUNTIME_PLOT_EXPONENTS[-1]),
    )
    ax.set_xlabel("Vertex insertion budget")
    ax.set_ylabel("Dataset-balanced mean median gap to best found (%)")
    ax.set_title(f"{selected_title(datasets)}: median solution gap by insertion budget")
    ax.grid(True, alpha=0.35)
    ax.legend(ncols=2, fontsize="small")
    fig.tight_layout()


def plot_cluster_grid(
    cluster_series: dict[float, dict[MethodKey, list[tuple[int, float]]]],
    datasets: list[str],
) -> None:
    column_count = len(RUNTIME_MAJOR_EXPONENTS)
    fig, axes = plt.subplots(
        2,
        column_count,
        figsize=(5.3 * column_count, 8),
        sharex="col",
        squeeze=False,
    )
    methods = sorted(
        {method for method_series in cluster_series.values() for method in method_series},
        key=method_sort_key,
    )
    top_values = [
        gap
        for method_series in cluster_series.values()
        for points in method_series.values()
        for _cluster_count, gap in points
    ]
    shared_ylim = robust_positive_y_limit(top_values)

    for column, exponent in enumerate(RUNTIME_MAJOR_EXPONENTS):
        column_values = [
            gap
            for points in cluster_series.get(exponent, {}).values()
            for _cluster_count, gap in points
        ]
        dynamic_ylim = robust_positive_y_limit(column_values)
        for row in range(2):
            ax = axes[row][column]
            for method in methods:
                points = cluster_series.get(exponent, {}).get(method, [])
                if not points:
                    continue
                x_values = [cluster_count for cluster_count, _gap in points]
                y_values = [gap for _cluster_count, gap in points]
                ax.plot(
                    x_values,
                    y_values,
                    linewidth=1.7,
                    color=method.color,
                    label=method.label,
                )

            if row == 0:
                ax.set_ylim(*shared_ylim)
                ax.set_title(f"{runtime_label(exponent)} budget, shared y")
            else:
                ax.set_ylim(*dynamic_ylim)
                ax.set_title(f"{runtime_label(exponent)} budget, dynamic y")

            ax.grid(True, alpha=0.35)
            ax.set_xlabel("Number of clusters")
            if column == 0:
                ax.set_ylabel("Dataset-balanced mean median gap to best found (%)")

    handles, labels = axes[0][0].get_legend_handles_labels()
    if handles:
        fig.legend(handles, labels, loc="lower center", ncols=3, fontsize="small")
    fig.suptitle(f"{selected_title(datasets)}: median solution gap by cluster count")
    fig.tight_layout(rect=(0, 0.08, 1, 0.95))


def plot_distribution_grid(
    distributions: dict[MethodKey, dict[float, tuple[float, float, float]]],
    datasets: list[str],
) -> None:
    grid_columns = len(DISTRIBUTION_GRID_METHODS[0])
    fig, axes = plt.subplots(2, grid_columns, figsize=(20, 8), sharex=True, sharey=True)
    x_values = runtime_axis_positions(RUNTIME_PLOT_EXPONENTS)
    methods_by_name = {method.name: method for method in distributions}
    grid_method_names = {
        method_name
        for method_names in DISTRIBUTION_GRID_METHODS
        for method_name in method_names
    }
    shared_values = [
        value
        for method_distribution in distributions.values()
        for exponent in RUNTIME_PLOT_EXPONENTS
        for value in method_distribution[exponent]
    ]
    shared_ylim = positive_y_limit(shared_values)

    for row, method_names in enumerate(DISTRIBUTION_GRID_METHODS):
        for column, method_name in enumerate(method_names):
            axis = axes[row][column]
            method = methods_by_name.get(method_name)
            if method is None:
                axis.set_visible(False)
                continue

            method_distribution = distributions[method]
            q25 = [
                method_distribution[exponent][0]
                for exponent in RUNTIME_PLOT_EXPONENTS
            ]
            q50 = [
                method_distribution[exponent][1]
                for exponent in RUNTIME_PLOT_EXPONENTS
            ]
            q75 = [
                method_distribution[exponent][2]
                for exponent in RUNTIME_PLOT_EXPONENTS
            ]

            axis.fill_between(x_values, q25, q75, color=method.color, alpha=0.22)
            axis.plot(x_values, q50, linewidth=2.0, color=method.color)
            axis.set_title(method.label)
            axis.set_xticks(
                runtime_axis_positions(RUNTIME_MAJOR_EXPONENTS),
                [runtime_label(exponent) for exponent in RUNTIME_MAJOR_EXPONENTS],
            )
            axis.set_xlim(
                runtime_axis_position(RUNTIME_PLOT_EXPONENTS[0]),
                runtime_axis_position(RUNTIME_PLOT_EXPONENTS[-1]),
            )
            axis.grid(True, alpha=0.35)
            axis.set_xlabel("Vertex insertion budget")
            if column == 0:
                axis.set_ylabel("Run gap to best found (%)")
            axis.set_ylim(*shared_ylim)

    for method in sorted(
        [
            method
            for method in distributions
            if method.name not in grid_method_names
        ],
        key=method_sort_key,
    ):
        print(f"Warning: method {method.name} is not shown in figure 3.", file=sys.stderr)

    fig.suptitle(
        f"{selected_title(datasets)}: dataset-balanced run-gap median "
        "with 25th-75th percentile band"
    )
    fig.tight_layout(rect=(0, 0, 1, 0.95))


def parse_args() -> argparse.Namespace:
    default_data_root = Path(__file__).resolve().parents[1] / "data"
    parser = argparse.ArgumentParser(
        description=(
            "Plot insert-vertex-limit experiment results for any combination of "
            "gtsp, mom, and baf. When multiple datasets are selected, each dataset "
            "has equal weight in aggregate statistics."
        )
    )
    parser.add_argument(
        "datasets",
        nargs="+",
        choices=sorted(DATASET_DIRS),
        help="Dataset(s) to plot: gtsp, mom, baf.",
    )
    parser.add_argument(
        "--data-root",
        type=Path,
        default=default_data_root,
        help="Root directory containing dataset folders. Defaults to ./data.",
    )
    parser.add_argument(
        "--save-dir",
        type=Path,
        default=None,
        help="Optional directory where the three figures are also saved as PNG files.",
    )
    parser.add_argument(
        "--results-dir-name",
        default=RESULTS_DIR_NAME,
        help=(
            "Experiment result directory name inside each dataset folder. "
            f"Defaults to {RESULTS_DIR_NAME}."
        ),
    )
    parser.add_argument(
        "--no-show",
        action="store_true",
        help="Build the figures without opening the matplotlib viewer.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if len(args.datasets) > 3:
        raise SystemExit("Use one, two, or three dataset arguments.")

    datasets = list(dict.fromkeys(args.datasets))

    all_results: list[InstanceResult] = []
    all_skipped: list[tuple[Path, str]] = []
    for dataset in datasets:
        results, skipped = load_dataset(
            args.data_root.resolve(),
            dataset,
            args.results_dir_name,
        )
        all_results.extend(results)
        all_skipped.extend(skipped)

    if all_skipped:
        print(f"Skipped or missing inputs: {len(all_skipped)}", file=sys.stderr)
        for path, reason in all_skipped[:20]:
            print(f"  {path}: {reason}", file=sys.stderr)
        if len(all_skipped) > 20:
            print(f"  ... {len(all_skipped) - 20} more", file=sys.stderr)

    if not all_results:
        raise SystemExit("No experiment result files could be loaded.")

    baselines = compute_baselines(all_results)
    if not baselines:
        raise SystemExit("No positive best-found baseline values could be computed.")

    print(f"Loaded result files: {len(all_results)}")
    print(f"Instances with best-found baselines: {len(baselines)}")

    runtime_series = aggregate_runtime_series(all_results, baselines)
    cluster_series = aggregate_cluster_series(all_results, baselines)
    distributions = aggregate_method_distribution(all_results, baselines)

    if not runtime_series:
        raise SystemExit("No plottable runtime series could be computed.")

    plot_runtime_figure(runtime_series, datasets)
    plot_cluster_grid(cluster_series, datasets)
    plot_distribution_grid(distributions, datasets)

    if args.save_dir is not None:
        args.save_dir.mkdir(parents=True, exist_ok=True)
        filenames = [
            "insert_vertex_budget_gap.png",
            "insert_vertex_cluster_gap.png",
            "insert_vertex_method_distributions.png",
        ]
        for number, filename in enumerate(filenames, start=1):
            plt.figure(number).savefig(args.save_dir / filename, dpi=180)
        print(f"Saved figures to: {args.save_dir.resolve()}")

    if not args.no_show:
        plt.show()


if __name__ == "__main__":
    main()
