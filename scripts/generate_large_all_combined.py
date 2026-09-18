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


DATASET = "large"
DATASET_DIR_NAME = "large_lib"
INSTANCE_DIR_NAME = "large_lib"
DATASET_TITLE = "LARGE"
RESULTS_DIR_NAME = "experiment_results_insert_vertex_limit_30runs"
OUTPUT_FILENAME = "large_all_combined.tex"
SNAPSHOT_EXPONENT = 2.0
SMOOTHING_RADIUS = 3
BLOCK_SCALE = 0.88
TOP_AXIS_SCALE = 0.76
PANEL_AXIS_SCALE = 0.82
RUNTIME_K_SQUARED_POINT = -1.0
RUNTIME_NK_POINT = 0.0
RUNTIME_NSK_POINT = 1.0
RUNTIME_MAJOR_EXPONENTS = (
    RUNTIME_K_SQUARED_POINT,
    RUNTIME_NK_POINT,
    RUNTIME_NSK_POINT,
    1.5,
    2.0,
)
RUNTIME_INTERVAL_STEPS = 10
RUNTIME_LABELS = {
    RUNTIME_K_SQUARED_POINT: r"$k^2$",
    RUNTIME_NK_POINT: r"$n k$",
    RUNTIME_NSK_POINT: r"$n s k$",
    1.5: r"$n s k^{1.5}$",
    2.0: r"$n s k^2$",
}
METHOD_NAMES = (
    "UNIFORM_SINGLE_REINSERT",
    "UNIFORM_ALL_REINSERT",
    "UNIFORM_ALL_NO_REINSERT",
)
METHOD_ORDER = {
    "UNIFORM_SINGLE_REINSERT": 2,
    "UNIFORM_ALL_REINSERT": 4,
    "UNIFORM_ALL_NO_REINSERT": 6,
}
METHOD_COLORS = {
    "UNIFORM_SINGLE_REINSERT": "#1b7f3a",
    "UNIFORM_ALL_REINSERT": "#7b3294",
    "UNIFORM_ALL_NO_REINSERT": "#d62728",
}
METHOD_LABELS = {
    "UNIFORM_SINGLE_REINSERT": "Uniform single with reinsertions",
    "UNIFORM_ALL_REINSERT": "Uniform all with reinsertions",
    "UNIFORM_ALL_NO_REINSERT": "Uniform all no reinsertions",
}

INSERT_VERTEX_LIMIT_RE = re.compile(r"^\s*InsertVertexLimit\s*:\s*(\d+)\s*$")
SEED_RE = re.compile(r"^\s*=== Seed\s+\d+\s+===\s*$")
SIZE_RE = re.compile(r"\bSize:\s*(-?\d+(?:\.\d+)?)")
SUMMARY_BEST_RE = re.compile(r"^\s*Best\s*:\s*(-?\d+(?:\.\d+)?)\s*$")
OFFICIAL_BEST_RE = re.compile(r"^\s*OfficialBest\s*:\s*(-?\d+(?:\.\d+)?)\s*$")
VERTEX_INSERTIONS_RE = re.compile(r"\bVertex insertions:\s*(\d+)")
METADATA_RE = re.compile(
    r"^\s*(N|M|DIMENSION|GTSP_SETS)\s*:?\s*(\d+)\b",
    re.IGNORECASE,
)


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


@dataclass(frozen=True)
class MethodKey:
    name: str

    @property
    def color(self) -> str:
        return METHOD_COLORS.get(self.name, "black")

    @property
    def label(self) -> str:
        return METHOD_LABELS.get(self.name, self.name.replace("_", " ").title())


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
        return self.dataset, self.instance_name


@dataclass(frozen=True)
class DistributionPoint:
    cluster_count: int
    whisker_min: float
    q25: float
    q50: float
    q75: float
    whisker_max: float


def natural_key(text: str) -> list[object]:
    return [
        int(part) if part.isdigit() else part.lower()
        for part in re.split(r"(\d+)", text)
    ]


def mean(values) -> float:
    materialized = list(values)
    return statistics.fmean(materialized) if materialized else math.nan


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


def method_sort_key(method: MethodKey) -> tuple[object, ...]:
    return METHOD_ORDER.get(method.name, 99), method.name


def ordered_methods(methods) -> list[MethodKey]:
    method_by_name = {method.name: method for method in methods}
    return [method_by_name[name] for name in METHOD_NAMES if name in method_by_name]


def method_start_runtime_point(method: MethodKey) -> float:
    if method.name.endswith("_ALL_NO_REINSERT"):
        return RUNTIME_NK_POINT
    if method.name.endswith("_NO_REINSERT"):
        return RUNTIME_K_SQUARED_POINT
    if method.name.endswith("_SINGLE_REINSERT"):
        return RUNTIME_NK_POINT
    return RUNTIME_NSK_POINT


def method_is_active_at_runtime_point(
    method: MethodKey,
    runtime_point: float,
) -> bool:
    return runtime_point >= method_start_runtime_point(method)


def parse_large_metadata(path: Path) -> tuple[int, int, int]:
    vertex_count: int | None = None
    cluster_count: int | None = None
    max_cluster_size: int | None = None
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()

    for raw_line in lines:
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
        if raw_line.strip().rstrip(":").upper() != "GTSP_SET_SECTION":
            continue
        cluster_sizes: list[int] = []
        for set_line in lines[index + 1:]:
            stripped = set_line.strip()
            if not stripped:
                continue
            if stripped.upper() == "EOF":
                break
            values = [int(part) for part in stripped.split()]
            cluster_sizes.append(sum(value != -1 for value in values[1:]))
            if len(cluster_sizes) == cluster_count:
                break
        if cluster_sizes:
            max_cluster_size = max(cluster_sizes)
        break

    if max_cluster_size is None or max_cluster_size <= 0:
        raise ValueError(f"missing maximum cluster size in {path}")
    return vertex_count, cluster_count, max_cluster_size


def fallback_metadata_from_name(instance_name: str) -> tuple[int, int, int]:
    cleaned = instance_name[3:] if instance_name.lower().startswith("baf") else instance_name
    numbers = [int(part) for part in re.findall(r"\d+", cleaned)]
    if len(numbers) < 2:
        raise ValueError(f"could not infer metadata from instance name {instance_name!r}")
    cluster_count = numbers[0]
    vertex_count = max(numbers[1:])
    return vertex_count, cluster_count, max(1, math.ceil(vertex_count / cluster_count))


def find_large_metadata(
    data_dir: Path,
    instance_name: str,
) -> tuple[int, int, int]:
    candidates = (
        data_dir / INSTANCE_DIR_NAME / f"{instance_name}.gtsp",
        data_dir / INSTANCE_DIR_NAME / f"{instance_name}.txt",
        data_dir / f"{instance_name}.gtsp",
        data_dir / f"{instance_name}.txt",
    )
    for candidate in candidates:
        if not candidate.is_file():
            continue
        try:
            return parse_large_metadata(candidate)
        except ValueError as exc:
            print(f"Warning: {exc}", file=sys.stderr)
    return fallback_metadata_from_name(instance_name)


def parse_large_result_file(
    path: Path,
    data_dir: Path,
    method: MethodKey,
) -> InstanceResult:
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
            if size_match is not None and insertions_match is not None:
                current_run.append(
                    (int(insertions_match.group(1)), float(size_match.group(1)))
                )

    if current_run is not None:
        runs.append(current_run)
    cleaned_runs = [
        tuple(sorted(run, key=lambda point: point[0]))
        for run in runs
        if run
    ]
    if not cleaned_runs:
        raise ValueError("missing seed traces")
    vertex_count, cluster_count, max_cluster_size = find_large_metadata(
        data_dir,
        path.stem,
    )
    return InstanceResult(
        dataset=DATASET,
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


def load_large_dataset(
    data_root: Path,
    results_dir_name: str,
) -> tuple[list[InstanceResult], list[tuple[Path, str]]]:
    data_dir = data_root / DATASET_DIR_NAME
    if not data_dir.is_dir():
        return [], [(data_dir, "dataset directory not found")]
    results_dir = data_dir / results_dir_name
    if not results_dir.is_dir():
        return [], [(results_dir, "results directory not found")]

    results: list[InstanceResult] = []
    skipped: list[tuple[Path, str]] = []
    for method_name in METHOD_NAMES:
        method_dir = results_dir / method_name
        if not method_dir.is_dir():
            skipped.append((method_dir, "method directory not found"))
            continue
        method = MethodKey(method_name)
        for result_file in sorted(
            method_dir.glob("*.txt"),
            key=lambda path: natural_key(path.name),
        ):
            try:
                results.append(parse_large_result_file(result_file, data_dir, method))
            except ValueError as exc:
                skipped.append((result_file, str(exc)))
    return results, skipped


def official_best_from_result_file(path: Path) -> float | None:
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for raw_line in handle:
            match = OFFICIAL_BEST_RE.match(raw_line)
            if match is not None:
                value = float(match.group(1))
                return value if value > 0 else None
    return None


def load_official_baselines(
    data_root: Path,
    results_dir_name: str,
) -> tuple[dict[tuple[str, str], float], list[tuple[Path, str]]]:
    results_dir = data_root / DATASET_DIR_NAME / results_dir_name
    baselines: dict[tuple[str, str], float] = {}
    skipped: list[tuple[Path, str]] = []
    if not results_dir.is_dir():
        return baselines, [(results_dir, "results directory not found")]

    for method_name in METHOD_NAMES:
        method_dir = results_dir / method_name
        if not method_dir.is_dir():
            skipped.append((method_dir, "method directory not found"))
            continue
        for result_file in sorted(
            method_dir.glob("*.txt"),
            key=lambda path: natural_key(path.name),
        ):
            official_best = official_best_from_result_file(result_file)
            if official_best is None:
                skipped.append((result_file, "missing positive OfficialBest value"))
                continue
            key = DATASET, result_file.stem
            baselines[key] = min(official_best, baselines.get(key, official_best))
    return baselines, skipped


def insertion_budget(result: InstanceResult, exponent: float) -> int:
    if exponent == RUNTIME_K_SQUARED_POINT:
        budget = result.cluster_count ** 2
    elif exponent == RUNTIME_NK_POINT:
        budget = result.vertex_count * result.cluster_count
    elif exponent < RUNTIME_NK_POINT:
        lower = result.cluster_count ** 2
        upper = result.vertex_count * result.cluster_count
        fraction = (exponent - RUNTIME_K_SQUARED_POINT) / (
            RUNTIME_NK_POINT - RUNTIME_K_SQUARED_POINT
        )
        budget = int(lower + (upper - lower) * fraction)
    elif exponent < RUNTIME_NSK_POINT:
        lower = result.vertex_count * result.cluster_count
        upper = result.vertex_count * result.max_cluster_size * result.cluster_count
        fraction = (exponent - RUNTIME_NK_POINT) / (
            RUNTIME_NSK_POINT - RUNTIME_NK_POINT
        )
        budget = int(lower + (upper - lower) * fraction)
    else:
        budget = int(
            result.vertex_count
            * result.max_cluster_size
            * result.cluster_count ** exponent
        )
    if result.insert_vertex_limit is not None:
        budget = min(budget, result.insert_vertex_limit)
    return max(0, budget)


def best_so_far_at_budget(
    run: tuple[tuple[int, float], ...],
    budget: int,
) -> float | None:
    best = math.inf
    found = False
    for vertex_insertions, value in run:
        if vertex_insertions > budget:
            break
        best = min(best, value)
        found = True
    return best if found else None


def run_gaps_at_budget(
    result: InstanceResult,
    exponent: float,
    baselines: dict[tuple[str, str], float],
) -> list[float]:
    baseline = baselines.get(result.instance_key)
    if baseline is None or baseline <= 0:
        return []
    budget = insertion_budget(result, exponent)
    gaps: list[float] = []
    for run in result.runs:
        value = best_so_far_at_budget(run, budget)
        if value is not None:
            gaps.append(100.0 * (value / baseline - 1.0))
    return gaps


def median_gap_at_budget(
    result: InstanceResult,
    exponent: float,
    baselines: dict[tuple[str, str], float],
) -> float | None:
    gaps = run_gaps_at_budget(result, exponent, baselines)
    return statistics.median(gaps) if gaps else None


def aggregate_runtime_series(
    results: list[InstanceResult],
    baselines: dict[tuple[str, str], float],
) -> dict[MethodKey, list[float]]:
    grouped: dict[MethodKey, dict[float, list[float]]] = defaultdict(
        lambda: defaultdict(list)
    )
    for result in results:
        for exponent in RUNTIME_PLOT_EXPONENTS:
            if not method_is_active_at_runtime_point(result.method, exponent):
                continue
            gap = median_gap_at_budget(result, exponent, baselines)
            if gap is not None:
                grouped[result.method][exponent].append(gap)
    return {
        method: [mean(values_by_exponent[exponent]) for exponent in RUNTIME_PLOT_EXPONENTS]
        for method, values_by_exponent in grouped.items()
    }


def aggregate_cluster_count_series(
    results: list[InstanceResult],
    baselines: dict[tuple[str, str], float],
) -> dict[MethodKey, list[tuple[int, float]]]:
    grouped: dict[MethodKey, dict[int, list[float]]] = defaultdict(
        lambda: defaultdict(list)
    )
    for result in results:
        if not method_is_active_at_runtime_point(result.method, SNAPSHOT_EXPONENT):
            continue
        gap = median_gap_at_budget(result, SNAPSHOT_EXPONENT, baselines)
        if gap is not None:
            grouped[result.method][result.cluster_count].append(gap)
    return {
        method: [
            (cluster_count, mean(values))
            for cluster_count, values in sorted(cluster_groups.items())
        ]
        for method, cluster_groups in grouped.items()
    }


def boxplot_whiskers(values: list[float]) -> tuple[float, float]:
    if not values:
        return math.nan, math.nan
    q1 = percentile(values, 0.25)
    q3 = percentile(values, 0.75)
    iqr = q3 - q1
    lower_bound = q1 - 1.5 * iqr
    upper_bound = q3 + 1.5 * iqr
    inliers = [
        value
        for value in values
        if lower_bound <= value <= upper_bound
    ]
    return (min(inliers), max(inliers)) if inliers else (math.nan, math.nan)


def aggregate_cluster_distributions(
    results: list[InstanceResult],
    baselines: dict[tuple[str, str], float],
) -> dict[MethodKey, list[DistributionPoint]]:
    grouped: dict[MethodKey, dict[int, list[float]]] = defaultdict(
        lambda: defaultdict(list)
    )
    for result in results:
        if not method_is_active_at_runtime_point(result.method, SNAPSHOT_EXPONENT):
            continue
        gaps = run_gaps_at_budget(result, SNAPSHOT_EXPONENT, baselines)
        if gaps:
            grouped[result.method][result.cluster_count].extend(gaps)

    distributions: dict[MethodKey, list[DistributionPoint]] = {}
    for method, cluster_map in grouped.items():
        points: list[DistributionPoint] = []
        for cluster_count, values in sorted(cluster_map.items()):
            whisker_min, whisker_max = boxplot_whiskers(values)
            points.append(
                DistributionPoint(
                    cluster_count=cluster_count,
                    whisker_min=whisker_min,
                    q25=percentile(values, 0.25),
                    q50=percentile(values, 0.50),
                    q75=percentile(values, 0.75),
                    whisker_max=whisker_max,
                )
            )
        distributions[method] = points
    return distributions


def smooth_cluster_points(
    points: list[tuple[int, float]],
) -> list[tuple[int, float]]:
    smoothed: list[tuple[int, float]] = []
    for index, (cluster_count, _gap) in enumerate(points):
        window = points[
            max(0, index - SMOOTHING_RADIUS):
            min(len(points), index + SMOOTHING_RADIUS + 1)
        ]
        smoothed.append((cluster_count, mean(gap for _count, gap in window)))
    return smoothed


def smooth_cluster_series(
    series: dict[MethodKey, list[tuple[int, float]]],
) -> dict[MethodKey, list[tuple[int, float]]]:
    return {
        method: smooth_cluster_points(points)
        for method, points in series.items()
    }


def smooth_distribution_points(
    points: list[DistributionPoint],
) -> list[DistributionPoint]:
    smoothed: list[DistributionPoint] = []
    for index, point in enumerate(points):
        window = points[
            max(0, index - SMOOTHING_RADIUS):
            min(len(points), index + SMOOTHING_RADIUS + 1)
        ]
        smoothed.append(
            DistributionPoint(
                cluster_count=point.cluster_count,
                whisker_min=mean(item.whisker_min for item in window),
                q25=mean(item.q25 for item in window),
                q50=mean(item.q50 for item in window),
                q75=mean(item.q75 for item in window),
                whisker_max=mean(item.whisker_max for item in window),
            )
        )
    return smoothed


def smooth_distributions(
    distributions: dict[MethodKey, list[DistributionPoint]],
) -> dict[MethodKey, list[DistributionPoint]]:
    return {
        method: smooth_distribution_points(points)
        for method, points in distributions.items()
    }


def format_number(value: float) -> str:
    if math.isfinite(value) and float(value).is_integer():
        return str(int(value))
    return f"{value:.6f}".rstrip("0").rstrip(".")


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
    }
    return "".join(replacements.get(char, char) for char in text)


def color_name(method: MethodKey) -> str:
    return f"largeall{method.name.lower().replace('_', '')}"


def runtime_label(exponent: float) -> str:
    return RUNTIME_LABELS.get(exponent, rf"$n s k^{{{exponent:g}}}$")


def runtime_axis_position(exponent: float) -> float:
    if exponent <= RUNTIME_NSK_POINT:
        return exponent - RUNTIME_K_SQUARED_POINT
    return 2.0 + (exponent - RUNTIME_NSK_POINT) / 0.5


def y_axis_max(values, pad_ratio: float = 0.08) -> float:
    finite_values = [value for value in values if math.isfinite(value)]
    maximum = max(finite_values, default=0.0)
    return maximum * (1.0 + pad_ratio) if maximum > 0 else 1.0


def runtime_coordinates(values: list[float]) -> str:
    return " ".join(
        f"({format_number(runtime_axis_position(exponent))},{format_number(value)})"
        for exponent, value in zip(RUNTIME_PLOT_EXPONENTS, values)
        if math.isfinite(value)
    )


def cluster_coordinates(points: list[tuple[int, float]]) -> str:
    return " ".join(
        f"({cluster_count},{format_number(gap)})"
        for cluster_count, gap in points
        if math.isfinite(gap)
    )


def distribution_coordinates(
    points: list[DistributionPoint],
    attribute: str,
) -> str:
    return " ".join(
        f"({point.cluster_count},{format_number(getattr(point, attribute))})"
        for point in points
    )


def band_coordinates(points: list[DistributionPoint]) -> str:
    upper = [(point.cluster_count, point.q75) for point in points]
    lower = [(point.cluster_count, point.q25) for point in reversed(points)]
    return " ".join(
        f"({cluster_count},{format_number(value)})"
        for cluster_count, value in upper + lower
    )


def x_axis_bounds(
    series: dict[MethodKey, list[tuple[int, float]]],
) -> tuple[int, int]:
    values = [
        cluster_count
        for points in series.values()
        for cluster_count, _gap in points
    ]
    return (min(values), max(values)) if values else (0, 1)


def distribution_axis_bounds(
    distributions: dict[MethodKey, list[DistributionPoint]],
) -> tuple[int, int]:
    values = [
        point.cluster_count
        for method in ordered_methods(distributions)
        for point in distributions[method]
    ]
    return (min(values), max(values)) if values else (0, 1)


def distribution_y_axis_max(
    distributions: dict[MethodKey, list[DistributionPoint]],
) -> float:
    return y_axis_max(
        value
        for method in ordered_methods(distributions)
        for point in distributions[method]
        for value in (
            point.whisker_min,
            point.q25,
            point.q50,
            point.q75,
            point.whisker_max,
        )
    )


def y_ticks(ymax: float) -> str:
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


def render_line_addplots(series, coordinate_renderer) -> list[str]:
    return [
        f"\\addplot[color={color_name(method)}, mark=none, thick, solid] "
        f"coordinates {{{coordinate_renderer(series[method])}}};"
        for method in ordered_methods(series)
    ]


def render_runtime_axis(
    series: dict[MethodKey, list[float]],
) -> list[str]:
    xmin = runtime_axis_position(RUNTIME_PLOT_EXPONENTS[0])
    xmax = runtime_axis_position(RUNTIME_PLOT_EXPONENTS[-1])
    ymax = y_axis_max(value for values in series.values() for value in values)
    ticks = ",".join(
        format_number(runtime_axis_position(exponent))
        for exponent in RUNTIME_MAJOR_EXPONENTS
    )
    labels = ",".join(runtime_label(exponent) for exponent in RUNTIME_MAJOR_EXPONENTS)
    return [
        "\\begin{minipage}{0.49\\linewidth}",
        "\\centering",
        f"\\resizebox{{{format_number(TOP_AXIS_SCALE)}\\linewidth}}{{!}}{{%",
        "\\begin{tikzpicture}[trim axis left, trim axis right]",
        "\\begin{axis}[",
        "    scale only axis,",
        "    width=\\linewidth,",
        "    height=0.76\\linewidth,",
        f"    xmin={format_number(xmin)}, xmax={format_number(xmax)},",
        "    ymin=0,",
        f"    ymax={format_number(ymax)},",
        f"    xtick={{{ticks}}},",
        f"    xticklabels={{{labels}}},",
        "    xlabel={Vertex insertion budget},",
        "    xlabel style={font=\\fontsize{11.96}{14.35}\\selectfont},",
        "    title={Gap by vertex-insertion budget},",
        "    title style={font=\\fontsize{13.46}{16.15}\\selectfont},",
        "    tick label style={font=\\fontsize{11.96}{14.35}\\selectfont},",
        "    grid=major,",
        "]",
        *render_line_addplots(series, runtime_coordinates),
        "\\end{axis}",
        "\\end{tikzpicture}",
        "}%",
        "\\end{minipage}%",
    ]


def render_cluster_axis(
    series: dict[MethodKey, list[tuple[int, float]]],
) -> list[str]:
    xmin, xmax = x_axis_bounds(series)
    ymax = y_axis_max(
        gap
        for points in series.values()
        for _cluster_count, gap in points
    )
    return [
        "\\begin{minipage}{0.49\\linewidth}",
        "\\centering",
        f"\\resizebox{{{format_number(TOP_AXIS_SCALE)}\\linewidth}}{{!}}{{%",
        "\\begin{tikzpicture}[trim axis left, trim axis right]",
        "\\begin{axis}[",
        "    scale only axis,",
        "    width=\\linewidth,",
        "    height=0.76\\linewidth,",
        f"    xmin={xmin}, xmax={xmax},",
        "    ymin=0,",
        f"    ymax={format_number(ymax)},",
        "    xlabel={Number of clusters},",
        "    xlabel style={font=\\fontsize{11.96}{14.35}\\selectfont},",
        "    title={Gap by number of clusters},",
        "    title style={font=\\fontsize{13.46}{16.15}\\selectfont},",
        "    tick label style={font=\\fontsize{11.96}{14.35}\\selectfont},",
        "    grid=major,",
        "]",
        *render_line_addplots(series, cluster_coordinates),
        "\\end{axis}",
        "\\end{tikzpicture}",
        "}%",
        "\\end{minipage}%",
    ]


def render_distribution_plot(
    method: MethodKey,
    points: list[DistributionPoint],
) -> list[str]:
    color = color_name(method)
    return [
        f"\\addplot[color={color}, fill={color}, fill opacity=0.40, draw=none, forget plot] "
        f"coordinates {{{band_coordinates(points)}}} \\closedcycle;",
        f"\\addplot[color={color}, mark=none, semithick, dashed, forget plot] "
        f"coordinates {{{distribution_coordinates(points, 'whisker_min')}}};",
        f"\\addplot[color={color}, mark=none, semithick, dashed, forget plot] "
        f"coordinates {{{distribution_coordinates(points, 'whisker_max')}}};",
        f"\\addplot[color={color}, mark=none, thick, solid] "
        f"coordinates {{{distribution_coordinates(points, 'q50')}}};",
    ]


def render_distribution_row(
    distributions: dict[MethodKey, list[DistributionPoint]],
) -> list[str]:
    xmin, xmax = distribution_axis_bounds(distributions)
    ymax = distribution_y_axis_max(distributions)
    methods = ordered_methods(distributions)
    lines: list[str] = []
    for index, method in enumerate(methods):
        if " with " in method.label:
            title_prefix, title_suffix = method.label.split(" with ", maxsplit=1)
            title = (
                f"\\shortstack{{{latex_escape(title_prefix)}\\\\"
                f"with {latex_escape(title_suffix)}}}"
            )
        elif " no " in method.label:
            title_prefix, title_suffix = method.label.split(" no ", maxsplit=1)
            title = (
                f"\\shortstack{{{latex_escape(title_prefix)}\\\\"
                f"no {latex_escape(title_suffix)}}}"
            )
        else:
            title = latex_escape(method.label)
        options = [
            "    width=\\linewidth,",
            "    height=0.92\\linewidth,",
            f"    xmin={xmin}, xmax={xmax},",
            "    ymin=-0.25,",
            f"    ymax={format_number(ymax)},",
            f"    ytick={{{y_ticks(ymax)}}},",
            "    xlabel={Number of clusters},",
            (
                "    xlabel style={font=\\fontsize{11.09}{13.30}\\selectfont},"
                if index == 1
                else "    xlabel style={font=\\fontsize{11.09}{13.30}\\selectfont, text opacity=0},"
            ),
            f"    title={{{title}}},",
            "    title style={font=\\fontsize{12.47}{14.97}\\selectfont},",
            "    tick label style={font=\\fontsize{11.09}{13.30}\\selectfont},",
            "    grid=major,",
        ]
        lines.extend(
            [
                "\\begin{minipage}{0.33\\linewidth}",
                "\\centering",
                f"\\resizebox{{{format_number(PANEL_AXIS_SCALE)}\\linewidth}}{{!}}{{%",
                "\\begin{tikzpicture}[trim axis left, trim axis right]",
                "\\begin{axis}[",
                "    scale only axis,",
                *options,
                "]",
                *render_distribution_plot(method, distributions[method]),
                "\\end{axis}",
                "\\end{tikzpicture}",
                "}%",
                "\\end{minipage}%",
            ]
        )
        if index < len(methods) - 1:
            lines.append("\\hfill%")
    return lines


def render_block(
    runtime_series: dict[MethodKey, list[float]],
    cluster_series: dict[MethodKey, list[tuple[int, float]]],
    distributions: dict[MethodKey, list[DistributionPoint]],
) -> list[str]:
    return [
        "\\noindent",
        *render_runtime_axis(runtime_series),
        "\\hfill%",
        *render_cluster_axis(cluster_series),
        "\\par\\vspace{0.15em}",
        "\\noindent",
        *render_distribution_row(distributions),
    ]


def render_scaled_block(block: list[str]) -> list[str]:
    return [
        "\\makebox[\\linewidth][c]{%",
        "\\makebox[0pt][r]{%",
        "\\raisebox{-0.5\\height}[0pt][0pt]{%",
        "\\rotatebox{90}{\\fontsize{7.5}{9}\\selectfont \\shortstack{\\AKrr{Mean of the per-instance median gaps}\\\\ \\AKrr{to the official best-known solution (\\%)}}}}%",
        "\\hspace{1em}%",
        "}%",
        f"\\resizebox{{{format_number(BLOCK_SCALE)}\\linewidth}}{{!}}{{%",
        "\\begin{minipage}{\\linewidth}",
        "\\centering",
        *block,
        "\\end{minipage}%",
        "}%",
        "}%",
    ]


def render_section_separator(text: str) -> list[str]:
    return [
        "\\noindent",
        "\\begin{tikzpicture}",
        "\\draw[line width=0.4pt] (0,0) -- (\\linewidth,0);",
        "\\node[fill=white, inner xsep=0.8em, inner ysep=0.15em] "
        f"at (0.5\\linewidth,0) {{\\AKrr{{\\normalsize {text}}}}};",
        "\\end{tikzpicture}\\par\\vspace{0.1em}",
    ]


def render_legend(methods: list[MethodKey]) -> list[str]:
    lines = [
        "\\par\\vspace{0.1em}",
        "\\noindent\\rule{\\linewidth}{0.4pt}\\par\\vspace{0.1em}",
        "\\begin{tikzpicture}",
        "\\begin{axis}[",
        "    hide axis,",
        "    scale only axis,",
        "    width=0pt, height=0pt,",
        "    xmin=0, xmax=1, ymin=0, ymax=1,",
        "    legend columns=2,",
        "    legend style={at={(0.5,0)}, anchor=north, draw=none, font=\\fontsize{8}{9.6}\\selectfont},",
        "]",
    ]
    for method in ordered_methods(methods):
        lines.extend(
            [
                f"\\addlegendimage{{color={color_name(method)}, mark=none, thick, solid}}",
                f"\\addlegendentry{{{latex_escape(method.label)}}}",
            ]
        )
    lines.extend(["\\end{axis}", "\\end{tikzpicture}%"])
    return lines


def render_tex(
    runtime_series: dict[MethodKey, list[float]],
    raw_cluster_series: dict[MethodKey, list[tuple[int, float]]],
    raw_distributions: dict[MethodKey, list[DistributionPoint]],
) -> str:
    smoothed_cluster_series = smooth_cluster_series(raw_cluster_series)
    smoothed_distributions = smooth_distributions(raw_distributions)
    methods = ordered_methods(
        set(runtime_series) | set(raw_cluster_series) | set(raw_distributions)
    )
    color_lines = [
        f"\\definecolor{{{color_name(method)}}}{{HTML}}{{{method.color.lstrip('#')}}}"
        for method in methods
    ]
    caption = (
        "Large-library insert-vertex-limit results. The upper block applies a "
        "centered seven-point rolling mean to the cluster-count and distribution "
        "curves, while the lower block shows their raw values at exact cluster "
        "counts. The runtime curves are identical in both blocks because no "
        "rolling mean is applied to them. Distribution panels show the median, "
        "the 25th--75th percentile band, and boxplot whiskers at the $n s k^2$ "
        "vertex-insertion budget. All gaps use the official best-known solution."
    )
    return "\n".join(
        [
            "% Generated by scripts/generate_large_all_combined.py.",
            "% This generator is self-contained and does not import another project script.",
            *color_lines,
            "",
            "\\begin{figure}[p]",
            "\\centering",
            f"{{\\large {DATASET_TITLE}}}\\par\\vspace{{0.1em}}",
            *render_section_separator(
                "Smoothed: centered seven-point rolling mean"
            ),
            *render_scaled_block(
                render_block(
                    runtime_series,
                    smoothed_cluster_series,
                    smoothed_distributions,
                )
            ),
            "\\par\\vspace{0em}",
            *render_section_separator("Raw: exact cluster counts"),
            *render_scaled_block(
                render_block(
                    runtime_series,
                    raw_cluster_series,
                    raw_distributions,
                )
            ),
            *render_legend(methods),
            "\\vspace{0.1em}",
            f"\\caption{{\\AKrr{{{caption}}}}}",
            "\\label{fig:large-all}",
            "\\end{figure}",
            "",
        ]
    )


def parse_args() -> argparse.Namespace:
    script_dir = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(
        description="Generate the combined smoothed/raw Figure 4."
    )
    parser.add_argument(
        "--data-root",
        type=Path,
        default=script_dir.parent / "data",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=script_dir.parent / "paper" / "plots" / OUTPUT_FILENAME,
    )
    parser.add_argument(
        "--results-dir-name",
        default=RESULTS_DIR_NAME,
    )
    return parser.parse_args()


def report_skipped(
    heading: str,
    skipped: list[tuple[Path, str]],
) -> None:
    if not skipped:
        return
    print(f"{heading}: {len(skipped)}", file=sys.stderr)
    for path, reason in skipped[:20]:
        print(f"  {path}: {reason}", file=sys.stderr)
    if len(skipped) > 20:
        print(f"  ... {len(skipped) - 20} more", file=sys.stderr)


def main() -> None:
    args = parse_args()
    data_root = args.data_root.expanduser().resolve()
    results, skipped = load_large_dataset(data_root, args.results_dir_name)
    report_skipped("Skipped or missing inputs", skipped)
    if not results:
        raise SystemExit("No large-library experiment result files could be loaded.")

    baselines, baseline_skipped = load_official_baselines(
        data_root,
        args.results_dir_name,
    )
    report_skipped("Skipped official baselines", baseline_skipped)
    if not baselines:
        raise SystemExit("No positive official best-known baselines could be loaded.")

    runtime_series = aggregate_runtime_series(results, baselines)
    raw_cluster_series = aggregate_cluster_count_series(results, baselines)
    raw_distributions = aggregate_cluster_distributions(results, baselines)

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        render_tex(runtime_series, raw_cluster_series, raw_distributions),
        encoding="utf-8",
    )
    print(f"Loaded result files: {len(results)}")
    print(f"Instances with official best-known baselines: {len(baselines)}")
    print(f"Wrote: {args.output.resolve()}")


if __name__ == "__main__":
    main()
