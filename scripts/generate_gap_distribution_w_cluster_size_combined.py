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


DATASETS = ("gtsp", "mom", "baf")
DATASET_DIRS = {
    "gtsp": ("gtsp_lib", "gtsp"),
    "mom": ("mom_lib", "mom"),
    "baf": ("baf_lib", "baf"),
}
RESULTS_DIR_NAME = "experiment_results_insert_vertex_limit_100runs"
OUTPUT_FILENAME = "gap_distribution_w_cluster_size_combined.tex"
SNAPSHOT_EXPONENT = 2.5
SMOOTHING_RADIUS = 3
BLOCK_SCALE = 0.92
PANEL_AXIS_SCALE = 0.90
RAW_Y_MAX_BY_COLUMN = (85.0, 8.5, 11.0)
RUNTIME_K_SQUARED_POINT = -1.0
RUNTIME_NK_POINT = 0.0
RUNTIME_NSK_POINT = 1.0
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
    "UNIFORM_SINGLE_NO_REINSERT": "#1f4e8c",
    "WEIGHTED_SINGLE_NO_REINSERT": "#76b7eb",
    "UNIFORM_SINGLE_REINSERT": "#1b7f3a",
    "WEIGHTED_SINGLE_REINSERT": "#8bd17c",
    "UNIFORM_ALL_REINSERT": "#7b3294",
    "WEIGHTED_ALL_REINSERT": "#e377c2",
    "UNIFORM_ALL_NO_REINSERT": "#d62728",
    "WEIGHTED_ALL_NO_REINSERT": "#ff9f1a",
}
GRID_METHOD_NAMES = (
    (
        "UNIFORM_SINGLE_REINSERT",
        "UNIFORM_ALL_REINSERT",
        "UNIFORM_ALL_NO_REINSERT",
    ),
    (
        "WEIGHTED_SINGLE_REINSERT",
        "WEIGHTED_ALL_REINSERT",
        "WEIGHTED_ALL_NO_REINSERT",
    ),
)
LEGEND_METHOD_NAMES = (
    "UNIFORM_SINGLE_REINSERT",
    "WEIGHTED_SINGLE_REINSERT",
    "UNIFORM_ALL_REINSERT",
    "WEIGHTED_ALL_REINSERT",
    "UNIFORM_ALL_NO_REINSERT",
    "WEIGHTED_ALL_NO_REINSERT",
)
LEGEND_LABELS = {
    "UNIFORM_SINGLE_REINSERT": "Uniform single with reinsertions",
    "WEIGHTED_SINGLE_REINSERT": "Weighted single with reinsertions",
    "UNIFORM_ALL_REINSERT": "Uniform all with reinsertions",
    "WEIGHTED_ALL_REINSERT": "Weighted all with reinsertions",
    "UNIFORM_ALL_NO_REINSERT": "Uniform all no reinsertions",
    "WEIGHTED_ALL_NO_REINSERT": "Weighted all no reinsertions",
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


@dataclass(frozen=True)
class MethodKey:
    name: str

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


def dataset_balanced_percentile(
    values_by_dataset: dict[str, list[float]],
    pct: float,
) -> float:
    return mean(
        percentile(values, pct)
        for values in values_by_dataset.values()
        if values
    )


def method_sort_key(method: MethodKey) -> tuple[object, ...]:
    return METHOD_ORDER.get(method.name, 99), method.name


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


def parse_metadata(path: Path) -> tuple[int, int, int]:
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
            if not stripped or stripped.upper() == "EOF":
                continue
            values = [int(part) for part in stripped.split()]
            if values:
                cluster_sizes.append(sum(value != -1 for value in values[1:]))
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
                if values:
                    cluster_sizes.append(values[0])
            if len(cluster_sizes) == cluster_count:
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


def find_metadata(data_dir: Path, instance_name: str) -> tuple[int, int, int]:
    candidates = (
        data_dir / "InstancesText" / f"{instance_name}.txt",
        data_dir / "InstancesText" / f"{instance_name}.gtsp",
        data_dir / "INSTANCES" / f"{instance_name}.gtsp",
        data_dir / "INSTANCES" / f"{instance_name}.txt",
    )
    for candidate in candidates:
        if not candidate.is_file():
            continue
        try:
            return parse_metadata(candidate)
        except ValueError as exc:
            print(f"Warning: {exc}", file=sys.stderr)
    return fallback_metadata_from_name(instance_name)


def parse_result_file(
    path: Path,
    dataset: str,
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
    vertex_count, cluster_count, max_cluster_size = find_metadata(
        data_dir,
        path.stem,
    )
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
    results_dir_name: str,
) -> tuple[list[InstanceResult], list[tuple[Path, str]]]:
    data_dir = resolve_dataset_dir(data_root, dataset)
    if data_dir is None:
        return [], [(data_root / DATASET_DIRS[dataset][0], "dataset directory not found")]
    results_dir = data_dir / results_dir_name
    if not results_dir.is_dir():
        return [], [(results_dir, "results directory not found")]

    results: list[InstanceResult] = []
    skipped: list[tuple[Path, str]] = []
    method_dirs = sorted(
        (path for path in results_dir.iterdir() if path.is_dir()),
        key=lambda path: natural_key(path.name),
    )
    for method_dir in method_dirs:
        if method_dir.name not in METHOD_ORDER:
            continue
        method = MethodKey(method_dir.name)
        for result_file in sorted(
            method_dir.glob("*.txt"),
            key=lambda path: natural_key(path.name),
        ):
            try:
                results.append(
                    parse_result_file(result_file, dataset, data_dir, method)
                )
            except ValueError as exc:
                skipped.append((result_file, str(exc)))
    return results, skipped


def compute_official_baselines(
    results: list[InstanceResult],
) -> dict[tuple[str, str], float]:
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
    baselines: dict[tuple[str, str], float],
) -> list[float]:
    baseline = baselines.get(result.instance_key)
    if baseline is None or baseline <= 0:
        return []
    budget = insertion_budget(result, SNAPSHOT_EXPONENT)
    gaps: list[float] = []
    for run in result.runs:
        value = best_so_far_at_budget(run, budget)
        if value is not None:
            gaps.append(100.0 * (value / baseline - 1.0))
    return gaps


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


def dataset_balanced_boxplot_whiskers(
    values_by_dataset: dict[str, list[float]],
) -> tuple[float, float]:
    lows: list[float] = []
    highs: list[float] = []
    for values in values_by_dataset.values():
        if not values:
            continue
        low, high = boxplot_whiskers(values)
        if math.isfinite(low) and math.isfinite(high):
            lows.append(low)
            highs.append(high)
    return mean(lows), mean(highs)


def aggregate_cluster_distributions(
    results: list[InstanceResult],
    baselines: dict[tuple[str, str], float],
) -> dict[MethodKey, list[DistributionPoint]]:
    grouped: dict[
        MethodKey,
        dict[int, dict[str, list[float]]],
    ] = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))
    for result in results:
        if not method_is_active_at_runtime_point(result.method, SNAPSHOT_EXPONENT):
            continue
        gaps = run_gaps_at_budget(result, baselines)
        if gaps:
            grouped[result.method][result.cluster_count][result.dataset].extend(gaps)

    distributions: dict[MethodKey, list[DistributionPoint]] = {}
    for method, cluster_map in grouped.items():
        points: list[DistributionPoint] = []
        for cluster_count in sorted(cluster_map):
            values_by_dataset = cluster_map[cluster_count]
            whisker_min, whisker_max = dataset_balanced_boxplot_whiskers(
                values_by_dataset
            )
            points.append(
                DistributionPoint(
                    cluster_count=cluster_count,
                    whisker_min=whisker_min,
                    q25=dataset_balanced_percentile(values_by_dataset, 0.25),
                    q50=dataset_balanced_percentile(values_by_dataset, 0.50),
                    q75=dataset_balanced_percentile(values_by_dataset, 0.75),
                    whisker_max=whisker_max,
                )
            )
        distributions[method] = points
    return distributions


def smooth_points(points: list[DistributionPoint]) -> list[DistributionPoint]:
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
        method: smooth_points(points)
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
    return f"gapdistwclustersize{method.name.lower().replace('_', '')}"


def coordinates(points: list[tuple[int, float]]) -> str:
    return " ".join(
        f"({format_number(float(x))},{format_number(y)})"
        for x, y in points
    )


def band_coordinates(points: list[DistributionPoint]) -> str:
    upper = [(point.cluster_count, point.q75) for point in points]
    lower = [(point.cluster_count, point.q25) for point in reversed(points)]
    return coordinates(upper + lower)


def distribution_coordinates(
    points: list[DistributionPoint],
    attribute: str,
) -> str:
    return coordinates(
        [(point.cluster_count, getattr(point, attribute)) for point in points]
    )


def y_axis_max(points: list[DistributionPoint], pad_ratio: float = 0.08) -> float:
    values = [
        value
        for point in points
        for value in (
            point.whisker_min,
            point.q25,
            point.q50,
            point.q75,
            point.whisker_max,
        )
        if math.isfinite(value)
    ]
    maximum = max(values, default=0.0)
    return maximum * (1.0 + pad_ratio) if maximum > 0 else 1.0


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


def render_method_plot(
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


def render_axis(
    method: MethodKey,
    points: list[DistributionPoint],
    xmin: int,
    xmax: int,
    ymax: float,
    *,
    show_x_tick_labels: bool,
    x_label: str | None,
    reserve_x_label: bool,
) -> list[str]:
    options = [
        "    scale only axis,",
        "    width=\\linewidth,",
        "    height=0.92\\linewidth,",
        f"    xmin={xmin}, xmax={xmax},",
        "    ymin=-0.25,",
        f"    ymax={format_number(ymax)},",
        f"    ytick={{{y_ticks(ymax)}}},",
        "    grid=major,",
        "    tick label style={font=\\fontsize{9.66}{11.59}\\selectfont},",
    ]
    if not show_x_tick_labels:
        options.append("    xticklabel=\\empty,")
    if x_label is not None:
        options.append(f"    xlabel={{{latex_escape(x_label)}}},")
        options.append("    xlabel style={font=\\fontsize{9.66}{11.59}\\selectfont},")
    elif reserve_x_label:
        options.extend(
            [
                "    xlabel={Number of vertices},",
                "    xlabel style={font=\\fontsize{9.66}{11.59}\\selectfont, text opacity=0},",
            ]
        )
    return [
        "\\begin{minipage}{0.33\\linewidth}",
        "\\centering",
        f"\\resizebox{{{format_number(PANEL_AXIS_SCALE)}\\linewidth}}{{!}}{{%",
        "\\begin{tikzpicture}[trim axis left, trim axis right]",
        "\\begin{axis}[",
        *options,
        "]",
        *render_method_plot(method, points),
        "\\end{axis}",
        "\\end{tikzpicture}",
        "}%",
        "\\end{minipage}%",
    ]


def selected_methods(
    distributions: dict[MethodKey, list[DistributionPoint]],
) -> list[MethodKey]:
    method_by_name = {method.name: method for method in distributions}
    return [
        method_by_name[name]
        for row in GRID_METHOD_NAMES
        for name in row
        if name in method_by_name
    ]


def axis_bounds(
    distributions: dict[MethodKey, list[DistributionPoint]],
) -> tuple[int, int]:
    values = [
        point.cluster_count
        for method in selected_methods(distributions)
        for point in distributions[method]
    ]
    return (min(values), max(values)) if values else (0, 1)


def render_block(
    distributions: dict[MethodKey, list[DistributionPoint]],
    xmin: int,
    xmax: int,
    *,
    smoothed: bool,
) -> list[str]:
    method_by_name = {method.name: method for method in distributions}
    lines = ["\\noindent"]
    for row_index, row in enumerate(GRID_METHOD_NAMES):
        for column_index, method_name in enumerate(row):
            method = method_by_name.get(method_name)
            if method is None:
                continue
            points = distributions[method]
            if smoothed and column_index in (1, 2):
                ymax = 6.25
            elif not smoothed:
                ymax = RAW_Y_MAX_BY_COLUMN[column_index]
            else:
                ymax = y_axis_max(points)
            lines.extend(
                render_axis(
                    method,
                    points,
                    xmin,
                    xmax,
                    ymax,
                    show_x_tick_labels=row_index == len(GRID_METHOD_NAMES) - 1,
                    x_label=(
                        "Number of clusters"
                        if row_index == len(GRID_METHOD_NAMES) - 1
                        and column_index == 1
                        else None
                    ),
                    reserve_x_label=(
                        row_index == len(GRID_METHOD_NAMES) - 1
                        and column_index != 1
                    ),
                )
            )
            if column_index < len(row) - 1:
                lines.append("\\hfill%")
        if row_index == 0:
            lines.extend(
                [
                    "\\par\\vspace{0.8em}",
                    "\\noindent",
                    "\\makebox[\\linewidth][l]{%",
                    "    \\hspace{-2.4em}%",
                    "    \\raisebox{-0.5\\height}[0pt][0pt]{%",
                    "        \\rotatebox{90}{\\fontsize{8.15}{9.78}\\selectfont Run gap to official best-known (\\%)}}}%",
                    "\\par\\vspace{0.4em}",
                    "\\noindent",
                ]
            )
    return lines


def render_scaled_block(block: list[str]) -> list[str]:
    return [
        "\\makebox[\\linewidth][c]{%",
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
    method_by_name = {method.name: method for method in methods}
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
    for name in LEGEND_METHOD_NAMES:
        method = method_by_name.get(name)
        if method is None:
            continue
        lines.extend(
            [
                f"\\addlegendimage{{color={color_name(method)}, mark=none, thick, solid}}",
                f"\\addlegendentry{{{latex_escape(LEGEND_LABELS[name])}}}",
            ]
        )
    lines.extend(["\\end{axis}", "\\end{tikzpicture}%"])
    return lines


def render_tex(
    raw_distributions: dict[MethodKey, list[DistributionPoint]],
) -> str:
    smoothed_distributions = smooth_distributions(raw_distributions)
    raw_xmin, raw_xmax = axis_bounds(raw_distributions)
    smooth_xmin, smooth_xmax = axis_bounds(smoothed_distributions)
    xmin = min(raw_xmin, smooth_xmin)
    xmax = max(raw_xmax, smooth_xmax)
    methods = selected_methods(raw_distributions)
    color_lines = [
        f"\\definecolor{{{color_name(method)}}}{{HTML}}{{{method.color.lstrip('#')}}}"
        for method in sorted(methods, key=method_sort_key)
    ]
    caption = (
        "Run-gap distributions by number of clusters at the $n s k^{2.5}$ "
        "vertex-insertion budget. The upper block applies a centered seven-point "
        "rolling mean, while the lower block shows exact cluster counts. Shaded "
        "bands show the 25th--75th percentile interval, solid curves show the "
        "median, and dashed curves show the boxplot whiskers. GTSP, MOM, and BAF "
        "have equal library weight. The single no-reinsert variant is omitted."
    )
    return "\n".join(
        [
            "% Generated by scripts/generate_gap_distribution_w_cluster_size_combined.py.",
            "% This generator is self-contained and does not import another project script.",
            *color_lines,
            "",
            "\\begin{figure}[p]",
            "\\centering",
            "{\\large GTSP + MOM + BAF}\\par\\vspace{0.1em}",
            *render_section_separator(
                "Smoothed: centered seven-point rolling mean"
            ),
            *render_scaled_block(
                render_block(
                    smoothed_distributions,
                    xmin,
                    xmax,
                    smoothed=True,
                )
            ),
            "\\par\\vspace{0.2em}",
            *render_section_separator("Raw: exact cluster counts"),
            *render_scaled_block(
                render_block(
                    raw_distributions,
                    xmin,
                    xmax,
                    smoothed=False,
                )
            ),
            *render_legend(methods),
            "\\vspace{0.1em}",
            f"\\caption{{\\AKrr{{{caption}}}}}",
            "\\label{fig:gap-distribution-w-cluster-size}",
            "\\end{figure}",
            "",
        ]
    )


def parse_args() -> argparse.Namespace:
    script_dir = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(
        description="Generate the combined smoothed/raw Figure 3."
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


def report_skipped(skipped: list[tuple[Path, str]]) -> None:
    if not skipped:
        return
    print(f"Skipped or missing inputs: {len(skipped)}", file=sys.stderr)
    for path, reason in skipped[:20]:
        print(f"  {path}: {reason}", file=sys.stderr)
    if len(skipped) > 20:
        print(f"  ... {len(skipped) - 20} more", file=sys.stderr)


def main() -> None:
    args = parse_args()
    data_root = args.data_root.expanduser().resolve()
    all_results: list[InstanceResult] = []
    skipped: list[tuple[Path, str]] = []

    for dataset in DATASETS:
        results, dataset_skipped = load_dataset(
            data_root,
            dataset,
            args.results_dir_name,
        )
        if not results:
            raise SystemExit(f"No experiment result files could be loaded for {dataset}.")
        all_results.extend(results)
        skipped.extend(dataset_skipped)
    report_skipped(skipped)

    baselines = compute_official_baselines(all_results)
    if not baselines:
        raise SystemExit("No positive official best-known baselines could be loaded.")
    raw_distributions = aggregate_cluster_distributions(all_results, baselines)

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(render_tex(raw_distributions), encoding="utf-8")
    print(f"Loaded result files: {len(all_results)}")
    print(f"Instances with official best-known baselines: {len(baselines)}")
    print(f"Wrote: {args.output.resolve()}")


if __name__ == "__main__":
    main()
