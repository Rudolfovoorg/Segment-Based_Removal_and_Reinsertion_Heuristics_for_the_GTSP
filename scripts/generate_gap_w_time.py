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
DATASETS = ("gtsp", "mom", "baf")
DATASET_DIRS = {
    "gtsp": ("gtsp_lib", "gtsp"),
    "mom": ("mom_lib", "mom"),
    "baf": ("baf_lib", "baf"),
}
OUTPUT_FILENAME = "gap_w_time.tex"
LARGE_Y_AXIS_MAX = 100.0
SMALL_Y_AXIS_MAX_BY_DATASET = {
    "gtsp": 5.0,
    "mom": 5.0,
    "baf": 45.0,
}
LEGEND_METHOD_NAMES = (
    "UNIFORM_SINGLE_NO_REINSERT",
    "WEIGHTED_SINGLE_NO_REINSERT",
    "UNIFORM_SINGLE_REINSERT",
    "WEIGHTED_SINGLE_REINSERT",
    "UNIFORM_ALL_REINSERT",
    "WEIGHTED_ALL_REINSERT",
    "UNIFORM_ALL_NO_REINSERT",
    "WEIGHTED_ALL_NO_REINSERT",
)
LEGEND_LABELS = {
    "UNIFORM_SINGLE_NO_REINSERT": "Uniform single no reinsertions",
    "WEIGHTED_SINGLE_NO_REINSERT": "Weighted single no reinsertions",
    "UNIFORM_SINGLE_REINSERT": "Uniform single with reinsertions",
    "WEIGHTED_SINGLE_REINSERT": "Weighted single with reinsertions",
    "UNIFORM_ALL_REINSERT": "Uniform all with reinsertions",
    "WEIGHTED_ALL_REINSERT": "Weighted all with reinsertions",
    "UNIFORM_ALL_NO_REINSERT": "Uniform all no reinsertions",
    "WEIGHTED_ALL_NO_REINSERT": "Weighted all no reinsertions",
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
RUNTIME_LABELS = {
    RUNTIME_K_SQUARED_POINT: r"$k^2$",
    RUNTIME_NK_POINT: r"$n k$",
    RUNTIME_NSK_POINT: r"$n s k$",
    1.5: r"$n s k^{1.5}$",
    2.0: r"$n s k^2$",
    2.5: r"$n s k^{2.5}$",
}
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

INSERT_VERTEX_LIMIT_RE = re.compile(r"^\s*InsertVertexLimit\s*:\s*(\d+)\s*$")
SEED_RE = re.compile(r"^\s*=== Seed\s+\d+\s+===\s*$")
SIZE_RE = re.compile(r"\bSize:\s*(-?\d+(?:\.\d+)?)")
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


@dataclass(frozen=True)
class InstanceResult:
    dataset: str
    instance_name: str
    method: MethodKey
    vertex_count: int
    cluster_count: int
    max_cluster_size: int
    insert_vertex_limit: int | None
    official_best: float | None
    runs: tuple[tuple[tuple[int, float], ...], ...]

    @property
    def instance_key(self) -> tuple[str, str]:
        return (self.dataset, self.instance_name)


def natural_key(text: str) -> list[object]:
    return [
        int(part) if part.isdigit() else part.lower()
        for part in re.split(r"(\d+)", text)
    ]


def mean(values: list[float]) -> float:
    return statistics.fmean(values) if values else math.nan


def dataset_balanced_mean(values_by_dataset: dict[str, list[float]]) -> float:
    return mean([mean(values) for values in values_by_dataset.values() if values])


def method_sort_key(method: MethodKey) -> tuple[object, ...]:
    return (METHOD_ORDER.get(method.name, 99), method.name)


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


def parse_method_name(name: str) -> MethodKey | None:
    return MethodKey(name) if name in METHOD_ORDER else None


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
        if raw_line.strip().rstrip(":").upper() != "GTSP_SET_SECTION":
            continue
        cluster_sizes: list[int] = []
        for set_line in lines[index + 1:]:
            stripped = set_line.strip()
            if not stripped or stripped.upper() == "EOF":
                continue
            values = [int(part) for part in stripped.split()]
            if values:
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
    max_cluster_size = max(1, math.ceil(vertex_count / cluster_count))
    return vertex_count, cluster_count, max_cluster_size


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
    official_best: float | None = None
    runs: list[list[tuple[int, float]]] = []
    current_run: list[tuple[int, float]] | None = None

    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for raw_line in handle:
            if match := INSERT_VERTEX_LIMIT_RE.match(raw_line):
                insert_vertex_limit = int(match.group(1))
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
    cleaned_runs = [tuple(sorted(run)) for run in runs if run]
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
        official_best=official_best,
        runs=tuple(cleaned_runs),
    )


def resolve_dataset_dir(data_root: Path, dataset: str) -> Path | None:
    for directory_name in DATASET_DIRS[dataset]:
        candidate = data_root / directory_name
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
    method_dirs = sorted(
        (path for path in results_dir.iterdir() if path.is_dir()),
        key=lambda path: natural_key(path.name),
    )
    for method_dir in method_dirs:
        method = parse_method_name(method_dir.name)
        if method is None:
            continue
        result_files = sorted(
            method_dir.glob("*.txt"),
            key=lambda path: natural_key(path.name),
        )
        for result_file in result_files:
            try:
                results.append(parse_result_file(result_file, dataset, data_dir, method))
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
            result.vertex_count * result.max_cluster_size * result.cluster_count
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


def median_gap_at_budget(
    result: InstanceResult,
    exponent: float,
    baselines: dict[tuple[str, str], float],
) -> float | None:
    baseline = baselines.get(result.instance_key)
    if baseline is None or baseline <= 0:
        return None
    budget = insertion_budget(result, exponent)
    values = [
        value
        for run in result.runs
        if (value := best_so_far_at_budget(run, budget)) is not None
    ]
    if not values:
        return None
    return 100.0 * ((statistics.median(values) / baseline) - 1.0)


def runtime_label(exponent: float) -> str:
    return RUNTIME_LABELS.get(exponent, rf"$n s k^{{{exponent:g}}}$")


def runtime_axis_position(exponent: float) -> float:
    if exponent <= RUNTIME_NSK_POINT:
        return exponent - RUNTIME_K_SQUARED_POINT
    return 2.0 + (exponent - RUNTIME_NSK_POINT) / 0.5


def runtime_axis_bounds() -> tuple[float, float]:
    return (
        runtime_axis_position(RUNTIME_PLOT_EXPONENTS[0]),
        runtime_axis_position(RUNTIME_PLOT_EXPONENTS[-1]),
    )


def format_number(value: float) -> str:
    if math.isfinite(value) and float(value).is_integer():
        return str(int(value))
    return f"{value:.6f}".rstrip("0").rstrip(".")


def color_name(method: MethodKey) -> str:
    return f"gapwtime{method.name.lower().replace('_', '')}"


def latex_escape(text: str) -> str:
    return (
        text.replace("\\", r"\textbackslash{}")
        .replace("&", r"\&")
        .replace("%", r"\%")
        .replace("$", r"\$")
        .replace("#", r"\#")
        .replace("_", r"\_")
        .replace("{", r"\{")
        .replace("}", r"\}")
    )


def coordinates(values: list[float]) -> str:
    points = [
        (
            f"({format_number(runtime_axis_position(exponent))},"
            f"{format_number(value)})"
        )
        for exponent, value in zip(RUNTIME_PLOT_EXPONENTS, values)
        if math.isfinite(value)
    ]
    return " ".join(points)


def aggregate_runtime_series(
    results: list[InstanceResult],
    baselines: dict[tuple[str, str], float],
    exponents: tuple[float, ...] = RUNTIME_PLOT_EXPONENTS,
) -> dict[MethodKey, list[float]]:
    gaps_by_method: dict[
        MethodKey,
        dict[float, dict[str, list[float]]],
    ] = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))

    for result in results:
        for exponent in exponents:
            if not method_is_active_at_runtime_point(result.method, exponent):
                continue
            gap = median_gap_at_budget(result, exponent, baselines)
            if gap is not None:
                gaps_by_method[result.method][exponent][result.dataset].append(gap)

    return {
        method: [
            dataset_balanced_mean(exponent_gaps.get(exponent, {}))
            for exponent in exponents
        ]
        for method, exponent_gaps in gaps_by_method.items()
    }


def render_addplots(series: dict[MethodKey, list[float]]) -> list[str]:
    lines: list[str] = []
    for method in sorted(series, key=method_sort_key):
        lines.append(
            f"\\addplot[color={color_name(method)}, mark=none, thick, solid] "
            f"coordinates {{{coordinates(series[method])}}};"
        )
    return lines


def legend_methods(methods: list[MethodKey]) -> list[MethodKey]:
    method_by_id = {method.name: method for method in methods}
    return [method_by_id[name] for name in LEGEND_METHOD_NAMES if name in method_by_id]


def render_legend_entries(methods: list[MethodKey]) -> list[str]:
    lines: list[str] = []
    for method in legend_methods(methods):
        lines.append(f"\\addlegendimage{{color={color_name(method)}, mark=none, thick, solid}}")
        lines.append(f"\\addlegendentry{{{latex_escape(LEGEND_LABELS[method.name])}}}")
    return lines


def axis_ticks(*, show_labels: bool = True) -> list[str]:
    ticks = ",".join(
        format_number(runtime_axis_position(exponent))
        for exponent in RUNTIME_MAJOR_EXPONENTS
    )
    lines = [f"    xtick={{{ticks}}},"]
    if show_labels:
        labels = ",".join(
            runtime_label(exponent)
            for exponent in RUNTIME_MAJOR_EXPONENTS
        )
        lines.append(f"    xticklabels={{{labels}}},")
    else:
        lines.append("    xticklabel=\\empty,")
    return lines


def render_top_axis(
    series: dict[MethodKey, list[float]],
    ymax: float,
    methods: list[MethodKey],
) -> list[str]:
    xmin, xmax = runtime_axis_bounds()
    return [
        "\\resizebox{0.94\\linewidth}{!}{%",
        "\\begin{tikzpicture}[trim axis left, trim axis right]",
        "\\begin{axis}[",
        "    scale only axis,",
        "    width=\\linewidth,",
        "    height=0.43\\linewidth,",
        f"    xmin={format_number(xmin)}, xmax={format_number(xmax)},",
        "    ymin=0,",
        f"    ymax={format_number(ymax)},",
        *axis_ticks(),
        "    xlabel={Vertex insertion budget},",
        "    xlabel style={font=\\fontsize{8.51}{10.21}\\selectfont},",
        "    title={GTSP + MOM + BAF},",
        "    title style={font=\\fontsize{9.57}{11.49}\\selectfont},",
        "    tick label style={font=\\fontsize{8.51}{10.21}\\selectfont},",
        "    grid=major,",
        "    legend columns=2,",
        "    legend style={at={(0.5,-0.24)}, anchor=north, draw=none, font=\\fontsize{8.51}{10.21}\\selectfont},",
        "]",
        *render_addplots(series),
        *render_legend_entries(methods),
        "\\end{axis}",
        "\\end{tikzpicture}",
        "}%",
    ]


def render_small_axis(
    dataset: str,
    series: dict[MethodKey, list[float]],
    ymax: float,
    *,
    show_ytick_labels: bool,
) -> list[str]:
    xmin, xmax = runtime_axis_bounds()
    axis_options = [
        "    width=\\linewidth,",
        "    height=0.92\\linewidth,",
        f"    xmin={format_number(xmin)}, xmax={format_number(xmax)},",
        "    ymin=0,",
        f"    ymax={format_number(ymax)},",
        *axis_ticks(show_labels=False),
        f"    title={{{dataset.upper()}}},",
        "    grid=major,",
        "    tick label style={font=\\fontsize{8.89}{10.67}\\selectfont},",
        "    title style={font=\\fontsize{10}{12}\\selectfont},",
    ]
    if not show_ytick_labels:
        axis_options.append("    yticklabel style={text opacity=0},")

    return [
        "\\begin{minipage}{0.33\\linewidth}",
        "\\centering",
        "\\resizebox{0.90\\linewidth}{!}{%",
        "\\begin{tikzpicture}[trim axis left, trim axis right]",
        "\\begin{axis}[",
        "    scale only axis,",
        *axis_options,
        "]",
        *render_addplots(series),
        "\\end{axis}",
        "\\end{tikzpicture}",
        "}%",
        "\\end{minipage}%",
    ]


def render_tex(
    combined_series: dict[MethodKey, list[float]],
    per_dataset_series: dict[str, dict[MethodKey, list[float]]],
    *,
    raw: bool = False,
) -> str:
    methods = sorted(combined_series, key=method_sort_key)
    large_ymax = LARGE_Y_AXIS_MAX
    color_methods = sorted(
        (MethodKey(name) for name in METHOD_COLORS),
        key=method_sort_key,
    )
    color_lines = [
        f"\\definecolor{{{color_name(method)}}}{{HTML}}{{{method.color.removeprefix('#')}}}"
        for method in color_methods
    ]
    if raw:
        generator_filename = "generate_gap_w_time_raw.py"
        aggregation_comments = [
            "% Each library-level axis averages per-instance median gaps directly.",
            "% The large axis averages library-level means so GTSP, MOM, and BAF have equal weight.",
            "% The small axes show the statistic for each library separately.",
        ]
        caption = (
            "\\AKrr{Mean of the per-instance median gaps to the official best-known solution by "
            "vertex-insertion budget. "
            "Each library-level curve directly averages the per-instance median gaps; the lower panel "
            "combines GTSP, MOM, and BAF with equal library weight.}"
        )
        figure_label = "fig:gap-w-time-raw"
    else:
        generator_filename = "generate_gap_w_time.py"
        aggregation_comments = [
            "% Each library-level axis averages per-instance median gaps directly.",
            "% The large axis averages library-level means so GTSP, MOM, and BAF have equal weight.",
            "% The small axes show the same statistic for each library separately.",
        ]
        caption = (
            "\\AKrr{Mean of the per-instance median gaps to the official best-known solution by "
            "vertex-insertion budget. "
            "Each library-level curve directly averages the per-instance median gaps; the lower panel "
            "combines GTSP, MOM, and BAF with equal library weight.}"
        )
        figure_label = "fig:gap-w-time"

    lines = [
        f"% Generated by scripts/{generator_filename}.",
        "% Requires \\usepackage{pgfplots} and \\usepackage{graphicx}.",
        "% Gaps are computed relative to the official best-known solution.",
        *aggregation_comments,
        *color_lines,
        "",
        "\\begin{figure}[H]",
        "\\centering",
        "\\noindent",
    ]

    for index, dataset in enumerate(DATASETS):
        lines.extend(
            render_small_axis(
                dataset,
                per_dataset_series[dataset],
                SMALL_Y_AXIS_MAX_BY_DATASET[dataset],
                show_ytick_labels=True,
            )
        )
        if index < len(DATASETS) - 1:
            lines.append("\\hfill%")

    lines.extend(
        [
            "\\par\\vspace{0.8em}",
            "\\noindent",
            "\\makebox[\\linewidth][l]{%",
            "    \\hspace{-2.4em}%",
            "    \\raisebox{-0.5\\height}[0pt][0pt]{%",
            "        \\rotatebox{90}{\\fontsize{7.5}{9}\\selectfont \\shortstack{\\AKrr{Mean of the per-instance median gaps}\\\\ \\AKrr{to the official best-known solution (\\%)}}}}}%",
            "\\par\\vspace{0.4em}",
            *render_top_axis(combined_series, large_ymax, methods),
            "\\vspace{0.6em}",
            f"\\caption{{{caption}}}",
            f"\\label{{{figure_label}}}",
            "\\end{figure}",
            "",
        ]
    )
    return "\n".join(lines)


def parse_args() -> argparse.Namespace:
    default_data_root = Path(__file__).resolve().parents[1] / "data"
    default_output = Path(__file__).resolve().parent / "generated" / OUTPUT_FILENAME

    parser = argparse.ArgumentParser(
        description="Generate a PGFPlots TeX figure for gap by vertex-insertion budget."
    )
    parser.add_argument(
        "--data-root",
        type=Path,
        default=default_data_root,
        help="Root directory containing gtsp_lib, mom_lib, and baf_lib.",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=default_output,
        help=f"Output TeX file. Defaults to scripts/generated/{OUTPUT_FILENAME}.",
    )
    parser.add_argument(
        "--results-dir-name",
        default=RESULTS_DIR_NAME,
        help=(
            "Experiment result directory name inside each dataset folder. "
            f"Defaults to {RESULTS_DIR_NAME}."
        ),
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    data_root = args.data_root.resolve()

    all_results: list[InstanceResult] = []
    per_dataset_results: dict[str, list[InstanceResult]] = {}
    skipped: list[tuple[Path, str]] = []

    for dataset in DATASETS:
        results, dataset_skipped = load_dataset(
            data_root,
            dataset,
            args.results_dir_name,
        )
        if not results:
            raise SystemExit(f"No experiment result files could be loaded for {dataset}.")
        per_dataset_results[dataset] = results
        all_results.extend(results)
        skipped.extend(dataset_skipped)

    if skipped:
        print(f"Skipped or missing inputs: {len(skipped)}", file=sys.stderr)
        for path, reason in skipped[:20]:
            print(f"  {path}: {reason}", file=sys.stderr)
        if len(skipped) > 20:
            print(f"  ... {len(skipped) - 20} more", file=sys.stderr)

    if not all_results:
        raise SystemExit("No experiment result files could be loaded.")

    baselines = compute_official_baselines(all_results)
    if not baselines:
        raise SystemExit("No positive official best-known baseline values could be loaded.")

    combined_series = aggregate_runtime_series(all_results, baselines)
    per_dataset_series = {
        dataset: aggregate_runtime_series(results, baselines)
        for dataset, results in per_dataset_results.items()
    }

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        render_tex(combined_series, per_dataset_series),
        encoding="utf-8",
    )

    print(f"Loaded result files: {len(all_results)}")
    print(f"Instances with official best-known baselines: {len(baselines)}")
    print(f"Wrote: {args.output.resolve()}")


if __name__ == "__main__":
    main()
