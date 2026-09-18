#!/usr/bin/env python3

from __future__ import annotations

import argparse
import itertools
import math
import re
import statistics
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy import stats


RESULTS_DIR_NAME = "experiment_fast_results_insert_vertex_limit_10runs"
OUTPUT_FILENAMES = {
    "aggregate": "optimized_variant_aggregate_statistics.tex",
    "pairwise": "optimized_variant_paired_comparisons.tex",
    "instances": "optimized_variant_instance_statistics.tex",
}
DEFAULT_RUNS = 10
DEFAULT_STOPPING_LIMIT_SECONDS = 5.0
DEFAULT_BOOTSTRAP_SAMPLES = 20_000
DEFAULT_RANDOM_SEED = 20_260_911
TIE_TOLERANCE = 1e-12


@dataclass(frozen=True)
class DatasetConfig:
    key: str
    label: str
    directory_name: str
    included_instances: frozenset[str] | None = None


@dataclass(frozen=True)
class MethodConfig:
    alias: str
    directory_name: str
    description: str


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

DATASETS = (
    DatasetConfig("gtsp", r"GTSP\_LIB", "gtsp_lib"),
    DatasetConfig("baf", r"BAF\_LIB", "baf_lib"),
    DatasetConfig("mom", r"MOM\_LIB", "mom_lib", MOM_INCLUDED_INSTANCES),
)

METHODS = (
    MethodConfig(
        "USWRf",
        "UNIFORM_SINGLE_REINSERT_FAST",
        "fast uniform single with reinsertions",
    ),
    MethodConfig(
        "UAWRf",
        "UNIFORM_ALL_REINSERT_FAST",
        "fast uniform all with reinsertions",
    ),
    MethodConfig(
        "UANRf",
        "UNIFORM_ALL_NO_REINSERT_FAST",
        "fast uniform all without reinsertions",
    ),
)

FLOAT_PATTERN = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?"
RUNS_RE = re.compile(r"^\s*Runs\s*:\s*(\d+)\s*$")
SEED_RE = re.compile(r"^\s*===\s*Seed\s+(\d+)\s*===\s*$")
OFFICIAL_BEST_RE = re.compile(r"^\s*OfficialBest\s*:\s*(\S+)\s*$")
TRACE_RE = re.compile(
    rf"^\s*Time:\s*(?P<time>.*?)\s*,\s*Size:\s*(?P<size>{FLOAT_PATTERN})"
)
INITIAL_RE = re.compile(r"\bInitial\b")
ITERATION_RE = re.compile(r"\bIteration:\s*\d+")
TIME_COMPONENT_RE = re.compile(r"(\d+)(d|h|ms|us|m|s)\b")
TIME_FACTORS = {
    "d": 86_400.0,
    "h": 3_600.0,
    "m": 60.0,
    "s": 1.0,
    "ms": 1e-3,
    "us": 1e-6,
}


@dataclass(frozen=True)
class TracePoint:
    elapsed_seconds: float
    solution: float


@dataclass(frozen=True)
class ParsedResult:
    official_best: float
    selected_solutions: tuple[float, ...]


@dataclass(frozen=True)
class InstanceResult:
    dataset: DatasetConfig
    method: MethodConfig
    instance_name: str
    official_best: float
    solutions: tuple[float, ...]

    @property
    def mean(self) -> float:
        return statistics.fmean(self.solutions)

    @property
    def median(self) -> float:
        return statistics.median(self.solutions)

    @property
    def best(self) -> float:
        return min(self.solutions)

    @property
    def worst(self) -> float:
        return max(self.solutions)

    @property
    def sample_standard_deviation(self) -> float:
        if len(self.solutions) < 2:
            return 0.0
        return statistics.stdev(self.solutions)

    @property
    def successes(self) -> int:
        return sum(value <= self.official_best for value in self.solutions)

    @property
    def success_rate(self) -> float:
        return 100.0 * self.successes / len(self.solutions)

    @property
    def mean_gap(self) -> float:
        return 100.0 * (self.mean - self.official_best) / self.official_best


@dataclass(frozen=True)
class AggregateResult:
    dataset: DatasetConfig
    method: MethodConfig
    number_of_instances: int
    mean_gap: float
    confidence_interval: tuple[float, float]
    run_success_rate: float
    solved_instances: int


@dataclass(frozen=True)
class PairwiseResult:
    dataset_label: str
    first_method: MethodConfig
    second_method: MethodConfig
    wins: int
    ties: int
    losses: int
    mean_difference: float
    confidence_interval: tuple[float, float]
    median_difference: float
    raw_p_value: float
    adjusted_p_value: float = math.nan


def natural_key(text: str) -> list[object]:
    return [
        int(part) if part.isdigit() else part.lower()
        for part in re.split(r"(\d+)", text)
    ]


def parse_finite_float(raw_value: str) -> float | None:
    try:
        value = float(raw_value)
    except ValueError:
        return None
    return value if math.isfinite(value) else None


def parse_positive_float(raw_value: str) -> float:
    value = parse_finite_float(raw_value)
    if value is None or value <= 0:
        raise argparse.ArgumentTypeError(
            f"expected a positive finite number, received {raw_value!r}"
        )
    return value


def parse_positive_integer(raw_value: str) -> int:
    try:
        value = int(raw_value)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(
            f"expected a positive integer, received {raw_value!r}"
        ) from exc
    if value <= 0:
        raise argparse.ArgumentTypeError(
            f"expected a positive integer, received {raw_value!r}"
        )
    return value


def parse_elapsed_seconds(raw_value: str) -> float | None:
    components = TIME_COMPONENT_RE.findall(raw_value)
    if not components:
        return None
    return sum(int(value) * TIME_FACTORS[unit] for value, unit in components)


def select_solution(
    trace: list[TracePoint], stopping_limit_seconds: float
) -> float:
    if not trace:
        raise ValueError("run has no solution trace")
    selected = trace[0]
    for point in trace[1:]:
        if point.elapsed_seconds < selected.elapsed_seconds:
            raise ValueError("run has decreasing elapsed times")
        if point.solution > selected.solution + TIE_TOLERANCE:
            raise ValueError("run has an increasing solution value")
        if point.elapsed_seconds - selected.elapsed_seconds > stopping_limit_seconds:
            break
        selected = point
    return selected.solution


def parse_result_file(
    path: Path,
    number_of_runs: int,
    stopping_limit_seconds: float,
) -> ParsedResult:
    declared_runs: int | None = None
    official_best: float | None = None
    seed_numbers: list[int] = []
    traces: list[list[TracePoint]] = []
    current_trace: list[TracePoint] | None = None

    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if match := RUNS_RE.match(line):
                declared_runs = int(match.group(1))
                continue
            if match := SEED_RE.match(line):
                if current_trace is not None:
                    traces.append(current_trace)
                seed_numbers.append(int(match.group(1)))
                current_trace = []
                continue
            if match := OFFICIAL_BEST_RE.match(line):
                official_best = parse_finite_float(match.group(1))
                continue
            if current_trace is None:
                continue
            trace_match = TRACE_RE.match(line)
            if trace_match is None:
                continue
            if INITIAL_RE.search(line) is None and ITERATION_RE.search(line) is None:
                continue
            elapsed_seconds = parse_elapsed_seconds(trace_match.group("time"))
            solution = parse_finite_float(trace_match.group("size"))
            if elapsed_seconds is None or solution is None or solution <= 0:
                raise ValueError("trace contains an invalid time or solution value")
            current_trace.append(TracePoint(elapsed_seconds, solution))

    if current_trace is not None:
        traces.append(current_trace)
    if declared_runs is not None and declared_runs != len(traces):
        raise ValueError(
            f"file declares {declared_runs} runs but contains {len(traces)}"
        )
    if len(seed_numbers) != len(set(seed_numbers)):
        raise ValueError("file contains duplicate seed numbers")
    if len(traces) < number_of_runs:
        raise ValueError(
            f"expected at least {number_of_runs} runs but parsed {len(traces)}"
        )
    if official_best is None or official_best <= 0:
        raise ValueError("file has no positive OfficialBest value")

    selected = tuple(
        select_solution(trace, stopping_limit_seconds)
        for trace in traces[:number_of_runs]
    )
    return ParsedResult(official_best, selected)


def collect_results(
    data_root: Path,
    results_directory_name: str,
    number_of_runs: int,
    stopping_limit_seconds: float,
) -> list[InstanceResult]:
    results: list[InstanceResult] = []
    errors: list[str] = []

    for dataset in DATASETS:
        instance_sets: dict[str, set[str]] = {}
        for method in METHODS:
            method_directory = (
                data_root
                / dataset.directory_name
                / results_directory_name
                / method.directory_name
            )
            if not method_directory.is_dir():
                errors.append(f"missing variant directory: {method_directory}")
                instance_sets[method.alias] = set()
                continue

            method_instances: set[str] = set()
            result_files = sorted(
                method_directory.glob("*.txt"),
                key=lambda item: natural_key(item.stem),
            )
            for result_file in result_files:
                if (
                    dataset.included_instances is not None
                    and result_file.stem not in dataset.included_instances
                ):
                    continue
                method_instances.add(result_file.stem)
                try:
                    parsed = parse_result_file(
                        result_file,
                        number_of_runs,
                        stopping_limit_seconds,
                    )
                except ValueError as exc:
                    errors.append(f"{result_file}: {exc}")
                    continue
                results.append(
                    InstanceResult(
                        dataset=dataset,
                        method=method,
                        instance_name=result_file.stem,
                        official_best=parsed.official_best,
                        solutions=parsed.selected_solutions,
                    )
                )
            instance_sets[method.alias] = method_instances

        reference_set = instance_sets[METHODS[0].alias]
        for method in METHODS[1:]:
            current_set = instance_sets[method.alias]
            if current_set != reference_set:
                missing = sorted(reference_set - current_set, key=natural_key)
                extra = sorted(current_set - reference_set, key=natural_key)
                errors.append(
                    f"{dataset.key}/{method.alias} has a different instance set; "
                    f"missing={missing}, extra={extra}"
                )
        if dataset.included_instances is not None:
            missing_included = dataset.included_instances - reference_set
            if missing_included:
                errors.append(
                    f"{dataset.key} is missing requested instances: "
                    f"{sorted(missing_included, key=natural_key)}"
                )

    if errors:
        preview = "\n".join(f"- {message}" for message in errors[:20])
        remainder = "" if len(errors) <= 20 else f"\n- ... and {len(errors) - 20} more"
        raise ValueError(f"input validation failed:\n{preview}{remainder}")

    by_instance: dict[tuple[str, str], list[InstanceResult]] = {}
    for result in results:
        key = result.dataset.key, result.instance_name
        by_instance.setdefault(key, []).append(result)
    for key, entries in by_instance.items():
        best_known_values = {entry.official_best for entry in entries}
        if len(entries) != len(METHODS):
            raise ValueError(f"{key} does not contain all three variants")
        if len(best_known_values) != 1:
            raise ValueError(f"{key} has inconsistent OfficialBest values")

    dataset_order = {dataset.key: index for index, dataset in enumerate(DATASETS)}
    method_order = {method.alias: index for index, method in enumerate(METHODS)}
    results.sort(
        key=lambda result: (
            dataset_order[result.dataset.key],
            natural_key(result.instance_name),
            method_order[result.method.alias],
        )
    )
    return results


def index_results(
    results: list[InstanceResult],
) -> dict[tuple[str, str, str], InstanceResult]:
    return {
        (result.dataset.key, result.instance_name, result.method.alias): result
        for result in results
    }


def instance_names(
    results_index: dict[tuple[str, str, str], InstanceResult],
    dataset_keys: tuple[str, ...],
) -> list[tuple[str, str]]:
    dataset_order = {dataset.key: index for index, dataset in enumerate(DATASETS)}
    keys = {
        (dataset_key, instance_name)
        for dataset_key, instance_name, method_alias in results_index
        if dataset_key in dataset_keys and method_alias == METHODS[0].alias
    }
    return sorted(
        keys,
        key=lambda key: (dataset_order[key[0]], natural_key(key[1])),
    )


def percentile_bootstrap_mean_interval(
    values: np.ndarray,
    bootstrap_samples: int,
    rng: np.random.Generator,
) -> tuple[float, float]:
    if values.ndim != 1 or values.size == 0:
        raise ValueError("bootstrap values must be a non-empty vector")
    indices = rng.integers(
        0,
        values.size,
        size=(bootstrap_samples, values.size),
    )
    bootstrap_means = values[indices].mean(axis=1)
    lower, upper = np.quantile(bootstrap_means, (0.025, 0.975))
    return float(lower), float(upper)


def calculate_aggregates(
    results_index: dict[tuple[str, str, str], InstanceResult],
    bootstrap_samples: int,
    rng: np.random.Generator,
) -> list[AggregateResult]:
    aggregates: list[AggregateResult] = []
    for dataset in DATASETS:
        names = instance_names(results_index, (dataset.key,))
        for method in METHODS:
            entries = [
                results_index[(dataset_key, name, method.alias)]
                for dataset_key, name in names
            ]
            gaps = np.asarray([entry.mean_gap for entry in entries], dtype=float)
            confidence_interval = percentile_bootstrap_mean_interval(
                gaps, bootstrap_samples, rng
            )
            total_runs = sum(len(entry.solutions) for entry in entries)
            total_successes = sum(entry.successes for entry in entries)
            aggregates.append(
                AggregateResult(
                    dataset=dataset,
                    method=method,
                    number_of_instances=len(entries),
                    mean_gap=float(gaps.mean()),
                    confidence_interval=confidence_interval,
                    run_success_rate=100.0 * total_successes / total_runs,
                    solved_instances=sum(entry.successes > 0 for entry in entries),
                )
            )
    return aggregates


def holm_adjust(p_values: list[float]) -> list[float]:
    number_of_tests = len(p_values)
    order = sorted(range(number_of_tests), key=p_values.__getitem__)
    adjusted = [math.nan] * number_of_tests
    running_maximum = 0.0
    for rank, original_index in enumerate(order):
        candidate = min(1.0, (number_of_tests - rank) * p_values[original_index])
        running_maximum = max(running_maximum, candidate)
        adjusted[original_index] = running_maximum
    return adjusted


def calculate_pairwise_comparisons(
    results_index: dict[tuple[str, str, str], InstanceResult],
    bootstrap_samples: int,
    rng: np.random.Generator,
) -> list[PairwiseResult]:
    pairwise_results: list[PairwiseResult] = []
    comparison_groups = [
        (dataset.label, (dataset.key,)) for dataset in DATASETS
    ] + [("All", tuple(dataset.key for dataset in DATASETS))]

    for dataset_label, dataset_keys in comparison_groups:
        names = instance_names(results_index, dataset_keys)
        matrix = np.asarray(
            [
                [
                    results_index[(dataset_key, name, method.alias)].mean_gap
                    for method in METHODS
                ]
                for dataset_key, name in names
            ],
            dtype=float,
        )
        family: list[PairwiseResult] = []
        for first_index, second_index in itertools.combinations(range(len(METHODS)), 2):
            first = matrix[:, first_index]
            second = matrix[:, second_index]
            differences = first - second
            wins = int(np.sum(differences < -TIE_TOLERANCE))
            losses = int(np.sum(differences > TIE_TOLERANCE))
            ties = int(differences.size - wins - losses)
            if np.all(np.abs(differences) <= TIE_TOLERANCE):
                raw_p_value = 1.0
            else:
                wilcoxon_result = stats.wilcoxon(
                    first,
                    second,
                    zero_method="pratt",
                    correction=False,
                    alternative="two-sided",
                    method="approx",
                )
                raw_p_value = float(wilcoxon_result.pvalue)
            family.append(
                PairwiseResult(
                    dataset_label=dataset_label,
                    first_method=METHODS[first_index],
                    second_method=METHODS[second_index],
                    wins=wins,
                    ties=ties,
                    losses=losses,
                    mean_difference=float(differences.mean()),
                    confidence_interval=percentile_bootstrap_mean_interval(
                        differences, bootstrap_samples, rng
                    ),
                    median_difference=float(np.median(differences)),
                    raw_p_value=raw_p_value,
                )
            )

        adjusted_values = holm_adjust([entry.raw_p_value for entry in family])
        pairwise_results.extend(
            PairwiseResult(
                dataset_label=entry.dataset_label,
                first_method=entry.first_method,
                second_method=entry.second_method,
                wins=entry.wins,
                ties=entry.ties,
                losses=entry.losses,
                mean_difference=entry.mean_difference,
                confidence_interval=entry.confidence_interval,
                median_difference=entry.median_difference,
                raw_p_value=entry.raw_p_value,
                adjusted_p_value=adjusted,
            )
            for entry, adjusted in zip(family, adjusted_values, strict=True)
        )

    return pairwise_results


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


def format_cost(value: float) -> str:
    if value.is_integer():
        return str(int(value))
    return f"{value:.2f}"


def format_statistic(value: float) -> str:
    if abs(value) < 0.00005:
        return "0.0000"
    return f"{value:.4f}"


def format_p_value(value: float) -> str:
    if value < 0.001:
        return r"$<0.001$"
    return f"${value:.3f}$"


def render_aggregate_table(
    aggregates: list[AggregateResult],
    bootstrap_samples: int,
    stopping_limit_seconds: float,
    number_of_runs: int,
) -> list[str]:
    lines = [
        r"\begin{table}[H]",
        r"\centering",
        r"\small",
        r"\begin{adjustbox}{max width=\textwidth}",
        r"\begin{tabular}{llrrrr}",
        r"\toprule",
        r"Library & \AKrr{Variant} & $N$ & Mean gap (\%) [95\% CI] & Run SR (\%) & Solved instances \\",
        r"\midrule",
    ]
    for aggregate_index, aggregate in enumerate(aggregates):
        if aggregate_index and aggregate_index % len(METHODS) == 0:
            lines.append(r"\addlinespace")
        lower, upper = aggregate.confidence_interval
        lines.append(
            f"{aggregate.dataset.label} & {aggregate.method.alias} & "
            f"{aggregate.number_of_instances} & {aggregate.mean_gap:.4f} "
            f"[{lower:.4f}, {upper:.4f}] & {aggregate.run_success_rate:.1f} & "
            f"{aggregate.solved_instances}/{aggregate.number_of_instances} \\\\"
        )
    lines.extend(
        [
            r"\bottomrule",
            r"\end{tabular}",
            r"\end{adjustbox}",
            rf"\caption{{Aggregate results for the three optimized variants. The mean gap is the arithmetic mean of the instance-level gaps, where each instance-level gap is based on the mean of {number_of_runs} runs. Each run is stopped after {stopping_limit_seconds:g} seconds without improvement. The 95\% confidence intervals are percentile intervals obtained using {bootstrap_samples:,} nonparametric bootstrap resamples of the instances. Run SR is the percentage of runs that reach or improve the best-known solution, and solved instances counts instances with at least one successful run.}}",
            r"\label{tab:optimized-variant-aggregate-statistics}",
            r"\end{table}",
            "",
        ]
    )
    return lines


def render_pairwise_table(
    results: list[PairwiseResult], bootstrap_samples: int
) -> list[str]:
    lines = [
        r"\begin{table}[H]",
        r"\centering",
        r"\scriptsize",
        r"\begin{adjustbox}{max width=\textwidth}",
        r"\begin{tabular}{llrrrrr}",
        r"\toprule",
        r"Library & Comparison & W/T/L & Mean difference [95\% CI] & Median difference & Raw $p$ & Holm $p$ \\",
        r"\midrule",
    ]
    previous_label: str | None = None
    for result in results:
        if previous_label is not None and result.dataset_label != previous_label:
            lines.append(r"\addlinespace")
        lower, upper = result.confidence_interval
        lines.append(
            f"{result.dataset_label} & {result.first_method.alias} vs. "
            f"{result.second_method.alias} & {result.wins}/{result.ties}/{result.losses} & "
            f"{format_statistic(result.mean_difference)} "
            f"[{format_statistic(lower)}, {format_statistic(upper)}] & "
            f"{format_statistic(result.median_difference)} & "
            f"{format_p_value(result.raw_p_value)} & "
            f"{format_p_value(result.adjusted_p_value)} \\\\"
        )
        previous_label = result.dataset_label
    lines.extend(
        [
            r"\bottomrule",
            r"\end{tabular}",
            r"\end{adjustbox}",
            rf"\caption{{Paired comparisons on instance-level mean gaps. In each A-vs.-B comparison, W/T/L gives the number of instances on which A has a smaller/equal/larger mean gap than B. Differences are A minus B in percentage points, so a negative value favours A. The confidence interval is obtained from {bootstrap_samples:,} paired bootstrap resamples of instances. The two-sided Wilcoxon signed-rank tests use the Pratt treatment of zero differences, and the $p$-values are adjusted by Holm's method within each library and within the pooled All comparison.}}",
            r"\label{tab:optimized-variant-paired-comparisons}",
            r"\end{table}",
            "",
        ]
    )
    return lines


def group_heading_count(records: list[InstanceResult]) -> int:
    return sum(
        index == 0 or record.dataset.key != records[index - 1].dataset.key
        for index, record in enumerate(records)
    )


def panel_display_height(records: list[InstanceResult]) -> int:
    return len(records) + group_heading_count(records)


def split_into_two_panels(
    records: list[InstanceResult],
) -> list[list[InstanceResult]]:
    if len(records) < 2:
        raise ValueError("at least two records are required for the detailed table")
    best_cut: int | None = None
    best_score: tuple[int, int] | None = None
    for cut in range(1, len(records)):
        heights = (
            panel_display_height(records[:cut]),
            panel_display_height(records[cut:]),
        )
        score = max(heights), max(heights) - min(heights)
        if best_score is None or score < best_score:
            best_score = score
            best_cut = cut
    if best_cut is None:
        raise RuntimeError("could not divide the detailed table into panels")
    return [records[:best_cut], records[best_cut:]]


def render_detailed_row(result: InstanceResult) -> str:
    return " & ".join(
        (
            latex_escape(result.instance_name),
            format_cost(result.official_best),
            str(len(result.solutions)),
            f"{result.mean:.2f}",
            f"{result.median:.2f}",
            format_cost(result.best),
            format_cost(result.worst),
            f"{result.sample_standard_deviation:.2f}",
            f"{result.success_rate:.1f}",
        )
    ) + r" \\"


def render_detailed_panel(
    records: list[InstanceResult], previous_dataset_key: str | None
) -> list[str]:
    lines = [
        r"\begin{minipage}[t]{0.492\linewidth}",
        r"\centering",
        r"\begin{adjustbox}{max width=\linewidth}",
        r"\begin{tabular}{@{}lrrrrrrrr@{}}",
        r"\toprule",
        r"Instance & BKS & $n$ & Mean & Med. & Best & Worst & SD & SR \\",
        r"\midrule",
    ]
    active_dataset_key: str | None = None
    for index, record in enumerate(records):
        if record.dataset.key != active_dataset_key:
            if active_dataset_key is not None:
                lines.append(r"\addlinespace[0.8pt]")
            continued = (
                index == 0
                and previous_dataset_key is not None
                and record.dataset.key == previous_dataset_key
            )
            suffix = " (continued)" if continued else ""
            lines.append(
                r"\multicolumn{9}{@{}l}{\textbf{"
                + record.dataset.label
                + suffix
                + r"}} \\"
            )
            active_dataset_key = record.dataset.key
        lines.append(render_detailed_row(record))
    lines.extend(
        [
            r"\bottomrule",
            r"\end{tabular}",
            r"\end{adjustbox}",
            r"\end{minipage}%",
        ]
    )
    return lines


def render_detailed_table(
    records: list[InstanceResult],
    method: MethodConfig,
    stopping_limit_seconds: float,
) -> list[str]:
    panels = split_into_two_panels(records)
    lines = [
        r"\begin{table}[H]",
        r"\centering",
        r"{\fontsize{5}{5.1}\selectfont",
        r"\setlength{\tabcolsep}{0.7pt}",
        r"\renewcommand{\arraystretch}{1}",
        r"\noindent",
        r"\makebox[\linewidth][c]{%",
    ]
    previous_dataset_key: str | None = None
    for panel_index, panel in enumerate(panels):
        if panel_index:
            lines.append(r"\hfill%")
        lines.extend(render_detailed_panel(panel, previous_dataset_key))
        previous_dataset_key = panel[-1].dataset.key
    lines.extend(
        [
            r"}",
            r"}",
            r"\par\vspace{0.5mm}",
            rf"\caption{{Per-instance solution statistics for {method.alias} (\texttt{{{latex_escape(method.directory_name)}}}; {method.description}) under the {stopping_limit_seconds:g}-second non-improving-time stopping protocol. BKS denotes the best-known solution, $n$ is the number of runs, SD is the sample standard deviation of the final run costs, and SR is the percentage of runs whose final cost is no greater than BKS.}}",
            rf"\label{{tab:optimized-instance-statistics-{method.alias.lower()}}}",
            r"\end{table}",
            "",
        ]
    )
    return lines


def render_tex_files(
    results: list[InstanceResult],
    aggregates: list[AggregateResult],
    pairwise_results: list[PairwiseResult],
    bootstrap_samples: int,
    stopping_limit_seconds: float,
    number_of_runs: int,
    random_seed: int,
) -> dict[str, str]:
    header = [
        "% Generated by scripts/generate_optimized_variant_statistics.py.",
        "% It requires adjustbox and booktabs.",
        f"% Bootstrap random seed: {random_seed}.",
        "% Inferential unit: benchmark instance; repeated runs are not treated as independent instances.",
        "",
    ]
    table_groups = {
        "aggregate": render_aggregate_table(
            aggregates,
            bootstrap_samples,
            stopping_limit_seconds,
            number_of_runs,
        ),
        "pairwise": render_pairwise_table(pairwise_results, bootstrap_samples),
    }
    detailed_tables: list[str] = []
    for method in METHODS:
        method_records = [result for result in results if result.method == method]
        detailed_tables.extend(
            render_detailed_table(
                method_records,
                method,
                stopping_limit_seconds,
            )
        )
    table_groups["instances"] = detailed_tables
    return {
        OUTPUT_FILENAMES[key]: "\n".join([*header, *lines]).rstrip() + "\n"
        for key, lines in table_groups.items()
    }


def parse_args() -> argparse.Namespace:
    script_directory = Path(__file__).resolve().parent
    repository_root = script_directory.parent
    default_data_root = repository_root / "data"
    default_output_directory = repository_root / "paper" / "plots"
    parser = argparse.ArgumentParser(
        description=(
            "Generate LaTeX tables containing detailed and inferential statistics "
            "for USWRf, UAWRf, and UANRf."
        )
    )
    parser.add_argument(
        "--data-root",
        type=Path,
        default=default_data_root,
        help=f"benchmark data directory (default: {default_data_root})",
    )
    parser.add_argument(
        "--results-dir-name",
        default=RESULTS_DIR_NAME,
        help=(
            "results directory within each benchmark library "
            f"(default: {RESULTS_DIR_NAME})"
        ),
    )
    parser.add_argument(
        "--output-directory",
        "--output-dir",
        dest="output_directory",
        type=Path,
        default=default_output_directory,
        help=(
            "directory for the three generated LaTeX fragments "
            f"(default: {default_output_directory})"
        ),
    )
    parser.add_argument(
        "--runs",
        type=parse_positive_integer,
        default=DEFAULT_RUNS,
        help=f"number of runs used per instance (default: {DEFAULT_RUNS})",
    )
    parser.add_argument(
        "--stopping-limit",
        type=parse_positive_float,
        default=DEFAULT_STOPPING_LIMIT_SECONDS,
        help=(
            "seconds without improvement before stopping each run "
            f"(default: {DEFAULT_STOPPING_LIMIT_SECONDS:g})"
        ),
    )
    parser.add_argument(
        "--bootstrap-samples",
        type=parse_positive_integer,
        default=DEFAULT_BOOTSTRAP_SAMPLES,
        help=(
            "number of instance bootstrap resamples "
            f"(default: {DEFAULT_BOOTSTRAP_SAMPLES})"
        ),
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=DEFAULT_RANDOM_SEED,
        help=f"bootstrap random seed (default: {DEFAULT_RANDOM_SEED})",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    data_root = args.data_root.expanduser().resolve()
    output_directory = args.output_directory.expanduser().resolve()
    if not data_root.is_dir():
        raise SystemExit(f"data root not found: {data_root}")

    try:
        results = collect_results(
            data_root=data_root,
            results_directory_name=args.results_dir_name,
            number_of_runs=args.runs,
            stopping_limit_seconds=args.stopping_limit,
        )
        results_index = index_results(results)
        rng = np.random.default_rng(args.seed)
        aggregates = calculate_aggregates(
            results_index,
            args.bootstrap_samples,
            rng,
        )
        pairwise_results = calculate_pairwise_comparisons(
            results_index,
            args.bootstrap_samples,
            rng,
        )
        tex_files = render_tex_files(
            results=results,
            aggregates=aggregates,
            pairwise_results=pairwise_results,
            bootstrap_samples=args.bootstrap_samples,
            stopping_limit_seconds=args.stopping_limit,
            number_of_runs=args.runs,
            random_seed=args.seed,
        )
    except ValueError as exc:
        raise SystemExit(str(exc)) from exc

    output_directory.mkdir(parents=True, exist_ok=True)
    output_paths: list[Path] = []
    for filename, tex in tex_files.items():
        output_path = output_directory / filename
        output_path.write_text(tex, encoding="utf-8")
        output_paths.append(output_path)

    print(f"Parsed instance-variant results: {len(results)}")
    for dataset in DATASETS:
        count = sum(
            result.dataset == dataset and result.method == METHODS[0]
            for result in results
        )
        print(f"{dataset.key.upper()} instances per variant: {count}")
    print(f"Runs per instance: {args.runs}")
    print(f"Non-improving-time stopping limit: {args.stopping_limit:g} s")
    print(f"Bootstrap samples: {args.bootstrap_samples}")
    for output_path in output_paths:
        print(f"Wrote: {output_path}")


if __name__ == "__main__":
    main()
