#!/usr/bin/env python3

from __future__ import annotations

import argparse
import math
import re
from dataclasses import dataclass
from pathlib import Path


FIGURE_FILES = (
    ("gap_w_time", "gap_w_time.tex"),
    ("gap_w_cluster_size", "gap_w_cluster_size.tex"),
)
# Each pair compares the two removal strategies under the same insertion method.
METHOD_PAIRS = (
    ("single no reinsert", "UNIFORM_SINGLE_NO_REINSERT", "WEIGHTED_SINGLE_NO_REINSERT"),
    ("single reinsert", "UNIFORM_SINGLE_REINSERT", "WEIGHTED_SINGLE_REINSERT"),
    ("all reinsert", "UNIFORM_ALL_REINSERT", "WEIGHTED_ALL_REINSERT"),
    ("all no reinsert", "UNIFORM_ALL_NO_REINSERT", "WEIGHTED_ALL_NO_REINSERT"),
)
COLOR_SUFFIX_TO_METHOD = {
    "uniformsinglenoreinsert": "UNIFORM_SINGLE_NO_REINSERT",
    "weightedsinglenoreinsert": "WEIGHTED_SINGLE_NO_REINSERT",
    "uniformsinglereinsert": "UNIFORM_SINGLE_REINSERT",
    "weightedsinglereinsert": "WEIGHTED_SINGLE_REINSERT",
    "uniformallreinsert": "UNIFORM_ALL_REINSERT",
    "weightedallreinsert": "WEIGHTED_ALL_REINSERT",
    "uniformallnoreinsert": "UNIFORM_ALL_NO_REINSERT",
    "weightedallnoreinsert": "WEIGHTED_ALL_NO_REINSERT",
}
TIE_TOLERANCE = 1e-12

# These expressions target the regular structure of the generated PGFPlots files;
# they are not intended to parse arbitrary TeX.
AXIS_RE = re.compile(r"\\begin\{axis\}\[(.*?)\](.*?)\\end\{axis\}", re.DOTALL)
TITLE_RE = re.compile(r"title=\{([^{}]+)\}")
ADDPLOT_RE = re.compile(
    r"\\addplot\[color=([^,\]]+)[^\]]*\]\s*coordinates\s*\{(.*?)\};",
    re.DOTALL,
)
COORDINATE_RE = re.compile(
    r"\(\s*([-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?)\s*,"
    r"\s*([-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?)\s*\)"
)


# Immutable records keep parsed data separate from calculated statistics.
@dataclass(frozen=True)
class AxisSeries:
    title: str
    series: dict[str, dict[float, float]]


@dataclass(frozen=True)
class Comparison:
    figure: str
    graph: str
    insertion_method: str
    point_count: int
    uniform_better_count: int
    weighted_better_count: int
    tie_count: int
    uniform_better_pct: float
    weighted_better_pct: float
    tie_pct: float
    avg_uniform_minus_weighted: float
    avg_weighted_minus_uniform: float


def format_number(value: float) -> str:
    # Missing statistics are rendered as empty cells in both output formats.
    if not math.isfinite(value):
        return ""
    if float(value).is_integer():
        return str(int(value))
    return f"{value:.3f}"


def render_markdown_table(headers: list[str], alignments: list[str], rows: list[list[str]]) -> list[str]:
    # Precompute widths so the Markdown source is readable as plain text.
    widths = [
        max(len(row[index]) for row in [headers, *rows])
        for index in range(len(headers))
    ]

    def render_row(cells: list[str], use_alignment: bool) -> str:
        padded_cells: list[str] = []
        for cell, alignment, width in zip(cells, alignments, widths):
            if use_alignment and alignment == "right":
                padded_cells.append(cell.rjust(width))
            else:
                padded_cells.append(cell.ljust(width))
        return "| " + " | ".join(padded_cells) + " |"

    separators: list[str] = []
    for width, alignment in zip(widths, alignments):
        dash_count = max(width, 3)
        if alignment == "right":
            separators.append("-" * (dash_count - 1) + ":")
        else:
            separators.append("-" * dash_count)

    return [
        render_row(headers, use_alignment=False),
        "| " + " | ".join(separators) + " |",
        *(render_row(row, use_alignment=True) for row in rows),
    ]


def color_to_method(color_name: str) -> str | None:
    # Generated color names may have a theme-specific prefix, hence suffix matching.
    for suffix, method in COLOR_SUFFIX_TO_METHOD.items():
        if color_name.endswith(suffix):
            return method
    return None


def parse_coordinates(raw_coordinates: str) -> dict[float, float]:
    points: dict[float, float] = {}
    for raw_x, raw_y in COORDINATE_RE.findall(raw_coordinates):
        # Normalization prevents insignificant floating-point differences from
        # stopping equivalent x-values from matching across two curves.
        x = round(float(raw_x), 10)
        points[x] = float(raw_y)
    return points


def parse_tex_axes(path: Path) -> list[AxisSeries]:
    content = path.read_text(encoding="utf-8")
    axes: list[AxisSeries] = []

    for options, body in AXIS_RE.findall(content):
        title_match = TITLE_RE.search(options)
        if title_match is None:
            continue

        series: dict[str, dict[float, float]] = {}
        for color_name, raw_coordinates in ADDPLOT_RE.findall(body):
            method = color_to_method(color_name)
            if method is None:
                # Ignore auxiliary plots that do not represent a target method.
                continue
            series[method] = parse_coordinates(raw_coordinates)

        axes.append(AxisSeries(title=title_match.group(1), series=series))

    return axes


def compare_pair(
    figure: str,
    graph: str,
    insertion_method: str,
    uniform_points: dict[float, float],
    weighted_points: dict[float, float],
) -> Comparison:
    # A comparison is valid only where both curves define a value.
    common_x = sorted(uniform_points.keys() & weighted_points.keys())
    return compare_value_pairs(
        figure,
        graph,
        insertion_method,
        [(uniform_points[x], weighted_points[x]) for x in common_x],
    )


def compare_value_pairs(
    figure: str,
    graph: str,
    insertion_method: str,
    value_pairs: list[tuple[float, float]],
) -> Comparison:
    point_count = len(value_pairs)
    if point_count == 0:
        # Preserve the report row even when no common x-values are available.
        return Comparison(
            figure=figure,
            graph=graph,
            insertion_method=insertion_method,
            point_count=0,
            uniform_better_count=0,
            weighted_better_count=0,
            tie_count=0,
            uniform_better_pct=math.nan,
            weighted_better_pct=math.nan,
            tie_pct=math.nan,
            avg_uniform_minus_weighted=math.nan,
            avg_weighted_minus_uniform=math.nan,
        )

    uniform_better = 0
    weighted_better = 0
    ties = 0
    uniform_minus_weighted = 0.0

    for uniform_value, weighted_value in value_pairs:
        difference = uniform_value - weighted_value
        uniform_minus_weighted += difference

        # Gap is minimized, so the smaller plotted value is better.
        if abs(difference) <= TIE_TOLERANCE:
            ties += 1
        elif difference < 0:
            uniform_better += 1
        else:
            weighted_better += 1

    avg_uniform_minus_weighted = uniform_minus_weighted / point_count
    # Store both difference directions to make each output column explicit.
    return Comparison(
        figure=figure,
        graph=graph,
        insertion_method=insertion_method,
        point_count=point_count,
        uniform_better_count=uniform_better,
        weighted_better_count=weighted_better,
        tie_count=ties,
        uniform_better_pct=100.0 * uniform_better / point_count,
        weighted_better_pct=100.0 * weighted_better / point_count,
        tie_pct=100.0 * ties / point_count,
        avg_uniform_minus_weighted=avg_uniform_minus_weighted,
        avg_weighted_minus_uniform=-avg_uniform_minus_weighted,
    )


def compare_figure(figure: str, path: Path) -> list[Comparison]:
    comparisons: list[Comparison] = []
    for axis in parse_tex_axes(path):
        # Retain all matched pairs to compute an axis-level pooled comparison.
        aggregate_pairs: list[tuple[float, float]] = []
        for insertion_method, uniform_method, weighted_method in METHOD_PAIRS:
            uniform_points = axis.series.get(uniform_method, {})
            weighted_points = axis.series.get(weighted_method, {})
            common_x = sorted(uniform_points.keys() & weighted_points.keys())
            aggregate_pairs.extend((uniform_points[x], weighted_points[x]) for x in common_x)
            comparisons.append(
                compare_pair(
                    figure=figure,
                    graph=axis.title,
                    insertion_method=insertion_method,
                    uniform_points=uniform_points,
                    weighted_points=weighted_points,
                )
            )
        comparisons.append(
            compare_value_pairs(
                figure=figure,
                graph=axis.title,
                insertion_method="all insertion methods",
                value_pairs=aggregate_pairs,
            )
        )
    return comparisons


def render_markdown(comparisons: list[Comparison]) -> str:
    lines = [
        "# Uniform vs weighted gap comparison",
        "",
        "This report is parsed from the generated TeX figures. Lower gap is better. "
        "Percentages use only x-values present in both compared curves. "
        "Rows labelled `all insertion methods` pool all four fixed insertion methods. "
        "Average differences are in percentage points of gap: "
        "`U-W = mean(u_i - w_i)` and `W-U = mean(w_i - u_i)`.",
        "",
    ]

    # Keep sections in the same order as the input figure configuration.
    for figure, _filename in FIGURE_FILES:
        lines.extend([f"## {figure}", ""])
        rows = []
        for comparison in [item for item in comparisons if item.figure == figure]:
            rows.append(
                [
                    comparison.graph,
                    comparison.insertion_method,
                    str(comparison.point_count),
                    f"{format_number(comparison.uniform_better_pct)}%",
                    f"{format_number(comparison.weighted_better_pct)}%",
                    f"{format_number(comparison.tie_pct)}%",
                    format_number(comparison.avg_uniform_minus_weighted),
                    format_number(comparison.avg_weighted_minus_uniform),
                ]
            )
        lines.extend(
            render_markdown_table(
                headers=[
                    "graph",
                    "insertion method",
                    "points",
                    "uniform better",
                    "weighted better",
                    "ties",
                    "avg U-W",
                    "avg W-U",
                ],
                alignments=[
                    "left",
                    "left",
                    "right",
                    "right",
                    "right",
                    "right",
                    "right",
                    "right",
                ],
                rows=rows,
            )
        )
        lines.append("")

    return "\n".join(lines)


def render_csv(comparisons: list[Comparison]) -> str:
    # CSV includes raw counts in addition to the percentages shown in Markdown.
    rows = [
        "figure,graph,insertion_method,points,uniform_better_pct,weighted_better_pct,"
        "tie_pct,avg_uniform_minus_weighted,avg_weighted_minus_uniform,"
        "uniform_better_count,weighted_better_count,tie_count"
    ]
    for comparison in comparisons:
        rows.append(
            ",".join(
                [
                    comparison.figure,
                    comparison.graph,
                    comparison.insertion_method,
                    str(comparison.point_count),
                    format_number(comparison.uniform_better_pct),
                    format_number(comparison.weighted_better_pct),
                    format_number(comparison.tie_pct),
                    format_number(comparison.avg_uniform_minus_weighted),
                    format_number(comparison.avg_weighted_minus_uniform),
                    str(comparison.uniform_better_count),
                    str(comparison.weighted_better_count),
                    str(comparison.tie_count),
                ]
            )
        )
    return "\n".join(rows)


def parse_args() -> argparse.Namespace:
    # Resolve the default relative to this script, independent of the working directory.
    generated_dir = Path(__file__).resolve().parent / "generated"
    parser = argparse.ArgumentParser(
        description="Compare uniform and weighted curves by parsing generated PGFPlots TeX files."
    )
    parser.add_argument(
        "--generated-dir",
        type=Path,
        default=generated_dir,
        help="Directory containing gap_w_time.tex and gap_w_cluster_size.tex.",
    )
    parser.add_argument(
        "--format",
        choices=("markdown", "csv"),
        default="markdown",
        help="Output format. Defaults to markdown.",
    )
    parser.add_argument(
        "--output",
        type=Path,
        help="Optional output file. If omitted, the report is printed to stdout.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    comparisons: list[Comparison] = []

    for figure, filename in FIGURE_FILES:
        path = args.generated_dir / filename
        if not path.is_file():
            raise SystemExit(f"Missing generated TeX file: {path}")
        comparisons.extend(compare_figure(figure, path))

    # Render only after all figures have been parsed and compared.
    report = render_csv(comparisons) if args.format == "csv" else render_markdown(comparisons)
    if args.output is None:
        print(report)
        return

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(report + "\n", encoding="utf-8")
    print(f"Wrote: {args.output.resolve()}")


if __name__ == "__main__":
    main()
