#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""Calculate empirical CDFs of spatial distances between barcode pairs."""

import argparse
import csv
from dataclasses import dataclass
from itertools import combinations
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import yaml
from astropy.table import Table

from traceratops.core.chromatin_trace_table import (
    ChromatinTraceTable,
    micrometer_scale_from_xyz_unit,
    save_table_to_ecsv,
)
from traceratops.plot_him_matrix import load_matrix
from traceratops.script_banner import print_script_banner
from traceratops.trace_conformations import (
    ConfigurationLoader,
    coordinate_scale,
    measure_distances,
)

MAX_DEFAULT_CURVES = 12
QUANTILES = (10, 25, 50, 75, 90)


def parse_arguments():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input", required=True, type=Path, help="PWD .npy or native trace table."
    )
    parser.add_argument(
        "--barcodes", type=Path, help="Barcode axis file, required for PWD matrices."
    )
    selection = parser.add_mutually_exclusive_group(required=True)
    selection.add_argument(
        "--pairs", type=Path, help="Version 1.0 pair-selection YAML."
    )
    selection.add_argument(
        "--barcode_subset",
        nargs="+",
        type=int,
        help="Analyze every pair in this subset of barcode IDs.",
    )
    parser.add_argument(
        "--replicates", type=Path, help="CSV assigning observations to replicates."
    )
    parser.add_argument(
        "--input_unit",
        choices=("um", "nm"),
        help="Units of PWD matrix values (default: um).",
    )
    parser.add_argument(
        "--distance_unit",
        choices=("um", "nm"),
        default="um",
        help="Units for tables, plot and limits.",
    )
    parser.add_argument(
        "-O",
        "--output",
        type=Path,
        help="Output path prefix (default: input stem plus _pwd_cdf).",
    )
    parser.add_argument("--output_format", choices=("png", "pdf", "svg"), default="png")
    parser.add_argument(
        "--xlim",
        type=float,
        nargs=2,
        metavar=("MIN", "MAX"),
        help="Distance limits for plotting.",
    )
    parser.add_argument(
        "--median_markers", action="store_true", help="Mark each plotted sample median."
    )
    parser.add_argument(
        "--plot_replicates",
        action="store_true",
        help="Overlay replicate curves on pooled curves.",
    )
    plots = parser.add_mutually_exclusive_group()
    plots.add_argument(
        "--plot_pairs", nargs="+", help="Plot only the specified pair names."
    )
    plots.add_argument(
        "--no_plot", action="store_true", help="Write only numerical outputs."
    )
    return parser


def load_pairs(path):
    """Read the classifier's pair syntax in a standalone version 1.0 file."""
    with path.open(encoding="utf-8") as stream:
        try:
            config = yaml.load(stream, Loader=ConfigurationLoader)
        except yaml.YAMLError as error:
            raise ValueError(f"Invalid YAML in {path}: {error}") from error
    if not isinstance(config, dict) or config.get("format_version") != "1.0":
        raise ValueError('format_version must be "1.0"')
    if set(config) != {"format_version", "pairs"}:
        raise ValueError("Expected only format_version and pairs")
    pairs = config["pairs"]
    if not isinstance(pairs, dict) or not pairs:
        raise ValueError("pairs must be a nonempty mapping")
    for name, pair in pairs.items():
        if not isinstance(name, str) or not name.strip():
            raise ValueError("Pair names must be nonempty strings")
        if (
            not isinstance(pair, list)
            or len(pair) != 2
            or any(type(barcode) is not int for barcode in pair)
            or pair[0] == pair[1]
        ):
            raise ValueError(
                f"Pair {name!r} must contain two distinct integer barcodes"
            )
    return pairs


def load_barcode_axis(path):
    """Read traceratops' headerless integer barcode list, also accepting commas."""
    with path.open(encoding="utf-8") as stream:
        tokens = (
            " ".join(line.partition("#")[0] for line in stream)
            .replace(",", " ")
            .split()
        )
    try:
        barcodes = [int(token) for token in tokens]
    except ValueError as error:
        raise ValueError(
            "Barcode axis file must contain integer IDs without a header"
        ) from error
    if not barcodes or len(set(barcodes)) != len(barcodes):
        raise ValueError("Barcode axis requires at least one ID and no duplicate IDs")
    return barcodes


def extract_matrix_distances(matrix, barcodes, pairs):
    """Extract one observation per slice from the upper triangle of the PWD matrix."""
    if (
        matrix.ndim != 3
        or matrix.shape[:2] != (len(barcodes), len(barcodes))
        or matrix.dtype.kind not in "iuf"
    ):
        raise ValueError(
            "Expected a real-valued PWD matrix of shape (barcodes, barcodes, observations)"
        )
    index = {barcode: position for position, barcode in enumerate(barcodes)}
    distances = {}
    for name, (first, second) in pairs.items():
        try:
            row, column = sorted((index[first], index[second]))
        except KeyError as error:
            raise ValueError(
                f"Unknown barcode {error.args[0]} in pair {name!r}"
            ) from error
        distances[name] = matrix[row, column, :]
    return distances


def extract_trace_distances(trace_table, pairs):
    """Measure selected pairs directly using the classifier's localization rules."""
    data = trace_table.data
    if np.ma.getmaskarray(data["Trace_ID"]).any():
        raise ValueError("Cannot process a row with a missing Trace_ID")
    if not len(data):
        return {name: np.empty(0) for name in pairs}, []
    traces = data.group_by("Trace_ID").groups
    distances = {name: np.full(len(traces), np.nan) for name in pairs}
    for index, trace in enumerate(traces):
        measured, _ = measure_distances(trace, pairs)
        for name, distance in measured.items():
            if distance is not None:
                distances[name][index] = distance
    trace_ids = [str(trace_id) for trace_id in traces.keys["Trace_ID"]]
    return distances, trace_ids


def load_replicates(path, observation_count, trace_ids=None):
    """Read replicate labels in matrix slice order or by trace ID."""
    required = {"replicate"} if trace_ids is None else {"Trace_ID", "replicate"}
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        if set(reader.fieldnames or ()) != required or len(reader.fieldnames) != len(
            required
        ):
            raise ValueError(
                f"Replicate CSV must contain columns {', '.join(sorted(required))}"
            )
        rows = list(reader)
    if any(None in row or not (row["replicate"] or "").strip() for row in rows):
        raise ValueError("Each replicate row must contain a nonempty replicate name")
    if len(rows) != observation_count:
        raise ValueError("Replicate CSV must contain one row per observation")
    if trace_ids is None:
        return [row["replicate"].strip() for row in rows]
    by_id = {row["Trace_ID"]: row["replicate"].strip() for row in rows}
    if set(by_id) != set(trace_ids):
        raise ValueError("Replicate CSV must contain each input Trace_ID exactly once")
    return [by_id[trace_id] for trace_id in trace_ids]


@dataclass
class EmpiricalCDF:
    pair_name: str
    barcode_1: int
    barcode_2: int
    replicate: str | None
    distances: np.ndarray
    probabilities: np.ndarray
    n_valid: int
    n_missing: int
    quantiles: tuple
    mean: float

    @property
    def identifiers(self):
        scope = "pooled" if self.replicate is None else "replicate"
        return (
            self.pair_name,
            self.barcode_1,
            self.barcode_2,
            scope,
            self.replicate or "",
        )


def empirical_cdf(values):
    """Return ECDF jump positions, probabilities and summary statistics."""
    finite = np.asarray(values, dtype=float)
    finite = finite[np.isfinite(finite)]
    if np.any(finite < 0):
        raise ValueError("Spatial distances must be nonnegative")
    n_valid = finite.size
    n_missing = len(values) - n_valid
    if not n_valid:
        return finite, finite, 0, n_missing, (np.nan,) * len(QUANTILES), np.nan
    distances, counts = np.unique(finite, return_counts=True)
    return (
        distances,
        counts.cumsum() / n_valid,
        n_valid,
        n_missing,
        tuple(np.percentile(finite, QUANTILES, method="linear")),
        float(np.mean(finite)),
    )


def analyze_pairs(pairs, distances, scale, replicates=None):
    """Build pooled CDFs and optionally one CDF per replicate."""
    indices = {}
    if replicates is not None:
        for index, replicate in enumerate(replicates):
            indices.setdefault(replicate, []).append(index)
    results = []
    for name, (first, second) in pairs.items():
        values = np.asarray(distances[name], dtype=float) * scale
        results.append(EmpiricalCDF(name, first, second, None, *empirical_cdf(values)))
        for replicate, selected in indices.items():
            results.append(
                EmpiricalCDF(
                    name, first, second, replicate, *empirical_cdf(values[selected])
                )
            )
    return results


def write_tables(results, prefix, distance_unit):
    """Write typed ECSV tables with one row per jump or per summary group."""
    identifiers = ("pair_name", "barcode_1", "barcode_2", "scope", "replicate")
    types = (str, int, int, str, str)
    cdf = Table(
        rows=[
            (*result.identifiers, distance, probability, result.n_valid)
            for result in results
            for distance, probability in zip(result.distances, result.probabilities)
        ],
        names=(*identifiers, "distance", "cumulative_probability", "n_valid"),
        dtype=(*types, float, float, int),
    )
    summary = Table(
        rows=[
            (
                *result.identifiers,
                result.n_valid,
                result.n_missing,
                *result.quantiles,
                result.mean,
            )
            for result in results
        ],
        names=(
            *identifiers,
            "n_valid",
            "n_missing",
            "p10",
            "p25",
            "median",
            "p75",
            "p90",
            "mean",
        ),
        dtype=(*types, int, int, float, float, float, float, float, float),
    )
    for table, suffix, distance_columns in (
        (cdf, "cdf", ("distance",)),
        (summary, "summary", ("p10", "p25", "median", "p75", "p90", "mean")),
    ):
        table.meta["distance_unit"] = distance_unit
        for name in distance_columns:
            table[name].unit = distance_unit
        save_table_to_ecsv(table, f"{prefix}_{suffix}.ecsv")


def plot_cdfs(results, path, distance_unit, xlim=None, median_markers=False):
    """Plot right-continuous empirical CDFs without changing the measured data."""
    label_unit = "µm" if distance_unit == "um" else distance_unit
    if xlim is None:
        maximum = max((result.distances[-1] for result in results), default=0)
        xlim = (
            0,
            maximum * 1.05 if maximum else (1 if distance_unit == "um" else 1000),
        )
    fig, ax = plt.subplots(figsize=(7, 4.5), layout="constrained")
    try:
        for result in results:
            label = result.pair_name
            if result.replicate is not None:
                label = f"{label} ({result.replicate})"
            end = max(xlim[1], result.distances[-1])
            (line,) = ax.step(
                np.r_[0, result.distances, end],
                np.r_[0, result.probabilities, 1],
                where="post",
                linestyle="-" if result.replicate is None else "--",
                label=label,
            )
            if median_markers:
                ax.plot(
                    result.quantiles[2],
                    0.5,
                    marker="|",
                    markersize=10,
                    color=line.get_color(),
                )
        if results:
            ax.legend(frameon=False, fontsize=9)
        else:
            ax.text(0.5, 0.5, "No valid distances", transform=ax.transAxes, ha="center")
        ax.set(
            xlabel=f"Spatial distance ({label_unit})",
            ylabel="Cumulative probability",
            xlim=xlim,
            ylim=(0, 1),
        )
        ax.tick_params(labelsize=10)
        ax.xaxis.label.set_size(12)
        ax.yaxis.label.set_size(12)
        fig.savefig(path, dpi=300)
    finally:
        plt.close(fig)


def main():
    print_script_banner(__file__, __doc__)
    parser = parse_arguments()
    args = parser.parse_args()
    try:
        if args.xlim and not (
            np.isfinite(args.xlim).all() and 0 <= args.xlim[0] < args.xlim[1]
        ):
            raise ValueError(
                "--xlim requires two finite, increasing, nonnegative distances"
            )
        if args.plot_replicates and not args.replicates:
            raise ValueError("--plot_replicates requires --replicates")
        if args.pairs:
            pairs = load_pairs(args.pairs)
        else:
            subset = args.barcode_subset
            if len(subset) < 2 or len(set(subset)) != len(subset):
                raise ValueError("--barcode_subset requires at least two distinct IDs")
            pairs = {
                f"{first}-{second}": (first, second)
                for first, second in combinations(subset, 2)
            }
        if args.plot_pairs and set(args.plot_pairs) - pairs.keys():
            raise ValueError("--plot_pairs contains an unknown pair name")

        source = args.input
        trace_ids = None
        if source.suffix.lower() == ".npy":
            if args.barcodes is None:
                raise ValueError("--barcodes is required for PWD matrices")
            matrix = load_matrix(source)
            distances = extract_matrix_distances(
                matrix, load_barcode_axis(args.barcodes), pairs
            )
            source_scale = micrometer_scale_from_xyz_unit(args.input_unit or "um")
        elif source.suffix.lower() in {".ecsv", ".dat"}:
            if args.barcodes is not None or args.input_unit is not None:
                raise ValueError(
                    "--barcodes and --input_unit apply only to PWD matrices"
                )
            if not source.is_file():
                raise ValueError(f"Cannot read input trace table: {source}")
            trace_table = ChromatinTraceTable()
            trace_table.load(source)
            distances, trace_ids = extract_trace_distances(trace_table, pairs)
            source_scale = coordinate_scale(trace_table)
        else:
            raise ValueError(
                "Expected a PWD .npy or a native .ecsv or .dat trace table"
            )

        replicates = None
        if args.replicates:
            count = len(next(iter(distances.values())))
            replicates = load_replicates(args.replicates, count, trace_ids)
        scale = source_scale / micrometer_scale_from_xyz_unit(args.distance_unit)
        results = analyze_pairs(pairs, distances, scale, replicates)
        prefix = args.output or source.with_name(f"{source.stem}_pwd_cdf")
        selected = set(args.plot_pairs or pairs)
        curves = [
            result
            for result in results
            if result.n_valid
            and result.pair_name in selected
            and (result.replicate is None or args.plot_replicates)
        ]
        figure = None
        if not args.no_plot:
            if len(curves) > MAX_DEFAULT_CURVES and not args.plot_pairs:
                print(
                    f"$ Skipped figure with {len(curves)} curves. Use --plot_pairs to select a subset."
                )
            else:
                figure = Path(f"{prefix}.{args.output_format}")

        inputs = [
            path
            for path in (source, args.barcodes, args.pairs, args.replicates)
            if path
        ]
        outputs = [Path(f"{prefix}_{suffix}.ecsv") for suffix in ("cdf", "summary")]
        if figure is not None:
            outputs.append(figure)
        for output in outputs:
            if any(
                output.resolve() == path.resolve()
                or (output.exists() and output.samefile(path))
                for path in inputs
            ):
                raise ValueError(f"Output would overwrite an input: {output}")

        prefix.parent.mkdir(parents=True, exist_ok=True)
        write_tables(results, prefix, args.distance_unit)
        if figure is not None:
            plot_cdfs(
                curves, figure, args.distance_unit, args.xlim, args.median_markers
            )
    except (OSError, ValueError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
