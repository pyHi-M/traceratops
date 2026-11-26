#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Export selected barcode-pair distances with one row per chromatin trace."""

import argparse
import json
from itertools import combinations
from pathlib import Path

import numpy as np
from astropy.table import MaskedColumn, Table

from traceratops.core.chromatin_trace_table import (
    ChromatinTraceTable,
    micrometer_scale_from_xyz_unit,
    save_table_to_ecsv,
)
from traceratops.plot_pwd_cdf import load_pairs, load_replicates
from traceratops.script_banner import print_script_banner
from traceratops.trace_conformations import coordinate_scale, measure_distances

RESERVED_COLUMNS = {
    "Trace_ID",
    "label",
    "replicate",
    "n_pairs_valid",
    "n_pairs_missing",
    "complete",
    "closest_pair",
    "closest_distance",
}


def parse_arguments():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input", required=True, type=Path, help="Native .ecsv or .dat trace table."
    )
    selection = parser.add_mutually_exclusive_group(required=True)
    selection.add_argument(
        "--pairs", type=Path, help="Version 1.0 pair-selection YAML."
    )
    selection.add_argument(
        "--barcode_subset",
        nargs="+",
        type=int,
        help="Generate all pairs among the given barcode IDs.",
    )
    parser.add_argument(
        "-O",
        "--output",
        type=Path,
        help="Output ECSV table (default: input stem plus _pair_distances.ecsv).",
    )
    parser.add_argument(
        "--distance_unit",
        choices=("um", "nm"),
        default="um",
        help="Output distance unit (default: um).",
    )
    parser.add_argument(
        "--complete_only",
        action="store_true",
        help="Retain traces with all requested distances.",
    )
    parser.add_argument(
        "--replicates", type=Path, help="CSV with Trace_ID and replicate columns."
    )
    parser.add_argument(
        "--closest_pair",
        action="store_true",
        help="Find the closest requested pair in each complete trace.",
    )
    return parser


def is_missing(value):
    """Recognize missing scalars in native trace identifiers and labels."""
    return (
        value is None
        or np.ma.is_masked(value)
        or (isinstance(value, (str, bytes)) and not value.strip())
        or (isinstance(value, (float, np.floating)) and not np.isfinite(value))
    )


def summarize_distances(valid, complete, output_count):
    """Calculate quality-control statistics over the full input population."""
    total = len(complete)
    n_complete = int(complete.sum())
    return {
        "total_input_traces": total,
        "complete_traces": n_complete,
        "incomplete_traces": total - n_complete,
        "output_traces": output_count,
        "complete_fraction": n_complete / total if total else 0.0,
        "traces_with_no_measurable_pairs": int((~valid.any(axis=1)).sum()),
    }


def closest_pairs(distances, complete, names):
    """Find exact minima among complete traces and summarize the assignments."""
    eligible = distances[complete]
    minimum = eligible.min(axis=1)
    ties = (eligible == minimum[:, None]).sum(axis=1) > 1
    winners = np.asarray((*names, "tie"))[
        np.where(ties, len(names), eligible.argmin(axis=1))
    ]
    labels = np.full(len(complete), "", dtype=winners.dtype)
    labels[complete] = winners
    minima = np.full(len(complete), np.nan)
    minima[complete] = minimum
    n_eligible = len(eligible)
    counts = {name: int((winners == name).sum()) for name in (*names, "tie")}
    return (
        labels,
        minima,
        {
            "eligible_traces": n_eligible,
            "ineligible_traces": len(complete) - n_eligible,
            "tied_traces": counts["tie"],
            "assignments": {
                name: {
                    "count": count,
                    "fraction": count / n_eligible if n_eligible else 0.0,
                }
                for name, count in counts.items()
            },
        },
    )


def build_distance_table(
    trace_table,
    pairs,
    distance_unit="um",
    complete_only=False,
    replicate_path=None,
    find_closest=False,
):
    """Measure each input trace once and return the analysis table and QC counts."""
    reserved = RESERVED_COLUMNS | ({"tie"} if find_closest else set())
    collisions = reserved.intersection(pairs)
    if collisions:
        raise ValueError(f"Reserved pair names: {', '.join(sorted(collisions))}")

    data = trace_table.data
    required = {"Trace_ID", "Barcode #", "x", "y", "z"}
    if missing := required.difference(data.colnames):
        raise ValueError(
            f"Missing required trace columns: {', '.join(sorted(missing))}"
        )
    groups = {}
    for index, trace_id in enumerate(data["Trace_ID"]):
        if is_missing(trace_id):
            raise ValueError(f"Missing Trace_ID in input row {index + 1}")
        groups.setdefault(trace_id, []).append(index)

    replicate_labels = None
    if replicate_path is not None:
        replicate_ids = [str(trace_id) for trace_id in groups]
        if len(set(replicate_ids)) != len(groups):
            raise ValueError(
                "Trace_ID values must have unique text representations for replicate mapping"
            )
        replicate_labels = load_replicates(replicate_path, len(groups), replicate_ids)

    scale = coordinate_scale(trace_table) / micrometer_scale_from_xyz_unit(
        distance_unit
    )
    distances = np.full((len(groups), len(pairs)), np.nan)
    first_rows = np.fromiter((rows[0] for rows in groups.values()), dtype=np.intp)
    label_column = data["label"] if "label" in data.colnames else None
    labels = []
    inconsistent_labels = 0
    coordinates = data[["Barcode #", "x", "y", "z"]]
    for i, rows in enumerate(groups.values()):
        measured, _ = measure_distances(coordinates[rows], pairs)
        for j, value in enumerate(measured.values()):
            if value is not None:
                distances[i, j] = value * scale
        if label_column is not None:
            distinct = {
                None if is_missing(value) else value for value in label_column[rows]
            }
            inconsistent_labels += len(distinct) > 1
            labels.append(distinct.pop() if len(distinct) == 1 else None)

    valid = np.isfinite(distances)
    distances[~valid] = np.nan
    n_valid = valid.sum(axis=1)
    complete = n_valid == len(pairs)
    table = Table([data["Trace_ID"][first_rows]])
    for j, name in enumerate(pairs):
        table[name] = distances[:, j]
        table[name].unit = distance_unit
    table["n_pairs_valid"] = n_valid
    table["n_pairs_missing"] = len(pairs) - n_valid
    table["complete"] = complete
    if label_column is not None:
        table["label"] = MaskedColumn(
            np.asarray(
                [value if value is not None else "" for value in labels], dtype=str
            ),
            mask=[value is None for value in labels],
        )
    if replicate_labels is not None:
        table["replicate"] = np.asarray(replicate_labels, dtype=str)

    summary = summarize_distances(
        valid, complete, int(complete.sum()) if complete_only else len(table)
    )
    summary["pair_completeness"] = {
        name: {
            "measurable": count,
            "missing": len(table) - count,
            "measurable_fraction": count / len(table) if len(table) else 0.0,
        }
        for name, count in zip(pairs, map(int, valid.sum(axis=0)))
    }
    if label_column is not None:
        summary["traces_with_inconsistent_labels"] = inconsistent_labels
    if find_closest:
        winners, minima, summary["closest_pair"] = closest_pairs(
            distances, complete, tuple(pairs)
        )
        table["closest_pair"] = MaskedColumn(winners, mask=~complete)
        table["closest_distance"] = minima
        table["closest_distance"].unit = distance_unit
    return (table[complete] if complete_only else table), summary


def main():
    print_script_banner(__file__, __doc__)
    parser = parse_arguments()
    args = parser.parse_args()
    source = args.input
    output = args.output or source.with_name(f"{source.stem}_pair_distances.ecsv")
    summary_path = output.with_name(f"{output.name}.summary.json")
    try:
        if source.suffix.lower() not in {".ecsv", ".dat"} or not source.is_file():
            raise ValueError(
                f"Expected an existing native .ecsv or .dat trace table: {source}"
            )
        if output.suffix.lower() != ".ecsv":
            raise ValueError("Output filename must end in .ecsv")
        for path in (output, summary_path):
            for input_path in (source, args.pairs, args.replicates):
                if input_path is not None and (
                    path.resolve() == input_path.resolve()
                    or (
                        path.exists()
                        and input_path.exists()
                        and path.samefile(input_path)
                    )
                ):
                    raise ValueError(f"Output would overwrite an input: {path}")
        if args.pairs:
            pairs = load_pairs(args.pairs)
        else:
            subset = args.barcode_subset
            if len(subset) < 2 or len(set(subset)) != len(subset):
                raise ValueError("--barcode_subset requires at least two distinct IDs")
            pairs = {
                f"{first}-{second}": [first, second]
                for first, second in combinations(subset, 2)
            }

        trace_table = ChromatinTraceTable()
        trace_table.load(source)
        table, summary = build_distance_table(
            trace_table,
            pairs,
            args.distance_unit,
            args.complete_only,
            args.replicates,
            args.closest_pair,
        )
        table.meta.update(
            format_version="1.0",
            source_trace_file=str(source),
            distance_unit=args.distance_unit,
            pairs=pairs,
            complete_only=args.complete_only,
            closest_pair_enabled=args.closest_pair,
        )
        summary = {**table.meta, "output_file": str(output), **summary}
        output.parent.mkdir(parents=True, exist_ok=True)
        save_table_to_ecsv(table, output)
        summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
        print(f"$ Saved: {output} ({len(table)} traces)")
        print(f"$ Summary: {summary_path}")
    except (OSError, ValueError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
