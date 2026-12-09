#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""Classify traces using simultaneous barcode-pair distance constraints."""

import json
import math
from collections import Counter, defaultdict
from pathlib import Path
from urllib.parse import quote

import numpy as np
import yaml
from astropy.table import Column

from traceratops.core.chromatin_trace_table import (
    micrometer_scale_from_xyz_unit,
    save_table_to_ecsv,
)

SPECIAL_STATES = ("incomplete", "ambiguous", "unclassified")
GROUPED_CONSTRAINTS = {"close_any", "far_all"}


class ConfigurationLoader(yaml.SafeLoader):
    """Reject duplicate keys instead of silently overwriting them."""

    def construct_mapping(self, node, deep=False):
        size = len(node.value)
        mapping = super().construct_mapping(node, deep=deep)
        if len(mapping) != size:
            raise ValueError("Duplicate or merged YAML mapping keys")
        return mapping


def validate_configuration(config):
    """Validate the version 1.0 schema and return the configuration."""
    if not isinstance(config, dict) or config.get("format_version") != "1.0":
        raise ValueError('format_version must be "1.0"')
    required = {"format_version", "distance_unit", "cutoff", "pairs", "states"}
    if required - config.keys() or config.keys() - (required | {"classification_mode"}):
        raise ValueError(
            "Expected format_version, distance_unit, cutoff, pairs, states and optional classification_mode"
        )
    mode = config.get("classification_mode", "exclusive")
    if mode not in ("exclusive", "multiple"):
        raise ValueError("classification_mode must be 'exclusive' or 'multiple'")
    if not isinstance(config["distance_unit"], str):
        raise ValueError("distance_unit must be a string")
    micrometer_scale_from_xyz_unit(config["distance_unit"])
    cutoff = config["cutoff"]
    try:
        valid_cutoff = (
            type(cutoff) in (int, float) and math.isfinite(cutoff) and cutoff > 0
        )
    except OverflowError:
        valid_cutoff = False
    if not valid_cutoff:
        raise ValueError("cutoff must be a finite positive number")

    pairs = config["pairs"]
    states = config["states"]
    for name, mapping in (("pairs", pairs), ("states", states)):
        if not isinstance(mapping, dict) or not mapping:
            raise ValueError(f"{name} must be a nonempty mapping")
        if any(not isinstance(key, str) or not key.strip() for key in mapping):
            raise ValueError(f"{name} must have nonempty string names")

    for name, pair in pairs.items():
        if (
            not isinstance(pair, list)
            or len(pair) != 2
            or any(type(barcode) is not int for barcode in pair)
            or pair[0] == pair[1]
        ):
            raise ValueError(
                f"Pair {name!r} must contain two distinct integer barcodes"
            )

    for name, state in states.items():
        if "," in name:
            raise ValueError(f"State name {name!r} cannot contain commas")
        if name in SPECIAL_STATES:
            raise ValueError(f"State name {name!r} is reserved")
        if not isinstance(state, dict) or set(state) - (
            {"close", "far"} | GROUPED_CONSTRAINTS
        ):
            raise ValueError(
                f"State {name!r} accepts only close, far, close_any and far_all constraints"
            )
        for relation, references in state.items():
            grouped = relation in GROUPED_CONSTRAINTS
            if grouped and (not isinstance(references, list) or not references):
                raise ValueError(
                    f"State {name!r} {relation} must be a nonempty list of pair groups"
                )
            for group in references if grouped else [references]:
                if (
                    not isinstance(group, list)
                    or (grouped and not group)
                    or any(
                        not isinstance(pair, str) or pair not in pairs for pair in group
                    )
                ):
                    raise ValueError(
                        f"State {name!r} {relation} must list known pair names in each group"
                    )
        close, far = state.get("close", []), state.get("far", [])
        if not any(state.values()) or set(close).intersection(far):
            raise ValueError(f"State {name!r} must have noncontradictory constraints")
    return config


def load_configuration(path):
    """Load and validate a YAML conformation configuration."""
    with open(path, encoding="utf-8") as stream:
        try:
            config = yaml.load(stream, Loader=ConfigurationLoader)
        except yaml.YAMLError as error:
            raise ValueError(f"Invalid YAML in {path}: {error}") from error
    return validate_configuration(config)


def coordinate_scale(trace_table):
    """Get the conversion factor from the table's coordinates to micrometers."""
    units = {
        micrometer_scale_from_xyz_unit(comment.partition("=")[2])
        for comment in trace_table.data.meta.get("comments", [])
        if comment.partition("=")[0].strip().lower() == "xyz_unit"
    }
    if len(units) > 1:
        raise ValueError("Trace table declares conflicting xyz_unit values")
    if units:
        return units.pop()
    return micrometer_scale_from_xyz_unit(trace_table.xyz_unit)


def measure_distances(trace, pairs):
    """Measure each pair using uniquely detected barcodes with finite XYZ."""
    required = {barcode for pair in pairs.values() for barcode in pair}
    barcodes = trace["Barcode #"]
    localizations = Counter(
        barcodes.compressed() if hasattr(barcodes, "compressed") else barcodes
    )
    coordinates = {}
    for row in trace:
        barcode = row["Barcode #"]
        if (
            np.ma.is_masked(barcode)
            or barcode not in required
            or localizations[barcode] != 1
        ):
            continue
        xyz = [row[axis] for axis in ("x", "y", "z")]
        if not any(np.ma.is_masked(value) for value in xyz) and np.isfinite(xyz).all():
            coordinates[barcode] = xyz
    distances = {
        name: (
            math.dist(coordinates[first], coordinates[second])
            if first in coordinates and second in coordinates
            else None
        )
        for name, (first, second) in pairs.items()
    }
    return distances, coordinates.keys()


def evaluate_group(relation, pairs, distances, cutoff):
    """Evaluate one group with a decisive match for OR or failure for AND."""
    any_close = relation == "close_any"
    require_close = relation in ("close", "close_any")
    unknown = False
    for pair in pairs:
        distance = distances[pair]
        if distance is None:
            unknown = True
        else:
            matches = (distance <= cutoff) == require_close
            if matches == any_close:
                return any_close
    return None if unknown else not any_close


def evaluate_state(state, distances, cutoff):
    """Return True, False, or None for the conjunction of all conditions."""
    result = True
    for relation, references in state.items():
        groups = references if relation in GROUPED_CONSTRAINTS else [references]
        for group in groups:
            condition = evaluate_group(relation, group, distances, cutoff)
            if condition is False:
                return False
            if condition is None:
                result = None
    return result


def classify_trace(states, distances, cutoff, mode="exclusive"):
    """Return the assigned label and all matching state names."""
    evaluations = {
        state: evaluate_state(constraints, distances, cutoff)
        for state, constraints in states.items()
    }
    matches = [state for state, result in evaluations.items() if result is True]
    if mode == "multiple" and matches:
        return ",".join(matches), matches
    matches.sort()
    if len(matches) > 1:
        return "ambiguous", matches
    if matches:
        return matches[0], matches
    if None in evaluations.values():
        return "incomplete", matches
    return "unclassified", matches


def label_trace_table(trace_table, config):
    """Update the label column in place and return trace-level QC statistics."""
    data = trace_table.data
    cutoff = config["cutoff"] * (
        micrometer_scale_from_xyz_unit(config["distance_unit"])
        / coordinate_scale(trace_table)
    )
    pairs, states = config["pairs"], config["states"]
    groups = defaultdict(list)
    for index, trace_id in enumerate(data["Trace_ID"]):
        if np.ma.is_masked(trace_id):
            raise ValueError("Cannot classify a row with a missing Trace_ID")
        groups[trace_id].append(index)
    mode = config.get("classification_mode", "exclusive")
    labels = [""] * len(data)
    counts, barcode_counts, pair_counts = Counter(), Counter(), Counter()
    ambiguous = {}
    multi_match_traces = 0
    for trace_id, indices in groups.items():
        distances, available = measure_distances(data[indices], pairs)
        label, matches = classify_trace(states, distances, cutoff, mode)
        for index in indices:
            labels[index] = label
        if mode == "multiple" and matches:
            counts.update(matches)
            multi_match_traces += len(matches) > 1
        else:
            counts[label] += 1
        barcode_counts.update(available)
        pair_counts.update(
            pair for pair, distance in distances.items() if distance is not None
        )
        if label == "ambiguous":
            key = (
                trace_id.decode("utf-8")
                if isinstance(trace_id, bytes)
                else str(trace_id)
            )
            ambiguous[key] = matches

    previous = data["label"]
    backup = "original_label"
    suffix = 2
    while backup in data.colnames:
        backup = f"original_label_{suffix}"
        suffix += 1
    data[backup] = previous.copy()
    data.replace_column(
        "label",
        Column(
            np.asarray(labels, dtype=str),
            name="label",
            description=previous.description,
            meta=previous.meta,
        ),
    )
    total = len(groups)
    summary = {
        "format_version": config["format_version"],
        "classification_mode": mode,
        "total_traces": total,
        "assignments": {
            state: {
                "count": counts[state],
                "fraction": counts[state] / total if total else 0.0,
            }
            for state in sorted(set(states).union(SPECIAL_STATES))
        },
        "usable_barcode_counts": {
            str(barcode): barcode_counts[barcode]
            for barcode in sorted(
                {barcode for pair in pairs.values() for barcode in pair}
            )
        },
        "measurable_pair_counts": {pair: pair_counts[pair] for pair in sorted(pairs)},
        "ambiguous_matches": ambiguous,
        "previous_label_column": backup,
    }
    if mode == "multiple":
        summary["multi_match_traces"] = multi_match_traces
    return summary


def write_classification_outputs(
    trace_table, output, summary, split_states=False, protected_paths=()
):
    """Save the native table, its JSON summary and optional state subsets."""
    output = Path(output)
    if output.suffix.lower() not in {".ecsv", ".dat"}:
        raise ValueError("Classification output must end in .ecsv or .dat")
    summary_path = output.with_name(f"{output.name}.summary.json")
    splits = {}
    if split_states:
        for state, assignment in summary["assignments"].items():
            if assignment["count"]:
                filename = f"{output.stem}__{quote(state, safe='')}{output.suffix}"
                splits[state] = output.with_name(filename)

    for path in (output, summary_path, *splits.values()):
        if any(path.resolve() == protected.resolve() for protected in protected_paths):
            raise ValueError(f"Output would overwrite an input file: {path}")
        if path.exists() and any(
            protected.exists() and path.samefile(protected)
            for protected in protected_paths
        ):
            raise ValueError(f"Output would overwrite an input file: {path}")

    data = trace_table.data
    save_table_to_ecsv(data, output)
    summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    if splits and summary.get("classification_mode") == "multiple":
        indices_by_state = defaultdict(list)
        for index, label in enumerate(data["label"]):
            for state in label.split(","):
                indices_by_state[state].append(index)
        for state, path in splits.items():
            save_table_to_ecsv(data[indices_by_state[state]], path)
    else:
        for state, path in splits.items():
            save_table_to_ecsv(data[data["label"] == state], path)
