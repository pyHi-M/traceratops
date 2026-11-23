import json
from pathlib import Path

import numpy as np
import pytest
from astropy.table import MaskedColumn
from astropy.table import Table as AstropyTable

from traceratops.core.chromatin_trace_table import (
    ChromatinTraceTable,
    save_table_to_ecsv,
)
from traceratops.trace_conformations import (
    classify_trace,
    label_trace_table,
    load_configuration,
    validate_configuration,
)
from traceratops.trace_sorter import main

EXAMPLE = (
    Path(__file__).resolve().parents[1]
    / "docs/source/scripts/trace/conformations.example.yaml"
)


def make_table(traces, unit="micron"):
    table = ChromatinTraceTable(xyz_unit=unit)
    table.initialize()
    for trace_id, spots in traces.items():
        for barcode, x in spots:
            index = len(table.data)
            table.data.add_row(
                (str(index), trace_id, x, 0, 0, "1", 0, 1, 3, 4, barcode, f"bio{index}")
            )
    table.data.meta["experiment"] = {"sample": "test"}
    return table


def two_pairs(first, second):
    return [(5, 0), (15, first), (6, 0), (14, second)]


def test_example_with_interleaved_traces_and_cutoff_boundary():
    table = make_table(
        {
            "a": two_pairs(0.25, 0.125),
            "b": two_pairs(0.125, 0.5),
            "c": two_pairs(0.5, 0.25),
            "d": two_pairs(0.5, 0.5),
            "e": [(5, 0), (6, 0), (14, 0.25)],
        }
    )
    table.data = table.data[np.argsort(table.data["Barcode #"], kind="stable")]
    original = table.data.copy()
    config = load_configuration(EXAMPLE)
    summary = label_trace_table(table, config)

    expected = dict(
        zip("abcde", ["both_close", "EP_only", "E1P1_only", "neither", "incomplete"])
    )
    assert list(table.data["label"]) == [
        expected[trace] for trace in original["Trace_ID"]
    ]
    for name in original.colnames:
        actual = table.data["original_label" if name == "label" else name]
        np.testing.assert_array_equal(actual, original[name])
        assert actual.dtype == original[name].dtype
    assert table.data.meta == original.meta
    assert summary["total_traces"] == 5
    for name in expected.values():
        assert summary["assignments"][name] == {"count": 1, "fraction": 0.2}
    assert summary["usable_barcode_counts"] == {"5": 5, "6": 5, "14": 5, "15": 4}
    assert summary["measurable_pair_counts"] == {"E1P1": 5, "EP": 4}


def test_three_valued_logic_and_order_independent_ambiguity():
    states = {
        "z": {"close": ["EP"]},
        "a": {"close": ["EP", "E1P1"]},
    }
    for ordering in (states, dict(reversed(list(states.items())))):
        assert classify_trace(ordering, {"EP": 0.1, "E1P1": 0.1}, 0.25) == (
            "ambiguous",
            ["a", "z"],
        )
        assert classify_trace(ordering, {"EP": 0.1, "E1P1": None}, 0.25) == ("z", ["z"])
        assert classify_trace(ordering, {"EP": 0.5, "E1P1": None}, 0.25) == (
            "unclassified",
            [],
        )
    assert classify_trace({"only": {"far": ["EP"]}}, {"EP": None}, 0.25) == (
        "incomplete",
        [],
    )


def test_duplicate_nonfinite_and_masked_localizations():
    table = make_table(
        {
            "a": two_pairs(0.1, 0.1) + [(15, 0.1)],
            "b": two_pairs(float("nan"), 0.1),
            "c": two_pairs(0.1, 0.1),
        }
    )
    mask = [False] * (len(table.data) - 1) + [True]
    table.data.replace_column("y", MaskedColumn(table.data["y"], mask=mask))
    summary = label_trace_table(table, load_configuration(EXAMPLE))
    assert set(table.data["label"]) == {"incomplete"}
    assert len(table.data) == 13
    assert summary["usable_barcode_counts"] == {"5": 3, "6": 3, "14": 2, "15": 1}


@pytest.mark.parametrize(
    ("key", "value"),
    [
        ("format_version", "2.0"),
        ("format_version", 1.0),
        ("cutoff", True),
        ("cutoff", float("inf")),
        ("cutoff", 0),
        ("distance_unit", "pixels"),
        ("pairs", {"EP": [True, 5]}),
        ("states", {"example": {"close": ["unknown_pair"]}}),
        ("states", {"example": {"close": ["EP"], "far": ["EP"]}}),
        ("states", {"ambiguous": {"close": ["EP"]}}),
        ("states", {"example": {"far": []}}),
    ],
)
def test_invalid_configuration(key, value):
    config = load_configuration(EXAMPLE)
    config[key] = value
    with pytest.raises(ValueError):
        validate_configuration(config)


@pytest.mark.parametrize("contents", ["states: [", "states: {}\nstates: {}"])
def test_invalid_yaml(tmp_path, contents):
    config_file = tmp_path / "bad.yaml"
    config_file.write_text(contents)
    with pytest.raises(ValueError, match="YAML"):
        load_configuration(config_file)


def test_cli_round_trip_splits_and_summary(tmp_path, monkeypatch):
    table = make_table(
        {"a": two_pairs(250, 125), "b": two_pairs(500, 125), "c": [(5, 0)]},
        unit="nm",
    )
    table.data["original_label"] = ["older"] * len(table.data)
    config_file = tmp_path / "overlap.yaml"
    config_file.write_text(
        'format_version: "1.0"\ndistance_unit: um\ncutoff: 0.25\n'
        "pairs: {EP: [5, 15], E1P1: [6, 14]}\n"
        "states: {joint: {close: [EP, E1P1]}, enhancer/promoter: {close: [E1P1]}}\n"
    )
    source = tmp_path / "traces.ecsv"
    combined = tmp_path / "traces_classified.ecsv"
    save_table_to_ecsv(table.data, source)
    monkeypatch.setattr(
        "sys.argv",
        [
            "trace_sorter",
            "--input",
            str(source),
            "--config",
            str(config_file),
            "--split_states",
        ],
    )
    main()

    original = ChromatinTraceTable().load(source)
    loaded = ChromatinTraceTable().load(combined)
    assert isinstance(loaded, AstropyTable)
    assert loaded.meta == original.meta
    for name in original.colnames:
        saved_name = "original_label_2" if name == "label" else name
        np.testing.assert_array_equal(loaded[saved_name], original[name])
    assert list(loaded["label"]) == ["ambiguous"] * 4 + ["enhancer/promoter"] * 4 + [
        "incomplete"
    ]
    summary = json.loads(combined.with_suffix(".ecsv.summary.json").read_text())
    assert summary["ambiguous_matches"] == {"a": ["enhancer/promoter", "joint"]}
    assert summary["previous_label_column"] == "original_label_2"
    assert summary["assignments"]["joint"] == {"count": 0, "fraction": 0.0}
    assert summary["assignments"]["ambiguous"]["count"] == 1
    for suffix, trace_id in (
        ("ambiguous", "a"),
        ("enhancer%2Fpromoter", "b"),
        ("incomplete", "c"),
    ):
        subset = ChromatinTraceTable().load(
            tmp_path / f"traces_classified__{suffix}.ecsv"
        )
        expected = loaded[loaded["Trace_ID"] == trace_id]
        assert subset.meta == loaded.meta
        for name in loaded.colnames:
            np.testing.assert_array_equal(subset[name], expected[name])


def test_cli_existing_sort_mode(tmp_path, monkeypatch):
    source = tmp_path / "traces.ecsv"
    table = make_table({"a": [(5, 0)], "b": [(5, 0), (6, 0)]})
    save_table_to_ecsv(table.data, source)
    monkeypatch.setattr(
        "sys.argv",
        ["trace_sorter", "--input", str(source), "--sort_by", "number_of_spots"],
    )
    result_path = tmp_path / "traces_sorted.ecsv"
    main()
    result = ChromatinTraceTable().load(result_path)
    assert list(result["Trace_ID"]) == ["b", "b", "a"]
    assert list(result["label"]) == ["bio1", "bio2", "bio0"]


def test_three_simultaneous_pairs_use_all_three_coordinates():
    table = make_table(
        {
            "a": two_pairs(0, 0) + [(9, 0), (10, 0)],
            "b": two_pairs(0, 0) + [(9, 0), (10, 0)],
        }
    )
    table.data["y"][5] = 0.125
    table.data["z"][11] = 0.5
    config = load_configuration(EXAMPLE)
    config["pairs"]["third"] = [9, 10]
    config["states"] = {"joint": {"close": ["EP", "E1P1", "third"]}}
    summary = label_trace_table(table, validate_configuration(config))
    assert list(table.data["label"]) == ["joint"] * 6 + ["unclassified"] * 6
    assert summary["assignments"]["unclassified"] == {"count": 1, "fraction": 0.5}
