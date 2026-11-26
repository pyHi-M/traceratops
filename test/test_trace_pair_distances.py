import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
from astropy.table import MaskedColumn, Table

from traceratops.core.chromatin_trace_table import (
    ChromatinTraceTable,
    save_table_to_ecsv,
)
from traceratops.plot_pwd_cdf import analyze_pairs, extract_trace_distances
from traceratops.trace_conformations import label_trace_table
from traceratops.trace_pair_distances import build_distance_table, main

ROOT = Path(__file__).resolve().parents[1]
LONG_LABEL = "EP_close,E1P1_close,both_close,additional_loop"
PAIRS = {"EP": [5, 15], "E1P1": [6, 14]}


@pytest.fixture
def traces():
    rows = [
        ("first-long-id", 5, 0, 0, 0, LONG_LABEL),
        ("winner", 5, 0, 0, 0, "unclassified"),
        ("missing", 5, 0, 0, 0, "incomplete"),
        ("first-long-id", 15, 3, 4, 12, LONG_LABEL),
        ("winner", 15, 0, 0, 0, "unclassified"),
        ("first-long-id", 6, 0, 0, 0, LONG_LABEL),
        ("winner", 6, 0, 0, 0, "unclassified"),
        ("missing", 15, 0, 0, 0, "ambiguous"),
        ("first-long-id", 14, 0, 0, 13, LONG_LABEL),
        ("winner", 14, 0, 0, 1, "unclassified"),
        ("duplicate", 5, 0, 0, 0, ""),
        ("duplicate", 15, 0, 0, 0, ""),
        ("duplicate", 15, 0, 0, 0, ""),
        ("duplicate", 6, 0, 0, 0, ""),
        ("duplicate", 14, 0, np.inf, 0, ""),
        ("masked", 5, 0, 0, 0, ""),
        ("masked", 15, 1, 0, 0, ""),
    ]
    data = Table(rows=rows, names=("Trace_ID", "Barcode #", "x", "y", "z", "label"))
    data["x"] = MaskedColumn(data["x"], mask=np.arange(len(data)) == 16)
    data.meta["comments"] = ["xyz_unit=nm"]
    trace_table = ChromatinTraceTable()
    trace_table.data = data
    return trace_table


def test_extraction_closest_labels_and_complete_cases(traces):
    table, summary = build_distance_table(traces, PAIRS, "nm", find_closest=True)
    assert list(table["Trace_ID"]) == [
        "first-long-id",
        "winner",
        "missing",
        "duplicate",
        "masked",
    ]
    assert table.colnames == [
        "Trace_ID",
        "EP",
        "E1P1",
        "n_pairs_valid",
        "n_pairs_missing",
        "complete",
        "label",
        "closest_pair",
        "closest_distance",
    ]
    np.testing.assert_equal(np.asarray(table["EP"]), [13, 0, 0, np.nan, np.nan])
    np.testing.assert_equal(np.asarray(table["E1P1"]), [13, 1, np.nan, np.nan, np.nan])
    assert list(table["n_pairs_valid"]) == [2, 2, 1, 0, 0]
    assert list(table["n_pairs_missing"]) == [0, 0, 1, 2, 2]
    assert list(table["complete"]) == [True, True, False, False, False]
    assert list(table["label"][:2]) == [LONG_LABEL, "unclassified"]
    assert list(table["label"].mask) == [False, False, True, True, True]
    assert list(table["closest_pair"][:2]) == ["tie", "EP"]
    assert list(table["closest_pair"].mask) == [False, False, True, True, True]
    np.testing.assert_equal(
        np.asarray(table["closest_distance"]), [13, 0, np.nan, np.nan, np.nan]
    )
    assert summary["traces_with_inconsistent_labels"] == 1
    assert summary["complete_fraction"] == 0.4
    assert summary["traces_with_no_measurable_pairs"] == 2
    assert summary["pair_completeness"]["EP"] == {
        "measurable": 3,
        "missing": 2,
        "measurable_fraction": 0.6,
    }
    assert summary["closest_pair"] == {
        "eligible_traces": 2,
        "ineligible_traces": 3,
        "tied_traces": 1,
        "assignments": {
            "EP": {"count": 1, "fraction": 0.5},
            "E1P1": {"count": 0, "fraction": 0.0},
            "tie": {"count": 1, "fraction": 0.5},
        },
    }
    filtered, filtered_summary = build_distance_table(
        traces, PAIRS, "nm", True, find_closest=True
    )
    assert np.all(filtered == table[table["complete"]])
    assert filtered_summary == {**summary, "output_traces": 2}


def test_agreement_with_cdf_and_proximity_states(traces):
    table, _ = build_distance_table(traces, PAIRS, "um")
    source, _ = extract_trace_distances(traces, PAIRS)
    expected = analyze_pairs(PAIRS, source, 0.001)
    actual = analyze_pairs(PAIRS, {name: table[name] for name in PAIRS}, 1)
    for reference, exported in zip(expected, actual):
        np.testing.assert_array_equal(exported.distances, reference.distances)
        np.testing.assert_array_equal(exported.probabilities, reference.probabilities)
        assert exported.n_valid == reference.n_valid
        assert exported.n_missing == reference.n_missing
    config = {
        "format_version": "1.0",
        "distance_unit": "nm",
        "cutoff": 13,
        "pairs": PAIRS,
        "states": {"close_EP": {"close": ["EP"]}, "far_EP": {"far": ["EP"]}},
    }
    label_trace_table(traces, config)
    exported_label = {
        row["Trace_ID"]: (
            "incomplete"
            if np.isnan(row["EP"])
            else "close_EP" if row["EP"] <= config["cutoff"] * 0.001 else "far_EP"
        )
        for row in table
    }
    assert list(traces.data["label"]) == [
        exported_label[trace_id] for trace_id in traces.data["Trace_ID"]
    ]


def test_round_trip_cli_yaml_and_replicates(tmp_path, monkeypatch, traces):
    source = tmp_path / "traces.dat"
    save_table_to_ecsv(traces.data, source)
    pairs = tmp_path / "pairs.yaml"
    pairs.write_text('format_version: "1.0"\npairs:\n  E1P1: [6, 14]\n  EP: [5, 15]\n')
    replicate = tmp_path / "replicate.csv"
    replicate.write_text(
        "Trace_ID,replicate\nmissing,2\nmasked,3\nwinner,1\nduplicate,2\nfirst-long-id,01\n"
    )
    monkeypatch.setattr(
        "sys.argv",
        [
            "trace_pair_distances",
            "--input",
            str(source),
            "--pairs",
            str(pairs),
            "--replicates",
            str(replicate),
            "--complete_only",
            "--closest_pair",
        ],
    )
    main()
    output = tmp_path / "traces_pair_distances.ecsv"
    table = Table.read(output, format="ascii.ecsv")
    assert table.colnames[:3] == ["Trace_ID", "E1P1", "EP"]
    assert list(table["replicate"]) == ["01", "1"]
    import astropy.units as u

    assert table["EP"].unit == table["closest_distance"].unit == u.um
    assert list(table.to_pandas()["label"]) == [LONG_LABEL, "unclassified"]
    np.testing.assert_allclose(table["EP"], [0.013, 0])
    assert table.meta == {
        "format_version": "1.0",
        "source_trace_file": str(source),
        "distance_unit": "um",
        "pairs": {"E1P1": [6, 14], "EP": [5, 15]},
        "complete_only": True,
        "closest_pair_enabled": True,
    }
    summary = json.loads(output.with_suffix(".ecsv.summary.json").read_text())
    assert summary["total_input_traces"] == 5
    assert summary["output_traces"] == 2
    assert summary["incomplete_traces"] == 3
    assert summary["output_file"] == str(output)


@pytest.mark.parametrize("rows", [0, 1])
def test_no_eligible_traces(traces, rows):
    traces.data = traces.data[:rows]
    table, summary = build_distance_table(
        traces, PAIRS, complete_only=True, find_closest=True
    )
    assert len(table) == 0
    assert (
        summary["total_input_traces"]
        == summary["traces_with_no_measurable_pairs"]
        == rows
    )
    assert summary["complete_fraction"] == 0
    assert summary["closest_pair"]["assignments"]["tie"] == {
        "count": 0,
        "fraction": 0.0,
    }


@pytest.mark.parametrize(
    "name", ["Trace_ID", "label", "replicate", "complete", "closest_distance", "tie"]
)
def test_reserved_names(traces, name):
    with pytest.raises(ValueError, match="Reserved pair names"):
        build_distance_table(traces, {name: [5, 15]}, find_closest=True)


@pytest.mark.parametrize("identifier", ["", "  ", np.ma.masked])
def test_missing_trace_ids(traces, identifier):
    traces.data["Trace_ID"] = MaskedColumn(traces.data["Trace_ID"])
    traces.data["Trace_ID"][0] = identifier
    with pytest.raises(ValueError, match="Missing Trace_ID in input row 1"):
        build_distance_table(traces, PAIRS)


@pytest.mark.parametrize("mutation", ["duplicate", "unknown", "missing"])
def test_replicate_validation(traces, tmp_path, mutation):
    rows = ["first-long-id,r", "winner,r", "missing,r", "duplicate,r", "masked,r"]
    if mutation == "duplicate":
        rows[-1] = rows[0]
    elif mutation == "unknown":
        rows[-1] = "unknown,r"
    else:
        rows.pop()
    path = tmp_path / "replicate.csv"
    path.write_text("Trace_ID,replicate\n" + "\n".join(rows))
    with pytest.raises(ValueError, match="Replicate CSV"):
        build_distance_table(traces, PAIRS, replicate_path=path)


@pytest.mark.parametrize("collision", ["input", "yaml", "replicates"])
def test_prevent_input_overwrite(tmp_path, monkeypatch, traces, collision):
    source = tmp_path / "source.ecsv"
    output = source if collision == "input" else tmp_path / "out.ecsv"
    save_table_to_ecsv(traces.data, source)
    pairs = output if collision == "yaml" else tmp_path / "pairs.yaml"
    pairs.write_text('format_version: "1.0"\npairs: {EP: [5, 15]}\n')
    argv = [
        "trace_pair_distances",
        "--input",
        str(source),
        "--pairs",
        str(pairs),
        "--output",
        str(output),
    ]
    if collision == "replicates":
        summary_path = output.with_suffix(".ecsv.summary.json")
        summary_path.write_text("Trace_ID,replicate\n")
        argv.extend(["--replicates", str(summary_path)])
        protected = summary_path
    else:
        protected = output
    original = protected.read_bytes()
    monkeypatch.setattr("sys.argv", argv)
    with pytest.raises(SystemExit) as error:
        main()
    assert error.value.code == 2
    assert protected.read_bytes() == original


def test_subset_cli_and_direct_help(tmp_path, monkeypatch, traces):
    source = tmp_path / "traces.ecsv"
    output = tmp_path / "nested" / "subset.ecsv"
    save_table_to_ecsv(traces.data, source)
    monkeypatch.setattr(
        "sys.argv",
        [
            "trace_pair_distances",
            "--input",
            str(source),
            "--barcode_subset",
            "5",
            "6",
            "14",
            "15",
            "--output",
            str(output),
        ],
    )
    main()
    table = Table.read(output, format="ascii.ecsv")
    assert table.colnames[1:7] == ["5-6", "5-14", "5-15", "6-14", "6-15", "14-15"]
    monkeypatch.setenv("PATH", str(Path(sys.executable).parent), prepend=os.pathsep)
    script = ROOT / "traceratops/trace_pair_distances.py"
    for command in (
        [sys.executable, "-m", "traceratops.trace_pair_distances"],
        [str(script)],
    ):
        result = subprocess.run(
            [*command, "--help"], check=True, capture_output=True, text=True
        )
        assert "--closest_pair" in result.stdout and "--barcode_subset" in result.stdout
