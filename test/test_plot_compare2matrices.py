import os
import subprocess
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pytest
from scipy.stats import ranksums

from traceratops import plot_compare2matrices as compare
from traceratops.core import plotting_functions
from traceratops.core.him_matrix_operations import (
    calculate_ensemble_pwd_matrix,
    match_pwd_barcodes,
)
from traceratops.core.io_manager import load_barcode_axis


def pwd_matrix(barcodes, n_traces=8, dtype=np.float64):
    matrix = np.full((len(barcodes), len(barcodes), n_traces), np.nan, dtype=dtype)
    for i, first in enumerate(barcodes):
        for j in range(i + 1, len(barcodes)):
            low, high = sorted((first, barcodes[j]))
            values = low / 10 + high / 100 + np.arange(n_traces) / 1000
            matrix[i, j] = matrix[j, i] = values
    return matrix


@pytest.mark.parametrize(
    ("barcodes1", "barcodes2", "common"),
    [
        ([1, 2, 3, 4, 5], [1, 3, 4, 5], [1, 3, 4, 5]),
        ([1, 2, 3, 4, 5], [5, 3, 1, 4, 2], [1, 2, 3, 4, 5]),
        ([1, 2, 3, 4, 5], [3, 4, 5, 6, 7], [3, 4, 5]),
        ([1, 2, 3, 4], [2, 3, 4, 5], [2, 3, 4]),
        ([5, 3, 1, 4], [1, 3, 5, 6], [5, 3, 1]),
    ],
)
def test_matches_both_axes_in_dataset1_order(barcodes1, barcodes2, common):
    first = pwd_matrix(barcodes1)
    second = pwd_matrix(barcodes2)
    aligned1, aligned2, barcodes = match_pwd_barcodes(
        first, barcodes1, second, barcodes2
    )
    assert barcodes == common
    expected = pwd_matrix(common)
    np.testing.assert_equal(aligned1, expected)
    np.testing.assert_equal(aligned2, expected)


def test_identical_lists_keep_original_matrices_and_ensemble_results():
    barcodes = [5, 1, 4]
    first = pwd_matrix(barcodes)
    second = pwd_matrix(barcodes, n_traces=12)
    aligned1, aligned2, common = match_pwd_barcodes(first, barcodes, second, barcodes)
    assert aligned1 is first
    assert aligned2 is second
    assert common == barcodes
    keep = ~np.eye(len(barcodes), dtype=bool)
    for matrix in (aligned1, aligned2):
        median, _ = calculate_ensemble_pwd_matrix(
            matrix, 1, range(matrix.shape[2]), mode="median"
        )
        np.testing.assert_equal(median[keep], np.median(matrix[keep], axis=1))
        assert np.isnan(np.diag(median)).all()


def test_preserves_trace_order_dtype_and_missing_observations():
    first = pwd_matrix([1, 2, 3, 4], n_traces=7, dtype=np.float32)
    second = pwd_matrix([4, 1, 3], n_traces=3)
    first[0, 2, [1, 5]] = first[2, 0, [1, 5]] = np.nan
    second[0, 2, :] = second[2, 0, :] = np.nan
    aligned1, aligned2, common = match_pwd_barcodes(
        first, [1, 2, 3, 4], second, [4, 1, 3]
    )
    assert common == [1, 3, 4]
    for matrix, original, indices in (
        (aligned1, first, [0, 2, 3]),
        (aligned2, second, [1, 2, 0]),
    ):
        assert matrix.shape == (3, 3, original.shape[2])
        assert matrix.dtype == original.dtype
        for i, original_i in enumerate(indices):
            for j, original_j in enumerate(indices):
                np.testing.assert_equal(matrix[i, j], original[original_i, original_j])


@pytest.mark.parametrize(
    ("shape1", "barcodes1", "barcodes2", "message"),
    [
        ((2, 2, 1), [1, 2], [3, 4], "0 common barcodes"),
        ((2, 2, 1), [1, 2], [2, 3], "1 common barcodes"),
        ((2, 2, 1), [1, 1], [1, 2], "duplicate barcode"),
        ((2, 2, 1), [1], [1, 2], "barcode list length"),
        ((2, 2, 1), [1, 2.5], [1, 2], "must be integers"),
        ((2, 3, 1), [1, 2], [1, 2], "square barcode axes"),
        ((2, 2), [1, 2], [1, 2], "expected a 3D PWD matrix"),
    ],
)
def test_rejects_invalid_matrices_and_axes(shape1, barcodes1, barcodes2, message):
    with pytest.raises(ValueError, match=message):
        match_pwd_barcodes(np.zeros(shape1), barcodes1, np.zeros((2, 2, 1)), barcodes2)


@pytest.mark.parametrize(
    ("contents", "message"),
    [
        ("1\n1\n", "duplicate IDs"),
        ("1\n2.5\n", "integer IDs"),
        ("1\nnan\n", "integer IDs"),
    ],
)
def test_rejects_invalid_barcode_file_ids(tmp_path, contents, message):
    path = tmp_path / "barcodes.ecsv"
    path.write_text(contents, encoding="utf-8")
    with pytest.raises(ValueError, match=message):
        load_barcode_axis(path)


def test_shuffle_and_normalization_follow_the_same_barcode_pair():
    barcodes1 = [1, 2, 3, 4, 5]
    barcodes2 = [5, 1, 4, 3]
    first, second = pwd_matrix(barcodes1), pwd_matrix(barcodes2)
    aligned1, aligned2, common, mode = compare.comparison_axes(
        first, barcodes1, second, barcodes2, "3,0,1", "0,2"
    )
    assert common == [5, 1, 3]
    assert mode == "1,2"
    np.testing.assert_equal(aligned1, pwd_matrix(common))
    np.testing.assert_equal(aligned2, pwd_matrix(common))
    for shuffle, mode in ((0, "0,1"), ("3,0,1", "0,3")):
        with pytest.raises(ValueError, match="--normalize requires barcode.*excluded"):
            compare.comparison_axes(first, barcodes1, second, barcodes2, shuffle, mode)
    with pytest.raises(ValueError, match="distinct zero-based positions"):
        compare.comparison_axes(first, barcodes1, second, barcodes2, "1,1", "none")


def calculate_ensembles(matrices, mode, norm_mode="n_cells"):
    args = compare.parse_arguments().parse_args(
        [
            "-T1",
            "first.npy",
            "-T2",
            "second.npy",
            "--dist_calc_mode",
            mode,
            "--matrix_norm_mode",
            norm_mode,
            "--proximity_threshold",
            "0.1435",
        ]
    )
    params = compare.create_dict_args(args)
    return [compare.calculate_ensemble_matrix(params, matrix) for matrix in matrices]


def test_ground_truth_comparisons_and_barcode_specific_perturbation(
    tmp_path, monkeypatch
):
    plt.switch_backend("Agg")
    # Keep the real numerical workflows, capture the arrays handed to the renderer.
    plots = {}

    def capture(matrix, barcode_names, cm_title, **kwargs):
        assert barcode_names == [1, 3, 4, 5]
        plots[cm_title] = matrix.copy()

    monkeypatch.setattr(plt, "savefig", lambda *args, **kwargs: None)
    monkeypatch.setattr(plotting_functions, "plot_single_matrix", capture)
    barcodes1 = [1, 2, 3, 4, 5]
    barcodes2 = [5, 1, 4, 3]
    first, second, common = match_pwd_barcodes(
        pwd_matrix(barcodes1), barcodes1, pwd_matrix(barcodes2), barcodes2
    )
    np.testing.assert_equal(first, second)
    output = str(tmp_path / "comparison")
    off_diagonal = ~np.eye(len(common), dtype=bool)
    for mode in ("median", "KDE", "proximity"):
        m1, m2 = calculate_ensembles((first, second), mode)
        np.testing.assert_equal(m1, m2)
        assert np.isfinite(m1[off_diagonal]).all()
        plotting_functions.plot_matrix_difference(m1, m2, common, ratio=False)
        np.testing.assert_equal(plots["difference"][off_diagonal], 0)
        plotting_functions.plot_matrix_difference(m1, m2, common, ratio=True)
        defined = off_diagonal & (m1 != 0)
        assert defined.any()
        np.testing.assert_equal(plots["log(ratio)"][defined], 0)
        np.testing.assert_equal(plots["log(ratio)"][off_diagonal & ~defined], np.nan)
        plotting_functions.plot_mixed_matrix(m1, m2, common, outputFileName=output)
        np.testing.assert_equal(np.load(output + "_mixed_matrix.npy"), m1)

    plotting_functions.plot_Wilcoxon_matrix(
        first, second, common, outputFileName=output
    )
    np.testing.assert_equal(np.load(output + "_Wilcoxon.npy")[off_diagonal], 0)

    modified = pwd_matrix(barcodes2)
    i, j = barcodes2.index(1), barcodes2.index(4)
    modified[i, j] += 0.4
    modified[j, i] += 0.4
    first, second, common = match_pwd_barcodes(
        pwd_matrix(barcodes1), barcodes1, modified, barcodes2
    )
    m1, m2 = calculate_ensembles((first, second), "median")
    plotting_functions.plot_matrix_difference(m1, m2, common, ratio=False)
    i, j = common.index(1), common.index(4)
    expected = np.zeros(m1.shape)
    expected[i, j] = expected[j, i] = -0.4
    np.testing.assert_allclose(
        plots["difference"][off_diagonal], expected[off_diagonal]
    )
    plotting_functions.plot_mixed_matrix(m1, m2, common, outputFileName=output)
    mixed = np.load(output + "_mixed_matrix.npy")
    assert mixed[i, j] == m1[i, j]
    assert mixed[j, i] == m2[j, i]

    plotting_functions.plot_Wilcoxon_matrix(
        first, second, common, outputFileName=output
    )
    expected[i, j] = expected[j, i] = np.log10(
        ranksums(first[i, j], second[i, j]).pvalue
    )
    result = np.load(output + "_Wilcoxon.npy")
    assert result[i, j] < -2
    np.testing.assert_allclose(result[off_diagonal], expected[off_diagonal])


def test_missing_pair_and_proximity_denominators():
    first, second = pwd_matrix([9, 1, 4, 3], 8), pwd_matrix([4, 3, 1], 4)
    first[1, 2] = first[2, 1] = [0.1, 0.1, 0.3, np.nan, np.nan, np.nan, np.nan, np.nan]
    second[2, 0] = second[0, 2] = [0.1, 0.3, np.nan, np.nan]
    first[2, 3] = first[3, 2] = np.nan
    second[0, 1] = second[1, 0] = np.nan
    first, second, common = match_pwd_barcodes(first, [9, 1, 4, 3], second, [4, 3, 1])
    for mode in ("median", "KDE"):
        m1, m2 = calculate_ensembles((first, second), mode)
        assert np.isnan(m1[1, 2]) and np.isnan(m2[1, 2])
    for norm_mode, expected in (
        ("n_cells", (2 / 8, 1 / 4)),
        ("nonNANs", (2 / 3, 1 / 2)),
    ):
        m1, m2 = calculate_ensembles((first, second), "proximity", norm_mode)
        assert (m1[0, 1], m2[0, 1]) == expected
        if norm_mode == "nonNANs":
            assert np.isnan(m1[1, 2]) and np.isnan(m2[1, 2])
        else:
            assert m1[1, 2] == m2[1, 2] == 0
    assert np.isnan(plotting_functions.Wilcoxon_matrix(first, second, common)[1, 2])


def write_input(tmp_path, name, barcodes):
    matrix_path = tmp_path / f"{name}_Matrix_PWDscMatrix.npy"
    barcode_path = tmp_path / f"{name}_Matrix_uniqueBarcodes.ecsv"
    np.save(matrix_path, pwd_matrix(barcodes))
    np.savetxt(barcode_path, barcodes, fmt="%d")
    return matrix_path, barcode_path


@pytest.mark.parametrize(
    ("mode", "distance_mode"),
    [
        ("shared", "median"),
        ("separate", "median"),
        ("automatic", "median"),
        ("automatic", "proximity"),
    ],
)
def test_cli_outputs_and_barcode_labels(tmp_path, mode, distance_mode):
    first, axis1 = write_input(tmp_path, "first", [11, 42, 56, 73])
    second_barcodes = [11, 42, 56, 73] if mode == "shared" else [73, 99, 56, 11]
    second, axis2 = write_input(tmp_path, "second", second_barcodes)
    original_files = {path: path.read_bytes() for path in (first, axis1, second, axis2)}
    common = [11, 42, 56, 73] if mode == "shared" else [11, 56, 73]
    options = {
        "shared": ["-U", str(axis1)],
        "separate": ["--uniqueBarcodes1", str(axis1), "-U2", str(axis2)],
        "automatic": [],
    }
    output = tmp_path / "plots"
    result = subprocess.run(
        [
            sys.executable,
            "-m",
            "traceratops.plot_compare2matrices",
            "-T1",
            str(first),
            "-T2",
            str(second),
            "-O",
            str(output),
            "--output_format",
            "svg",
            "--dist_calc_mode",
            distance_mode,
            "--proximity_threshold",
            "2.0",
            *options[mode],
        ],
        env={**os.environ, "MPLBACKEND": "Agg"},
        capture_output=True,
        text=True,
        check=True,
    )
    assert str(axis1) in result.stdout
    if mode != "shared":
        assert str(axis2) in result.stdout
    assert (
        "automatically discovered" if mode == "automatic" else "explicit"
    ) in result.stdout
    assert f"Final barcode order: {common}" in result.stdout
    prefix = f"Fig_{first.stem}"
    figures = [
        f"{prefix}_{distance_mode}_n_cells_0.0.svg",
        f"Fig_{second.stem}_{distance_mode}_n_cells_0.0.svg",
        f"{prefix}_difference.svg",
        f"{prefix}_mixed_matrix.svg",
    ]
    axis_output = output / f"{prefix}_uniqueBarcodes.ecsv"
    mixed_output = output / f"{prefix}_mixed_matrix.npy"
    wilcoxon_output = output / f"{prefix}_Wilcoxon.npy"
    outputs = [axis_output.name, mixed_output.name]
    if distance_mode == "median":
        figures.append(f"{prefix}_Wilcoxon.svg")
        outputs.append(wilcoxon_output.name)
    assert {path.name for path in output.iterdir()} == set(figures + outputs)
    assert load_barcode_axis(axis_output) == common
    for name in figures:
        svg = (output / name).read_text(encoding="utf-8")
        for barcode in common:
            assert svg.count(f"<!-- {barcode} -->") == 2
        if mode != "shared":
            assert "<!-- 42 -->" not in svg and "<!-- 99 -->" not in svg
    expected = pwd_matrix(common)
    keep = ~np.eye(len(common), dtype=bool)
    if distance_mode == "median":
        np.testing.assert_allclose(
            np.load(mixed_output)[keep], np.median(expected[keep], axis=1)
        )
        np.testing.assert_allclose(np.load(wilcoxon_output)[keep], 0)
    else:
        np.testing.assert_allclose(
            np.load(mixed_output)[keep], np.mean(expected[keep] < 2, axis=1)
        )
    for path, contents in original_files.items():
        assert path.read_bytes() == contents


@pytest.mark.parametrize(
    ("mode", "message"),
    [
        ("ambiguous", "either the shared -U option or the separate -U1 and -U2"),
        ("incomplete", "Provide both -U1 and -U2"),
        ("missing_explicit", "supplied with -U2 was not found"),
        (
            "missing_automatic",
            "second_Matrix_uniqueBarcodes.ecsv. Provide both -U1 and -U2",
        ),
        ("shared_wrong_length", "match both barcode dimensions"),
    ],
)
def test_cli_invalid_inputs_exit_before_plotting(
    tmp_path, monkeypatch, capsys, mode, message
):
    first, axis1 = write_input(tmp_path, "first", [1, 2, 3])
    second, axis2 = write_input(tmp_path, "second", [1, 2])
    options = {
        "ambiguous": ["-U", str(axis1), "-U1", str(axis1), "-U2", str(axis2)],
        "incomplete": ["-U1", str(axis1)],
        "missing_explicit": ["-U1", str(axis1), "-U2", str(axis2)],
        "missing_automatic": [],
        "shared_wrong_length": ["-U", str(axis1)],
    }
    if mode.startswith("missing"):
        axis2.unlink()
        (tmp_path / "unrelated_uniqueBarcodes.ecsv").write_text(
            "1\n2\n", encoding="utf-8"
        )
    output = tmp_path / "plots"
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "plot_compare2matrices",
            "-T1",
            str(first),
            "-T2",
            str(second),
            "-O",
            str(output),
            *options[mode],
        ],
    )
    with pytest.raises(SystemExit, match="2"):
        compare.main()
    assert message in capsys.readouterr().err
    assert not output.exists()


def run_comparison(monkeypatch, first, second, output, *options):
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "plot_compare2matrices",
            "-T1",
            str(first),
            "-T2",
            str(second),
            "-O",
            str(output),
            *map(str, options),
        ],
    )
    compare.main()


@pytest.fixture
def rendered_heatmaps(monkeypatch):
    """Record the final Matplotlib limits on the image that will be saved."""
    plt.switch_backend("Agg")
    rendered = {}

    def capture(path, **kwargs):
        axes = plt.gcf().axes[0]
        image = axes.images[0]
        rendered[os.fspath(path)] = (
            np.asarray(image.get_array()).copy(),
            image.get_clim(),
        )
        with open(path, "wb") as stream:
            stream.write(b"rendered\n")

    monkeypatch.setattr(plt, "savefig", capture)
    yield rendered
    plt.close("all")


def matrix_with_pairs(pair_values, n_traces=8):
    matrix = np.full((3, 3, n_traces), np.nan)
    for (i, j), values in zip(((0, 1), (0, 2), (1, 2)), pair_values):
        matrix[i, j] = matrix[j, i] = values
    return matrix


@pytest.mark.parametrize(
    ("ratio", "limits", "expected_comparison", "expected_mixed"),
    [
        (False, [], (-4, 4), (0, 6)),
        (True, [], (-2, 2), (0, 6)),
        (False, ["--c_min", "-0.5", "--c_max", "2"], (-0.5, 2), (-0.5, 2)),
        (False, ["--c_max", "0"], (-4, 0), (-1, 0)),
    ],
)
def test_color_limits_use_rendered_normalized_matrices(
    tmp_path,
    monkeypatch,
    rendered_heatmaps,
    ratio,
    limits,
    expected_comparison,
    expected_mixed,
):
    first, _ = write_input(tmp_path, "first", [1, 2, 3])
    second, _ = write_input(tmp_path, "second", [1, 2, 3])
    np.save(first, matrix_with_pairs([3, 6, 1]))
    np.save(second, matrix_with_pairs([8, 4, 8]))
    output = tmp_path / "plots"
    run_comparison(
        monkeypatch,
        first,
        second,
        output,
        "--normalize",
        "2",
        *limits,
        *(["--ratio"] if ratio else []),
    )

    prefix = str(output / f"Fig_{first.stem}")
    comparison, clim = rendered_heatmaps[prefix + "_difference.png"]
    assert clim == expected_comparison
    expected = [np.log2(0.75), np.log2(3), -2] if ratio else [-1, 4, -3]
    np.testing.assert_allclose(comparison[np.triu_indices(3, 1)], expected)
    _, clim = rendered_heatmaps[prefix + "_mixed_matrix.png"]
    assert clim == expected_mixed
    upper = float(limits[-1]) if limits else 0.0
    _, clim = rendered_heatmaps[prefix + f"_median_n_cells_{upper}.png"]
    assert clim == (expected_mixed if limits else (0, 6))
    _, clim = rendered_heatmaps[prefix + "_Wilcoxon.png"]
    assert clim == (-3, 0)


@pytest.mark.parametrize(
    ("values1", "values2", "ratio", "expected_limits"),
    [
        ([1, 1, 1], [1, 1, 1], False, (-1, 1)),
        ([np.nan, np.nan, np.nan], [1, 1, 1], False, (-1, 1)),
        ([1, 1, 1], [0, 0, 0], True, (-1, 1)),
        ([4, 1, 0], [1, 0, 0], True, (-2, 2)),
    ],
)
def test_color_limits_handle_degenerate_comparisons(
    tmp_path,
    monkeypatch,
    rendered_heatmaps,
    values1,
    values2,
    ratio,
    expected_limits,
):
    first, _ = write_input(tmp_path, "first", [1, 2, 3])
    second, _ = write_input(tmp_path, "second", [1, 2, 3])
    np.save(first, matrix_with_pairs(values1))
    np.save(second, matrix_with_pairs(values2))
    output = tmp_path / "plots"
    run_comparison(
        monkeypatch,
        first,
        second,
        output,
        "--normalize",
        "none",
        *(["--ratio"] if ratio else []),
    )
    prefix = str(output / f"Fig_{first.stem}")
    _, clim = rendered_heatmaps[prefix + "_difference.png"]
    assert clim == expected_limits
    if np.isnan(values1).all():
        _, clim = rendered_heatmaps[prefix + "_median_n_cells_0.0.png"]
        assert clim == (0, 1)


@pytest.mark.parametrize("mode", ["median", "KDE", "proximity"])
def test_ensemble_color_limits_use_final_units(
    tmp_path, monkeypatch, rendered_heatmaps, mode
):
    first, _ = write_input(tmp_path, "first", [1, 2, 3])
    second, _ = write_input(tmp_path, "second", [1, 2, 3])
    np.save(first, matrix_with_pairs([[0.5] * 4 + [40.0] * 4, 0.75, 1.0]))
    output = tmp_path / "plots"
    run_comparison(
        monkeypatch,
        first,
        second,
        output,
        "--normalize",
        "none",
        "--dist_calc_mode",
        mode,
        "--pixelSize",
        "2",
        "--proximity_threshold",
        "1.25",
    )
    matrix, clim = rendered_heatmaps[
        str(output / f"Fig_{first.stem}_{mode}_n_cells_0.0.png")
    ]
    assert clim == (0, np.nanmax(matrix))
    if mode == "proximity":
        assert clim == (0, 0.5)
    elif mode == "median":
        assert clim == (0, 40.5)
    else:
        assert 1.9 < clim[1] < 2.1


@pytest.mark.parametrize(
    ("mode", "norm_mode", "reference1", "reference2", "normalize", "expected"),
    [
        ("median", "n_cells", np.nan, 0.2, "0,1", "barcodes 1 and 2"),
        ("median", "n_cells", 0.0, 0.2, "0,1", "barcodes 1 and 2"),
        ("median", "n_cells", 0.2, 0.0, "0,1", "barcodes 1 and 2"),
        ("KDE", "n_cells", np.nan, 0.2, "0,1", "barcodes 1 and 2"),
        ("proximity", "nonNANs", np.nan, 0.2, "0,1", "barcodes 1 and 2"),
        ("proximity", "n_cells", 0.8, 0.2, "0,1", "barcodes 1 and 2"),
        ("proximity", "n_cells", 0.2, 0.8, "0,1", "barcodes 1 and 2"),
        ("median", "n_cells", 0.2, np.inf, "maximum", "maximum"),
        ("median", "n_cells", 0.2, 0.3, "0", "from 0"),
        ("median", "n_cells", 0.2, 0.3, "-2", "from -2"),
        ("median", "n_cells", 0.2, 0.3, "inf", "from inf"),
        ("median", "n_cells", 0.2, 0.3, "nan", "from nan"),
    ],
)
def test_invalid_normalization_is_reported_before_writing(
    tmp_path,
    monkeypatch,
    capsys,
    mode,
    norm_mode,
    reference1,
    reference2,
    normalize,
    expected,
):
    first, _ = write_input(tmp_path, "first", [1, 2, 3])
    second, _ = write_input(tmp_path, "second", [1, 2, 3])
    np.save(first, matrix_with_pairs([reference1, 0.2, 0.3]))
    np.save(second, matrix_with_pairs([reference2, 0.3, 0.4]))
    output = tmp_path / "plots"
    with pytest.raises(SystemExit, match="2"):
        run_comparison(
            monkeypatch,
            first,
            second,
            output,
            "--dist_calc_mode",
            mode,
            "--matrix_norm_mode",
            norm_mode,
            "--normalize",
            normalize,
        )
    error = capsys.readouterr().err
    assert "Invalid normalization factor" in error and expected in error
    assert not output.exists()


def test_pair_normalization_is_shared_after_matching_and_shuffling(
    tmp_path,
    monkeypatch,
    rendered_heatmaps,
    capsys,
):
    first, axis1 = write_input(tmp_path, "first", [1, 2, 3, 4, 5])
    second, axis2 = write_input(tmp_path, "second", [6, 5, 4, 3, 1])
    raw1 = pwd_matrix([1, 2, 3, 4, 5], 8)
    raw2 = 2 * pwd_matrix([6, 5, 4, 3, 1], 12)
    # Dataset 2 has a change at the retained pair 1,5, but not at reference pair 1,3.
    raw2[4, 1] += 0.3
    raw2[1, 4] += 0.3
    np.save(first, raw1)
    np.save(second, raw2)
    output = tmp_path / "fig.abc" / "nested"
    run_comparison(
        monkeypatch,
        first,
        second,
        output,
        "--shuffle",
        "3,0,1",
        "--normalize",
        "0,2",
    )
    summary = capsys.readouterr().out
    for line in (
        "Matrix shape: (5, 5, 8) | Barcodes: 5",
        "Matrix shape: (5, 5, 12) | Barcodes: 5",
        "Barcodes only in dataset 1: [2]",
        "Barcodes only in dataset 2: [6]",
        "Common barcodes before shuffling (4): [1, 3, 4, 5]",
        "Barcodes removed by --shuffle: [4]",
        "Final barcode order: [5, 1, 3]",
        "Final matrix 1 shape: (3, 3, 8)",
        "Final matrix 2 shape: (3, 3, 12)",
    ):
        assert line in summary
    prefix = str(output / f"Fig_{first.stem}")
    assert load_barcode_axis(prefix + "_uniqueBarcodes.ecsv") == [5, 1, 3]
    first_axis, second_axis = [4, 0, 2], [1, 4, 3]
    a = raw1[np.ix_(first_axis, first_axis, range(8))]
    b = raw2[np.ix_(second_axis, second_axis, range(12))]
    factor = np.median(b[1, 2]) / np.median(a[1, 2])
    expected1 = np.nanmedian(a, axis=2)
    expected2 = np.nanmedian(b, axis=2) / factor
    actual_difference, _ = rendered_heatmaps[prefix + "_difference.png"]
    np.testing.assert_allclose(actual_difference, expected1 - expected2, equal_nan=True)
    lower = np.tril_indices(3, -1)
    mixed = np.load(prefix + "_mixed_matrix.npy")
    np.testing.assert_allclose(mixed[lower], expected2[lower])
    upper = np.triu_indices(3, 1)
    np.testing.assert_allclose(mixed[upper], expected1[upper])
    expected_p = [
        np.log10(ranksums(a[i, j], b[i, j] / factor).pvalue) for i, j in zip(*upper)
    ]
    np.testing.assert_allclose(np.load(prefix + "_Wilcoxon.npy")[upper], expected_p)


def test_overwrites_outputs_and_reuses_identical_input_barcode_file(
    tmp_path,
    monkeypatch,
    rendered_heatmaps,
):
    first, _ = write_input(tmp_path, "first", [1, 2, 3])
    second, _ = write_input(tmp_path, "second", [1, 2, 3])
    output = tmp_path / "fig.png" / "nested"
    output.mkdir(parents=True)
    barcode_output = output / f"Fig_{first.stem}_uniqueBarcodes.ecsv"
    original_axis = b"# Preserve this comment\n1\n2\n3\n"
    barcode_output.write_bytes(original_axis)
    same_axis = ["-U", barcode_output]
    run_comparison(monkeypatch, first, second, output, *same_axis)
    outputs = set(output.iterdir())
    assert len(outputs) == 8
    for path in outputs - {barcode_output}:
        path.write_bytes(b"old content")
    original_input = first.read_bytes()
    run_comparison(monkeypatch, first, second, output, *same_axis)
    assert set(output.iterdir()) == outputs
    assert all(path.read_bytes() != b"old content" for path in outputs)
    assert barcode_output.read_bytes() == original_axis
    assert first.read_bytes() == original_input
    with pytest.raises(SystemExit, match="2"):
        run_comparison(
            monkeypatch, first, second, output, *same_axis, "--shuffle", "2,1,0"
        )
    assert barcode_output.read_bytes() == original_axis


@pytest.mark.parametrize("link_type", ["symlink", "hardlink"])
def test_figures_and_numerical_outputs_cannot_overwrite_linked_inputs(
    tmp_path,
    monkeypatch,
    capsys,
    link_type,
):
    first, axis1 = write_input(tmp_path, "first", [1, 2, 3])
    second, _ = write_input(tmp_path, "second", [1, 2, 3])
    before = {path: path.read_bytes() for path in (axis1, first)}
    output = tmp_path / "plots"
    output.mkdir()
    prefix = output / f"Fig_{first.stem}"
    for suffix, source in (
        ("_median_n_cells_0.0.png", axis1),
        ("_mixed_matrix.npy", first),
        ("_Wilcoxon.png", first),
    ):
        path = prefix.with_name(prefix.name + suffix)
        if link_type == "symlink":
            path.symlink_to(source)
        else:
            path.hardlink_to(source)
        with pytest.raises(SystemExit, match="2"):
            run_comparison(monkeypatch, first, second, output)
        assert f"Output would overwrite input {path}" in capsys.readouterr().err
        assert list(output.iterdir()) == [path]
        for original, contents in before.items():
            assert original.read_bytes() == contents
        path.unlink()


def test_proximity_rerun_keeps_existing_wilcoxon_axis(
    tmp_path,
    monkeypatch,
    rendered_heatmaps,
    capsys,
):
    first, _ = write_input(tmp_path, "first", [1, 2, 3])
    second, _ = write_input(tmp_path, "second", [1, 2, 3])
    output = tmp_path / "plots"
    prefix = str(output / f"Fig_{first.stem}")
    run_comparison(monkeypatch, first, second, output)
    wilcoxon = Path(prefix + "_Wilcoxon.npy")
    rank_sum_data = wilcoxon.read_bytes()

    options = ["--dist_calc_mode", "proximity", "--normalize", "none"]
    run_comparison(monkeypatch, first, second, output, *options)
    assert wilcoxon.read_bytes() == rank_sum_data
    before = {path: path.read_bytes() for path in output.iterdir()}
    with pytest.raises(SystemExit, match="2"):
        run_comparison(
            monkeypatch, first, second, output, *options, "--shuffle", "2,1,0"
        )
    assert "Existing Wilcoxon data" in capsys.readouterr().err
    assert {path: path.read_bytes() for path in output.iterdir()} == before
