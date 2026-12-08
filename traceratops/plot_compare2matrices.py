#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Compare two single-cell PWD datasets using their common barcode identities
in the order of the first dataset.
"""

import argparse
from pathlib import Path

import numpy as np

from traceratops.core.him_matrix_operations import (
    calculate_contact_probability_matrix,
    match_pwd_barcodes,
    plot_matrix,
)
from traceratops.core.io_manager import load_barcode_axis
from traceratops.core.plotting_functions import (
    normalize_matrix,
    plot_matrix_difference,
    plot_mixed_matrix,
    plot_Wilcoxon_matrix,
)
from traceratops.script_banner import print_script_banner


def parse_arguments():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "-O",
        "--output",
        "--outputFolder",
        dest="outputFolder",
        help="Folder for outputs",
    )
    parser.add_argument(
        "-T1", "--input1", help="Filename of single-cell PWD matrices in Numpy"
    )
    parser.add_argument(
        "-T2", "--input2", help="Filename of single-cell PWD matrices in Numpy"
    )
    parser.add_argument(
        "-U",
        "--barcodes",
        "--uniqueBarcodes",
        dest="barcodes",
        help="Shared barcode file for matrices with identical barcode axes.",
    )
    parser.add_argument(
        "-U1",
        "--uniqueBarcodes1",
        help="Barcode file for input 1. Supply with -U2. By default, discover "
        "the matching prefix_uniqueBarcodes.ecsv beside each prefix_PWDscMatrix.npy.",
    )
    parser.add_argument(
        "-U2", "--uniqueBarcodes2", help="Barcode file for input 2. Supply with -U1."
    )

    parser.add_argument("--fontsize", help="Size of fonts to be used in matrix")
    parser.add_argument(
        "--axisLabel", help="Use if you want a label in x and y", action="store_true"
    )
    parser.add_argument(
        "--axisTicks", help="Use if you want axes ticks", action="store_true"
    )
    parser.add_argument(
        "--ratio",
        help="Does ratio between matrices. Default: difference",
        action="store_true",
    )
    parser.add_argument(
        "--output_format",
        choices=["png", "svg", "pdf"],
        default="png",
        help="Output image format. Default = png.",
    )
    parser.add_argument(
        "--normalize",
        help="Normalization of matrix 2: maximum (default), none, a numeric "
        "factor, or a pair of zero-based positions in the original matrix 1 "
        "barcode axis (e.g. 1,2). Both barcodes must remain in the comparison.",
    )
    parser.add_argument("--pixelSize", help="pixelSize in microns")
    parser.add_argument(
        "--matrix_norm_mode",
        choices=["n_cells", "nonNANs"],
        help="Proximity denominator: all traces (n_cells, default) "
        "or only traces with a distance for the pair (nonNANs).",
    )
    parser.add_argument(
        "--dist_calc_mode",
        help="Mode used to calculate the mean distance. Can be either 'median', 'KDE' or 'proximity'. Default: median",
    )
    parser.add_argument("--proximity_threshold", help="proximity threshold in um")

    parser.add_argument(
        "--c_max", "--cMax", dest="cMax", help="Colormap max scale. Default: automatic"
    )
    parser.add_argument(
        "--scalingParameter",
        help="Scaling parameter. Default: 1",
    )
    parser.add_argument(
        "--shuffle",
        help="Comma-separated zero-based positions in the matched barcode axis "
        "to select and reorder for both datasets.",
    )

    parser.add_argument(
        "--c_min", "--cMin", dest="cMin", help="Colormap min cscale. Default: 0"
    )
    parser.add_argument(
        "--cmap", "--c_map", dest="cmap", help="Colormap. Default: coolwarm"
    )
    return parser


def create_dict_args(args):
    run_parameters = {}
    if not args.input1 or not args.input2:
        raise ValueError(
            "Provide both single-cell PWD matrix filenames with -T1 and -T2."
        )
    run_parameters["input1"] = args.input1
    run_parameters["input2"] = args.input2
    if args.barcodes is not None and (
        args.uniqueBarcodes1 is not None or args.uniqueBarcodes2 is not None
    ):
        raise ValueError(
            "Use either the shared -U option or the separate -U1 and -U2 options."
        )
    if (args.uniqueBarcodes1 is None) != (args.uniqueBarcodes2 is None):
        raise ValueError(
            "Provide both -U1 and -U2, or omit both for automatic discovery."
        )
    run_parameters["uniqueBarcodes"] = args.barcodes
    run_parameters["uniqueBarcodes1"] = args.uniqueBarcodes1
    run_parameters["uniqueBarcodes2"] = args.uniqueBarcodes2
    if args.outputFolder:
        run_parameters["outputFolder"] = args.outputFolder
    else:
        run_parameters["outputFolder"] = "plots"
    if args.proximity_threshold:
        run_parameters["proximity_threshold"] = float(args.proximity_threshold)
    else:
        run_parameters["proximity_threshold"] = 0.25
    if args.cmap:
        run_parameters["cmap"] = args.cmap
    else:
        run_parameters["cmap"] = "coolwarm"
    if args.fontsize:
        run_parameters["fontsize"] = args.fontsize
    else:
        run_parameters["fontsize"] = 12
    if args.pixelSize:
        run_parameters["pixelSize"] = float(args.pixelSize)
    else:
        run_parameters["pixelSize"] = 1
    if args.axisLabel:
        run_parameters["axisLabel"] = args.axisLabel
    else:
        run_parameters["axisLabel"] = True
    if args.axisTicks:
        run_parameters["axisTicks"] = args.axisTicks
    else:
        run_parameters["axisTicks"] = True
    if args.ratio:
        run_parameters["ratio"] = args.ratio
    else:
        run_parameters["ratio"] = False
    run_parameters["plottingFileExtension"] = "." + args.output_format
    if args.normalize:
        run_parameters["normalize"] = args.normalize
    else:
        run_parameters["normalize"] = "maximum"
    if args.dist_calc_mode:
        run_parameters["dist_calc_mode"] = args.dist_calc_mode
    else:
        run_parameters["dist_calc_mode"] = "median"
    if run_parameters["dist_calc_mode"] == "proximity":
        run_parameters["cmtitle"] = "proximity frequency"
    else:
        run_parameters["cmtitle"] = "distance, um"
    if args.matrix_norm_mode:
        run_parameters["matrix_norm_mode"] = args.matrix_norm_mode
    else:
        run_parameters["matrix_norm_mode"] = "n_cells"
    if args.cMax:
        run_parameters["cMax"] = float(args.cMax)
    else:
        run_parameters["cMax"] = 0.0
    if args.scalingParameter:
        run_parameters["scalingParameter"] = float(args.scalingParameter)
    else:
        run_parameters["scalingParameter"] = 1
    if args.shuffle:
        run_parameters["shuffle"] = args.shuffle
    else:
        run_parameters["shuffle"] = 0
    if args.cMin:
        run_parameters["cMin"] = float(args.cMin)
    else:
        run_parameters["cMin"] = 0.0
    print("Input parameters:{}".format(run_parameters))
    return run_parameters


def barcode_file(matrix_path, explicit_path, option):
    if explicit_path is not None:
        path = Path(explicit_path)
        if not path.is_file():
            raise ValueError(
                f"Barcode file supplied with {option} was not found: {path}"
            )
        return path, f"explicit {option}"

    suffix = "_PWDscMatrix.npy"
    if not matrix_path.name.endswith(suffix):
        raise ValueError(
            f"Cannot discover barcodes for {matrix_path}: expected a matrix filename "
            f"ending in {suffix}. Provide both -U1 and -U2 explicitly."
        )
    prefix = matrix_path.name.removesuffix(suffix)
    path = matrix_path.with_name(prefix + "_uniqueBarcodes.ecsv")
    if not path.is_file():
        raise ValueError(
            f"Expected barcode file for {matrix_path}: {path}. "
            "Provide both -U1 and -U2 explicitly."
        )
    return path, "automatically discovered"


def comparison_axes(matrix1, barcodes1, matrix2, barcodes2, shuffle, normalize):
    order = [int(value) for value in shuffle.split(",")] if shuffle else None
    matrix1, matrix2, common = match_pwd_barcodes(
        matrix1, barcodes1, matrix2, barcodes2, order=order
    )

    if "," in normalize:
        positions = [int(value) for value in normalize.split(",")]
        if len(positions) != 2 or any(
            not 0 <= position < len(barcodes1) for position in positions
        ):
            raise ValueError(
                "--normalize requires two zero-based positions in the original dataset 1 barcode axis."
            )
        pair = [barcodes1[position] for position in positions]
        missing = [barcode for barcode in pair if barcode not in common]
        if missing:
            raise ValueError(
                f"--normalize requires barcode(s) {missing}, excluded by barcode "
                "matching or --shuffle."
            )
        normalize = ",".join(str(common.index(barcode)) for barcode in pair)

    return matrix1, matrix2, common, normalize


def report_barcode_matching(datasets, common, matched_matrices):
    print("------- Barcode matching -------")
    common_set = set(common)
    for dataset, (shape, barcodes, path, source) in enumerate(datasets, start=1):
        excluded = [barcode for barcode in barcodes if barcode not in common_set]
        print(f"Dataset {dataset} barcode file: {path} ({source})")
        print(f"  Matrix shape: {shape}")
        print(f"  Number of barcodes: {len(barcodes)}")
        print(f"  Barcodes excluded from dataset {dataset}: {excluded}")

    print(f"Common barcodes used: {len(common)}")
    print(f"Common barcode order: {common}")
    for dataset, matrix in enumerate(matched_matrices, start=1):
        print(f"Final matrix {dataset} shape: {matrix.shape}")
    print("--------------------------------")


def gets_ensemble_matrix(run_parameters, sc_matrix, barcodes, output_prefix):
    mode = run_parameters["dist_calc_mode"]
    pixel_size = run_parameters["pixelSize"]
    n_cells = sc_matrix.shape[2]
    c_scale = run_parameters["cMax"]
    if c_scale == 0:
        maximum = np.fmax.reduce(np.fmax.reduce(sc_matrix, axis=2), axis=None)
        c_scale = (
            1.0 if np.isnan(maximum) else maximum / run_parameters["scalingParameter"]
        )

    if mode == "proximity":
        sc_matrix = calculate_contact_probability_matrix(
            sc_matrix,
            pixel_size,
            threshold=run_parameters["proximity_threshold"],
            remove_nan=run_parameters["matrix_norm_mode"] == "nonNANs",
        )
        pixel_size = 1

    filename_ending = (
        f"_{mode}_{run_parameters['matrix_norm_mode']}_{run_parameters['cMax']}"
        + run_parameters["plottingFileExtension"]
    )
    return plot_matrix(
        sc_matrix,
        barcodes,
        pixel_size,
        1,
        output_prefix,
        "log",
        figtitle="Map: " + mode,
        mode=mode,
        clim=c_scale,
        c_min=run_parameters["cMin"],
        n_cells=n_cells,
        c_m=run_parameters["cmap"],
        cmtitle=run_parameters["cmtitle"],
        filename_ending=filename_ending,
        font_size=run_parameters["fontsize"],
    )


def main():
    print_script_banner(__file__, __doc__)
    parser = parse_arguments()
    args = parser.parse_args()
    try:
        run_parameters = create_dict_args(args)
        input1, input2 = Path(args.input1), Path(args.input2)
        shared = args.barcodes is not None
        path1, source1 = barcode_file(
            input1,
            args.barcodes if shared else args.uniqueBarcodes1,
            "-U" if shared else "-U1",
        )
        if shared:
            path2, source2 = path1, source1
        else:
            path2, source2 = barcode_file(input2, args.uniqueBarcodes2, "-U2")
        barcodes1 = load_barcode_axis(path1)
        barcodes2 = barcodes1 if shared else load_barcode_axis(path2)
        m1_sc, m2_sc = np.load(input1), np.load(input2)
        shape1, shape2 = m1_sc.shape, m2_sc.shape
        if shared and any(
            len(shape) == 3 and shape[0] == shape[1] and shape[0] != len(barcodes1)
            for shape in (shape1, shape2)
        ):
            raise ValueError(
                f"Shared barcode file {path1} has {len(barcodes1)} entries and must "
                f"match both barcode dimensions (matrix shapes {shape1} and {shape2}). "
                "Use -U1 and -U2 or omit barcode options for automatic discovery."
            )
        m1_sc, m2_sc, barcodes, normalize = comparison_axes(
            m1_sc,
            barcodes1,
            m2_sc,
            barcodes2,
            run_parameters["shuffle"],
            run_parameters["normalize"],
        )
        n_cells1, n_cells2 = m1_sc.shape[2], m2_sc.shape[2]
        if not n_cells1 or not n_cells2:
            raise ValueError("Both input PWD matrices must contain at least one trace.")
    except (OSError, ValueError) as error:
        parser.error(str(error))

    report_barcode_matching(
        [(shape1, barcodes1, path1, source1), (shape2, barcodes2, path2, source2)],
        barcodes,
        [m1_sc, m2_sc],
    )

    output_dir = Path(run_parameters["outputFolder"])
    output_prefix1 = str(output_dir / ("Fig_" + input1.name.split(".")[0]))
    output_prefix2 = str(output_dir / ("Fig_" + input2.name.split(".")[0]))
    if output_prefix2 == output_prefix1:
        output_prefix2 += "_dataset2"

    input_paths = {path.resolve() for path in (input1, input2, path1, path2)}
    data_suffixes = ["_mixed_matrix.npy"]
    if run_parameters["dist_calc_mode"] != "proximity":
        data_suffixes.append("_Wilcoxon.npy")
    for suffix in data_suffixes:
        data_path = Path(output_prefix1 + suffix)
        if data_path.resolve() in input_paths:
            parser.error(
                f"Output would overwrite input {data_path}. Use another output folder."
            )

    barcode_output = Path(output_prefix1 + "_uniqueBarcodes.ecsv")
    for path, original_barcodes in ((path1, barcodes1), (path2, barcodes2)):
        if barcode_output.resolve() == path.resolve():
            if barcodes != original_barcodes:
                parser.error(
                    f"Barcode output would overwrite input {path}. Use another output folder."
                )
            break
    else:
        output_dir.mkdir(parents=True, exist_ok=True)
        np.savetxt(
            barcode_output, np.asarray(barcodes, dtype=object), delimiter=" ", fmt="%d"
        )
    print(f"Comparison barcode axis: {barcode_output}")

    m1 = gets_ensemble_matrix(run_parameters, m1_sc, barcodes, output_prefix1)
    m2 = gets_ensemble_matrix(run_parameters, m2_sc, barcodes, output_prefix2)

    comparison_options = dict(
        axisLabel=run_parameters["axisLabel"],
        fontsize=run_parameters["fontsize"],
        axis_ticks=run_parameters["axisTicks"],
        outputFileName=output_prefix1,
        fig_title=run_parameters["cmtitle"],
        plottingFileExtension=run_parameters["plottingFileExtension"],
        n_cells=n_cells1 + n_cells2,
    )
    plot_matrix_difference(
        m1,
        m2,
        barcodes,
        normalize=normalize,
        ratio=run_parameters["ratio"],
        c_scale=run_parameters["cMax"],
        c_min=run_parameters["cMin"],
        cmap=run_parameters["cmap"],
        **comparison_options,
    )
    plot_mixed_matrix(
        m1,
        m2,
        barcodes,
        normalize=normalize,
        cAxis=run_parameters["cMax"],
        cmap=run_parameters["cmap"],
        **comparison_options,
    )

    if run_parameters["dist_calc_mode"] != "proximity":
        _, _, m2_norm = normalize_matrix(m1, m2, normalize)
        plot_Wilcoxon_matrix(
            m1_sc,
            m2_sc,
            barcodes,
            normalize=m2_norm,
            cmap="Reds_r",
            **comparison_options,
        )


if __name__ == "__main__":
    main()
