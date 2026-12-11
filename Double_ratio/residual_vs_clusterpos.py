#!/usr/bin/env python3
"""Plot 3p cluster positions against 3p residuals.

Only clusters belonging to a 3-point track are included. The 3-point track
selection requires positive, finite chi2 in both xy and xz.
"""

from pathlib import Path
import argparse

import awkward as ak
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import uproot

from chi2_distribution_time_evolution_avg_improved_goodruns_controlregion import (
    DATA_DIR_TEMPLATE,
    FILENAME_TEMPLATE,
    get_good_run_set,
    RUN_RANGES,
    SLOWCONTROL_DIR,
    TREE_NAME,
)


PROJECTIONS = {"Y": "xy", "Z": "xz"}
RESIDUAL_PLANES = {
    "3p": {"Y": (1, 2, 3), "Z": (1, 2, 3)},
    "4p": {"Y": (1, 2, 3, 4), "Z": (1, 2, 3, 4)},
}


def parse_run_spec(value):
    """Expand a run number or inclusive run range such as ``4000-4010``."""
    try:
        if "-" in value:
            start_text, stop_text = value.split("-", 1)
            start, stop = int(start_text), int(stop_text)
            if stop < start:
                raise argparse.ArgumentTypeError(
                    f"Invalid run range {value!r}: end must be >= start."
                )
            return range(start, stop + 1)
        return range(int(value), int(value) + 1)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(
            f"Invalid run specification {value!r}; use RUN or START-END."
        ) from exc


def pick(values, indices, dtype=float, fill=np.nan):
    mask = ak.local_index(values, axis=1) == indices[:, None]
    return ak.to_numpy(ak.fill_none(ak.firsts(values[mask], axis=1), fill)).astype(dtype)


def pick_match(values, candidate_chi2, best_chi2, dtype=float, fill=np.nan):
    mask = candidate_chi2 == best_chi2[:, None]
    return ak.to_numpy(ak.fill_none(ak.firsts(values[mask], axis=1), fill)).astype(dtype)


'''def branch_names(fit):
    branches = [
        "Theta_3p",
        f"BestTrack_{fit}_ChiSquare_xy",
        f"BestTrack_{fit}_ChiSquare_xz",
    ]
    for projection in PROJECTIONS.values():
        branches += [
            f"Slope_{fit}_{projection}",
            f"Slope_3p_{projection}",
        ]
        if fit == "4p":
            branches += [
                f"BestTrack_3p_{projection}_index",
                f"Track_3p_of_4p_index_{projection}",
                f"chiSquare_4p_{projection}",
            ]
        else:
            branches.append(f"BestTrack_3p_{projection}_index")
        for letter in PROJECTIONS:
            for plane in RESIDUAL_PLANES[fit][letter]:
                if plane <= 3:
                    branches += [
                        f"TrackCluster_{letter.lower()}{plane}_index",
                        f"Residue_Track3p_{letter.lower()}{plane}",
                    ]
                elif fit == "4p":
                    branches += [
                        f"cluster_c4_index_{projection}",
                        f"displacement_p4_{projection}",
                    ]
    return list(dict.fromkeys(branches))'''

def branch_names(_fit):
    branches = [
        "BestTrack_3p_ChiSquare_xy",
        "BestTrack_3p_ChiSquare_xz",
        "Phi_3p",
    ]
    for projection in PROJECTIONS.values():
        branches.append(f"BestTrack_3p_{projection}_index")
        for letter in PROJECTIONS:
            for plane in RESIDUAL_PLANES["3p"][letter]:
                branches += [
                    f"TrackCluster_{letter.lower()}{plane}_index",
                    f"ClusterPosition_{letter}{plane}",
                    f"Residue_Track3p_{letter.lower()}{plane}",
                ]
    return list(dict.fromkeys(branches))


def read_run(path, fit):
    try:
        with uproot.open(path) as root_file:
            if TREE_NAME not in root_file:
                print(f"  [warn] {path}: tree {TREE_NAME!r} not found")
                return None
            tree = root_file[TREE_NAME]
            available = set(tree.keys())
            requested = branch_names(fit)
            optional = {f"Slope_4p_{p}" for p in PROJECTIONS.values()}
            required = [b for b in requested if b not in optional]
            missing = sorted(set(required) - available)
            if missing:
                print(f"  [warn] {path.name}: missing branches: {missing}")
                return None
            present = [b for b in requested if b in available]
            return tree.arrays(present, library="ak")
    except (OSError, ValueError, uproot.exceptions.KeyInFileError) as exc:
        print(f"  [warn] could not read {path}: {exc}")
        return None


def extract(arrays, _fit, forward_only=False):
    chi = {
        p: ak.to_numpy(arrays[f"BestTrack_3p_ChiSquare_{p}"]).astype(float)
        for p in PROJECTIONS.values()
    }
    selected = (
        np.isfinite(chi["xy"]) & np.isfinite(chi["xz"])
        & (chi["xy"] > 0) & (chi["xz"] > 0)
    )
    if forward_only:
        phi = ak.to_numpy(arrays["Phi_3p"]).astype(float)
        finite_phi = np.isfinite(phi)
        if finite_phi.any() and np.nanmax(np.abs(phi[finite_phi])) <= 2 * np.pi + 0.01:
            phi = np.degrees(phi)
        phi = np.mod(phi, 360.0)
        selected &= finite_phi & (phi >= 90.0) & (phi <= 270.0)
    if not selected.any():
        return {}

    data = {}
    selected_arrays = arrays[selected]
    for letter, projection in PROJECTIONS.items():
        parent_index = ak.to_numpy(
            selected_arrays[f"BestTrack_3p_{projection}_index"]
        ).astype(np.int64)

        for plane in RESIDUAL_PLANES["3p"][letter]:
            cluster = pick(
                selected_arrays[f"TrackCluster_{letter.lower()}{plane}_index"],
                parent_index,
                dtype=np.int64,
                fill=-1,
            )
            residual = pick(
                selected_arrays[f"Residue_Track3p_{letter.lower()}{plane}"],
                parent_index,
            )
            position = pick(
                selected_arrays[f"ClusterPosition_{letter}{plane}"],
                cluster,
            )
            valid = (
                (cluster >= 0)
                & np.isfinite(residual)
                & np.isfinite(position)
            )
            data[f"{letter}{plane}"] = (
                position[valid], residual[valid]
            )
    return data


def plot_2d(
    values,
    title,
    output,
    residual_scale,
    position_bin_width_mm,
    residual_bin_width_mm,
):
    position, residual = values
    residual = residual * residual_scale
    if len(position) < 1:
        return

    finite = np.isfinite(position) & np.isfinite(residual)
    position = position[finite]
    residual = residual[finite]
    if len(position) < 1:
        return

    position_bin_width_m = position_bin_width_mm / 1000.0
    position_min = np.floor(np.min(position) / position_bin_width_m)
    position_max = np.ceil(np.max(position) / position_bin_width_m)
    residual_min = np.floor(np.min(residual) / residual_bin_width_mm)
    residual_max = np.ceil(np.max(residual) / residual_bin_width_mm)
    position_edges = np.arange(
        position_min, position_max + 1.5
    ) * position_bin_width_m
    residual_edges = np.arange(
        residual_min, residual_max + 1.5
    ) * residual_bin_width_mm

    fig, axis = plt.subplots(figsize=(7, 5), constrained_layout=True)
    counts, position_edges, residual_edges = np.histogram2d(
        position, residual, (position_edges, residual_edges),
    )
    mesh = axis.pcolormesh(
        residual_edges, position_edges, counts,
        shading="auto", cmap="viridis",
    )
    fig.colorbar(mesh, ax=axis, label="tracks")
    axis.set_ylabel("Cluster position [m]")
    axis.set_xlabel("3p residual [mm]")
    axis.set_title(
        "3p cluster position vs residual "
        f"(position bins = {position_bin_width_mm:g} mm, "
        f"residual bins = {residual_bin_width_mm:g} mm)"
    )

    axis.axvline(0, color="red", linestyle="--", linewidth=1, label="zero residual")

    means = []
    centers = 0.5 * (position_edges[:-1] + position_edges[1:])
    for left, right in zip(position_edges[:-1], position_edges[1:]):
        in_bin = (position >= left) & (position < right)
        means.append(np.mean(residual[in_bin]) if in_bin.any() else np.nan)
    axis.plot(means, centers, color="white", marker=".", linewidth=1,
              label="mean residual")
    axis.legend(loc="best", fontsize=8)

    '''nonempty = [
        f"{center:.3g}: {mean:.2f}"
        for center, mean in zip(centers, means)
        if np.isfinite(mean)
    ]
    if nonempty:
        axis.text(
            0.02, 0.98,
            "mean residual [mm] by position bin\n" + "\n".join(nonempty),
            transform=axis.transAxes,
            va="top", ha="left", fontsize=6, color="white",
            bbox={"facecolor": "black", "alpha": 0.65, "pad": 3},
        )'''

    fig.suptitle(f"{title} (N={len(residual):,})")
    fig.savefig(output, dpi=160)
    plt.close(fig)


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--detector", choices=sorted(RUN_RANGES), default="ROSSO")
    parser.add_argument(
        "--fit",
        choices=("3p",),
        default="3p",
        help="The script currently plots only 3-point tracks.",
    )
    parser.add_argument("--run-selection", choices=("all", "good"), default="all")
    parser.add_argument(
        "--forward-only",
        action="store_true",
        help="Keep only tracks with 90 <= Phi_3p <= 270 degrees.",
    )
    parser.add_argument(
        "--runs",
        nargs="+",
        metavar="RUN[-RUN]",
        help="Process only these runs/ranges (inclusive), e.g. 4000-4010 4020.",
    )
    parser.add_argument("--output-dir", default="./residual_vs_clusterpos")
    parser.add_argument("--residual-scale", type=float, default=1000.0,
                        help="Scale ROOT residuals before plotting (default: 1000, m to mm).")
    parser.add_argument(
        "--position-bin-width-mm",
        type=float,
        default=1.0,
        help="Cluster-position bin width in mm (default: 1).",
    )
    parser.add_argument(
        "--residual-bin-width-mm",
        type=float,
        default=0.2,
        help="Residual bin width in mm (default: 0.2).",
    )
    args = parser.parse_args()
    if args.position_bin_width_mm <= 0 or args.residual_bin_width_mm <= 0:
        parser.error("Bin widths must be positive.")
    return args


def main():
    args = parse_args()
    detector = args.detector
    output_dir = Path(args.output_dir) / detector / args.fit
    combined = {}
    ranges = RUN_RANGES[detector]
    good_runs = get_good_run_set(detector) if args.run_selection == "good" else None
    requested_runs = (
        {run for spec in args.runs for run in parse_run_spec(spec)}
        if args.runs else None
    )

    for data_type, run_ranges in ranges.items():
        for start, stop in run_ranges:
            for run in range(start, stop + 1):
                if requested_runs is not None and run not in requested_runs:
                    continue
                path = Path(DATA_DIR_TEMPLATE.format(detector=detector))
                path /= FILENAME_TEMPLATE.format(run=run)
                if not path.is_file():
                    continue
                if good_runs is not None and run not in good_runs:
                    continue
                arrays = read_run(path, args.fit)
                if arrays is None:
                    continue
                for key, values in extract(
                    arrays, args.fit, forward_only=args.forward_only
                ).items():
                    combined.setdefault(key, []).append(values)

    for key, chunks in combined.items():
        values = tuple(np.concatenate(parts) for parts in zip(*chunks))
        output_dir.mkdir(parents=True, exist_ok=True)
        plot_2d(
            values,
            f"{detector} {args.fit} {key}",
            output_dir
            / (
                f"clusterpos_3p_vs_residual_3p_{key}_"
                f"pos{args.position_bin_width_mm:g}mm_"
                f"res{args.residual_bin_width_mm:g}mm.png"
            ),
            args.residual_scale,
            args.position_bin_width_mm,
            args.residual_bin_width_mm,
        )
        print(
            f"{key}: {len(values[0]):,} tracks; "
            f"position bins={args.position_bin_width_mm:g} mm, "
            f"residual bins={args.residual_bin_width_mm:g} mm"
        )


if __name__ == "__main__":
    main()
