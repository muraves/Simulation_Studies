#!/usr/bin/env python3
"""Plot track residuals against slope and theta.

The event selection follows the chi2 and residual analysis scripts: a track is
used only when the requested fit has a positive, finite chi2 in both xy and
xz.  For a 4-point track, residuals in planes 1--3 are taken from its matched
3-point parent track and the plane-4 residual is matched to the best 4-point
candidate.  The 3-point theta branch is used for both fits.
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

def branch_names(fit):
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
                        f"ClusterPosition_{letter}{plane}",
                    ]
                elif fit == "4p":
                    branches += [
                        f"cluster_c4_index_{projection}",
                        f"displacement_p4_{projection}",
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


def extract(arrays, fit):
    chi = {
        p: ak.to_numpy(arrays[f"BestTrack_{fit}_ChiSquare_{p}"]).astype(float)
        for p in PROJECTIONS.values()
    }
    theta = ak.to_numpy(arrays["Theta_3p"]).astype(float)
    selected = (
        np.isfinite(theta)
        & np.isfinite(chi["xy"]) & np.isfinite(chi["xz"])
        & (chi["xy"] > 0) & (chi["xz"] > 0)
    )
    if not selected.any():
        return {}

    data = {}
    event_theta = theta[selected]
    selected_arrays = arrays[selected]
    for letter, projection in PROJECTIONS.items():
        best = chi[projection][selected]
        if fit == "4p":
            parent_index = ak.to_numpy(
                selected_arrays[f"Track_3p_of_4p_index_{projection}"]
            ).astype(np.int64)
            candidate_chi2 = selected_arrays[f"chiSquare_4p_{projection}"]
            slope = np.full(len(best), np.nan)
            if f"Slope_4p_{projection}" in selected_arrays.fields:
                slope = pick_match(
                    selected_arrays[f"Slope_4p_{projection}"],
                    candidate_chi2,
                    best,
                )
            if np.all(~np.isfinite(slope)):
                slope = pick(selected_arrays[f"Slope_3p_{projection}"], parent_index)
        else:
            parent_index = ak.to_numpy(
                selected_arrays[f"BestTrack_3p_{projection}_index"]
            ).astype(np.int64)
            slope = pick(selected_arrays[f"Slope_3p_{projection}"], parent_index)

        for plane in RESIDUAL_PLANES[fit][letter]:
            if plane <= 3:
                cluster = pick(
                    selected_arrays[f"TrackCluster_{letter.lower()}{plane}_index"],
                    parent_index,
                    dtype=np.int64,
                    fill=-1,
                )
                '''residual = pick(
                    selected_arrays[f"Residue_Track3p_{letter.lower()}{plane}"],
                    parent_index,
                )'''
                residual = pick(
                    selected_arrays[f"ClusterPosition_{letter}{plane}"],
                    parent_index,
                )
            else:
                candidate_chi2 = selected_arrays[f"chiSquare_4p_{projection}"]
                cluster = pick_match(
                    selected_arrays[f"cluster_c4_index_{projection}"],
                    candidate_chi2,
                    best,
                    dtype=np.int64,
                    fill=-1,
                )
                residual = pick_match(
                    selected_arrays[f"displacement_p4_{projection}"],
                    candidate_chi2,
                    best,
                )
            valid = (
                (cluster >= 0)
                & np.isfinite(slope)
                & np.isfinite(residual)
                & np.isfinite(event_theta)
            )
            data[f"{letter}{plane}"] = (
                residual[valid], slope[valid], event_theta[valid]
            )
    return data


def plot_2d(values, title, output, residual_scale, ordinate_name, ordinate_label):
    residual, slope, _theta = values
    ordinate = slope if ordinate_name == "slope" else _theta
    residual = residual * residual_scale
    if len(residual) < 1:
        return

    def limits(value, default):
        lo, hi = np.nanpercentile(value, [1, 99])
        if not np.isfinite(lo) or not np.isfinite(hi) or lo == hi:
            return default
        margin = 0.05 * (hi - lo)
        return lo - margin, hi + margin

    ordinate_edges = (
        np.linspace(0.0, 90.0, 41)
        if ordinate_name == "theta"
        else np.linspace(*limits(ordinate, (-0.55, 0.55)), 111)
    )
    residual_edges = np.linspace(*limits(residual, (-10, 10)), 61)

    fig, axis = plt.subplots(figsize=(7, 5), constrained_layout=True)
    counts, x_edges, y_edges = np.histogram2d(
        residual, ordinate, (residual_edges, ordinate_edges),
    )
    mesh = axis.pcolormesh(
        x_edges, y_edges, counts.T, shading="auto", cmap="viridis",
    )
    fig.colorbar(mesh, ax=axis, label="tracks")
    axis.set_xlabel("3p residual [mm]")
    axis.set_ylabel(ordinate_label)
    axis.set_title(f"3p residual vs {ordinate_label}")

    axis.vlines(0, ymin=-2, ymax=2, color="red", linestyle="--", linewidth=1, label="zero residual")

    means = []
    centers = 0.5 * (x_edges[:-1] + x_edges[1:])
    for left, right in zip(x_edges[:-1], x_edges[1:]):
        in_bin = (ordinate >= left) & (ordinate < right)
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
            "mean residual [mm] by slope bin\n" + "\n".join(nonempty),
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
        "--runs",
        nargs="+",
        metavar="RUN[-RUN]",
        help="Process only these runs/ranges (inclusive), e.g. 4000-4010 4020.",
    )
    parser.add_argument("--output-dir", default="./residual_vs_slope_theta")
    parser.add_argument("--residual-scale", type=float, default=1000.0,
                        help="Scale ROOT residuals before plotting (default: 1000, m to mm).")
    return parser.parse_args()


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
                for key, values in extract(arrays, args.fit).items():
                    combined.setdefault(key, []).append(values)

    for key, chunks in combined.items():
        values = tuple(np.concatenate(parts) for parts in zip(*chunks))
        output_dir.mkdir(parents=True, exist_ok=True)
        plot_2d(
            values,
            f"{detector} {args.fit} {key}",
            output_dir / f"residual_3p_vs_slope_3p_{key}.png",
            args.residual_scale,
            "slope",
            "3p track slope",
        )
        plot_2d(
            values,
            f"{detector} {args.fit} {key}",
            output_dir / f"residual_3p_vs_theta_3p_{key}.png",
            args.residual_scale,
            "theta",
            r"$\theta_{3p}$ [deg]",
        )
        print(f"{key}: {len(values[0]):,} tracks")


if __name__ == "__main__":
    main()
