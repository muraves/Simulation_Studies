#!/usr/bin/env python3
"""
Quick monitoring plots for a stored MuravesSim run.

Usage:
    python monitor_run.py <run_dir> [-o <output_dir>]

    <run_dir>  e.g. /pnfs/iihe/muraves/muraves_SIM/MARIAELENA_GEOMETRY/NERO/test_samples/musimMC_run_1
               (reads all <run_dir>/individual_root_files/*.root)

Produces:
    gen_phi_theta_energy.png   phi, theta_x and energy: all generated vs triggered
    trig_angular_map.png       2D (phi, theta_x) map of triggering muons
    hits_per_plane.png         strip occupancy for each X/Y plane (triggered events)

Angle convention (G4 frame: z vertical, detector axis along x):
    phi'    = 180 - phi[deg]
    theta_x = acos(sin(theta) * cos(phi))   angle between muon direction and +x
              (< 90 deg: travelling along +x, > 90 deg: along -x)
"""
import argparse
import glob
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import numpy as np
import uproot

GEN_COLS = ["GenPartTheta", "GenPartPhi", "GenPartE"]
HIT_COLS = ["ScintHitStation", "ScintHitModule", "ScintHitBar", "ScintHitPDG"]
PLANES = {"X0": 0, "X1": 1, "X2": 2, "X3": 3, "Y0": 8, "Y1": 9, "Y2": 10, "Y3": 11}
N_BARS = 32  # bars per module, 2 modules per plane


def load(files, tree, cols):
    arrs = [uproot.open(f)[tree].arrays(cols, library="np") for f in files]
    return {c: np.concatenate([a[c] for a in arrs]) for c in cols}


def transform(gen):
    theta, phi = gen["GenPartTheta"], gen["GenPartPhi"]
    phi_deg = 180 - np.rad2deg(phi)
    theta_x = np.rad2deg(np.arccos(np.sin(theta) * np.cos(phi)))
    energy = gen["GenPartE"] * 1e-3  # MeV -> GeV
    elevation = np.rad2deg(theta) - 90  # 0 = horizontal, 90 = vertical (muons travel downward)
    return phi_deg, theta_x, energy, elevation


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run_dir")
    ap.add_argument("-o", "--outdir", default=None,
                    help="output directory (default: ./monitor_plots/<run_dir name>)")
    args = ap.parse_args()

    run_name = os.path.basename(os.path.normpath(args.run_dir))
    outdir = args.outdir or os.path.join("monitor_plots", run_name)
    os.makedirs(outdir, exist_ok=True)

    files = sorted(glob.glob(os.path.join(args.run_dir, "individual_root_files", "*.root")))
    if not files:
        raise SystemExit(f"No .root files in {args.run_dir}/individual_root_files")
    print(f"Reading {len(files)} files from {args.run_dir}")

    trig = transform(load(files, "PrimaryGenData", GEN_COLS))
    nt = transform(load(files, "PrimaryGenData_NT", GEN_COLS))
    hits = load(files, "HitData", HIT_COLS)
    all_ = tuple(np.concatenate([t, n]) for t, n in zip(trig, nt))

    n_all, n_trig = len(all_[0]), len(trig[0])
    print(f"Generated: {n_all}   triggered: {n_trig}  ({100 * n_trig / n_all:.3f} %)")
    tag = f"{run_name}  ({len(files)} jobs)"

    # ---- 1. phi / theta_x / energy: all vs triggered ------------------------
    bins = [np.linspace(0, 360, 91),
            np.linspace(0, 180, 91),
            np.logspace(np.log10(all_[2].min()), np.log10(all_[2].max()), 91)]
    labels = [r"$\phi'$ [deg]", r"$\theta_x$ [deg]", r"$E_{gen}$ [GeV]"]

    fig, axes = plt.subplots(1, 3, figsize=(16, 5))
    for i, ax in enumerate(axes):
        ax.hist(all_[i], bins=bins[i], histtype="step", lw=1.5, density=True,
                color="tab:blue", label=f"all generated (N={n_all})")
        ax.hist(trig[i], bins=bins[i], histtype="step", lw=1.5, density=True,
                color="tab:red", label=f"triggered (N={n_trig})")
        ax.set_xlabel(labels[i])
        ax.set_ylabel("Density")
        ax.minorticks_on()
        ax.legend(fontsize=9)
    axes[2].set_xscale("log")
    axes[2].set_yscale("log")
    fig.suptitle(tag)
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "gen_phi_theta_energy.png"), dpi=150)
    plt.close(fig)

    # ---- 2. azimuth / elevation maps: triggered and all generated -----------
    map_bins = [np.linspace(90, 270, 61), np.linspace(0, 90, 46)]
    fig, axes = plt.subplots(1, 2, figsize=(16, 6))
    for ax, (d, name) in zip(axes, [(trig, "Triggered muons"), (all_, "All generated muons")]):
        _, _, _, im = ax.hist2d(d[0], d[3], bins=map_bins, norm=LogNorm(), cmap="viridis")
        fig.colorbar(im, ax=ax, label="Muons")
        ax.set_xlabel(r"Azimuth $\phi'$ [deg]")
        ax.set_ylabel("Elevation [deg]")
        ax.set_title(f"{name} — {tag}")
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "trig_angular_map.png"), dpi=150)
    plt.close(fig)

    # ---- 3. hit distribution per plane (triggered events) -------------------
    strip = hits["ScintHitModule"] * N_BARS + hits["ScintHitBar"]
    is_mu = np.abs(hits["ScintHitPDG"]) == 13
    sbins = np.arange(2 * N_BARS + 1) - 0.5

    fig, axes = plt.subplots(2, 4, figsize=(18, 8), sharex=True)
    for ax, (name, sid) in zip(axes.flat, PLANES.items()):
        sel = hits["ScintHitStation"] == sid
        ax.hist(strip[sel], bins=sbins, histtype="step", lw=1.5, color="tab:blue",
                label=f"all hits ({sel.sum()})")
        ax.hist(strip[sel & is_mu], bins=sbins, histtype="step", lw=1.5, color="tab:red",
                label=rf"$\mu^\pm$ hits ({(sel & is_mu).sum()})")
        ax.set_title(f"{name} (station {sid})")
        ax.legend(fontsize=8)
    for ax in axes[1]:
        ax.set_xlabel("strip (module*32 + bar)")
    for ax in axes[:, 0]:
        ax.set_ylabel("Hits")
    fig.suptitle(f"Hit occupancy, triggered events — {tag}")
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "hits_per_plane.png"), dpi=150)
    plt.close(fig)

    print(f"Plots written to {outdir}/")


if __name__ == "__main__":
    main()
