#!/usr/bin/env python3
"""
Absolute differential muon intensity of generated muons (triggered + NT),
compared to the Guan parameterisation used as custom EcoMug flux.

Usage:
    python flux_absolute.py --sample <merged.root> <logdir> <label> [--sample ...] [-o out.png]

Normalisation (EcoMug hemisphere generation):
  * Per job, the log gives "Muon generation rate (m-2 s-1)". With the modified
    MCJprimeCustomHSphereIntegration (which also integrates over position phi0),
    this number is  (total muons per second) / R^2  -- NOT per m^2 of dome.
    -> exposure time T_j = N_j / (rate_j * R^2),  T = sum_j T_j
  * Muons from direction with zenith theta cross the dome through its projected
    area A(theta) = pi R^2 (1 + cos theta) / 2, so
        I(E, theta) = dN / (dE dOmega) / (T * A(theta))   [m-2 s-1 sr-1 GeV-1]
"""
import argparse
import glob
import os
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import uproot

M_MU = 0.1056583755  # GeV
ZEN_SLICES = [(0, 30), (30, 60), (60, 75), (75, 90)]  # deg


def guan_dNdE(E, theta):
    """Guan et al. intensity dN/dE [m-2 s-1 sr-1 GeV-1], E = total energy [GeV]."""
    P1, P2, P3, P4, P5 = 0.102573, -0.068287, 0.958633, 0.0407253, 0.817285
    c = np.cos(theta)
    cta = np.sqrt((c**2 + P1**2 + P2 * c**P3 + P4 * c**P5) / (1 + P1**2 + P2 + P4))
    B = E * (1 + 3.64 / (E * cta**1.29))
    C = 1 / (1 + 1.1 * E * cta / 115)
    D = 0.054 / (1 + 1.1 * E * cta / 850)
    return 1400 * B**-2.7 * (C + D)


def exposure(logdir):
    """Sum of per-job exposure times [s] and hemisphere radius [m] from musimLog_*.txt."""
    T, radius = 0.0, None
    logs = sorted(glob.glob(os.path.join(logdir, "musimLog_*.txt")))
    if not logs:
        raise SystemExit(f"No musimLog_*.txt in {logdir}")
    for f in logs:
        txt = open(f).read()
        n = float(re.search(r"Number of events \(/run/beamOn\):\s*(\S+)", txt).group(1))
        rate = float(re.search(r"Muon generation rate \(m-2 s-1\):\s*(\S+)", txt).group(1))
        r = float(re.search(r"fHSphereRadius \(cm\):\s*(\S+)", txt).group(1)) / 100
        if radius is not None and r != radius:
            raise SystemExit(f"Inconsistent hemisphere radius in {f}")
        radius = r
        T += n / (rate * r**2)
    return T, radius, len(logs)


def load(path):
    cols = ["GenPartE", "GenPartTheta"]
    with uproot.open(path) as f:
        arrs = [f[t].arrays(cols, library="np") for t in ("PrimaryGenData", "PrimaryGenData_NT")]
    E = np.concatenate([a["GenPartE"] for a in arrs]) * 1e-3          # total energy, GeV
    zen = np.pi - np.concatenate([a["GenPartTheta"] for a in arrs])   # rad, 0 = vertical
    return E, zen


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sample", nargs=3, action="append", required=True,
                    metavar=("ROOTFILE", "LOGDIR", "LABEL"))
    ap.add_argument("-o", "--out", default="flux_absolute.png")
    args = ap.parse_args()

    bins = np.logspace(np.log10(M_MU), 3, 61)
    centers = np.sqrt(bins[:-1] * bins[1:])
    widths = np.diff(bins)

    fig, axes = plt.subplots(2, len(ZEN_SLICES), figsize=(5 * len(ZEN_SLICES), 7), sharex=True,
                             gridspec_kw={"height_ratios": [3, 1]})
    colors = ["tab:blue", "tab:red", "tab:green", "tab:orange"]

    for (root, logdir, label), color in zip(args.sample, colors):
        T, R, njobs = exposure(logdir)
        E, zen = load(root)
        w = 1.0 / (T * np.pi * R**2 * (1 + np.cos(zen)) / 2)  # per-muon weight [m-2 s-1]
        horiz = np.sum(w * np.cos(zen))                          # rate through horizontal plane
        print(f"{label}: N={len(E)}  jobs={njobs}  R={R} m  T={T:.1f} s  "
              f"total rate N/T={len(E) / T:.1f} /s  horizontal-plane rate={horiz:.1f} m-2 s-1")

        for col, (z0, z1) in enumerate(ZEN_SLICES):
            sel = (zen >= np.deg2rad(z0)) & (zen < np.deg2rad(z1))
            dOmega = 2 * np.pi * (np.cos(np.deg2rad(z0)) - np.cos(np.deg2rad(z1)))
            s, _ = np.histogram(E[sel], bins=bins, weights=w[sel])
            s2, _ = np.histogram(E[sel], bins=bins, weights=w[sel] ** 2)
            I, dI = s / (widths * dOmega), np.sqrt(s2) / (widths * dOmega)
            axes[0, col].step(bins[:-1], I, where="post", color=color, lw=1.5, label=label)

            # Guan expectation averaged over the slice solid angle
            th = np.linspace(np.deg2rad(z0), np.deg2rad(z1), 200)
            g = np.trapz(guan_dNdE(centers[:, None], th[None, :]) * np.sin(th), th, axis=1) \
                / (np.cos(th[0]) - np.cos(th[-1]))
            with np.errstate(divide="ignore", invalid="ignore"):
                axes[1, col].errorbar(centers, I / g, yerr=dI / g, fmt="o", ms=2, color=color)
            if color == colors[0]:
                axes[0, col].plot(centers, g, "k--", lw=1, label="Guan (input flux)")

    for col, (z0, z1) in enumerate(ZEN_SLICES):
        ax, rax = axes[0, col], axes[1, col]
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.set_title(f"zenith {z0}–{z1}°")
        ax.legend(fontsize=8)
        rax.axhline(1, color="gray", ls="--")
        rax.set_ylim(0.5, 1.5)
        rax.set_xlabel(r"$E_{gen}$ (total) [GeV]")
    axes[0, 0].set_ylabel(r"$dN/dE\,d\Omega\,dA\,dt$ [m$^{-2}$ s$^{-1}$ sr$^{-1}$ GeV$^{-1}$]")
    axes[1, 0].set_ylabel("sim / Guan")
    fig.suptitle("Absolute intensity of generated muons (triggered + NT)")
    fig.tight_layout()
    fig.savefig(args.out, dpi=150)
    print(f"Saved {args.out}")


if __name__ == "__main__":
    main()
