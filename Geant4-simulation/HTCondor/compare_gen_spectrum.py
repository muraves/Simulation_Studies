#!/usr/bin/env python3
"""
Compare generated muon distributions (triggered + NT) of two merged samples:
energy, zenith angle and azimuth, each with a ratio panel (B / A).

Usage:
    python compare_gen_spectrum.py <fileA> <fileB> [--labels A B] [-o out.png]

Angle convention (G4 frame: z vertical, muons travel downward), as in monitor_run.py:
    zenith = 180 - theta[deg]   (0 = vertical, 90 = horizontal)
    phi'   = 180 - phi[deg]
"""
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import uproot

COLS = ["GenPartE", "GenPartTheta", "GenPartPhi"]


def load(path):
    with uproot.open(path) as f:
        arrs = [f[t].arrays(COLS, library="np") for t in ("PrimaryGenData", "PrimaryGenData_NT")]
    d = {c: np.concatenate([a[c] for a in arrs]) for c in COLS}
    return {
        "E": d["GenPartE"] * 1e-3,  # MeV -> GeV
        "zenith": 180 - np.rad2deg(d["GenPartTheta"]),
        "phi": 180 - np.rad2deg(d["GenPartPhi"]),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("files", nargs=2)
    ap.add_argument("--labels", nargs=2, default=None)
    ap.add_argument("-o", "--out", default="gen_comparison.png")
    args = ap.parse_args()
    labels = args.labels or args.files

    samples = [load(f) for f in args.files]
    for s, lab in zip(samples, labels):
        print(f"{lab}: N={len(s['E'])}  mean E={s['E'].mean():.2f} GeV  median E={np.median(s['E']):.2f} GeV  "
              f"mean zenith={s['zenith'].mean():.2f} deg  mean phi'={s['phi'].mean():.2f} deg")

    lo = min(s["E"].min() for s in samples)
    hi = max(s["E"].max() for s in samples)
    zlo = min(s["zenith"].min() for s in samples)
    zhi = max(s["zenith"].max() for s in samples)
    plo = min(s["phi"].min() for s in samples)
    phi_ = max(s["phi"].max() for s in samples)
    panels = [
        ("E", np.logspace(np.log10(lo), np.log10(hi), 81), r"$E_{gen}$ [GeV]", r"[GeV$^{-1}$]", True),
        ("zenith", np.linspace(zlo, zhi, 61), "Zenith angle [deg]", r"[deg$^{-1}$]", False),
        ("phi", np.linspace(plo, phi_, 61), r"Azimuth $\phi'$ [deg]", r"[deg$^{-1}$]", False),
    ]

    fig, axes = plt.subplots(2, 3, figsize=(18, 7), sharex="col",
                             gridspec_kw={"height_ratios": [3, 1]})
    for col, (key, bins, xlabel, unit, logx) in enumerate(panels):
        ax, rax = axes[0, col], axes[1, col]
        widths = np.diff(bins)
        centers = np.sqrt(bins[:-1] * bins[1:]) if logx else 0.5 * (bins[:-1] + bins[1:])
        dens, errs = [], []
        for s, lab, c in zip(samples, labels, ["tab:blue", "tab:red"]):
            n, _ = np.histogram(s[key], bins=bins)
            norm = len(s[key]) * widths  # per generated muon, per unit x
            dens.append(n / norm); errs.append(np.sqrt(n) / norm)
            ax.step(bins[:-1], n / norm, where="post", color=c, lw=1.5, label=f"{lab} (N={len(s[key])})")
        ax.set_ylabel(r"$\frac{1}{N_{gen}}\,\frac{dN}{dx}$ " + unit)
        if logx:
            ax.set_xscale("log"); ax.set_yscale("log")
        ax.legend(fontsize=8)

        with np.errstate(divide="ignore", invalid="ignore"):
            ratio = dens[1] / dens[0]
            rerr = ratio * np.sqrt((errs[0] / dens[0]) ** 2 + (errs[1] / dens[1]) ** 2)
        rax.errorbar(centers, ratio, yerr=rerr, fmt="o", ms=2, color="k")
        rax.axhline(1, color="gray", ls="--")
        rax.set_ylim(0.5, 1.5)
        rax.set_ylabel("B / A")
        rax.set_xlabel(xlabel)

    fig.suptitle("Generated muons (triggered + NT)")
    fig.tight_layout()
    fig.savefig(args.out, dpi=150)
    print(f"Saved {args.out}")


if __name__ == "__main__":
    main()
