"""Generate A4-proportioned Figure 4: Site-level 2-4 kyr power ratios versus
representative sedimentation rate S_rep (panel a) and within-pair
sedimentation-rate sensitivity beta_S(f) with the approximate surface
mixed-layer fit (panel b).

Reads strictly from `data/processed/`.

Run from repository root:
    python src/plotting/plot_fig4_sar_and_mixedlayer.py
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = ROOT / "data" / "processed"
OUT_DIR = ROOT / "outputs" / "figures"

BANDS_5 = ("2_4", "4_6", "6_12", "12_24", "24_48")
BAND_LABELS = ["2–4", "4–6", "6–12", "12–24", "24–48"]


def main() -> None:
    lev = pd.read_csv(DATA_DIR / "sar_leverage_2_4.csv")
    bins = pd.read_csv(DATA_DIR / "sar_bins.csv")
    bins24 = bins[bins["band"] == "2_4"].copy()
    sar = pd.read_csv(DATA_DIR / "sar_scaling.csv")
    sar_main = sar[(sar["band"] == "2_4") & (sar["rate_mode"] == "site_median") & (sar["omit"] == "none")].iloc[0]
    sar_nokx = sar[(sar["band"] == "2_4") & (sar["rate_mode"] == "site_median") & (sar["omit"] == "omit_both_KX")].iloc[0]
    bands = pd.read_csv(DATA_DIR / "bands.csv")
    bands = bands[bands["pool"] == "rebuilt_main"].set_index("band")
    ml = json.loads((DATA_DIR / "mixed_layer_fit.json").read_text(encoding="utf-8"))
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.6,
        "axes.labelsize": 9.0,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#5E717C",
        "pdf.fonttype": 42,
    })

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(7.0, 6.6), layout="constrained")

    # Panel (a): 2-4 kyr adjusted site-median R24 vs S_rep + sedimentation-rate classes
    ax1.axhline(1.0, color="#222222", ls="--", lw=1.0, zorder=1)
    S_sites = lev["S_med_cm_kyr"].to_numpy(dtype=float)
    R_sites = np.exp(lev["y_adj_med"].to_numpy(dtype=float))
    sizes = 22.0 + 10.0 * np.log1p(lev["n_pairs"].to_numpy(dtype=float))

    is_kx = lev["site"].isin(["kx212", "kx224"]).to_numpy()
    ax1.scatter(S_sites[~is_kx], R_sites[~is_kx], s=sizes[~is_kx], color="#5B8DB8",
                edgecolor="white", lw=0.6, alpha=0.82, zorder=3, label="Site adjusted median (N = 34)")
    ax1.scatter(S_sites[is_kx], R_sites[is_kx], s=30, color="#C0392B",
                marker="D", edgecolor="#111111", lw=0.7, zorder=5, label="High-leverage slow sites (KX21-2, KX22-4)")

    ax1.errorbar(
        bins24["S_median"], bins24["R24_adj_site_med"],
        yerr=[bins24["R24_adj_site_med"] - bins24["R24_adj_iqr_lo"],
              bins24["R24_adj_iqr_hi"] - bins24["R24_adj_site_med"]],
        fmt="s", color="#1A3A4A", ecolor="#1A3A4A", elinewidth=1.8, capsize=3.5,
        ms=6.2, zorder=6, label="Sedimentation-rate class median & IQR",
    )

    label_specs = [
        ("kx224", "KX22-4\n(42% lev.)", (10, -24)),
        ("kx212", "KX21-2\n(33% lev.)", (10, 12)),
        ("md032607", "MD03-2607", (8, 2)),
    ]
    for sid, txt, xyoff in label_specs:
        row = lev[lev["site"] == sid].iloc[0]
        ax1.annotate(
            txt,
            xy=(float(row["S_med_cm_kyr"]), float(np.exp(row["y_adj_med"]))),
            xytext=xyoff, textcoords="offset points",
            fontsize=7.3, fontweight="bold" if sid.startswith("kx") else "normal",
            color="#96281B" if sid.startswith("kx") else "#333333",
            arrowprops=dict(arrowstyle="-", color="#666666", lw=0.7),
            zorder=7,
        )

    ax1.text(
        0.98, 0.96,
        f"Joint WLS slope on $1/S_{{\\mathrm{{rep}}}}^2$:\n"
        f"$\\hat{{\\gamma}} = {sar_main['point']:+.2f}$ (two-way 95% CI: {sar_main['two_lo95']:+.2f} to {sar_main['two_hi95']:+.2f})\n"
        f"Omitting KX21-2 & KX22-4: ${sar_nokx['point']:+.2f}$ ({sar_nokx['two_lo95']:+.2f} to {sar_nokx['two_hi95']:+.2f})",
        transform=ax1.transAxes, ha="right", va="top", fontsize=7.5, color="#222222",
        bbox=dict(facecolor="white", edgecolor="#CFD8DC", alpha=0.92, pad=3.2),
    )

    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xlim(1.35, 45.0)
    ax1.set_xticks([2, 4, 8, 15, 30], labels=["2", "4", "8", "15", "30"])
    ax1.set_ylim(0.08, 4.0)
    ax1.set_yticks([0.1, 0.25, 0.5, 1.0, 2.0, 3.0], labels=["0.1", "0.25", "0.5", "1.0", "2.0", "3.0"])
    ax1.set_xlabel(r"Site median sedimentation rate $S_{\mathrm{rep}}$ (cm kyr$^{-1}$)")
    ax1.set_ylabel(r"Adjusted 2–4 kyr power ratio $R_{24}$")
    ax1.set_title("(a)", loc="left", fontweight="bold", fontsize=10.5, pad=4)
    ax1.grid(which="major", ls=":", alpha=0.45)
    ax1.legend(loc="lower left", fontsize=6.7, ncol=1, frameon=True, facecolor="white", framealpha=0.90, edgecolor="#E0E0E0")

    # Panel (b): Surface mixed-layer response beta_S(f) across 5 well-constrained bands
    freqs, beta_s, beta_se, beta_lo, beta_hi, s_meds = [], [], [], [], [], []
    for b in BANDS_5:
        lo, hi = map(int, b.split("_"))
        freqs.append(1.0 / math.sqrt(lo * hi))
        r = bands.loc[b]
        beta_s.append(float(r["beta_S"]))
        beta_se.append(float(r["beta_S_se"]))
        beta_lo.append(float(r["beta_S_lo95"]))
        beta_hi.append(float(r["beta_S_hi95"]))
        s_meds.append(float(r["sar_med_cm_kyr"]))

    freqs = np.array(freqs)
    beta_s = np.array(beta_s)
    beta_se = np.array(beta_se)
    s_meds = np.array(s_meds)
    L_fit = float(ml["L_fit_cm"])
    L_se = float(ml["L_se_abs_cm"])

    tau = L_fit / s_meds
    pred_fit = 2.0 * ((2.0 * np.pi * freqs * tau) ** 2) / (1.0 + (2.0 * np.pi * freqs * tau) ** 2)
    tau_lo = max(0.0, L_fit - L_se) / s_meds
    tau_hi = (L_fit + L_se) / s_meds
    pred_lo = 2.0 * ((2.0 * np.pi * freqs * tau_lo) ** 2) / (1.0 + (2.0 * np.pi * freqs * tau_lo) ** 2)
    pred_hi = 2.0 * ((2.0 * np.pi * freqs * tau_hi) ** 2) / (1.0 + (2.0 * np.pi * freqs * tau_hi) ** 2)

    ax2.axhline(0.0, color="#666666", ls=":", lw=1.0, zorder=1)
    ax2.axhline(2.0, color="#8D99AE", ls="--", lw=0.9, zorder=1)
    ax2.text(0.027, 2.15, r"High-frequency asymptote ($\beta_S \to 2$)", fontsize=7.3, color="#556270",
             bbox=dict(facecolor="white", edgecolor="none", alpha=0.85, pad=1.2), zorder=6)

    order = np.argsort(freqs)
    ax2.fill_between(freqs[order], pred_lo[order], pred_hi[order], color="#D55E00", alpha=0.14, zorder=2,
                     label=r"Mixed-layer fit $\pm 1\ \mathrm{SE}$")
    ax2.plot(freqs[order], pred_fit[order], color="#D55E00", ls="-", marker="D", ms=5.0, lw=1.6, zorder=3,
             label=rf"Mixed-layer model ($L = {L_fit:.1f} \pm {L_se:.1f}$ cm)")

    for fi, bi, se_i, lo_i, hi_i in zip(freqs, beta_s, beta_se, beta_lo, beta_hi):
        ax2.plot([fi, fi], [lo_i, hi_i], color="#8FBCE0", lw=1.3, zorder=3)
        ax2.plot([fi, fi], [bi - se_i, bi + se_i], color="#0072B2", lw=2.8, zorder=4)
    ax2.scatter(freqs, beta_s, s=52, color="#0072B2", edgecolor="white", lw=0.7, zorder=5,
                label=r"Observed $\beta_S$ ($\pm 1$ SE thick, 95% CI thin)")

    offsets_b = [(8, 4), (8, 4), (8, 6), (8, -14), (8, -14)]
    for fi, bi, lbl, off in zip(freqs, beta_s, BAND_LABELS, offsets_b):
        ax2.annotate(f"{lbl} kyr", xy=(fi, bi), xytext=off, textcoords="offset points",
                     fontsize=7.6, color="#1A3A4A")

    ax2.text(
        0.98, 0.08,
        f"5-band weighted fit ($S_b$ = band median):\n"
        f"$L = {L_fit:.1f} \\pm {L_se:.1f}$ cm  "
        f"($\\Delta\\chi^2 = {ml['delta_chi2']:.2f}$, $\\Delta\\mathrm{{AIC}} = {ml['delta_aic']:.2f}$)",
        transform=ax2.transAxes, ha="right", va="bottom", fontsize=7.6, color="#222222",
        bbox=dict(facecolor="white", edgecolor="#CFD8DC", alpha=0.92, pad=3.0),
    )

    ax2.set_xscale("log")
    ax2.set_xlim(0.025, 0.45)
    ax2.set_xticks([0.03, 0.05, 0.1, 0.2, 0.35], labels=["0.03", "0.05", "0.10", "0.20", "0.35"])
    ax2.set_ylim(-3.2, 4.5)
    ax2.set_xlabel(r"Band geometric center frequency $f_{\mathrm{geom}}$ (cycles kyr$^{-1}$)")
    ax2.set_ylabel(r"Within-pair sedimentation-rate sensitivity $\beta_S$")
    ax2.set_title("(b)", loc="left", fontweight="bold", fontsize=10.5, pad=4)
    ax2.grid(ls=":", alpha=0.45)
    ax2.legend(loc="upper left", fontsize=7.4, frameon=True, facecolor="white", framealpha=0.88, edgecolor="none")

    fig.savefig(OUT_DIR / "fig4_sar_and_mixedlayer.png", dpi=300, facecolor="white")
    fig.savefig(OUT_DIR / "fig4_sar_and_mixedlayer.pdf", facecolor="white")
    plt.close(fig)
    print(f"Generated A4 Fig. 4 -> {OUT_DIR / 'fig4_sar_and_mixedlayer.png'}")


if __name__ == "__main__":
    main()
