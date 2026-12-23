"""Generate A4-proportioned Figure 1: Global distribution of the 129 deduplicated
marine sediment sites (2–96 kyr primary sample), highlighting the 2–4 kyr subset
and the two illustrated example cores (MD01-2380 and GeoB4317-2), with ocean-basin
breakdown.

Reads strictly from `data/processed/site_metadata.csv`.

Run from repository root:
    python src/plotting/plot_fig1_site_map.py
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

try:
    import cartopy.crs as ccrs
    import geopandas as gpd
    import pyogrio
    HAS_CARTOPY = True
except Exception:
    HAS_CARTOPY = False

ROOT = Path(__file__).resolve().parents[2]
SITE_CSV = ROOT / "data" / "processed" / "site_metadata.csv"
OUT_DIR = ROOT / "outputs" / "figures"

COL_PALMOD = "#0072B2"
COL_PANGAEA = "#D55E00"
COL_BOTH = "#009E73"
COL_STAR = "#C2185B"


def build_figure(central_lon: float = 0.0, out_png: Path | None = None, out_pdf: Path | None = None) -> None:
    sites_all = pd.read_csv(SITE_CSV)
    sites = sites_all[sites_all["in_6band_main"].astype(bool)].copy()
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.8,
        "axes.labelsize": 9.2,
        "axes.titlesize": 10.2,
        "pdf.fonttype": 42,
    })

    fig = plt.figure(figsize=(7.2, 7.1))

    # Panel (a): Full-width Global Robinson Map matching total outer width of Panel (b)
    ne_shp = None
    if HAS_CARTOPY:
        cand = Path(pyogrio.__file__).resolve().parent / "tests" / "fixtures" / "naturalearth_lowres" / "naturalearth_lowres.shp"
        if cand.exists():
            ne_shp = cand

    if HAS_CARTOPY and ne_shp is not None:
        ax = fig.add_axes([0.03, 0.44, 0.94, 0.51], projection=ccrs.Robinson(central_longitude=central_lon))
        ax.set_global()
        ax.set_facecolor("#F4F8FB")
        world = gpd.read_file(ne_shp)
        ax.add_geometries(
            world.geometry,
            crs=ccrs.PlateCarree(),
            facecolor="#EAE6DF",
            edgecolor="#8C8C8C",
            linewidth=0.42,
            zorder=1,
        )
        ax.gridlines(draw_labels=False, linewidth=0.40, color="#B8C4CC", alpha=0.6, linestyle="--")
        tr = ccrs.PlateCarree()
    else:
        ax = fig.add_axes([0.08, 0.45, 0.89, 0.49])
        ax.set_xlim(-180, 180)
        ax.set_ylim(-85, 85)
        ax.set_xlabel("Longitude (°E)")
        ax.set_ylabel("Latitude (°N)")
        ax.grid(ls="--", alpha=0.4)
        tr = None

    def plot_pts(
        df_sub: pd.DataFrame,
        color: str,
        marker: str,
        size: float,
        label: str | None,
        zorder: int,
        edge: str = "white",
        lw: float = 0.60,
        alpha: float = 0.92,
    ):
        if df_sub.empty:
            return
        kw = {"transform": tr} if tr is not None else {}
        ax.scatter(
            df_sub["lon"], df_sub["lat"],
            c=color, marker=marker, s=size, edgecolor=edge, linewidth=lw,
            alpha=alpha, zorder=zorder, label=label, **kw,
        )

    valid_geo = sites[sites["lat"].notna() & sites["lon"].notna()].copy()
    base = valid_geo[~valid_geo["has_2_4"].astype(bool)]
    hi = valid_geo[valid_geo["has_2_4"].astype(bool)]

    n_pal = int((sites["sources"] == "PALMOD").sum())
    n_pan = int((sites["sources"] == "PANGAEA").sum())
    n_both = int(sites["sources"].str.contains(r"\+").sum())
    n_24 = int(sites["has_2_4"].astype(bool).sum())

    plot_pts(base[base["sources"] == "PALMOD"], COL_PALMOD, "o", 28, f"PalMod 130k v2.0 (N={n_pal})", 3)
    plot_pts(base[base["sources"] == "PANGAEA"], COL_PANGAEA, "s", 28, f"PANGAEA (N={n_pan})", 3)
    plot_pts(base[base["sources"].str.contains(r"\+")], COL_BOTH, "^", 36, f"Both sources (N={n_both})", 4)

    for src, col, mk, sz in [
        ("PALMOD", COL_PALMOD, "o", 48),
        ("PANGAEA", COL_PANGAEA, "s", 46),
        ("PALMOD+PANGAEA", COL_BOTH, "^", 56),
    ]:
        sub = hi[hi["sources"] == src]
        plot_pts(sub, col, mk, sz, None, 5, edge="#111111", lw=1.15, alpha=0.96)

    # Highlight the two Fig. 2 example cores
    kw = {"transform": tr} if tr is not None else {}
    ex_info = [
        ("md012380", "MD01-2380", (12, -16)),
        ("geob43172", "GeoB4317-2", (-56, 12)),
    ]
    ex_df = valid_geo[valid_geo["site"].isin([x[0] for x in ex_info])]
    ax.scatter(
        ex_df["lon"], ex_df["lat"],
        c="#FFEB3B", marker="*", s=135, edgecolor="#111111", linewidth=0.8,
        zorder=8, label="Fig. 2 example cores (N=2)", **kw,
    )
    for sid, lbl, offset in ex_info:
        row = valid_geo[valid_geo["site"] == sid].iloc[0]
        ax.annotate(
            lbl,
            xy=(float(row["lon"]), float(row["lat"])),
            xycoords=tr._as_mpl_transform(ax) if tr is not None else "data",
            xytext=offset,
            textcoords="offset points",
            fontsize=7.6,
            fontweight="bold",
            color="#1A1A1A",
            bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="#444444", alpha=0.90, lw=0.6),
            arrowprops=dict(arrowstyle="-", color="#333333", lw=0.75),
            zorder=9,
        )

    ax.scatter([], [], c="white", edgecolor="#111111", linewidth=1.15, s=48,
               label=f"Black ring: 2–4 kyr band (N={n_24})")

    fig.text(0.03, 0.968, "(a)", fontweight="bold", fontsize=11.0, va="top", ha="left")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.02), fontsize=7.8,
              framealpha=0.95, ncol=3, borderpad=0.38, columnspacing=0.9, handletextpad=0.4)

    # Panel (b): Ocean-basin breakdown; outer width aligned with Panel (a)
    ax2 = fig.add_axes([0.19, 0.08, 0.78, 0.245])
    basin_order = ["Pacific Ocean", "North Atlantic", "South Atlantic", "Southern Ocean", "Indian Ocean", "Marginal Seas"]
    basin_order = [b for b in basin_order if b in set(sites["basin"])]
    y = np.arange(len(basin_order))[::-1]

    pal_cnt = np.array([int(((sites["basin"] == b) & (sites["sources"] == "PALMOD")).sum()) for b in basin_order])
    pan_cnt = np.array([int(((sites["basin"] == b) & (sites["sources"] == "PANGAEA")).sum()) for b in basin_order])
    both_cnt = np.array([int(((sites["basin"] == b) & (sites["sources"].str.contains(r"\+"))).sum()) for b in basin_order])

    ax2.barh(y, pal_cnt, color=COL_PALMOD, height=0.60, label="PalMod")
    ax2.barh(y, pan_cnt, left=pal_cnt, color=COL_PANGAEA, height=0.60, label="PANGAEA")
    ax2.barh(y, both_cnt, left=pal_cnt + pan_cnt, color=COL_BOTH, height=0.60, label="Both")

    totals = pal_cnt + pan_cnt + both_cnt
    for yi, tot, b in zip(y, totals, basin_order):
        n24_b = int(((sites["basin"] == b) & sites["has_2_4"].astype(bool)).sum())
        ax2.text(tot + 0.7, yi, f"{tot} ({n24_b} in 2–4 kyr)", va="center", ha="left", fontsize=8.2, color="#222222")

    ax2.set_yticks(y, basin_order, fontsize=8.6)
    ax2.set_xlim(0, max(totals) * 1.42)
    ax2.set_xlabel("Number of deduplicated marine sites (N = 129)", fontsize=9.0)
    fig.text(0.03, 0.345, "(b)", fontweight="bold", fontsize=11.0, va="top", ha="left")
    ax2.grid(axis="x", ls=":", alpha=0.45)
    ax2.spines[["top", "right"]].set_visible(False)
    ax2.legend(loc="lower right", fontsize=8.0, frameon=False, ncol=3)

    png_dest = out_png if out_png is not None else (OUT_DIR / "fig1_global_sites.png")
    png_dest.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(png_dest, dpi=300, facecolor="white")
    if out_pdf is not None:
        fig.savefig(out_pdf, facecolor="white")
    elif out_png is None:
        fig.savefig(OUT_DIR / "fig1_global_sites.pdf", facecolor="white")
    plt.close(fig)
    print(f"Generated A4 Fig. 1 ({len(sites)} sites, central_lon={central_lon}) -> {png_dest}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--central-lon", type=float, default=0.0)
    parser.add_argument("--out-png", type=Path, default=None)
    parser.add_argument("--out-pdf", type=Path, default=None)
    args = parser.parse_args()
    build_figure(central_lon=args.central_lon, out_png=args.out_png, out_pdf=args.out_pdf)


if __name__ == "__main__":
    main()
