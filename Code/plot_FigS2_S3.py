"""Draw Fig. S2 (PAH composition by station) and Fig. S3 (alpha diversity vs environment).

Reads data/ and results/si_alpha_correlations.csv (written by SI_analyses.R).
Usage: python Code/plot_FigS2_S3.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Patch, Rectangle

ROOT = Path(__file__).resolve().parents[1]
ENV_FILE = ROOT / "data" / "ENdata_MicroEU_ECS_fmp20261229.csv"
ALPHA_FILE = ROOT / "results" / "si_alpha_correlations.csv"
OUT = ROOT / "figures"
plt.rcParams.update({"font.family": "Arial", "hatch.linewidth": 1.0})

# label: (column, number of rings, colour), in stacking order
PAHS = {
    "NAP": ("Nap", 2, "#f3c677"), "ACY": ("Acenaphthylene", 3, "#dda15e"),
    "ACE": ("Ace", 3, "#f6bdc0"), "FLU": ("Flu", 3, "#ee8a8a"),
    "PHE": ("Phe", 3, "#d45d79"), "ANT": ("Ant", 3, "#a83f5f"),
    "FLA": ("Fl", 4, "#d9c36a"), "PYR": ("Py", 4, "#a9b86e"),
    "BaA": ("BaA", 4, "#6e9f71"), "CHR": ("Chr", 4, "#3e7c59"),
    "BbF": ("BbF", 5, "#9ac6c5"), "BkF": ("BkF", 5, "#66a5ad"),
    "BaP": ("BaP", 5, "#3f7c85"), "DahA": ("DahA", 5, "#9a6d9a"),
    "IcdP": ("IcdP", 6, "#73628a"), "BghiP": ("BghiP", 6, "#514663"),
}
HATCH = {2: "//", 3: "...", 4: "xx", 5: "--", 6: "oo"}


def fig_s2():
    en = pd.read_csv(ENV_FILE, encoding="utf-8-sig")
    values = en[[c for c, _, _ in PAHS.values()]]
    assert len(en) == 29 and len(PAHS) == 16
    assert np.allclose(values.sum(axis=1), en["sum_PAH"])
    pct = values.div(values.sum(axis=1), axis=0) * 100

    fig = plt.figure(figsize=(13.2, 6.0))
    ax = fig.add_axes([0.0648, 0.2203, 0.7353, 0.6797])
    x, bottom = np.arange(len(en)), np.zeros(len(en))
    for column, ring, colour in PAHS.values():
        ax.bar(x, pct[column], 0.78, bottom=bottom, color=colour, edgecolor="white",
               linewidth=0.4, hatch=HATCH[ring], zorder=3)
        bottom += pct[column].to_numpy()
    ax.set(xlim=(-0.7, len(en) - 0.3), ylim=(0, 100))
    ax.set_xlabel("Sampling station", fontsize=8)
    ax.set_ylabel("Percent (%)", fontsize=8)
    ax.set_xticks(x, en["Site"], rotation=55, ha="right", rotation_mode="anchor", fontsize=8)
    ax.tick_params(axis="y", labelsize=8)
    ax.grid(axis="y", color="#d9d9d9", linewidth=0.7, zorder=0)
    ax.set_axisbelow(True)
    compounds = [Patch(facecolor=c, edgecolor="white", hatch=HATCH[r], linewidth=0, label=n)
                 for n, (_, r, c) in PAHS.items()]
    rings = [Patch(facecolor="white", edgecolor="#555555", hatch=h, linewidth=0.7,
                   label=f"{r} rings") for r, h in HATCH.items()]
    kw = dict(frameon=False, fontsize=7, title_fontsize=8, loc="upper left", borderaxespad=0)
    ax.add_artist(ax.legend(handles=compounds, title="PAH compound",
                            bbox_to_anchor=(1.015, 1.0), **kw))
    ax.legend(handles=rings, title="Ring class", bbox_to_anchor=(1.015, 0.23), **kw)
    fig.savefig(OUT / "FigS2.png", dpi=600)


ENV = {"HMW": "HMW PAH", "sum_PAH": "Total PAH", "Depth": "Depth", "Sal": "Salinity",
       "Tem": "Temperature", "TOC_pct": "TOC", "TON_pct": "TON", "clay_pct": "Clay",
       "silt_pct": "Silt"}
INDEX = {"Richness": "Observed richness", "Chao1": "Chao1", "Shannon": "Shannon",
         "Simpson": "Simpson"}


def star(p):
    return "***" if p <= 0.001 else "**" if p <= 0.01 else "*" if p <= 0.05 else ""


def fig_s3():
    tab = pd.read_csv(ALPHA_FILE)
    rho = tab.pivot(index="variable", columns="index", values="rho").loc[list(ENV), list(INDEX)]
    p = tab.pivot(index="variable", columns="index", values="p").loc[list(ENV), list(INDEX)]
    assert not rho.isna().any().any()
    cmap = LinearSegmentedColormap.from_list(
        "rb", ["#2166AC", "#67A9CF", "#F7F7F7", "#F4A582", "#B2182B"])

    fig, ax = plt.subplots(figsize=(4.86, 4.35))
    im = ax.imshow(rho, cmap=cmap, vmin=-0.5, vmax=0.5, aspect="auto")
    for i in range(len(ENV)):
        for j in range(len(INDEX)):
            v, s = rho.iat[i, j], star(p.iat[i, j])
            ax.text(j, i, f"{v:.2f}{s}", ha="center", va="center", fontsize=7.5,
                    fontweight="bold" if s else "normal",
                    color="white" if abs(v) >= 0.29 else "#1A1A1A")
    for i in range(2):                                      # frame the two PAH rows
        ax.add_patch(Rectangle((-0.5, i - 0.5), len(INDEX), 1, fill=False, ec="black", lw=1))
    ax.set_xticks(range(len(INDEX)), INDEX.values(), rotation=30, ha="right", fontsize=8)
    ax.set_yticks(range(len(ENV)), ENV.values(), fontsize=8)
    ax.set_title("Alpha diversity", loc="left", fontsize=10, fontweight="bold")
    cb = fig.colorbar(im, ax=ax, fraction=0.035, pad=0.018)
    cb.set_label("Spearman rho", fontsize=8)
    cb.ax.tick_params(labelsize=7, length=2)
    fig.tight_layout()
    fig.savefig(OUT / "FigS3.png", dpi=300)


fig_s2()
fig_s3()
