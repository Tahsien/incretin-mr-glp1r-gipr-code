"""Revision 1: Figure 3 (GIPR region) redrawn on the dense, unfiltered +/-500 kb window (3,140 variants; UK Biobank BMI and
cholelithiasis; LD r2 with rs1800437 from 673 non-Finnish European genomes). Shaded spans mark SuSiE 95% credible sets (R6)."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy.stats import norm
INK, MUTED, GRID = "#1f1f1e", "#6b6a63", "#e6e5e0"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "pdf.fonttype": 42,
                     "xtick.color": MUTED, "ytick.color": INK, "axes.spines.top": False, "axes.spines.right": False})
v = pd.read_csv('/root/mrdata/ldref/gipr_dense_variants.tsv', sep='\t'); R = np.load('/root/mrdata/ldref/gipr_dense_ld.npy')
i0 = int(np.where(v.POS == 45678134)[0][0]); r2 = R[i0] ** 2
cs = pd.read_csv('revision1/results/R6_susie_cs_dense.csv'); cs = cs[cs.analysis == 'all variants']
bins = [(0.8, "#104281"), (0.6, "#2a78d6"), (0.4, "#6da7ec"), (0.2, "#b7d3f6"), (0.0, "#d9d8d2")]
colour = lambda x: next(c for t, c in bins if x >= t)
fig, axs = plt.subplots(2, 1, figsize=(7.0, 5.2), sharex=True)
for ax, (tr, b, s, title, cstr, cc) in zip(axs, [('bmi', 'beta_bmi', 'sebeta_bmi', 'A  Body mass index (UK Biobank)', 'BMI', '#eb6834'),
                                              ('gal', 'beta_gal', 'sebeta_gal', 'B  Cholelithiasis (UK Biobank)', 'Cholelithiasis', '#c2185b')]):
    lp = pd.Series(-(norm.logsf(np.abs(v[b] / v[s])) + np.log(2)) / np.log(10)); o = np.argsort(r2)
    for _, c in cs[cs.trait == cstr].iterrows():
        ax.axvspan(c.start_bp / 1e6, c.end_bp / 1e6 + 0.002, color=cc, alpha=0.18, lw=0, zorder=0)
    ax.scatter(v.POS.values[o] / 1e6, lp.values[o], c=[colour(x) for x in r2[o]], s=7, lw=0.2, edgecolors="white", zorder=2)
    ax.scatter([45.678134], [lp[i0]], marker="D", s=40, color="#eb6834", edgecolors=INK, lw=0.6, zorder=4)
    ax.annotate("rs1800437 (Glu354Gln)", (45.678134, lp[i0]), xytext=(-8, -9), textcoords="offset points", fontsize=6.8, ha="right", color=INK)
    j = int(np.where(v.POS == 45893249)[0][0])
    if tr == 'gal': ax.scatter([45.893249], [lp[j]], marker="s", s=30, color="#c2185b", edgecolors=INK, lw=0.5, zorder=4)
    if tr == 'gal': ax.annotate("rs12976390\n(FOXA3/IRF2BP1/MYPOP)", (45.893249, lp[j]), xytext=(6, 2), textcoords="offset points", fontsize=6.6, color="#c2185b")
    ax.axhline(-np.log10(5e-8), color=MUTED, lw=0.7, ls="--"); ax.set_ylabel("−log$_{10}$ p")
    ax.set_title(title, loc="left", fontsize=8.5, color=INK, fontweight="bold"); ax.grid(axis="y", color=GRID, lw=0.6, zorder=0)
axs[0].text(45.669, 0.55, "GIPR", ha="right", va="center", fontsize=7, color=MUTED, style="italic", transform=axs[0].get_xaxis_transform())
axs[1].set_xlabel("Chromosome 19 position (Mb, GRCh38)"); axs[1].set_xlim(45.17, 46.19)
hs = [Line2D([0], [0], marker="o", ls="", color=c, ms=4.5) for _, c in bins] + [Patch(color="#eb6834", alpha=0.3), Patch(color="#c2185b", alpha=0.3)]
fig.legend(hs, ["r² ≥ 0.8", "0.6–0.8", "0.4–0.6", "0.2–0.4", "< 0.2", "BMI 95% credible sets", "Gallstone 95% credible set"], loc="upper center",
           frameon=False, fontsize=6.6, ncol=7, bbox_to_anchor=(0.5, 1.0), handletextpad=0.3, columnspacing=0.8)
fig.tight_layout(rect=(0, 0, 1, 0.95))
for ext in ["pdf", "png"]: fig.savefig(f"manuscript/figures/Fig2_GIPR_region.{ext}", dpi=300)
fig.savefig("manuscript/figures/Fig2_GIPR_region.tiff", dpi=300, pil_kwargs={"compression": "tiff_lzw"})
