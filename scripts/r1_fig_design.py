"""Revision 1: Figure 1 (study design), drawn in matplotlib to replace the BioRender figure."""
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
INK, MUTED = "#1f1f1e", "#55544e"
plt.rcParams.update({"font.family": "DejaVu Sans", "pdf.fonttype": 42})
fig, ax = plt.subplots(figsize=(7.2, 3.3)); ax.set_xlim(0, 100); ax.set_ylim(0, 46); ax.axis("off")
boxes = [
 ("Instruments", "#e3edf9", ["GLP1R Ala316Thr", "rs10305492 (A)", "higher GLP1R activity", "", "GIPR Glu354Gln", "rs1800437 (C)", "lower BMI, reduced", "sustained signalling"]),
 ("Discovery", "#e5f2e7", ["FinnGen R13", "up to 500k", "", "20 safety outcomes", "controls: type 2", "diabetes, obesity,", "sleep apnoea", "FDR across 40 tests"]),
 ("Replication", "#f8e4e4", ["UK Biobank", "MVP European", "MVP African", "MVP Hispanic", "", "combined upper bound", "~1.5 million", "(no overlap)"]),
 ("Secondary", "#eee6f5", ["split-sample cis MR", "BMI mediation", "fine-mapping +", "colocalisation", "conditional analysis", "eQTL and GTEx checks", "", ""]),
 ("FAERS (openFDA)", "#fbf3dc", ["21 million reports", "vs all drugs", "vs DPP-4i, vs SGLT2i", "T2D indication", "NAION over time", "", "R / W / A", "mechanism classes"]),
]
w, gap, x = 17.2, 3.0, 1.0
for i, (title, col, lines) in enumerate(boxes):
    ax.add_patch(FancyBboxPatch((x, 2), w, 40, boxstyle="round,pad=0.4,rounding_size=1.5", fc=col, ec="#8a8980", lw=0.8))
    ax.text(x + w / 2, 38.6, title, ha="center", va="center", fontsize=8.6, fontweight="bold", color=INK)
    for j, l in enumerate(lines):
        ax.text(x + w / 2, 33.2 - j * 3.9, l, ha="center", va="center", fontsize=6.9, color=INK if l and not l.startswith("(") else MUTED)
    if i < len(boxes) - 1:
        ax.annotate("", xy=(x + w + gap - 0.3, 22), xytext=(x + w + 0.5, 22), arrowprops=dict(arrowstyle="-|>", color=INK, lw=0.9))
    x += w + gap
ax.text(50, -0.5, "Exploratory comparison: genetic association per allele versus FAERS reporting odds ratio", ha="center", va="center", fontsize=7.2, color=MUTED, style="italic")
fig.tight_layout(pad=0.3)
for ext in ["pdf", "png"]: fig.savefig(f"manuscript/figures/Fig0_design.{ext}", dpi=300)
fig.savefig("manuscript/submission_r1/Figure1_study_design.tif", dpi=300, pil_kwargs={"compression": "tiff_lzw"})
