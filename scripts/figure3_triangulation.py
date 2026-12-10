"""Figure 3: triangulation. x = FAERS ROR (GLP-1RA class, log), y = genetically proxied GLP1R OR per drug-like allele
(three-cohort combined, log), with 95% CIs. Shaded = FAERS signal (lower CI > 1)."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
RES = "/home/claude/incretin_mr/results_confirmatory"; FIG = "/home/claude/incretin_mr/figures"
INK, MUTED, GRID = "#1f1f1e", "#6b6a63", "#e6e5e0"
t = pd.read_csv(f"{RES}/G2_faers_triangulation.csv").dropna(subset=["ROR_class"])
short = {"Optic nerve disorder NEC (H47.0; NAION proxy)": "NAION proxy", "Optic nerve and visual pathway disorders": "Optic nerve",
         "Aspiration pneumonitis (solids/liquids)": "Aspiration", "Suicide or intentional self-harm": "Suicide/self-harm",
         "Ileus and intestinal obstruction": "Ileus", "Medullary thyroid cancer": "Medullary thyroid ca.", "Diabetic retinopathy": "Retinopathy",
         "Functional dyspepsia": "Dyspepsia", "Acute kidney injury": "AKI", "Osteoporotic fracture": "Osteoporotic fx", "Femur fracture": "Femur fx"}
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": MUTED})
fig, ax = plt.subplots(figsize=(7.2, 4.8))
ax.axvspan(1, 80, color="#fbe7dd", zorder=0, lw=0); ax.text(60, 1.72, "FAERS signal\n(ROR lower CI > 1)", ha="right", va="top", fontsize=7, color=MUTED)
for _, r in t.iterrows():
    col = "#eb6834" if r.signal_class else "#2a78d6"
    ax.errorbar(r.ROR_class, r.GLP1R_primary_OR, xerr=[[r.ROR_class - r.lci_class], [r.uci_class - r.ROR_class]],
                yerr=[[r.GLP1R_primary_OR - r.GLP1R_primary_lci], [min(r.GLP1R_primary_uci, 1.8) - r.GLP1R_primary_OR]],
                fmt="o", ms=4.5, color=col, mec="white", mew=0.6, elinewidth=0.8, capsize=0, zorder=3)
    if r.outcome in ("Anxiety disorders", "Depression", "Optic nerve and visual pathway disorders"): continue
    off = {"Acute kidney injury": (4, -9), "Paralytic ileus": (4, -9), "Cholelithiasis": (-4, 6), "Suicide or intentional self-harm": (-10, 6)}.get(r.outcome, (4, 3))
    ax.annotate(short.get(r.outcome, r.outcome), (r.ROR_class, r.GLP1R_primary_OR), xytext=off, textcoords="offset points", fontsize=6.5, color=INK,
                ha="right" if off[0] < 0 else "left")
ax.axhline(1, color=MUTED, lw=0.8); ax.axvline(1, color=MUTED, lw=0.8)
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(0.05, 80); ax.set_ylim(0.5, 1.8)
ax.set_xticks([0.1, 0.3, 1, 3, 10, 30]); ax.set_xticklabels(["0.1", "0.3", "1", "3", "10", "30"])
ax.set_yticks([0.5, 0.7, 1, 1.4, 1.8]); ax.set_yticklabels(["0.5", "0.7", "1", "1.4", "1.8"]); ax.minorticks_off()
ax.grid(color=GRID, lw=0.5, zorder=0)
ax.set_xlabel("FAERS reporting odds ratio, GLP-1RA class vs all other reports (95% CI, log)")
ax.set_ylabel("Genetic GLP1R OR per drug-like allele\n(FinnGen + UKB + MVP, 95% CI, log)")
ax.set_title("12 FAERS signals, none reproduced by lifelong genetic GLP1R activity", loc="left", fontsize=9.5, color=INK)
ax.text(0.055, 0.52, "Unlabelled near (0.8, 1.0): anxiety, depression, optic nerve disorders", fontsize=6, color=MUTED)
fig.tight_layout()
for ext in ["png", "pdf"]: fig.savefig(f"{FIG}/Fig3_triangulation.{ext}", dpi=300)
print("ok")
