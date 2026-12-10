"""Manuscript figures (no in-figure titles; legends carry the text).
Fig 1: forest plot, 20 outcomes x 2 genes x cohorts (from figures.py, title removed).
Fig 2: GIPR region, UK Biobank BMI and cholelithiasis, LD r2 with rs1800437 from 673 non-Finnish European genomes, SuSiE 95% credible sets.
Fig 3: FAERS ROR vs genetic GLP1R OR (from figure3_triangulation.py, title removed, labels de-overlapped)."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
RES = "/home/claude/incretin_mr/results_confirmatory"; OUT = "/home/claude/manuscript/figures"
INK, MUTED, GRID = "#1f1f1e", "#6b6a63", "#e6e5e0"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "pdf.fonttype": 42,
                     "xtick.color": MUTED, "ytick.color": INK, "axes.spines.top": False, "axes.spines.right": False})
# ---------- Fig 1 ----------
COH = {"fg13": ("FinnGen R13 (discovery)", "#2a78d6", "o"), "ukb": ("UK Biobank", "#eb6834", "s"), "mvp": ("MVP European", "#1baf7a", "^")}
a = pd.read_csv(f"{RES}/A_replication.csv"); a = a[~a.is_control]
order = ["Eye", "Pancreas", "GI", "Aspiration", "Psychiatric", "Musculoskeletal", "Hair", "Kidney", "Thyroid"]
a["dom_i"] = a.domain.map(lambda x: next((i for i, d in enumerate(order) if d.lower() in str(x).lower()), 99))
lab = {"Optic nerve disorder NEC (H47.0; NAION proxy)": "NAION proxy (H47.0)", "Aspiration pneumonitis (solids/liquids)": "Aspiration pneumonitis",
       "Optic nerve and visual pathway disorders": "Optic nerve disorders", "Suicide or intentional self-harm": "Suicide / self-harm",
       "Ileus and intestinal obstruction": "Ileus / obstruction"}
fig, axes = plt.subplots(1, 2, figsize=(7.0, 7.0), sharey=True)
for ax, gene in zip(axes, ["GLP1R", "GIPR"]):
    d = a[a.gene == gene].sort_values(["dom_i", "outcome"]).reset_index(drop=True); ys = np.arange(len(d))[::-1] * 1.0
    for y in ys[::2]: ax.axhspan(y - 0.5, y + 0.5, color="#f6f5f2", zorder=0, lw=0)
    lo, hi = (0.5, 2.0) if gene == "GLP1R" else (0.8, 1.25)
    for j, (c, (nm, colr, mk)) in enumerate(COH.items()):
        off = (j - 1) * 0.22; o, l, u = d[f"or_{c}"], d[f"lci_{c}"], d[f"uci_{c}"]; ok = o.notna()
        ax.errorbar(o[ok], ys[ok] + off, xerr=[o[ok] - l[ok].clip(lower=lo), u[ok].clip(upper=hi) - o[ok]], fmt=mk, ms=3.4, color=colr, elinewidth=0.9,
                    capsize=0, mec="white", mew=0.5, label=nm, zorder=3)
        for y, ll, uu in zip(ys, l, u):
            if pd.notna(uu) and uu > hi: ax.annotate("", xy=(hi, y + off), xytext=(hi * 0.97, y + off), arrowprops=dict(arrowstyle="->", color=colr, lw=0.8))
            if pd.notna(ll) and ll < lo: ax.annotate("", xy=(lo, y + off), xytext=(lo * 1.03, y + off), arrowprops=dict(arrowstyle="->", color=colr, lw=0.8))
    ax.scatter(d.or_all, ys - 0.38, marker="D", s=15, color=INK, zorder=4, label="Combined (fixed effect)")
    ax.axvline(1, color=MUTED, lw=0.8, zorder=1); ax.set_xscale("log"); ax.set_xlim(lo, hi)
    ticks = [0.5, 0.7, 1, 1.4, 2] if gene == "GLP1R" else [0.8, 0.9, 1, 1.1, 1.25]
    ax.set_xticks(ticks); ax.set_xticklabels([str(t) for t in ticks]); ax.minorticks_off(); ax.grid(axis="x", color=GRID, lw=0.6, zorder=0)
    ax.set_title(("A  GLP1R Ala316Thr (rs10305492)" if gene == "GLP1R" else "B  GIPR Glu354Gln (rs1800437)"), fontsize=8.5, color=INK, loc="left", fontweight="bold")
    if gene == "GLP1R": ax.set_yticks(ys); ax.set_yticklabels([lab.get(x, x) for x in d.outcome])
    for _, r in d[(d.q_fg13 < 0.05) & d.replicates_ukb].iterrows():
        ax.text(hi * 0.995, ys[r.name] + 0.42, "replicated, q < 0.05", va="center", ha="right", fontsize=6.3, color=INK)
h, l = axes[0].get_legend_handles_labels()
fig.legend(h, l, loc="lower center", ncol=4, frameon=False, fontsize=7.2, bbox_to_anchor=(0.55, 0.0))
fig.supxlabel("Odds ratio per drug-like allele (95% CI), log scale", fontsize=8, y=0.04, color=INK)
fig.tight_layout(rect=(0, 0.055, 1, 1))
for ext in ["pdf", "png"]: fig.savefig(f"{OUT}/Fig2_forest.{ext}", dpi=300)
# ---------- Fig 2 ----------
v = pd.read_csv("/root/mrdata/ldref/gipr_ukb_variants.tsv", sep="\t"); R = np.load("/root/mrdata/ldref/gipr_1kg_eur_ld.npy")
it = int(np.where(v.POS.values == 45678134)[0][0]); r2map = dict(zip(v.POS, R[it] ** 2))
mem = pd.read_csv(f"{RES}/R_D_susie1kg_cs_members.csv")
def reg(code):
    d = pd.read_csv(f"/root/mrdata/meta/regions/{code}.tsv.gz", sep="\t", dtype={"#CHR": str}).rename(columns={"#CHR": "CHR"})
    return d[(d.CHR == "19") & d.POS.between(45430000, 45930000)].drop_duplicates(["POS", "REF", "ALT"])
bins = [(0.8, "#104281"), (0.6, "#2a78d6"), (0.4, "#6da7ec"), (0.2, "#b7d3f6"), (0.0, "#d9d8d2")]
colour = lambda x: next(c for t, c in bins if x >= t)
fig, axs = plt.subplots(2, 1, figsize=(7.0, 5.0), sharex=True)
panels = [(reg("BMI"), "UKBB", "BMI", "A  Body mass index (UK Biobank)"), (reg("K11_CHOLELITH"), "ukbb", "Cholelithiasis", "B  Cholelithiasis (UK Biobank)")]
for ax, (d, pre, trait, title) in zip(axs, panels):
    b, s = pd.to_numeric(d[f"{pre}_beta"], errors="coerce"), pd.to_numeric(d[f"{pre}_sebeta"], errors="coerce")
    from scipy.stats import norm
    lp = pd.Series(-(norm.logsf(np.abs(b / s)) + np.log(2)) / np.log(10), index=d.index); ok = lp.notna(); d, lp = d[ok], lp[ok]
    rv = d.POS.map(r2map).fillna(0.0).values; o = np.argsort(rv)
    ax.scatter(d.POS.values[o] / 1e6, lp.values[o], c=[colour(x) for x in rv[o]], s=8, lw=0.25, edgecolors="white", zorder=2)
    m = mem[mem.trait == trait]
    for k, (cs, g) in enumerate(m.groupby("cs")):
        sel = d.POS.isin(g.POS)
        ax.scatter(d.POS[sel] / 1e6, lp[sel], s=34, facecolors="none", edgecolors="#c2185b" if trait == "Cholelithiasis" else "#eb6834", lw=0.9, zorder=3)
    t = d.POS == 45678134
    ax.scatter(d.POS[t] / 1e6, lp[t], marker="D", s=42, color="#eb6834", edgecolors=INK, lw=0.6, zorder=4)
    ax.annotate("rs1800437 (Glu354Gln)", (45.678134, lp[t].values[0]), xytext=(-8, 3), textcoords="offset points", fontsize=6.8, ha="right", color=INK)
    if trait == "Cholelithiasis":
        lead = d.POS == 45893249
        if lead.any(): ax.annotate("credible set,\nlead rs12976390", (45.893249, lp[lead].values[0]), xytext=(-6, 8), textcoords="offset points", fontsize=6.8, ha="right", color="#c2185b")
    else:
        l2 = d.POS == 45800774
        if l2.any(): ax.annotate("rs34759281", (45.800774, lp[l2].values[0]), xytext=(5, 2), textcoords="offset points", fontsize=6.8, color=INK)
    ax.axhline(-np.log10(5e-8), color=MUTED, lw=0.7, ls="--"); ax.set_ylabel("−log$_{10}$ p"); ax.set_title(title, loc="left", fontsize=8.5, color=INK, fontweight="bold")
    ax.grid(axis="y", color=GRID, lw=0.6, zorder=0)
    ax.axvspan(45.668221, 45.683722, color="#f1efe8", zorder=0)
axs[1].text(45.676, 0.97, "GIPR", ha="center", va="top", fontsize=7, color=MUTED, transform=axs[1].get_xaxis_transform())
axs[1].set_xlabel("Chromosome 19 position (Mb, GRCh38)")
hs = [Line2D([0], [0], marker="o", ls="", color=c, ms=4.5) for _, c in bins] + [Line2D([0], [0], marker="o", ls="", mfc="none", mec="#eb6834", ms=6), Line2D([0], [0], marker="o", ls="", mfc="none", mec="#c2185b", ms=6)]
fig.legend(hs, ["r² ≥ 0.8", "0.6–0.8", "0.4–0.6", "0.2–0.4", "< 0.2", "BMI 95% credible sets", "Gallstone 95% credible set"], loc="upper center", frameon=False,
           fontsize=6.6, ncol=7, bbox_to_anchor=(0.5, 1.0), handletextpad=0.2, columnspacing=0.8)
fig.tight_layout(rect=(0, 0, 1, 0.95))
for ext in ["pdf", "png"]: fig.savefig(f"{OUT}/Fig3_GIPR_region.{ext}", dpi=300)
# ---------- Fig 3 ----------
t = pd.read_csv(f"{RES}/G2_faers_triangulation.csv").dropna(subset=["ROR_class"])
short = {"Optic nerve disorder NEC (H47.0; NAION proxy)": "NAION proxy", "Aspiration pneumonitis (solids/liquids)": "Aspiration",
         "Suicide or intentional self-harm": "Suicide/self-harm", "Ileus and intestinal obstruction": "Ileus", "Medullary thyroid cancer": "Medullary thyroid ca.",
         "Diabetic retinopathy": "Retinopathy", "Functional dyspepsia": "Dyspepsia", "Acute kidney injury": "AKI", "Osteoporotic fracture": "Osteoporotic fracture",
         "Femur fracture": "Femur fracture", "Acute pancreatitis": "Pancreatitis"}
offs = {"Acute kidney injury": (5, -10), "Paralytic ileus": (5, -10), "Cholelithiasis": (-6, -11), "Cholecystitis": (5, 4), "Suicide or intentional self-harm": (-6, -12),
        "Femur fracture": (5, 5), "Osteoporotic fracture": (5, 4), "Panic disorder": (5, 4), "Functional dyspepsia": (5, 8), "Diabetic retinopathy": (5, -10),
        "Acute pancreatitis": (5, 4), "Aspiration pneumonitis (solids/liquids)": (5, -9), "Ileus and intestinal obstruction": (-5, -10), "Thyroid cancer": (5, -3)}
fig, ax = plt.subplots(figsize=(7.0, 4.4))
ax.axvspan(1, 80, color="#fbe7dd", zorder=0, lw=0); ax.text(70, 1.74, "FAERS signal\n(ROR lower 95% CI > 1)", ha="right", va="top", fontsize=7, color=MUTED)
for _, r in t.iterrows():
    col = "#eb6834" if r.signal_class else "#2a78d6"
    ax.errorbar(r.ROR_class, r.GLP1R_primary_OR, xerr=[[r.ROR_class - r.lci_class], [r.uci_class - r.ROR_class]],
                yerr=[[r.GLP1R_primary_OR - max(r.GLP1R_primary_lci, 0.5)], [min(r.GLP1R_primary_uci, 1.8) - r.GLP1R_primary_OR]],
                fmt="o", ms=4.3, color=col, mec="white", mew=0.6, elinewidth=0.8, capsize=0, zorder=3)
    if r.outcome in ("Anxiety disorders", "Depression", "Optic nerve and visual pathway disorders"): continue
    off = offs.get(r.outcome, (5, 3))
    ax.annotate(short.get(r.outcome, r.outcome), (r.ROR_class, r.GLP1R_primary_OR), xytext=off, textcoords="offset points", fontsize=6.4, color=INK, ha="right" if off[0] < 0 else "left")
ax.axhline(1, color=MUTED, lw=0.8); ax.axvline(1, color=MUTED, lw=0.8)
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(0.05, 80); ax.set_ylim(0.5, 1.8)
ax.set_xticks([0.1, 0.3, 1, 3, 10, 30]); ax.set_xticklabels(["0.1", "0.3", "1", "3", "10", "30"])
ax.set_yticks([0.5, 0.7, 1, 1.4, 1.8]); ax.set_yticklabels(["0.5", "0.7", "1", "1.4", "1.8"]); ax.minorticks_off(); ax.grid(color=GRID, lw=0.5, zorder=0)
ax.set_xlabel("FAERS reporting odds ratio, GLP-1RA class vs all other reports (95% CI, log scale)")
ax.set_ylabel("Genetic GLP1R OR per drug-like allele\n(combined, 95% CI, log scale)")
ax.text(0.056, 0.52, "Unlabelled points near ROR 0.8: anxiety, depression, optic nerve disorders", fontsize=6, color=MUTED)
fig.tight_layout()
for ext in ["pdf", "png"]: fig.savefig(f"{OUT}/Fig4_triangulation.{ext}", dpi=300)
print("ok")
