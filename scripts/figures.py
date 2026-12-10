"""Figure 1: forest plot, 20 safety outcomes x 2 genes, per cohort (FinnGen R13, UK Biobank, MVP EUR) + fixed-effect combined.
Figure 2: GIPR regional plot (FinnGen R12): BMI and cholelithiasis -log10 p, coloured by LD r2 with rs1800437 (FinnGen R12 LD)."""
import os, numpy as np, pandas as pd, pysam, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.stats import norm
os.environ.setdefault("CURL_CA_BUNDLE", "/root/.ccr/ca-bundle.crt")
RES = "/home/claude/incretin_mr/results_confirmatory"; FIG = "/home/claude/incretin_mr/figures"; os.makedirs(FIG, exist_ok=True)
INK, MUTED, GRID = "#1f1f1e", "#6b6a63", "#e6e5e0"
COH = {"fg13": ("FinnGen R13 (discovery)", "#2a78d6", "o"), "ukb": ("UK Biobank", "#eb6834", "s"), "mvp": ("MVP European", "#1baf7a", "^")}
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.edgecolor": MUTED, "axes.labelcolor": INK,
                     "xtick.color": MUTED, "ytick.color": INK, "axes.spines.top": False, "axes.spines.right": False})
a = pd.read_csv(f"{RES}/A_replication.csv"); a = a[~a.is_control]
order = ["Eye", "Pancreas & biliary", "GI motility", "Aspiration", "Psychiatric", "Musculoskeletal", "Hair & skin", "Kidney", "Thyroid"]
a["dom_i"] = a.domain.map(lambda x: next((i for i, d in enumerate(order) if d.split()[0].lower() in str(x).lower()), 99))
lab = {"Optic nerve disorder NEC (H47.0; NAION proxy)": "NAION proxy (H47.0)", "Aspiration pneumonitis (solids/liquids)": "Aspiration pneumonitis",
       "Optic nerve and visual pathway disorders": "Optic nerve disorders", "Suicide or intentional self-harm": "Suicide / self-harm",
       "Ileus and intestinal obstruction": "Ileus / obstruction"}
fig, axes = plt.subplots(1, 2, figsize=(7.2, 7.4), sharey=True)
for ax, gene in zip(axes, ["GLP1R", "GIPR"]):
    d = a[a.gene == gene].sort_values(["dom_i", "outcome"]).reset_index(drop=True)
    ys = np.arange(len(d))[::-1] * 1.0
    for y in ys[::2]: ax.axhspan(y - 0.5, y + 0.5, color="#f6f5f2", zorder=0, lw=0)
    for j, (c, (nm, colr, mk)) in enumerate(COH.items()):
        off = (j - 1) * 0.22
        o, l, u = d[f"or_{c}"], d[f"lci_{c}"], d[f"uci_{c}"]
        ok = o.notna()
        ax.errorbar(o[ok], ys[ok] + off, xerr=[o[ok] - l[ok], u[ok] - o[ok]], fmt=mk, ms=3.6, color=colr, elinewidth=1, capsize=0,
                    mec="white", mew=0.5, label=nm, zorder=3)
    ax.scatter(d.or_all, ys - 0.38, marker="D", s=16, color=INK, zorder=4, label="Combined (fixed effect)")
    ax.axvline(1, color=MUTED, lw=0.8, zorder=1)
    ax.set_xscale("log"); ax.set_xlim(0.5, 2.0) if gene == "GLP1R" else ax.set_xlim(0.8, 1.25)
    ticks = [0.5, 0.7, 1, 1.4, 2] if gene == "GLP1R" else [0.8, 0.9, 1, 1.1, 1.25]
    ax.set_xticks(ticks); ax.set_xticklabels([str(t) for t in ticks]); ax.minorticks_off()
    ax.grid(axis="x", color=GRID, lw=0.6, zorder=0)
    ax.set_title(f"{gene}  ({'Ala316Thr, rs10305492' if gene == 'GLP1R' else 'Glu354Gln, rs1800437'})", fontsize=8.5, color=INK, loc="left")
    if gene == "GLP1R":
        ax.set_yticks(ys); ax.set_yticklabels([lab.get(x, x) for x in d.outcome])
    # clip arrows for CIs beyond axis
    lo, hi = ax.get_xlim()
    for c, (nm, colr, mk) in COH.items():
        j = list(COH).index(c); off = (j - 1) * 0.22
        for y, l, u in zip(ys, d[f"lci_{c}"], d[f"uci_{c}"]):
            if pd.notna(u) and u > hi: ax.annotate("", xy=(hi, y + off), xytext=(hi * 0.97, y + off), arrowprops=dict(arrowstyle="->", color=colr, lw=0.8))
            if pd.notna(l) and l < lo: ax.annotate("", xy=(lo, y + off), xytext=(lo * 1.03, y + off), arrowprops=dict(arrowstyle="->", color=colr, lw=0.8))
    sig = d[(d.q_fg13 < 0.05) & d.replicates_ukb]
    for _, r in sig.iterrows():
        ax.text(hi * 0.995, ys[r.name] + 0.42, "replicated, q < 0.05", va="center", ha="right", fontsize=6.5, color=INK)
h, l = axes[0].get_legend_handles_labels()
fig.legend(h, l, loc="lower center", ncol=4, frameon=False, fontsize=7.5, bbox_to_anchor=(0.55, 0.0))
fig.supxlabel("Odds ratio per drug-like allele (95% CI), log scale", fontsize=8, y=0.045, color=INK)
fig.suptitle("Genetically proxied GLP1R and GIPR activity and 20 incretin safety outcomes", x=0.02, ha="left", fontsize=10, color=INK)
fig.tight_layout(rect=(0, 0.06, 1, 0.97))
for ext in ["png", "pdf"]: fig.savefig(f"{FIG}/Fig1_forest.{ext}", dpi=300)

# ---------- Figure 2: GIPR regional plot ----------
def reg(code):
    d = pd.read_csv(f"/root/mrdata/meta/regions/{code}.tsv.gz", sep="\t", dtype={"#CHR": str}).rename(columns={"#CHR": "CHR"})
    return d[(d.CHR == "19") & d.POS.between(45430000, 45930000)].drop_duplicates(["POS", "REF", "ALT"])
bmi, gal = reg("BMI"), reg("K11_CHOLELITH")
LD = pysam.TabixFile("https://storage.googleapis.com/finngen-public-data-r12/ld_matrix/finngen_r12_chr19_ld.tsv.gz")
r2 = {}
for line in LD.fetch("19", 45678133, 45678134):
    x = line.split("\t")
    if x[2] == "chr19_45678134_G_C": r2[x[3]] = float(x[5])
r2["chr19_45678134_G_C"] = 1.0
bins = [(0.8, "#104281"), (0.6, "#2a78d6"), (0.4, "#6da7ec"), (0.2, "#b7d3f6"), (0.0, "#d9d8d2")]
def colour(v): return next(c for t, c in bins if v >= t)
fig, axs = plt.subplots(2, 1, figsize=(7.2, 5.2), sharex=True)
for ax, (d, col, title) in zip(axs, [(bmi, "FINNGEN", "BMI (FinnGen R12)"), (gal, "fg", "Cholelithiasis (FinnGen R12)")]):
    p = pd.to_numeric(d[f"{col}_pval"], errors="coerce"); keep = p.notna()
    d, p = d[keep], p[keep]
    key = "chr19_" + d.POS.astype(str) + "_" + d.REF + "_" + d.ALT
    rv = key.map(r2).fillna(0.0)
    o = np.argsort(rv.values)
    ax.scatter(d.POS.values[o] / 1e6, -np.log10(p.values[o]), c=[colour(v) for v in rv.values[o]], s=9, lw=0.3, edgecolors="white", zorder=2)
    t = d.POS == 45678134
    ax.scatter(d.POS[t] / 1e6, -np.log10(p[t]), marker="D", s=40, color="#eb6834", edgecolors=INK, lw=0.6, zorder=4)
    ax.annotate("rs1800437\n(GIPR Glu354Gln)", (45.678134, -np.log10(p[t].values[0])), xytext=(-10, 4), textcoords="offset points", fontsize=7, color=INK, ha="right")
    top = p.idxmin()
    if d.POS[top] != 45678134 and rv[top] < 0.8:
        ax.annotate(d.rsid[top] if isinstance(d.rsid[top], str) else "lead", (d.POS[top] / 1e6, -np.log10(p[top])), xytext=(6, -2), textcoords="offset points", fontsize=7, color=INK)
    ax.axhline(-np.log10(5e-8), color=MUTED, lw=0.7, ls="--"); ax.set_ylabel("-log10 p"); ax.set_title(title, loc="left", fontsize=8.5, color=INK)
    ax.grid(axis="y", color=GRID, lw=0.6, zorder=0)
    ax.axvspan(45.668221, 45.683722, color="#f1efe8", zorder=0); ax.text(45.6759, -0.06, "GIPR", ha="center", va="top", fontsize=7, color=MUTED, transform=ax.get_xaxis_transform())
axs[1].set_xlabel("Chromosome 19 position (Mb, GRCh38)")
from matplotlib.lines import Line2D
hs = [Line2D([0], [0], marker="o", ls="", color=c, ms=5) for _, c in bins]
fig.legend(hs, ["r² ≥ 0.8", "0.6–0.8", "0.4–0.6", "0.2–0.4", "< 0.2"], title="LD with rs1800437 (FinnGen)", loc="upper right",
           frameon=False, fontsize=7, title_fontsize=7, ncol=5, bbox_to_anchor=(0.99, 1.0))
fig.suptitle("GIPR region: BMI and gallstone signals", x=0.02, ha="left", fontsize=10, color=INK)
fig.tight_layout(rect=(0, 0, 1, 0.93))
for ext in ["png", "pdf"]: fig.savefig(f"{FIG}/Fig2_GIPR_region.{ext}", dpi=300)
print("saved")
