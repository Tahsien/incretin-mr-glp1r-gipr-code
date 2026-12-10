"""Minimum detectable odds ratio (80% power, two-sided alpha 0.05) for each gene x outcome, from the observed SE:
MDOR = exp((1.96 + 0.8416) x SE), reported in the harmful direction (and its protective mirror 1/MDOR).
For discovery (FinnGen R13) and the combined three-cohort meta-analysis."""
import numpy as np, pandas as pd
a = pd.read_csv("/home/claude/incretin_mr/results_confirmatory/A_replication.csv")
k = 1.959964 + 0.841621
out = a[["gene", "code", "outcome", "is_control", "or_all", "lci_all", "uci_all"]].copy()
out["MDOR_discovery"] = np.exp(k * a.se_fg13); out["MDOR_combined"] = np.exp(k * a.se_all)
out["MDOR_ukb"] = np.exp(k * a.se_ukb)
out.to_csv("/home/claude/incretin_mr/results_confirmatory/MDOR.csv", index=False)
pd.set_option("display.width", 200)
print(out[~out.is_control].sort_values(["gene", "MDOR_combined"])[["gene", "outcome", "or_all", "MDOR_discovery", "MDOR_combined"]].round(3).to_string(index=False))
