"""Figures and the age analysis of the dermal ECM score. Run after analysis.py."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats
import statsmodels.formula.api as smf

from analysis import PANEL

R = Path("results"); F = Path("figures"); F.mkdir(exist_ok=True)
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                     "font.family": "DejaVu Sans"})
GROUP_COL = {"Dermal ECM": "#2a9d8f", "ECM remodelling": "#e76f51",
             "Basement membrane": "#8e7dbe", "Barrier": "#457b9d"}

panel = pd.read_csv(R / "panel_ecm_barrier.csv")
fc = pd.read_csv(R / "panel_log2FC_by_donor.csv", index_col=0)
don = pd.read_csv(R / "donors.csv", index_col=0)
gw = pd.read_csv(R / "genome_wide_paired.csv", index_col=0)

# ---- dermal ECM score: per-donor mean log2FC of the dermal ECM genes
ecm_genes = [g for g in PANEL["Dermal ECM"] if g in fc.columns]
bar_genes = [g for g in ["FLG", "FLG2", "LOR", "KRT10"] if g in fc.columns]
score = fc[ecm_genes].mean(axis=1)
df = don.assign(ecm=score, barrier=fc[bar_genes].mean(axis=1))
rho, p = stats.spearmanr(df.age_mid, df.ecm)
m = smf.ols("ecm ~ age_mid + C(sex)", data=df).fit()
slope_decade = m.params["age_mid"] * 10
ci = m.conf_int().loc["age_mid"].values * 10
rho_b, p_b = stats.spearmanr(df.age_mid, df.barrier)

# permutation test: shuffle donor ages, keep the score
rng = np.random.default_rng(0)
null = np.array([stats.spearmanr(rng.permutation(df.age_mid.values), df.ecm)[0] for _ in range(5000)])
p_perm = (np.sum(np.abs(null) >= abs(rho)) + 1) / (len(null) + 1)

by_age = df.groupby("age_mid").ecm.agg(["median", "count"])
# which site drives the trend?
ls_ = pd.read_csv(R / "panel_log2TPM_sun.csv", index_col=0)[ecm_genes].mean(axis=1)
lp_ = pd.read_csv(R / "panel_log2TPM_protected.csv", index_col=0)[ecm_genes].mean(axis=1)
rho_s, p_s = stats.spearmanr(df.age_mid, ls_)
rho_p, p_p = stats.spearmanr(df.age_mid, lp_)
age_stats = {"ecm_genes": ecm_genes, "spearman_rho": rho, "spearman_p": p, "perm_p": p_perm,
             "ols_slope_per_decade_log2": slope_decade, "ols_ci_per_decade": list(ci),
             "ols_p": m.pvalues["age_mid"],
             "fold_gap_age_20s": float(2 ** by_age.loc[25, "median"]),
             "fold_gap_age_60s": float(2 ** by_age.loc[65, "median"]),
             "median_by_age": by_age["median"].round(3).to_dict(),
             "n_by_age": by_age["count"].to_dict(),
             "barrier_rho": rho_b, "barrier_p": p_b,
             "sun_site_level_vs_age_rho": rho_s, "sun_site_level_vs_age_p": p_s,
             "protected_site_level_vs_age_rho": rho_p, "protected_site_level_vs_age_p": p_p}
json.dump(age_stats, open(R / "ecm_age_stats.json", "w"), indent=2, default=float)
print(json.dumps(age_stats, indent=2, default=float))

# ---- main figure
fig = plt.figure(figsize=(14, 4.6))
gs = fig.add_gridspec(1, 3, width_ratios=[1.35, 1, 1.1], wspace=0.32)

# A: panel effects
ax = fig.add_subplot(gs[0])
pp = panel.iloc[::-1].reset_index(drop=True)
for i, r in pp.iterrows():
    x = fc[r.gene]
    se = x.std() / np.sqrt(len(x))
    ax.errorbar(r.mean_log2FC, i, xerr=1.96 * se, fmt="o", color=GROUP_COL[r.group], ms=5, capsize=0)
ax.axvline(0, color="grey", lw=0.8)
ax.set_yticks(range(len(pp))); ax.set_yticklabels(pp.gene, fontsize=8.5)
ax.set_xlabel("log2 fold change, sun-exposed vs protected\n(same donor, mean ± 95% CI)")
ax.set_title("A  ECM and barrier genes (470 donors)", loc="left", fontweight="bold")
for g, c in GROUP_COL.items():
    ax.plot([], [], "o", color=c, label=g)
ax.legend(frameon=False, fontsize=8, loc="lower right")

# B: ECM score vs age
ax = fig.add_subplot(gs[1])
ages = sorted(df.age_mid.unique())
data = [df.loc[df.age_mid == a, "ecm"] for a in ages]
bp = ax.boxplot(data, positions=range(len(ages)), widths=0.6, patch_artist=True, showfliers=False,
                medianprops=dict(color="#1d6f66", lw=2))
for b in bp["boxes"]:
    b.set_facecolor("#2a9d8f"); b.set_alpha(0.35)
for i, d in enumerate(data):
    ax.scatter(np.full(len(d), i) + rng.uniform(-0.18, 0.18, len(d)), d, s=5, color="#2a9d8f", alpha=0.45)
ax.axhline(0, color="grey", lw=0.8)
ax.set_xticks(range(len(ages)))
ax.set_xticklabels([f"{int(a-5)}s\n{len(d)}" for a, d in zip(ages, data)], fontsize=8)
ax.set_xlabel("age bracket / donors", fontsize=8.5)
ax.set_ylabel("Dermal ECM score\n(mean log2FC, sun-exposed vs protected)")
ax.set_title("B  The gap widens with age", loc="left", fontweight="bold")
ax.text(0.02, 0.97, f"Spearman ρ = {rho:.2f}, p = {p:.1e}", transform=ax.transAxes, va="top", fontsize=8.5)

# C: volcano
ax = fig.add_subplot(gs[2])
y = gw.t
sig = (gw.fdr < 0.05) & (gw.mean_log2FC.abs() > 1)
ax.text(0.02, 0.97, f"{sig.sum()} genes: FDR < 0.05 and |log2FC| > 1", transform=ax.transAxes, va="top", fontsize=8.5)
ax.scatter(gw.mean_log2FC[~sig], y[~sig], s=3, color="#c9ccd1", rasterized=True)
ax.scatter(gw.mean_log2FC[sig], y[sig], s=6, color="#264653", rasterized=True)
lab = ["MMP3", "SPRR2G", "PRG4", "FLG", "ELN", "FOSB", "MAB21L1", "AWAT2"]
for g in lab:
    r = gw[gw.symbol == g]
    if len(r):
        ax.annotate(g, (r.mean_log2FC.iloc[0], y.loc[r.index[0]]), fontsize=7.5,
                    xytext=(3, 2), textcoords="offset points")
ax.set_xlabel("mean log2 fold change (sun-exposed vs protected)")
ax.set_ylabel("paired t statistic")
ax.axhline(0, color="grey", lw=0.8)
ax.set_title(f"C  Genome-wide, {len(gw):,} expressed genes", loc="left", fontweight="bold")

fig.savefig(F / "main_figure.png", dpi=180, bbox_inches="tight")

# per-gene paired plots for the dermal ECM genes
ls = pd.read_csv(R / "panel_log2TPM_sun.csv", index_col=0)
lp = pd.read_csv(R / "panel_log2TPM_protected.csv", index_col=0)
fig, axes = plt.subplots(1, len(ecm_genes), figsize=(2.0 * len(ecm_genes), 3.2), sharey=False)
for ax, g in zip(axes, ecm_genes):
    for a, b in zip(lp[g], ls[g]):
        ax.plot([0, 1], [a, b], color="grey", alpha=0.06, lw=0.6)
    ax.boxplot([lp[g], ls[g]], positions=[0, 1], widths=0.45, showfliers=False)
    ax.set_xticks([0, 1]); ax.set_xticklabels(["protected", "sun-\nexposed"], fontsize=8)
    ax.set_title(g, fontsize=10)
axes[0].set_ylabel("log2(TPM + 1)")
fig.tight_layout()
fig.savefig(F / "dermal_ecm_paired.png", dpi=160)
print("figures written")
