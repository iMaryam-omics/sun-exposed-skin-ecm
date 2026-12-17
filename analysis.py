"""Sun-exposed vs sun-protected skin in GTEx v8: a paired-donor pilot.

Run:  python analysis.py --data data/
Expects in data/:
  gtex_skin_sun_exposed_lower_leg.gct.gz
  gtex_skin_not_sun_exposed_suprapubic.gct.gz
  GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

# Genes named in the project area: dermal ECM, basement membrane, barrier
PANEL = {
    "Dermal ECM": ["COL1A1", "COL1A2", "COL3A1", "ELN", "FBN1", "FBLN5", "LOX"],
    "ECM remodelling": ["MMP1", "MMP3", "MMP9", "MMP12", "TIMP1"],
    "Basement membrane": ["COL4A1", "COL4A2", "COL7A1", "COL17A1", "LAMB3"],
    "Barrier": ["FLG", "FLG2", "LOR", "IVL", "CLDN1", "KRT1", "KRT10"],
}
AGE_MID = {"20-29": 25, "30-39": 35, "40-49": 45, "50-59": 55, "60-69": 65, "70-79": 75}


def load_gct(path):
    df = pd.read_csv(path, sep="\t", skiprows=2, index_col=0)
    sym = df.pop("Description")
    df = df.set_index("Name").astype(np.float32)
    donors = ["-".join(c.split("-")[:2]) for c in df.columns]
    df.columns = donors
    df = df.loc[:, ~df.columns.duplicated()]
    return df, sym.set_axis(df.index)


def main(data, out):
    out = Path(out)
    (out / "results").mkdir(parents=True, exist_ok=True)

    sun, sym = load_gct(Path(data) / "gtex_skin_sun_exposed_lower_leg.gct.gz")
    pro, _ = load_gct(Path(data) / "gtex_skin_not_sun_exposed_suprapubic.gct.gz")
    pheno = pd.read_csv(Path(data) / "GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt",
                        sep="\t", index_col="SUBJID")

    print(f"Samples: sun-exposed {sun.shape[1]}, protected {pro.shape[1]}")
    donors = sorted(set(sun.columns) & set(pro.columns))
    sun, pro = sun[donors], pro[donors]
    print(f"Matched donors: {len(donors)}")

    # expressed genes: median TPM >= 1 in at least one site
    keep = (sun.median(axis=1) >= 1) | (pro.median(axis=1) >= 1)
    ls, lp = np.log2(sun[keep] + 1), np.log2(pro[keep] + 1)
    d = (ls - lp)  # per-donor log2 fold change, sun-exposed minus protected
    print(f"Expressed genes: {keep.sum()}")

    # genome-wide paired test
    t, p = stats.ttest_1samp(d.values, 0, axis=1)
    gw = pd.DataFrame({
        "symbol": sym[keep].values,
        "mean_log2FC": d.mean(axis=1).values,
        "frac_donors_up": (d > 0).mean(axis=1).values,
        "t": t, "p": p,
    }, index=d.index)
    gw["fdr"] = multipletests(gw["p"], method="fdr_bh")[1]
    gw = gw.sort_values("p")
    gw.to_csv(out / "results/genome_wide_paired.csv")

    # age: does the sun-exposure difference grow with age?
    age = pheno.loc[donors, "AGE"].map(AGE_MID).astype(float)
    sex = pheno.loc[donors, "SEX"].map({1: "male", 2: "female"})

    rows = []
    for grp, genes in PANEL.items():
        for g in genes:
            ids = sym[keep][sym[keep] == g].index
            if len(ids) == 0:
                continue
            gid = ids[0]
            x = d.loc[gid]
            w = stats.wilcoxon(x)
            rho, pa = stats.spearmanr(age, x)
            rows.append({"group": grp, "gene": g, "mean_log2FC": x.mean(),
                         "fold_change": 2 ** x.mean(), "frac_donors_up": (x > 0).mean(),
                         "wilcoxon_p": w.pvalue, "age_rho": rho, "age_p": pa})
    panel = pd.DataFrame(rows)
    panel["fdr"] = multipletests(panel["wilcoxon_p"], method="fdr_bh")[1]
    panel["age_fdr"] = multipletests(panel["age_p"], method="fdr_bh")[1]
    panel.to_csv(out / "results/panel_ecm_barrier.csv", index=False)

    # per-donor tables for plotting
    pd.DataFrame({"age_mid": age, "sex": sex}).to_csv(out / "results/donors.csv")
    pgenes = [g for v in PANEL.values() for g in v]
    pid = {g: sym[keep][sym[keep] == g].index[0] for g in pgenes if (sym[keep] == g).any()}
    pd.DataFrame({g: d.loc[i] for g, i in pid.items()}).to_csv(out / "results/panel_log2FC_by_donor.csv")
    pd.DataFrame({g: ls.loc[i] for g, i in pid.items()}).to_csv(out / "results/panel_log2TPM_sun.csv")
    pd.DataFrame({g: lp.loc[i] for g, i in pid.items()}).to_csv(out / "results/panel_log2TPM_protected.csv")

    # summary numbers
    sig = gw[gw.fdr < 0.05]
    summ = {
        "matched_donors": len(donors),
        "expressed_genes": int(keep.sum()),
        "genes_fdr05": len(sig),
        "genes_fdr05_absFC_gt1": int(((gw.fdr < 0.05) & (gw.mean_log2FC.abs() > 1)).sum()),
        "age_counts": age.value_counts().sort_index().to_dict(),
        "sex_counts": sex.value_counts().to_dict(),
    }
    pd.Series(summ).to_json(out / "results/summary.json", indent=2)
    print(summ)
    print(panel.round(4).to_string())


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default="data")
    ap.add_argument("--out", default=".")
    a = ap.parse_args()
    main(a.data, a.out)
