# Does sun-exposed skin age differently?

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/iMaryam-omics/sun-exposed-skin-ecm/blob/main/sun_exposed_skin.ipynb)

A small independent pilot on public GTEx data. It compares **sun-exposed** (lower leg) and **sun-protected** (suprapubic) skin from the **same 470 donors** and asks:

1. Do dermal ECM, basement membrane and barrier genes differ between sun-exposed and protected skin?
2. Does the difference grow with age, as you would expect from cumulative UV exposure?

![Main figure](figures/main_figure.png)

## Data

- [GTEx v8](https://gtexportal.org/home/downloads/adult-gtex) bulk RNA-seq, gene TPM:
  - *Skin – Sun Exposed (Lower leg)*: 701 samples
  - *Skin – Not Sun Exposed (Suprapubic)*: 604 samples
- **470 donors gave both tissues** and are matched by donor ID
- Donor age (10-year brackets, 20s to 70s) and sex from the open-access subject phenotypes

## Method

1. Keep genes with median TPM ≥ 1 in at least one site (17,118 genes), then log2(TPM + 1).
2. For each donor: **log2 fold change = sun-exposed − protected**. Every donor is their own control.
3. A gene panel taken from the skin barrier/ECM literature:
   - dermal ECM: COL1A1, COL1A2, COL3A1, ELN, FBN1, FBLN5, LOX
   - ECM remodelling: MMP3, MMP9, TIMP1
   - basement membrane: COL4A1, COL4A2, COL7A1, COL17A1, LAMB3
   - barrier: FLG, FLG2, LOR, IVL, CLDN1, KRT1, KRT10
   
   MMP1 and MMP12 were also in the panel but are below the expression filter in both sites.
4. Tests: paired Wilcoxon test per panel gene and a paired t-test genome-wide, both with Benjamini–Hochberg FDR.
5. **Dermal ECM score** = each donor's mean log2FC over the 7 dermal ECM genes. Its link with age is tested with Spearman correlation, a 5,000-fold age permutation test, and a linear model that adjusts for sex.

## Results

**Sun-exposed skin has higher dermal ECM and barrier gene expression.** All values are paired, from 470 donors, at FDR < 0.05 unless noted.

| Group | Gene | Fold change (sun-exposed / protected) | Donors higher in sun-exposed |
|---|---|---|---|
| Dermal ECM | ELN | 1.47 | 66% |
| | LOX | 1.53 | 69% |
| | FBN1 | 1.34 | 64% |
| | COL3A1 | 1.27 | 61% |
| | COL1A1 | 1.13 | 53% |
| Remodelling | **MMP3** | **4.89** | **90%** |
| Basement membrane | COL4A2 | 1.48 | 70% |
| | COL7A1 | 0.76 | 29% |
| Barrier | FLG | 2.10 | 85% |
| | LOR | 1.71 | 70% |
| | CLDN1 | 0.97 (FDR 0.09, not significant) | 47% |

The full panel is in [`results/panel_ecm_barrier.csv`](results/panel_ecm_barrier.csv).

**The ECM gap widens with age.** In donors in their 20s, the sun-exposed site shows slightly *lower* dermal ECM expression than the protected site (median 0.87×). In donors in their 60s it is **1.62× higher**.

- Spearman ρ = 0.19, p = 5 × 10⁻⁵ (permutation p = 0.0002)
- Adjusted for sex: +0.19 log2 units per decade (95% CI 0.10–0.27)
- The trend comes from the **sun-exposed site rising with age** (ρ = 0.13, p = 0.004). The protected site does not change with age (ρ = −0.06, p = 0.19).
- Barrier genes show no clear age trend (ρ = −0.08, p = 0.09).

Higher elastin and fibrillin expression in chronically sun-exposed skin fits earlier reports on photodamaged skin. The age-dependent widening is what you would expect if the signal builds up with cumulative exposure.

![Dermal ECM genes, paired](figures/dermal_ecm_paired.png)

**Genome-wide**, 66 genes differ by more than 2-fold (FDR < 0.05):
- Higher in the sun-exposed site: cornified-envelope genes (LCE family, SPRR2G, KRT2) and MMP3.
- Higher in the protected site: sebaceous-gland genes (AWAT2, ELOVL3, THRSP). These most likely reflect the anatomy of the suprapubic site, not sun exposure.

The full table is in [`results/genome_wide_paired.csv`](results/genome_wide_paired.csv).

## Limitations

- **Site is confounded with sun exposure.** Lower leg and suprapubic skin also differ in anatomy, mechanics and gland density. That is why the age interaction, not the plain difference, is the main result here.
- Bulk tissue: cell-type composition can drive differences. Cell-type deconvolution is the next step.
- RNA only. mRNA changes in ECM genes do not tell us about protein amounts, cross-linking or fibre structure.
- Cross-sectional data, 10-year age brackets, and post-mortem donors. Only 22 donors are in their 70s, and the donors are mostly male (320 male, 150 female).
- Immediate-early genes (FOS, FOSB, ATF3) differ between sites and probably reflect tissue handling.

## Next steps

- **Proteomics:** test whether the ECM signal holds at the protein level, for example with DIA proteomics on paired biopsies.
- **Histology + ML:** GTEx also provides histology images for these samples. Quantifying dermal fibre and elastosis features with deep-learning segmentation would link structure to the expression signal.
- Cell-type deconvolution, and adjustment for ischemic time and cause of death.

## Reproduce

```bash
pip install -r requirements.txt
python download_data.py      # ~120 MB from the GTEx public bucket
python analysis.py --data data
python figures.py
```

Or open the notebook in Colab with the badge at the top.
