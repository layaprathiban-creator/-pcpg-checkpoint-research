# Methods & Materials Reference — PCPG Checkpoint Gene Analysis

Compiled for use in the paper's Methods/Materials section. Source: this project's own pipeline (scripts 01–07 in `/scripts`).

## Software environment
- Python 3.14.6
- pandas 2.3.3
- requests 2.34.2
- lifelines 0.30.3
- matplotlib 3.11.1
- Data pulled via the cBioPortal public REST API (https://www.cbioportal.org/api)

## Data source
- Study: TCGA Pheochromocytoma and Paraganglioma, PanCancer Atlas (`pcpg_tcga_pan_can_atlas_2018`)
- Accessed via cBioPortal for Cancer Genomics (cbioportal.org)
- Molecular profile used for expression: `pcpg_tcga_pan_can_atlas_2018_rna_seq_v2_mrna` (mRNA Expression, RSEM, batch-normalized from Illumina HiSeq RNA-Seq V2)
- **Data download date: 2026-07-23**
- Cite: Fishbein et al., *Cancer Cell*, 2017 (original TCGA-PCPG study); Cerami et al., *Cancer Discovery*, 2012 and Gao et al., *Science Signaling*, 2013 (cBioPortal)

## Gene panel
| Gene symbol | Protein / common name | Entrez Gene ID |
|---|---|---|
| CD274 | PD-L1 (established baseline) | 29126 |
| PDCD1 | PD-1 | 5133 |
| TIGIT | TIGIT | 201633 |
| LAG3 | LAG-3 | 3902 |
| VSIR | VISTA | 64115 |
| CD276 | B7-H3 | 80381 |
| HHLA2 | HHLA2 | 11148 |

## Sample count
- Total patients/samples pulled: **178**
- Excluded: **0** (no missing data in any field used; no filtering applied)
- Final analysis N: **178**
- Outcome measure: Progression-Free Survival (PFS), not Overall Survival (OS had only 5 events across 178 patients and was judged unusable)
  - Progression events: **20** (1:PROGRESSION)
  - Censored: **158** (0:CENSORED)

## Statistical method
- Patients split into "High" / "Low" expression groups per gene at the median (89 vs. 89 per gene)
- Kaplan–Meier estimator fit per group; log-rank test for between-group comparison
- Benjamini-Hochberg procedure applied across all 7 genes to control false discovery rate (FDR = 0.05)

## Statistical outputs (raw log-rank results)
| gene | median_expression | n_high | events_high | n_low | events_low | p_value |
|---|---|---|---|---|---|---|
| PDCD1 | 5.687 | 89 | 14 | 89 | 6 | 0.0448 |
| CD276 | 1854.970 | 89 | 14 | 89 | 6 | 0.0539 |
| TIGIT | 3.979 | 89 | 12 | 89 | 8 | 0.1413 |
| CD274 | 33.434 | 89 | 7 | 89 | 13 | 0.3221 |
| LAG3 | 29.576 | 89 | 11 | 89 | 9 | 0.3793 |
| VSIR | 512.027 | 89 | 10 | 89 | 10 | 0.7796 |
| HHLA2 | 1.597 | 89 | 9 | 89 | 11 | 0.8889 |

## Statistical outputs (after Benjamini-Hochberg correction, FDR = 0.05)
| gene | p_value | rank | bh_critical_value | bh_adjusted_p (q-value) | significant_after_correction |
|---|---|---|---|---|---|
| PDCD1 | 0.0448 | 1 | 0.00714 | 0.1887 | False |
| CD276 | 0.0539 | 2 | 0.01429 | 0.1887 | False |
| TIGIT | 0.1413 | 3 | 0.02143 | 0.3297 | False |
| CD274 | 0.3221 | 4 | 0.02857 | 0.5310 | False |
| LAG3 | 0.3793 | 5 | 0.03571 | 0.5310 | False |
| VSIR | 0.7796 | 6 | 0.04286 | 0.8889 | False |
| HHLA2 | 0.8889 | 7 | 0.05000 | 0.8889 | False |

Raw CSVs: `output/survival_results_summary.csv`, `output/survival_results_BH_corrected.csv`

## Sensitivity analysis: Cox regression on continuous expression
Median-split log-rank testing discards information (it only knows "high half" vs. "low half"). As a sensitivity check, we also ran univariate Cox proportional-hazards regression per gene using continuous, log2-transformed, standardized expression (one gene per model — with only 20 events total, multi-covariate models risk overfitting).

| gene | hazard_ratio | hr_lower_95 | hr_upper_95 | p_value | bh_adjusted_p | significant_after_correction |
|---|---|---|---|---|---|---|
| CD276 | 1.648 | 1.099 | 2.471 | 0.0156 | 0.1092 | False |
| PDCD1 | 1.472 | 0.955 | 2.269 | 0.0798 | 0.1790 | False |
| CD274 | 0.658 | 0.407 | 1.064 | 0.0876 | 0.1790 | False |
| HHLA2 | 0.656 | 0.396 | 1.088 | 0.1023 | 0.1790 | False |
| TIGIT | 1.183 | 0.757 | 1.849 | 0.4598 | 0.6437 | False |
| LAG3 | 1.113 | 0.716 | 1.730 | 0.6341 | 0.7398 | False |
| VSIR | 0.959 | 0.592 | 1.554 | 0.8654 | 0.8654 | False |

Hazard ratio > 1 = higher expression linked to more progression risk; < 1 = linked to less risk. Raw CSV: `output/cox_regression_results.csv`

Under this method, CD276 is the most consistent candidate (raw p improved from 0.0539 to 0.0156, and its 95% CI excludes 1.0). PDCD1's signal was less stable across methods (log-rank raw p=0.0448, but Cox CI crosses 1.0). CD274 and HHLA2 trend in the *opposite* direction (HR<1) — not statistically confident, but worth noting in discussion. No gene survives BH correction under either method.

## Verification pass
Before drawing conclusions, all of the above was independently checked:
- **Gene identities**: all 7 Entrez IDs and symbol mappings cross-checked directly against NCBI's Gene database (independent of cBioPortal) — all confirmed correct (CD274=PD-L1, PDCD1=PD-1/CD279, TIGIT, LAG3=CD223, VSIR=VISTA, CD276=B7-H3, HHLA2=B7-H7). Note: HHLA2 and VSIR both carry an old shared alias ("B7-H5") in some databases — refer to them by their primary names to avoid ambiguity.
- **Sample counts recomputed from scratch**: N=178, 20 events, 158 censored — matches.
- **Group-labeling sanity check**: for every gene, "High" group mean expression exceeds "Low" group mean (rules out a label-swap bug).
- **Cross-validation of the CD276 result** using a second, independent lifelines function (`multivariate_logrank_test` vs. `logrank_test`): both returned p=0.053876 — identical, confirming no call-specific bug.
- **Cox proportional-hazards assumption check for CD276**: assumption holds ("Proportional hazard assumption looks okay"), so its hazard ratio is validly interpretable.

Verification script: `07_verify_results.py`

## Plots (all saved as PNG, 150 dpi, in `/output`)
- `km_CD274.png` — PD-L1 (baseline)
- `km_PDCD1.png` — PD-1
- `km_TIGIT.png`
- `km_LAG3.png`
- `km_VSIR.png` — VISTA
- `km_CD276.png` — B7-H3
- `km_HHLA2.png`

Each plot shows two Kaplan-Meier curves (High vs. Low expression) with the log-rank p-value in the title.

## Follow-up analysis: composite checkpoint score
Rationale: reduce the multiple-testing burden (1 test instead of 7) and check whether the 7 genes share a common signal too weak to see individually. Two composite scores built from standardized, log2-transformed expression: (1) **PC1** from PCA across all 7 genes (unsupervised — built without reference to survival outcome, so no double-dipping/circularity); (2) a simple **mean z-score** across all 7 genes, as a transparent cross-check. PC1 explained only 34.0% of the shared variance across genes (loadings: PDCD1 -0.516, TIGIT -0.532, LAG3 -0.409, VSIR -0.340, CD276 -0.363, CD274 -0.183, HHLA2 -0.049), indicating the genes don't move together as a strong single program. Each composite tested the same way as individual genes (median-split log-rank + KM plot, Cox regression on the continuous score).

| composite | logrank_p | logrank_bh_q | cox_HR | cox_p | cox_bh_q |
|---|---|---|---|---|---|
| PC1_composite | 0.4353 | 0.4699 | 0.826 (0.619–1.102) | 0.1934 | 0.3868 |
| MeanZ_composite | 0.4699 | 0.4699 | 1.253 (0.547–2.869) | 0.5944 | 0.5944 |

Neither composite showed a survival signal. Plots: `output/km_PC1_composite.png`, `output/km_MeanZ_composite.png`. Raw CSV: `output/composite_score_results.csv`. Script: `08_composite_score.py`.

## Follow-up analysis: hypoxia score correlation and adjustment
Motivation: published work (PMC9691952) found PD-L1/PD-L2 upregulation concentrated in PCPG's pseudohypoxic molecular subtype. We used the three continuous hypoxia signature scores already in the clinical data (BUFFA, RAGNUM, WINTER) as a proxy, since the categorical subtype requires a separate supplementary table not yet pulled.

**Part A — Spearman correlation, gene expression (log2) vs. hypoxia score, N=178 (full cohort, not event-limited), BH-corrected across all 21 gene x hypoxia-score pairs:**

| gene | hypoxia_score | rho | p_value | bh_adjusted_p | significant |
|---|---|---|---|---|---|
| CD274 | BUFFA | -0.348 | <0.0001 | <0.0001 | True |
| CD274 | WINTER | -0.324 | <0.0001 | <0.0001 | True |
| PDCD1 | WINTER | 0.338 | <0.0001 | <0.0001 | True |
| VSIR | WINTER | 0.349 | <0.0001 | <0.0001 | True |
| CD276 | BUFFA | 0.376 | <0.0001 | <0.0001 | True |
| VSIR | BUFFA | 0.392 | <0.0001 | <0.0001 | True |
| CD276 | WINTER | 0.315 | <0.0001 | <0.0001 | True |
| PDCD1 | BUFFA | 0.257 | 0.0005 | 0.0013 | True |
| CD276 | RAGNUM | 0.243 | 0.0011 | 0.0026 | True |
| PDCD1 | RAGNUM | 0.204 | 0.0064 | 0.0134 | True |
| LAG3 | WINTER | 0.200 | 0.0075 | 0.0143 | True |
| TIGIT | WINTER | 0.173 | 0.0209 | 0.0366 | True |
| (remaining 9 pairs) | — | — | >0.05 | >0.05 | False |

Higher BUFFA/WINTER score = more hypoxic tumor. **CD274 (PD-L1) is negatively correlated with hypoxia** (more expressed in less-hypoxic tumors); **CD276, PDCD1, VSIR, and (weaker) LAG3/TIGIT are positively correlated with hypoxia** (more expressed in more-hypoxic tumors). Full table: `output/hypoxia_correlation_results.csv`.

**Part B — Cox regression for the 3 genes with the strongest raw survival signal (CD276, PDCD1, CD274), each re-fit with BUFFA_HYPOXIA_SCORE added as a second covariate (both z-scored). Exploratory: with 20 events, 2 predictors is at the edge of the ~10-events-per-predictor guideline.**

| gene | adjusted_HR | 95% CI | adjusted_p | unadjusted_p (script 06) |
|---|---|---|---|---|
| CD276 | 1.613 | 1.043–2.494 | 0.0315 | 0.0156 |
| PDCD1 | 1.427 | 0.918–2.218 | 0.1146 | 0.0798 |
| CD274 | 0.689 | 0.412–1.152 | 0.1553 | 0.0876 |

CD276's hazard ratio and significance are largely stable after adjusting for hypoxia — its association with progression risk does not appear to be simply a hypoxia proxy. PDCD1 and (more so) CD274 weaken after adjustment, consistent with part of their raw association being attributable to shared variation with hypoxia. Raw CSV: `output/hypoxia_adjusted_cox_results.csv`. Script: `09_hypoxia_analysis.py`.

## Full analysis code
Scripts, in execution order, all in `/scripts`:
1. `01_explore_available_data.py` — lists available molecular profiles and clinical attributes for the study
2. `02_pull_data.py` — pulls and merges expression + clinical data into `data/pcpg_checkpoint_data.csv`
3. `03_check_data.py` — data quality checks (missingness, event counts, expression ranges)
4. `04_survival_analysis.py` — median split, KM fitting, log-rank tests, plot generation
5. `05_bh_correction.py` — Benjamini-Hochberg multiple-testing correction
6. `06_cox_regression.py` — Cox regression sensitivity analysis on continuous expression
7. `07_verify_results.py` — independent verification of gene IDs, sample counts, and statistical results
8. `08_composite_score.py` — follow-up: PC1 and mean-z composite checkpoint scores, tested for survival association
9. `09_hypoxia_analysis.py` — follow-up: correlation of each gene with hypoxia scores, and Cox models adjusted for hypoxia
