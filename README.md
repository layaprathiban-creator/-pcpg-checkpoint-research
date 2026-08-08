# PCPG Checkpoint Gene Screen

Does expression of immune checkpoint genes correlate with progression-free survival in pheochromocytoma and paraganglioma (PCPG), a rare adrenal/neuroendocrine cancer?

**Live report:** https://layaprathiban-creator.github.io/-pcpg-checkpoint-research/

## Summary

A systematic screen of 7 immune checkpoint genes (`CD274`/PD-L1, `PDCD1`/PD-1, `TIGIT`, `LAG3`, `VSIR`/VISTA, `CD276`/B7-H3, `HHLA2`) against progression-free survival in TCGA-PCPG (N=178). No gene survives Benjamini-Hochberg correction for multiple testing — an honest null result. A follow-up analysis found that checkpoint gene expression is robustly correlated with tumor hypoxia state (N=178, 12/21 gene-by-hypoxia-score pairs BH-significant), independent of the survival question.

Full methodology, numbers, and discussion are on the report page linked above; `PROJECT_STATUS.md` and `METHODS_REFERENCE.md` in this repo have the complete working notes.

## Repository layout

```
data/       merged expression + clinical data pulled from cBioPortal
scripts/    01-11, run in order — pulls data, runs the analysis, exports the report
output/     result CSVs and static KM plots (PNG) from the core analysis
docs/       the report website (GitHub Pages serves this folder)
```

## Reproducing this

```
cd scripts
python 02_pull_data.py        # pulls fresh data from the public cBioPortal API
python 03_check_data.py
python 04_survival_analysis.py
python 05_bh_correction.py
python 06_cox_regression.py
python 07_verify_results.py
python 08_composite_score.py
python 09_hypoxia_analysis.py
python 10_export_web_data.py  # writes docs/data.json
python 11_build_site.py       # inlines docs/data.json into docs/index.html
```

Requires Python 3.14, pandas, requests, lifelines, matplotlib, numpy, scipy.

## Data source

TCGA-PCPG, PanCancer Atlas (`pcpg_tcga_pan_can_atlas_2018`), via the public [cBioPortal](https://www.cbioportal.org) REST API. See `METHODS_REFERENCE.md` for full citations.

## License

MIT (see `LICENSE`). Covers the code and this writeup — the underlying TCGA data is not ours to relicense and remains subject to its own terms via cBioPortal/TCGA.
