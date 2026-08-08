# PCPG Checkpoint Gene Research — Project Status

Read this file first when resuming in a new Claude Code CLI session in this folder — it has the full narrative. `METHODS_REFERENCE.md` (same folder) has the detailed tables/numbers for the paper itself.

## Background on the researcher
Student pursuing minors in pre-med, business, and data science; interested in a bioinformatics career. No formal biology coursework — first exposure to cancer genomics was a camp starting around early/mid August 2026. Strong at coding (uses Claude Code) and research writing. Comfortable with Python once packages/environment are working.

## The research question
Does expression of immune checkpoint genes correlate with progression-free survival in PCPG (pheochromocytoma/paraganglioma), a rare adrenal/neuroendocrine cancer?

## Why PCPG, and why these genes
Before settling on this, several cancer types and angles were literature-searched (sarcoma subtypes, glioblastoma checkpoint genes, mesothelioma biomarkers, and a racial-disparity angle that was explicitly rejected by the researcher as unwanted subject matter). PCPG was chosen because:
- Checkpoint-gene literature there is limited almost entirely to **PD-L1/CD274** — genuine gap for the other checkpoint genes
- Sarcoma and glioblastoma were oversaturated/fast-moving fields (risk of being "scooped")
- TCGA-PCPG is a clean, well-curated cohort (178 samples, zero missing data in fields used)

**Gene panel** (verified against NCBI Gene database, all correct):
| Symbol | Protein | Entrez ID | Status going in |
|---|---|---|---|
| CD274 | PD-L1 | 29126 | established baseline (already studied in PCPG) |
| PDCD1 | PD-1 | 5133 | undertested — note: marks T-cell infiltration, not quite the same axis as PD-L1 |
| TIGIT | TIGIT | 201633 | undertested |
| LAG3 | LAG-3/CD223 | 3902 | undertested |
| VSIR | VISTA | 64115 | undertested |
| CD276 | B7-H3 | 80381 | undertested |
| HHLA2 | HHLA2/B7-H7 | 11148 | undertested |

**Publication plan (changed 2026-08-08):** researcher decided NOT to submit to a journal. Instead publishing as an open, interactive web report on GitHub Pages — see "Web publication" section below. (Original journal shortlist, no longer pursued: Journal of Emerging Investigators, National High School Journal of Science, International Journal of High School Research, Oxford Journal of Student Scholarship.)

## Data source
TCGA-PCPG, PanCancer Atlas (`pcpg_tcga_pan_can_atlas_2018`), pulled live via the public cBioPortal API on 2026-07-23. 178 patients, 0 excluded. Used **progression-free survival (PFS)**, not overall survival — OS had only 5 deaths across 178 patients (unusable); PFS has 20 events, which is workable though still modest.

## Pipeline built (all in `scripts/`, run in order)
1. `01_explore_available_data.py` — surveys what's available in the study (molecular profiles, clinical attributes)
2. `02_pull_data.py` — pulls + merges expression and clinical data → `data/pcpg_checkpoint_data.csv`
3. `03_check_data.py` — data quality check (missingness, event counts)
4. `04_survival_analysis.py` — median split per gene, Kaplan-Meier curves (saved as PNGs), log-rank tests
5. `05_bh_correction.py` — Benjamini-Hochberg correction across the 7 genes
6. `06_cox_regression.py` — sensitivity analysis: Cox regression on continuous (log2 + standardized) expression, one gene per model
7. `07_verify_results.py` — independent verification pass (see below)

## Key findings, in plain language
- **Log-rank test (median split):** PDCD1 borderline (p=0.0448), CD276 close behind (p=0.0539); no other gene close.
- **After Benjamini-Hochberg correction for testing 7 genes:** nothing survives — best adjusted q-value was 0.19, well above the 0.05 bar. Honest conclusion: no gene reaches statistical significance once multiple testing is accounted for.
- **Cox regression (continuous expression, sensitivity check):** CD276 got *stronger* (p=0.0156, 95% CI 1.099–2.471, excludes 1.0 — fairly confident direction), while PDCD1 got *weaker* (p=0.0798, CI crosses 1.0 — direction uncertain). CD274 (PD-L1) and HHLA2 both trended in the opposite direction (HR<1, protective), not significantly. Nothing survives BH correction under this method either.
- **Bottom line: CD276 (B7-H3) is the most consistent candidate signal across both methods, but does not reach formal statistical significance after correction.** This is a legitimate, reportable, honest finding — not a failure. Framing for the paper: "a systematic screen found no gene surviving correction for multiple comparisons, a limitation of this rare cancer's small event count, but CD276 shows a consistent, uncorrected signal warranting validation in a larger/pooled cohort."

## Verification performed (why we trust these numbers)
- Gene identities cross-checked against NCBI Gene (independent of cBioPortal) — all 7 correct
- Sample counts (178 patients, 20 events, 158 censored) recomputed from scratch, matched
- "High" group mean > "Low" group mean confirmed for every gene (rules out label-swap bugs)
- CD276's log-rank p-value cross-validated with a second, independently-coded lifelines function — identical result (0.053876)
- Cox model's proportional-hazards assumption tested directly for CD276 — holds

Software: Python 3.14.6, pandas 2.3.3, requests 2.34.2, lifelines 0.30.3, matplotlib 3.11.1.

## Current status / what's NOT done yet
- Paper has not been outlined or drafted yet — this is the next step
- The researcher has seen the KM plots for CD276, PDCD1, CD274 (sent as images) but hasn't yet given a read on how convincing the visual separation looks
- Have not yet checked the proportional-hazards assumption for genes other than CD276 (only did it for the top candidate)
- Have not yet explored the hypoxia-score clinical fields (BUFFA/RAGNUM/WINTER_HYPOXIA_SCORE) that are available in the clinical data — these could substitute for the categorical molecular subtypes (pseudohypoxic/kinase-signaling/Wnt-altered/cortical-admixture) that require pulling a separate supplementary table from the original 2017 Fishbein et al. paper, which was never actually completed (attempted once, failed on a wrong URL guess, was not retried)

## Literature check (2026-08-08) — before concluding "no strong patterns"
Researcher asked whether we'd done enough to conclude no gene passed, whether a different pattern-matching algorithm might find something, and what's already published. Findings:

- **Important limitation found, not previously flagged:** Liu et al. 2018 (*Cell*, the official TCGA Pan-Cancer Clinical Data Resource paper) explicitly marks **all four** TCGA-PCPG survival endpoints — OS, DSS, DFI, *and* PFI — as **not recommended for use**, citing short follow-up and small event counts (their Table 2 lists 179 cases, only 21 PFI events — matches our 178/20). Reasoning: "need a longer follow-up... number of events is small." This means the ceiling on this analysis isn't which statistical/ML method we pick — it's that TCGA's own curators consider PCPG follow-up too immature for confident survival conclusions on any endpoint. **This should go in the paper's Limitations section as a citable, authoritative caveat**, not just "small rare-cancer cohort."
- **Algorithm choice is not the bottleneck.** We used Kaplan-Meier + log-rank (median split) plus Cox regression (continuous expression) as a sensitivity check — the standard, complementary toolkit for time-to-event data, not "pattern matching" in the ML sense. With only 20 events, more complex pattern-matching methods (random survival forests, LASSO/elastic-net-penalized multivariate Cox, gradient-boosted survival models) need *more* events per predictor to be trustworthy, not fewer — applying them here would raise overfitting risk and produce a less trustworthy result, not reveal a hidden truth. Not recommended as a fix.
- **Legitimate next steps that don't require new data:**
  1. **Composite checkpoint score** — combine the 7 genes into one score (mean z-score or first principal component) and test once instead of seven times. Cuts multiple-testing burden; could reveal a combined signal even if no single gene clears correction.
  2. **Hypoxia/molecular-subtype stratification** — PMC9691952 (2022) found PD-L1/PD-L2 upregulation concentrated in the *pseudohypoxic* molecular cluster specifically. We already have BUFFA/RAGNUM/WINTER hypoxia scores pulled but unused (see "not done yet" below) — testing checkpoint expression *within* hypoxia strata is a real, literature-motivated pattern we haven't checked, distinct from just re-running stats.
  3. **Cross-cohort pooling** — the Endocrine Reviews review (below) explicitly calls for multi-institutional pooling given rarity; a second cohort would add events, which is what actually buys power here.
- **Published papers directly relevant, with their own stated open questions:**
  - **Xu et al., *Endocrine Reviews* 2024, "Immune Landscape of Pheochromocytoma and Paraganglioma: Current Advances and Perspectives"** (https://academic.oup.com/edrv/article/45/4/521/7611592) — current, comprehensive review. Confirms "most studies have focused exclusively on PD-L1/PD-L2" and that PDCD1, VSIR, CD276, HHLA2 specifically are essentially unaddressed in PCPG literature — **our gene panel's "gap" framing still holds and is current as of 2024**. States checkpoint-expression-to-survival correlations remain "largely unestablished," TMB alone isn't a reliable predictor, and explicitly recommends multi-institutional pooling due to rarity.
  - **Wang et al./PMC9691952, "PD-L1 expression and association with genetic background in pheochromocytoma and paraganglioma"** — ties PD-L1/PD-L2 to the pseudohypoxic molecular subtype; motivates next step #2 above.
  - **Frontiers in Genetics 2022, "Initial characterization of immune microenvironment in PCPG"** (PMC9768187) — immune score (not single checkpoint genes) was an independent predictor of metastasis-free survival; PCPG immune microenvironment described as "immune desert" (low CD4+/CD8+ infiltration), which is itself a plausible mechanistic reason checkpoint expression alone shows weak survival signal — checkpoint molecules may matter less when there's little immune infiltrate to exhaust in the first place.
  - **Liu et al. 2018, *Cell*** (PMC6066282) — the endpoint-reliability caveat above.

**Bottom line for the researcher:** the "no gene survives correction" finding looks solid given the method — swapping algorithms is unlikely to change it and could make results *less* trustworthy, not more. The stronger move is (a) cite the Liu et al. TCGA endpoint caveat honestly in Limitations, (b) try the composite-score and hypoxia-stratification angles as genuinely new (not redundant) analyses, and (c) frame CD276 as reportable-but-unconfirmed, consistent with what the 2024 review says about the field generally.

## Follow-up analytical pass (2026-08-08) — composite score + hypoxia
Ran the two next-step analyses proposed above. Scripts `08_composite_score.py` and `09_hypoxia_analysis.py` added to `/scripts`.

**Composite checkpoint score — null result.** Combined all 7 genes into one score two ways: (1) PC1 from PCA on standardized log2 expression (unsupervised, doesn't look at survival — avoids double-dipping), which explained only 34% of shared variance, and (2) a simple mean z-score as a transparency check. Neither showed a survival signal: PC1 log-rank p=0.4353 (BH q=0.47), Cox p=0.1934; mean z-score log-rank p=0.4699, Cox p=0.5944. **Interpretation: the 7 genes don't share enough of a common expression program for combining them to help — this rules out "maybe it's a weak shared signal split across 7 tests" as an explanation.** Plots: `output/km_PC1_composite.png`, `output/km_MeanZ_composite.png`. Results: `output/composite_score_results.csv`.

**Hypoxia angle — genuinely new, robust finding (this is the useful result from this pass).**
- *Part A (correlation screen, N=178, not event-limited):* Spearman correlation between each of the 7 genes' expression and each of 3 hypoxia scores (BUFFA/RAGNUM/WINTER), BH-corrected across all 21 tests. **12 of 21 correlations survive correction** — much stronger evidence than anything in the survival analysis, because this uses the full 178-patient sample rather than being limited to 20 events. Clearest patterns: **CD274 (PD-L1) is negatively correlated with hypoxia** (BUFFA rho=-0.348, WINTER rho=-0.324, both q<0.0001 — higher in *less* hypoxic tumors), while **CD276, PDCD1, and VSIR are positively correlated with hypoxia** (rho 0.20–0.39, mostly q<0.05 — higher in *more* hypoxic tumors). This independently confirms, in our own cohort, the published finding that PD-L1-axis genes track the pseudohypoxic molecular subtype (PMC9691952) — and extends it to show CD276/VSIR/PDCD1 track hypoxia in the *opposite* direction from CD274. Results: `output/hypoxia_correlation_results.csv`.
- *Part B (Cox models adjusted for BUFFA hypoxia score, exploratory — 2 predictors on 20 events is at the edge of the usual guideline):* CD276's association with progression barely moved after adjusting for hypoxia (HR 1.648→1.613, p 0.0156→0.0315 — still nominally significant unadjusted) — **its survival signal looks largely independent of hypoxia, not just a hypoxia proxy.** PDCD1 weakened somewhat (p 0.0798→0.1146) and CD274 weakened more (p 0.0876→0.1553) once hypoxia was accounted for — consistent with hypoxia being a partial confounder for those two. Results: `output/hypoxia_adjusted_cox_results.csv`.

**Updated bottom line:** the "no gene survives correction for survival" conclusion is unchanged — this pass was a genuine attempt to find a pattern the first pass missed, not a re-run, and it still didn't produce a corrected-significant survival result. But it adds a legitimate, well-powered, novel finding for the paper: **checkpoint gene expression is structured by tumor hypoxia state in TCGA-PCPG**, with CD274 anti-correlated and CD276/PDCD1/VSIR pro-correlated with hypoxia, and CD276's link to progression risk holds up independent of hypoxia. This is worth its own Results subsection and ties the checkpoint-gene story to PCPG's well-established pseudohypoxic molecular subtype rather than leaving it as an isolated gene screen.

## Web publication (2026-08-08) — pivot away from journal submission
Researcher decided to publish this as a public, interactive web report instead of a journal paper, and to host it alongside an existing project (an epidemic-timeline-globe site) as one shared research portfolio, with each project kept in its own GitHub repo.

**Architecture decided:**
- Hub/landing page → repo `layaprathiban-creator.github.io` (GitHub's special user-page repo name, auto-serves at the account's root URL). Content built at `C:\Users\layap\STEM Research Folder\landing-page-site\index.html` — links to both projects as cards. Existing pandemic project already lives at `epidemic-timeline-globe`; PCPG project's repo is planned as `pcpg-checkpoint-research` (researcher said they'll create this repo themselves — not yet created as of this session).
- PCPG project site built directly in this project folder at `docs/` (already renamed from `site/` so it matches GitHub Pages' supported "/docs" source option) — self-contained `index.html` with the report data inlined (no fetch/backend needed), built from `docs/index.template.html` + `docs/data.json` via `scripts/11_build_site.py`. `scripts/10_export_web_data.py` exports the KM curves, stats tables, and per-patient data to `docs/data.json`.
- Report page has interactive charts (hand-rolled SVG, no external chart library): a Cox hazard-ratio forest plot, a Kaplan-Meier viewer with gene tabs (7 genes + PC1 composite), a sortable results table, and a hypoxia correlation heatmap + adjusted-Cox mini chart. Design uses the dataviz skill's validated categorical/diverging palette; fonts (Newsreader/Public Sans/IBM Plex Mono) load via Google Fonts CDN — fine on GitHub Pages, but will fall back to system fonts in Claude's Artifact preview sandbox (CSP blocks the CDN there) — this is expected, not a bug.
- `README.md` added at the project root for the GitHub repo, including a "pick a license" TODO — not yet decided, needs the researcher's input before making the repo public.

**Not yet done:**
- Researcher has not yet created the `pcpg-checkpoint-research` GitHub repo or pushed anything
- Landing page repo/content not yet pushed either
- License not chosen
- GitHub Pages settings (Deploy from branch → main → /docs) not yet configured on either repo — needs to happen after each repo is created and pushed

## Natural next step
Once the researcher creates the `pcpg-checkpoint-research` repo: push this whole project folder to it, set GitHub Pages source to `main` / `/docs` in repo Settings, confirm the live URL matches what's linked from the landing page and from the report's own "View the repository on GitHub" link (currently hardcoded to `https://github.com/layaprathiban-creator/pcpg-checkpoint-research` — update `docs/index.template.html` + rebuild via `11_build_site.py` if the researcher picks a different repo name). Then do the same for the landing-page repo (`layaprathiban-creator.github.io`, content in `landing-page-site/`).
