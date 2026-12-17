# Pre-registered analysis plan

**Study:** "Age or dataset?" How much donor-age signal in CELLxGENE Census embeddings survives collection-held-out evaluation (human blood, brain, lung).
**Frozen:** 2026-12-17. Written after the cohort was frozen and features were extracted, and **before any model was fitted on real age labels.** The fit-free audit in §2 is the only result that was seen. Any departure from this plan is listed in §9 of the final paper, with its reason.

## 1. Data (frozen)

- **Source.** CZ CELLxGENE Census release `2025-11-08`, `homo_sapiens`, read directly from the public S3 bucket.
- **Cell filters.**
  - `is_primary_data`
  - `disease == "normal"`
  - `tissue_type == "tissue"`
  - `development_stage` matching `^(\d+)-year-old stage$` with age ≥ 20
  - Top-coded labels (e.g. "80 year-old and over stage") and non-year labels are excluded.
- **Donor unit.** (`collection_name`, `donor_id`).
  - Longitudinal donors: only the earliest visit is kept.
  - Cross-collection duplicates (same `donor_id`, sex and age in more than one collection): only the unit from the larger collection is kept.
- **Qualifying collection.** At least 8 donor units and age SD of at least 8 years.
- **Primary cohort.**

| Tissue | Collections | Donors | Notes |
|---|---|---|---|
| Blood | 10 | 1,830 | The CD34+-enriched cHSPC collection, "Human circulating hematopoietic stem and progenitor cells in aging, cytopenia and MDS" (123 donors), is excluded from the primary analysis and used in robustness check Rb2. |
| Brain | 11 | 458 | Primary set: 432 donors with at least 50% of cells from cortex. Only cortex cells are used for features. |
| Lung | 6 | 164 | Secondary and exploratory, because it has only 6 held-out folds. |

- **Cell sampling** (seed 20261217).
  - At most 50 cells per donor × coarse cell class, and at most 300 per donor.
  - Coarse classes come from rule-based maps (`scripts/coarse_types.py`).
  - Cells in the classes "other" and platelet/erythroid are excluded.
  - Every feature set is computed from the same sampled cells. The exceptions are composition (all of a donor's eligible cells) and ablation A3.

## 2. Fit-free audit (already seen)

Collection η² for donor age, among qualifying collections: blood 0.356, brain 0.180, lung 0.010.

## 3. Feature sets

| ID | Feature set | Definition |
|---|---|---|
| F1 | scVI | Census `CxG-czi-15`, 50 dimensions; trained with batch keys assay, dataset, **donor** and suspension type |
| F2 | TF-Sapiens | `CxG-czi-17`, 2048 dimensions |
| F3 | TF-Exemplar | `CxG-czi-18`, 2048 dimensions |
| F4 | Geneformer | `CxG-czi-11` (release 2025-01-30, mapped via `observation_joinid`), 512 dimensions; fine-tuned on Census labels that include development stage |
| F5 | HVG pseudobulk | Summed raw counts of protein-coding genes → CPM → log1p → 2,000 highest-variance genes, selected on training donors |
| F6 | Composition | CLR of coarse-class proportions (pseudocount 0.5), from all of the donor's eligible cells |
| F7 | QC only | Donor medians of log raw_sum, log nnz and n_measured_vars, plus one-hot assay and suspension type |
| F8 | Random projection | Gaussian random projection of the F5 HVG matrix to 50 dimensions |
| B0 | Dataset prior | Mean training age of the donor's collection; the global training mean when the collection was not in training |

**How embedding features (F1–F4) are built per donor.** The donor's overall mean embedding is concatenated with per-class mean embeddings. A missing class is imputed with the training-fold mean, and a missing-class indicator is added.

**How each feature set is fed to the model.**
- **F1–F5:** standardised, then PCA with k = 50.
- **F6–F7:** standardised only.
- **F8:** standardised after projection.

All preprocessing is fitted inside the training fold: HVG selection, imputation means, scaling, PCA and the projection.

## 4. Models

- **Primary model.** Ridge regression on age in years.
  - α is chosen from 15 log-spaced values in [10⁻², 10⁵] by minimising inner-CV MAE.
  - The inner split is GroupKFold over training collections when there are at least 3 of them; otherwise it is a donor-level 5-fold split.
- **Robustness model.** LightGBM with fixed hyperparameters (Rb4).

## 5. Split regimes

| Regime | Unit | Split | Role |
|---|---|---|---|
| R0 | Cells | Random-cell 5-fold; a donor's score is its mean prediction over its test cells | Illustrative only. Uses the cell-level subset of F1, F2 and F5. |
| R0g | Cells | Same cell-level model as R0, but folds are grouped by donor | Isolates donor leakage from cell-versus-donor modelling |
| R1 | Donors | 5-fold, stratified by collection | |
| R2 | Donors | Leave-one-collection-out (LOCO) | **Primary** |

## 6. Endpoints

- **Primary (E3).** Pooled within-held-out-collection Spearman ρ under R2.
  - Computed per collection, Fisher-z transformed, and pooled with a DerSimonian–Laird random-effects meta-analysis.
  - Uses collections with at least 40 donors for the headline. Collections with 10–39 donors are pooled separately; collections with fewer than 10 donors are excluded from the meta-analysis.
- **Co-primary.**
  - E1: the inflation ratio MAE(R2) / MAE(R1).
  - E2: the B0 fraction R²_B0 / R²_model under R1, and the skill score 1 − SSE_model / SSE_B0 under R2.
- **Secondary.**
  - E4: Geneformer on seen vs unseen collections. A collection is seen if its dataset is present in Census 2024-07-01. The test of H4 is run only if there are at least 2 unseen collections with at least 10 donors each; otherwise Geneformer is reported as an upper bound with no test.
  - E5: within-collection probes, in collections with at least 40 donors. A donor-level 5-fold ridge is fitted on PCA-k (k = 10, 20, 50) for F1 vs F2 vs F5.
  - E6: OneK1K ↔ AIDA transfer, restricted to ages 21–77, before and after an affine recalibration fitted on a random 10% of the target cohort.
  - E7: LOCO learning curve over n_train ∈ {25, 50, 100, 200, 400, 800, all}, with 20 repeats each.

## 7. Hypotheses

| ID | Prediction |
|---|---|
| H1 | MAE(R0) < MAE(R1) < MAE(R2) for every feature set; B0 achieves a substantial fraction of R² under R1 in blood and brain |
| H2 | F5 ≥ every embedding on E3 |
| H3 | F1 (scVI) < F2 and F5 on within-collection probes at matched k |
| H4 | The Geneformer advantage shrinks on unseen collections |
| H5 | Cross-cohort calibration slope is below 1; affine recalibration reduces the bias |

## 8. Statistics

- **Confidence intervals.** 1,000 donor-level bootstrap resamples, stratified by collection, of the out-of-fold predictions. The models are not refitted in the bootstrap, so these CIs leave out fitting variance; the paper states this.
- **Feature-set comparisons on E3.**
  - The paired bootstrap difference of the pooled within-collection ρ.
  - A paired Wilcoxon test over held-out collections. It is reported with an explicit low-power caveat.
- **Permutation null.** 200 permutations that shuffle age within collection, with α fixed at the value selected in the real run. Tests whether within-collection signal exceeds chance.
- **Multiple testing.** Benjamini–Hochberg FDR over the family tissue × feature set × {E3 permutation p, paired comparisons against F5}.
- **Exploratory labels.** Lung results and collections with fewer than 10 donors are labelled exploratory.

## 9. Ablations and robustness (all reported)

**Ablations**
- A1: overall mean only vs overall mean plus per-class means.
- A2: PCA k ∈ {10, 20, 50, full}.
- A3: cells per donor ∈ {50, 100, 300}; F5 additionally uses all of a donor's cells.
- A4: each feature set combined with F6.
- A5: TF-Sapiens vs TF-Exemplar.

**Robustness**
- Rb1: brain, all regions vs cortex only.
- Rb2: blood including cHSPC.
- Rb3: PsychAD donors aged 89 and over excluded.
- Rb4: LightGBM in place of ridge.
- Rb5: blood LOCO without OneK1K and AIDA.
- Rb6: no donor de-duplication.
- Rb7: age 30 and over only.
