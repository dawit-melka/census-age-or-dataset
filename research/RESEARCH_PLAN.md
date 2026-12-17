# FINAL RESEARCH PLAN: Donor-age signal in CELLxGENE Census embeddings, audited under dataset hold-out

PI decision date: 2026-12-17 (Thu). Target: arXiv submission on Day 13 (Tue 2026-12-29), with Day 14 as buffer.
Compute available: 4 CPUs, 15 GB RAM, no GPU. Data comes only from the CZ CELLxGENE Census (S3). The plan does not depend on GEO, EBI or HuggingFace.

---

## 1. Ranked proposals

Combined score = mean of the novelty and feasibility scores (each out of 10). A proposal with an unresolved fatal issue is dropped as written; useful parts of it move into the top proposal.

| Rank | ID | Short title | Novelty | Feasibility | Combined | Decision and one-line rationale |
|---|---|---|---|---|---|---|
| 1 | P1 | Age or dataset? A confound-aware, collection-held-out audit of Census embeddings for donor age | 6 | 7.5 | **6.75** | **Selected.** The aging-scFM benchmark already covers TranscriptFormer, so the "first TF evaluation" claim is gone. What is still open is the evaluation-protocol audit: the split-inflation ladder, a dataset-prior baseline, an offset-immune metric, and the Census-hosted embeddings people actually download. All embedding reads have been checked as fast. |
| 2 | P5 | Within-protocol, within-site portability of immune age models across AIDA population groups | 6 | 6.5 | **6.25** | **Fallback.** Nobody has published a within-site population analysis, but age range is confounded with population, and IDEAL-Age plus the Nat Commun 2026 sex paper take the cross-cohort and sex angles. It is rescuable with the Singapore contrast, age matching on common support, and TOST. |
| 3 | P3 | Do disease "age accelerations" survive bias correction and same-dataset controls? | 6 | 6 | **6.00** | Deferred to a follow-up paper. Its contrasts are verified (Perez SLE 162 vs 99, Sound Life CMV 44 vs 52, PsychAD AD 240 vs 319, COVID 146 vs 25). It overlaps benchmark Task 3, and the bias corrections themselves are well known. It reuses the P1 pipeline. |
| 4 | P4 | Technical-confound and gene-module ablation audit of expression clocks | 5 | 5.5 | **5.25** | Not standalone: Feng (SSRN) and Al Amin (bioRxiv) cover much of it, and the dissociation hypothesis was badly designed for PBMC and nuclei. **The QC-only clock moves into P1 as a baseline.** |
| — | P2 | Composition vs intrinsic aging across 15 organs | 7 | 4.5 | — | **Dropped: unresolved fatal issue.** Only blood, brain, eye, lung and kidney have 3 or more qualifying collections. Eye donors are shared across collections (83 of 222), so leave-one-collection-out (LOCO) would leak. The scVI intrinsic features are biased because donor was a batch key. **The composition-only clock moves into P1 as a baseline.** |

---

## 2. Top proposal (P1, revised with the critics' fixes)

### 2.1 Title
**"Age or dataset? Collection-held-out evaluation shows how much donor-age signal in CELLxGENE Census embeddings survives dataset confounding (blood, brain, lung)"**

### 2.2 Abstract-style summary
Single-cell aging clocks and age probes of foundation models (FMs) are usually scored with cell-level or donor-level splits. In atlas data, though, donor age is strongly confounded with dataset. We measured this in the CELLxGENE Census (release 2025-11-08, adults 20 years and older, healthy donors, exact ages). Collection identity explains a large share of donor-age variance: η² = 0.36 in blood (11 collections), 0.25 in brain (13) and 0.18 in lung (6).

The aging-scFM benchmark points the same way. On its single cross-dataset brain test, R² falls to between −3.6 and −10 while Pearson r stays around 0.5–0.76, which is the signature of a dataset offset.

Using about 2,400 donors, we compare the frozen embeddings that the Census itself hosts with transparent baselines under three split regimes of increasing strictness: random-cell, donor-grouped, and leave-one-collection-out (LOCO).
- **Hosted embeddings:** scVI (czi-15), TranscriptFormer TF-Sapiens (czi-17) and TF-Exemplar (czi-18), and multi-task fine-tuned Geneformer (czi-11).
- **Baselines:** HVG pseudobulk with PCA, cell-type composition, QC metrics only, a random projection, and a dataset-mean-age "prior".

We report three things:
1. The inflation ladder across split regimes.
2. The fraction of apparent performance that dataset identity and QC metadata alone already achieve.
3. An offset-immune headline metric: Spearman ρ between predicted and true age within each held-out collection, meta-analysed across collections.

We also audit two documented properties of the hosted embeddings:
- Census scVI treats donor as a batch covariate. We test whether this suppresses within-dataset age signal.
- Census Geneformer was fine-tuned on development-stage labels, which is the age field itself. We contrast datasets that predate its fine-tuning snapshot with datasets added later.

All code, seeds and cell joinid lists will be released.

### 2.3 Research questions and hypotheses (pre-registered; every outcome is reportable)
- **RQ1 – Inflation.** How much does apparent accuracy fall from random-cell to donor-grouped to LOCO splits?
  - **H1:** MAE rises and pooled r falls in that order for every feature set. Under the donor-grouped split, the dataset-prior baseline already achieves a substantial fraction of the model R². The η² values above suggest this fraction could be on the order of 0.2–0.4, but that is a hypothesis, not a promise.
- **RQ2 – Surviving signal.** Under LOCO, which features keep within-held-out-collection rank correlation with age?
  - **H2:** HVG-pseudobulk PCA matches or beats every hosted FM embedding. This would replicate the benchmark's HVG2000 finding and Kendiukhov's PCA finding in a new setting: blood and lung, at Census scale, with LOCO. We frame it as a confirmation, not a discovery.
- **RQ3 – scVI donor-batch effect.**
  - **H3:** At matched dimension (PCA-k, with k = 10, 20, 50), within-collection age probes on Census scVI do worse than on TF-Sapiens and HVG-PCA.
- **RQ4 – Geneformer label leakage.**
  - **H4:** Geneformer czi-11 performs better on collections that were in the Census before its fine-tuning snapshot (model gf-12L-95M-i4096_MTLCellClassifier_CELLxGENE_240522; metadata: fine-tuned to distinguish "cell types, tissues, developmental stages, and diseases") than on collections added later. Its advantage over TF-Sapiens and HVG shrinks on post-snapshot collections. If there are too few post-snapshot collections with enough age spread, we report Geneformer only as a "label-contaminated upper bound" and make no test.
- **RQ5 – Cross-cohort calibration.**
  - **H5:** Transfer between OneK1K and AIDA in either direction gives a calibration slope well below 1 and large signed bias, which affine recalibration largely fixes. This is descriptive only, because protocol, site, population and age range all differ between the cohorts.
- **RQ6 – Data efficiency.** How does LOCO performance grow with the number of training donors (25 to about 1,600)?

### 2.4 Data specification
**Source.** Census release 2025-11-08, opened from S3 with `scripts/census_open.py`, organism `homo_sapiens`.

**Cell filters.**
- `is_primary_data == True`
- `disease == "normal"`
- `development_stage` matches `^(\d+)-year-old stage$` with age ≥ 20
- `tissue_general ∈ {blood, brain, lung}`
- tissue type is primary tissue (organoid and cell-culture samples excluded)

**Unit of analysis.** A donor is the pair (collection_name, donor_id). Duplicates across collections are found by matching donor_id plus sex and age, and removed. All grouping uses **collection_name, not dataset_id**. This keeps together AIDA v1 and v2 (20 shared donors), the two cHSPC chemistries (123 unique donors), and the duplicated "Time-resolved Systems Immunology" dataset.

**Cohorts.** Counts come from metadata scans by the feasibility reviewer. Qualifying collections have ≥ 8 donors and age SD ≥ 8 years.

| Tissue | Qualifying collections / donors | Primary cohort after exclusions | Notes |
|---|---|---|---|
| Blood | 11 / 1,953 | ≈ 10 collections / ≈ 1,830 donors | cHSPC (123 donors, CD34+-enriched) excluded from the primary analysis and reported as a separate out-of-distribution case. OneK1K: 976 donors, 10x 3′ v2, ages 20–97, mean 64. AIDA: 624 donors, 10x 5′ v2, mean 41.5. Perez lupus normals: 99. Sound Life: 52. The rest have 9–25 donors each. |
| Brain | 13 / 482 | about 12 collections, under 466 donors; exact count after the cortex filter is to be measured on Day 1 | HNOCA organoids excluded. **Cortex only for the primary analysis** (DLPFC, MTG, prefrontal and other cortical labels); all regions as a sensitivity analysis. PsychAD is ONE collection (MSSM 213, HBCC 88, RADC 18). PsychAD ages are top-coded at 89 (39 donors): train on them with label 89 and run a sensitivity analysis that excludes donors aged 89 or over from the metrics. |
| Lung | 6 / 164 | 6 / 164 | HLCA has 80 donors. Six LOCO folds is a small number, so lung is labelled secondary. |

**Cell sampling.**
- Map cell types to coarse classes per tissue with a curated map of `cell_type` strings: about 10 PBMC classes, about 8 brain classes (excitatory neurons, inhibitory neurons, astrocytes, oligodendrocytes, OPCs, microglia, vascular, other) and about 8 lung classes.
- Sample at most 50 cells per donor × coarse type and at most 300 cells per donor, with a fixed seed.
- Expected totals: about 550k blood cells, under 135k brain cells and about 50k lung cells.

**Embeddings** (contrib bucket `s3://cellxgene-contrib-public/contrib/cell-census/soma/<release>/CxG-<id>`):

| ID | Model | Dimensions | Release | Indexing |
|---|---|---|---|---|
| czi-15 | scVI | 50 | 2025-11-08 | soma_joinid |
| czi-17 | TF-Sapiens | 2048 | 2025-11-08 | soma_joinid |
| czi-18 | TF-Exemplar | 2048 | 2025-11-08 | soma_joinid |
| czi-11 | Geneformer | 512 | 2025-01-30 | mapped via `observation_joinid` (do NOT use soma_joinid) |

- Read embeddings in sorted, contiguous joinid blocks per dataset. Measured: 5,000 contiguous TF rows take 5.5 s, and 2,000 rows scattered within one dataset take 13.3 s.
- Geneformer exists only for cells already present in 2025-01-30. Any analysis involving Geneformer is therefore restricted to the common donor subset, and every other feature is re-scored on that same subset.

**Geneformer "seen" vs "unseen" labelling.**
- Seen: dataset_id is present in the 2024-07-01 Census datasets table (read from S3). This is a conservative superset of the 2024-05-22 fine-tuning snapshot.
- Unseen: dataset is present in 2025-01-30 but not in 2024-07-01.
- Count the unseen collections with age spread on Day 2. This number decides the go/no-go for H4.

**Expression for the HVG baseline.** Raw X for the same sampled cells, restricted to about 3–5k candidate genes via var_coords. HVGs are selected on training folds only, using a fixed global candidate list to keep reads cheap. **Read speed is unverified and is benchmarked on Day 1.**

**Obs QC columns** (verified): raw_sum, nnz, raw_mean_nnz, raw_variance_nnz, n_measured_vars, assay, suspension_type.

### 2.5 Methods

**Feature sets** (all built per donor from the same sampled cells):
- **F1–F4: embeddings.** scVI, TF-Sapiens, TF-Exemplar and Geneformer. Each donor gets (a) an overall mean embedding and (b) per-coarse-type mean embeddings, concatenated. A missing type is filled with the training-fold mean plus a missingness indicator. PCA (fit on training folds) reduces each to k = 50 for the main comparison, alongside the full-dimension versions.
- **F5: HVG pseudobulk.** Summed counts per donor, then log-CPM, 2,000 training-fold HVGs, then PCA-50.
- **F6: composition.** CLR of coarse-type proportions, computed from all of the donor's cells in obs (no sampling needed).
- **F7: QC-only.** Donor medians of the QC columns plus one-hot assay and suspension type. This is the P4 contribution, folded in.
- **F8: Gaussian random projection** of F5 to 50 dimensions.
- **B0: dataset-prior.** Predict the mean training age of the donor's own collection. Under LOCO this becomes the global training mean.
- **B1: permuted-age null.** Ages shuffled within collection.

**Models.**
- Ridge regression (primary) and elastic net, with hyperparameters set by an inner GroupKFold on collection; when only one training collection exists, the inner split groups by donor.
- LightGBM as a nonlinear robustness check.
- The target is age in years.

**Split regimes.**
- **R0 random-cell:** a cell-level ridge on F1, F2 and F5 (cell-level), averaged per donor. Reported as one illustrative row per tissue, since it is not the focus.
- **R1 donor-grouped:** 5-fold, stratified by collection.
- **R2 LOCO** (primary).
- **R3 cross-cohort:** OneK1K ↔ AIDA, restricted to the shared age range 21–77, before and after an affine recalibration fitted on 10% of the target cohort. Secondary: PsychAD MSSM ↔ HBCC, age-range-matched (cohort mean ages are 66 vs 42).
- **R4 Geneformer seen/unseen.**

**Within-collection probes (for RQ3).** Inside each collection with ≥ 40 donors (OneK1K, AIDA, Perez lupus normals, Sound Life, PsychAD, HLCA), run donor-grouped 5-fold ridge on PCA-k (k = 10, 20, 50) for scVI, TF-Sapiens and HVG. Dataset offsets cannot contribute here.

**Optional delta (time permitting).** Re-run the benchmark's released cell-level internal-validation protocol on Census blood, so that its inflation can be cited directly against our LOCO numbers.

### 2.6 Experiments

**Main**
- **E1 – Split-inflation ladder.** Donor-level MAE, Pearson r and Spearman ρ for each tissue × feature set under R0, R1 and R2. Summary statistic: inflation ratio = MAE(R2) / MAE(R1).
- **E2 – How much is dataset identity?** For each feature set under R1, report R²_B0 / R²_model and R²_F7 / R²_model. Under R2, report the skill score 1 − SSE_model / SSE_B0 (it can be negative).
- **E3 – Headline.** Within-held-out-collection Spearman ρ under LOCO, per collection. For collections with ≥ 10 donors, pool with a random-effects meta-analysis of Fisher-z values (DerSimonian–Laird). The headline uses collections with ≥ 40 donors; pooled smaller collections are reported separately.
- **E4 – Geneformer leakage (RQ4).** Geneformer vs TF-Sapiens vs HVG on seen vs unseen collections, on matched donor subsets.
- **E5 – scVI donor-batch test (RQ3).** Within-collection probe accuracy at matched k.
- **E6 – Cross-cohort transfer** with calibration slope and intercept, and the correlation between age gap and age before and after the standard linear bias correction.
- **E7 – Learning curve.** Training donors subsampled to 25, 50, 100, 200, 400, 800 and all, under LOCO, 20 repeats each.

**Ablations**
- A1: per-type mean embeddings vs the overall mean only.
- A2: PCA-k ∈ {10, 20, 50, full} for each embedding.
- A3: cells per donor ∈ {50, 100, 300}.
- A4: F1–F5 each combined with F6 composition (does composition add signal beyond expression or embedding?).
- A5: TF-Sapiens vs TF-Exemplar. Not separated in the benchmark; a secondary novelty.

**Robustness**
- Rb1: brain with all regions vs cortex only.
- Rb2: blood including cHSPC as a held-out collection.
- Rb3: PsychAD donors aged 89 or over excluded vs included.
- Rb4: LightGBM vs ridge.
- Rb5: exclude OneK1K and AIDA, then run LOCO on small collections only (balanced folds).
- Rb6: donor de-duplication strict vs lenient.
- Rb7: age ≥ 30 only.

**Statistical tests**
- 95% CIs from 1,000 donor-level bootstrap resamples, stratified by collection.
- Feature-set comparisons:
  - a paired bootstrap of the difference in meta-analysed within-collection ρ and in donor-level absolute error;
  - a paired Wilcoxon signed-rank test over held-out collections, reported with the caveat that blood and brain have about 10–12 folds and lung has 6, so power is low.
- Permutation p-values: 200 permutations that shuffle ages within collection. This keeps dataset offsets and therefore tests within-collection signal.
- Benjamini–Hochberg FDR over the pre-registered family: tissue × feature × endpoint.
- Lung and collections with fewer than 10 donors are labelled exploratory.

**Pre-registration.** On Day 4, before any LOCO model is fitted on the full cohorts, commit a tagged `ANALYSIS_PLAN.md` to the public GitHub repository. It fixes the endpoints (E3 primary; inflation ratio and B0 fraction co-primary), the comparisons, the exclusions and the FDR family.

### 2.7 Baselines
B0 dataset-prior, B1 permuted null, F5 HVG-PCA50, F6 composition, F7 QC-only, F8 random projection. Prior work is not re-implemented. sc-ImmuAging and scAgeClock are cited, not rerun; that would need GitHub and PyPI weights and would add scope.

### 2.8 Evaluation protocol
- Every metric is at donor level, and no donor or collection appears in both training and test.
- All preprocessing is fitted inside training folds: PCA, HVG selection, CLR means, imputation means and scalers.
- Collections are the grouping unit.
- Reported metrics: MAE, RMSE, pooled Pearson and Spearman, skill vs B0, within-collection Spearman (meta-analysed), calibration slope and intercept, and corr(gap, age).
- Seeds, joinid manifests and fold assignments are released.

### 2.9 Planned figures and tables
- **Fig 1 – Data audit.** Donors per collection and tissue, age distribution per collection (ridgeline), η² of collection for age, and a schematic of the split regimes. Inset: Table S4 of the aging-scFM benchmark replotted as motivation, with attribution.
- **Fig 2 – Split-inflation ladder.** MAE and r per feature set under R0, R1 and R2, faceted by tissue.
- **Fig 3 – Dataset identity.** Fraction of R² explained by B0 and F7, and the LOCO skill score.
- **Fig 4 – Headline forest plot.** Within-held-out-collection ρ per collection and feature set, with meta-analytic diamonds.
- **Fig 5 – Embedding audits.** (a) scVI vs TF vs HVG within-collection probes at matched k. (b) Geneformer on seen vs unseen collections.
- **Fig 6 – Transfer and learning curve.** (a) OneK1K ↔ AIDA calibration plots. (b) LOCO learning curves.
- **Table 1:** cohort summary. **Table 2:** main LOCO results with CIs. **Table 3:** hosted-embedding provenance (training data, batch keys, supervision labels, from the Census metadata).
- **Supplement:** ablations A1–A5, robustness Rb1–Rb7, and the full FDR table.

### 2.10 Risks and fallbacks

| Risk | Likelihood | Fallback |
|---|---|---|
| Fetching X for HVG pseudobulk is too slow (unverified) | Medium | Day 1 benchmark. If 100k cells × 3k genes takes more than 1 h: cut to 100 cells per donor and about 1,500 candidate genes, or read whole contiguous blocks for small datasets. Last resort: drop F5 and use F6/F7/F8 on obs plus the embeddings, and say so. |
| Too few post-snapshot ("unseen") collections for H4 | Medium-high | Report Geneformer as a label-contaminated upper bound with no test (decided in advance). |
| Novelty overlap with the aging-scFM benchmark, Kendiukhov, or Alipour arXiv 2612.19563 | Known | Claim only the protocol audit, dataset-prior/QC baselines, the offset-immune metric, multi-tissue LOCO on Census-hosted embeddings, and the scVI/Geneformer provenance audit. Cite all three prominently. Read the benchmark full text, Kendiukhov and Alipour before Day 11; if needed, ask for bioRxiv/arXiv network access or have the user read them on their laptop. |
| Blood LOCO dominated by OneK1K (976) and AIDA (624) | Certain | Per-fold reporting, Rb5 (small collections only), and meta-analysis that weights by collection. |
| Brain region confounded with collection | High | Cortex-only primary analysis; all-region sensitivity. |
| Transductive pretraining: scVI was trained on all primary Census cells, and TF pretraining likely included CELLxGENE cells | Certain | State it as a limitation. No age labels were involved for TF or scVI, but held-out collections are not unseen by the encoders. |
| Lung underpowered (6 folds, 164 donors) | Certain | Labelled secondary and exploratory. |
| A "null" headline (no feature keeps within-collection signal) | Possible | Still publishable as a cautionary audit. Pre-registration protects credibility. |
| arXiv endorsement not obtained in time | Medium | Ask on Day 1. Fallback: post to bioRxiv (no endorsement needed, a few days of screening), then cross-post to arXiv once endorsed. |

### 2.11 14-day timeline (Day 1 = Thu 2026-12-17)

| Day | Date | Work |
|---|---|---|
| 1 | Thu Dec 17 | **Start the arXiv endorsement request**: create or verify an arXiv account, pick the primary category (suggested q-bio.QM, cross-listed to cs.LG and q-bio.GN), and email a prospective endorser such as a former supervisor or co-author with an outline. Check arXiv's current endorsement policy. Create a public GitHub repo. Run obs scans to freeze the cohort tables (blood/brain/lung, collections, dedupe, cortex filter). Benchmark the X fetch. |
| 2 | Fri Dec 18 | Coarse cell-type maps. Sampling manifest (joinids, seeds). Read the 2024-07-01 datasets table, label seen/unseen collections, and make the H4 go/no-go call. Fetch scVI and TF-Sapiens for blood. |
| 3 | Sat Dec 19 | Fetch TF-Exemplar and Geneformer (observation_joinid mapping; check coverage), plus brain and lung. Build composition and QC features. Start the X pseudobulk. |
| 4 | Sun Dec 20 | Finish the HVG pseudobulk. Unit-test fold-internal preprocessing for leakage. **Commit and tag `ANALYSIS_PLAN.md` (pre-registration).** Dry-run the pipeline on donor-CV only. |
| 5 | Mon Dec 21 | Run E1–E3 (all regimes, all tissues). |
| 6 | Tue Dec 22 | E4 (Geneformer), E5 (within-collection matched-k probes), permutation nulls. |
| 7 | Wed Dec 23 | E6 transfer, E7 learning curves, bootstraps, FDR. |
| 8 | Thu Dec 24 | Ablations A1–A5 and robustness Rb1–Rb7. **Freeze results.** If endorsement is still pending, follow up. |
| 9 | Fri Dec 25 | Make the figures (Fig 1–6) and tables. Holiday, so this is a light buffer day. |
| 10 | Sat Dec 26 | Write Methods and Results. If no endorser by today, start bioRxiv-first preparation in parallel. |
| 11 | Sun Dec 27 | Write Introduction, Related Work, Discussion, Limitations and Abstract. Verify every reference against its full text, including the benchmark, Kendiukhov, Alipour, and scAgeClock's split design. |
| 12 | Mon Dec 28 | Reproducibility check: re-run everything from a clean clone. Check every number in the text against the result files. Send the draft to the endorser or a mentor for a quick read. Prepare the LaTeX and arXiv metadata, with data licence and citation statements for CELLxGENE. |
| 13 | Tue Dec 29 | Final edits. **Submit to arXiv before the 14:00 US-Eastern cutoff** (check arXiv's holiday announcement schedule). Make the code release public; archive to Zenodo from the user's own machine, since Zenodo is blocked here. |
| 14 | Wed Dec 30 | Buffer: answer any moderation hold or reclassification. Draft a one-page summary for the MBZUAI application (fit: single-cell methods and evaluation, e.g. Beltrame; aging, e.g. Segal). Expected announcement is Dec 30 – early Jan, depending on 1–3 days of moderation and the holiday schedule. |

---

## 3. Fallback: P5 (short version, revised)

**Title.** "Are single-cell immune age models portable across population groups? A within-protocol, within-site evaluation in AIDA"

**Question.** Within one protocol (10x 5′ v2), do donor-age models show group-specific signed bias across AIDA population groups once age distributions are matched?

**Primary design: within the Singapore site.** Singaporean Chinese (n = 86, ages 30–77), Indian (n = 70, 30–66) and Malay (n = 61, 30–68). Leave one group out, and also pool training with group-stratified evaluation.

**Secondary design.** Leave-one-population-out across all of AIDA (Korean 164, Japanese 149, Thai 58), **restricted to common age support (about 30–65) with exact age-bin matching**. Japanese and Thai donors are young and narrow in range, so without matching, regression to the mean would create spurious group bias. Indian (India), n = 30, ages 22–34, is excluded.

**Features.** Composition, TF-Sapiens and HVG pseudobulk per coarse type. scVI is not used alone, because donor was its batch key.

**Metrics and tests.**
- Bias-corrected mean signed error per group, and within-group Spearman.
- error ~ group + age + sex, with permutation of group labels within site.
- **Pre-registered TOST equivalence at ±3 years.** Power is borderline: the SE of a pairwise difference is about 1.6 years, so the paper reports CIs and does not simply declare models "portable".
- Shapley decomposition of group offsets into composition and intrinsic parts (links to P2).
- OneK1K ↔ AIDA transfer is descriptive only, importance-weighted to a common age distribution. Sex is a minor point, because Nat Commun 2026 covers it.

**Wording.** Always "self-reported population group / site", never ancestry. Include a responsible-use statement.

**Novelty claim, kept narrow.** Neither IDEAL-Age nor the Nat Commun 2026 sex-specific study reports per-population signed error under a fixed protocol and site. Check their supplements to confirm this before claiming it.

**Effort.** It reuses the P1 blood pipeline, so it needs about 4 days. It can be switched to on Day 5 if P1 fails on data or novelty grounds.

---

## 4. Key references (only those found by the surveys or critics)

**Closest prior work and competitors**
1. Aging-scFM benchmark, "Benchmarking single-cell foundation models for aging biology", bioRxiv 10.64898/2026.09.21.753191 — https://sciety.org/articles/activity/10.64898/2026.09.21.753191 ; code https://github.com/xiaomin820/Aging-scFM-Benchmark ; https://zenodo.org/records/23148336
2. Kendiukhov 2026, Biogerontology, "Inflammation-linked aging signals in frozen single-cell foundation models" — https://link.springer.com/article/10.1007/s10522-026-10471-8 ; https://pmc.ncbi.nlm.nih.gov/articles/PMC13407579/
3. Xie et al., scAgeClock, npj Aging 2026 — https://www.nature.com/articles/s41514-026-00379-5 ; bioRxiv https://www.biorxiv.org/content/10.1101/2025.08.29.673183.full.pdf
4. Alipour, arXiv 2612.19563 (Dec 2026; **not yet read; verify**) — https://arxiv.org/abs/2612.19563
5. Feng, "Sufficient but Not Necessary…", SSRN — https://papers.ssrn.com/sol3/papers.cfm?abstract_id=7242778
6. Al Amin, Le & Qin 2026, bioRxiv 10.64898/2026.07.24.740647 — https://www.biorxiv.org/content/10.64898/2026.07.24.740647v2

**Single-cell aging clocks**
7. Li et al. 2025, sc-ImmuAging, Nature Aging — https://www.nature.com/articles/s43587-025-00819-z
8. Zakar-Polyák et al. 2024, Communications Biology — https://www.nature.com/articles/s42003-024-07094-5
9. Muralidharan et al. 2025, Advanced Science — https://pmc.ncbi.nlm.nih.gov/articles/PMC12631854/ ; https://www.biorxiv.org/content/10.1101/2025.02.28.640749v2.full
10. Tomusiak et al. 2026, Tictock, Aging (Albany NY) — https://www.aging-us.com/article/206353
11. IDEAL-Age, Genome Biology 2026 — https://link.springer.com/article/10.1186/s13059-026-04188-7 ; https://www.biorxiv.org/content/10.64898/2025.12.25.696528v2.full ; https://github.com/Lzcstan/IDEAL-Age
12. Buckley et al., Nature Aging (mouse SVZ clocks) — https://link.springer.com/article/10.1038/s43587-022-00335-4
13. Pasta transcriptomic clock, Advanced Science 2026 — https://advanced.onlinelibrary.wiley.com/doi/10.1002/advs.76740
14. Sex-specific trajectories of nonlinear immune aging, Nat Commun 2026 — https://www.nature.com/articles/s41467-026-76737-4
15. TU Delft MSc thesis, improving single-cell clocks — https://repository.tudelft.nl/file/File_996df35a-73e6-4c98-ab26-2a855093743f
16. Lung aging clock, Nat Commun 2026 — https://www.nature.com/articles/s41467-026-75427-5

**Foundation models vs simple baselines**
17. Kedzierska et al. 2025, Genome Biology — https://link.springer.com/article/10.1186/s13059-025-03574-x
18. Souza & Mehta 2026, arXiv 2602.16696 — https://arxiv.org/abs/2602.16696
19. Census embeddings documentation — https://chanzuckerberg.github.io/cellxgene-census/notebooks/api_demo/census_access_maintained_embeddings.html ; scVI Census model, which uses dataset and donor batch keys — https://docs.scvi-tools.org/en/latest/tutorials/notebooks/hub/cellxgene_census_model.html

**Evaluation pitfalls and bias correction**
20. de Lange & Cole 2020, NeuroImage: Clinical (brain-age correction) — https://pmc.ncbi.nlm.nih.gov/articles/PMC7049655 (Smith et al. 2019, NeuroImage, is cited via this commentary)
21. Probabilistic inference of epigenetic age acceleration — https://www.biorxiv.org/content/10.1101/2023.03.01.530570
22. "Trustworthy ML/AI for Aging Clocks", bioRxiv 10.64898/2026.05.27.728155 — https://www.biorxiv.org/content/10.64898/2026.05.27.728155v2.full.pdf
23. Kriukov et al. 2025, npj Aging, "Do we actually need aging clocks?" — PMC12820280

**Cohorts and context**
24. AIDA, Kock et al., Cell 2025 — https://www.cell.com/cell/fulltext/S0092-8674(25)00202-8 ; https://www.biorxiv.org/content/10.1101/2024.06.30.601119v1.full
25. Ibañez-Solé et al. 2022, eLife — https://elifesciences.org/articles/80380
26. Tissue architecture vs composition, GTEx, bioRxiv 2026 — https://www.biorxiv.org/content/10.64898/2026.09.06.749715v1.full
27. sc-ChromAging (notes European-ancestry bias as a limitation) — https://www.nature.com/articles/s41514-026-00398-2

**Reference caveat.** Most of the literature survey relied on search snippets, because arXiv, PMC and Nature full texts were blocked in this session. Before Day 11, check every claim and number to be cited against the full text, especially for references 1, 2, 3, 4, 11 and 14.
