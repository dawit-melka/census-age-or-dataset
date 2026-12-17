# Single-cell foundation models (scFMs) and embeddings for aging and age prediction: survey and gap analysis

**How this was gathered.** I ran 17 web searches. WebFetch failed on every page I tried: pmc.ncbi.nlm.nih.gov, chanzuckerberg.github.io and arxiv.org all fail DNS. So the paper details below come from search-engine summaries, and anything I could not confirm is marked **[unverified]**. The Census embedding inventory in section 0 is different: I checked it directly against the public S3 buckets from this container.

## 0. Census embeddings, checked directly from S3

- **Two hosts are blocked here:** `census.cellxgene.cziscience.com` (the release directory) and `contrib.cellxgene.cziscience.com` (the embeddings manifest). Because of this, `get_all_available_embeddings()` and `open_soma(census_version=...)` fail.
- **The S3 buckets work.** The embeddings are SOMA SparseNDArrays at `s3://cellxgene-contrib-public/contrib/cell-census/soma/<release>/CxG-<id>`. Open them with `tiledbsoma.open(uri, context=SOMATileDBContext(tiledb_config=TILEDB_CFG))`, using the config in `/home/user/aging-research/scripts/census_open.py`.
- **Embeddings are not stored inside `census_data`.** The `ms["RNA"]` measurement has no `obsm` in releases 2024-07-01, 2025-01-30 or 2025-11-08.
- **Release matching matters.** Rows are indexed by soma_joinid, so each embedding must be paired with the Census release it was built on.

| Release | ID | Model | Organism | Shape (rows × dims) |
|---|---|---|---|---|
| **2025-11-08** (the release `census_open.py` opens) | czi-15 | scVI | human | 158,982,719 × 50 |
| | czi-16 | scVI | mouse | 43,653,561 × 50 |
| | czi-17 | TranscriptFormer TF-Sapiens | human | × 2048 |
| | czi-18 | TranscriptFormer TF-Exemplar | human | × 2048 |
| | czi-19 | TranscriptFormer TF-Exemplar | mouse | × 2048 |
| 2025-01-30 | czi-9 / czi-10 | scVI | mouse / human | 42.8M / 106.1M × 50 |
| | czi-11 | Geneformer, multi-task fine-tuned | human | × 512 |
| | czi-12 | TF-Sapiens | human | × 2048 |
| | czi-13 / czi-14 | TF-Exemplar | human / mouse | × 2048 |
| 2024-07-01 | czi-6 | Geneformer, multi-task fine-tuned | human | 74.3M × 512 |
| | czi-7 / czi-8 | scVI | mouse / human | × 50 |
| | contrib-7 | scGPT | human | × 512 |
| 2023-12-15 | contrib-1 | scGPT | human | 63.0M × 512 |
| | contrib-2 / contrib-3 | UCE | human / mouse (5.7M) | × 1280 |
| | contrib-4 / contrib-6 | NMF, rank 200 | human | × 200 |
| | czi-1 | Geneformer, fine-tuned for cell-subclass classification | human | × 512 |
| | czi-4 / czi-5 | scVI | mouse / human | × 50 |

There are no Geneformer, UCE or scGPT embeddings in 2025-11-08. I have not checked whether every row is populated for primary and non-primary cells alike **[unverified]**.

**Three facts from the embedding metadata matter a lot for the study design:**
- **Census scVI removes donor variation by design.** It is "trained on all primary Census cells while accounting for the batch effects of sequencing assay, dataset, donor, and suspension type". Donor is a batch covariate, and age is a donor-level trait, so donor-level age signal may be partly removed.
- **Census Geneformer (2024-07 and 2025-01) has seen age labels.** It is "fine-tuned using a multi-task learning strategy to distinguish ... cell types, tissues, developmental stages, and diseases". Development stage is the Census age field, so this is label leakage for any age task.
- **TranscriptFormer is self-supervised.** It is trained on 57M human cells (Sapiens) or 110M cells across 5 species (Exemplar), with no labels. It is the cleanest of the three for an age probe.

## 1. Key papers

**Age and aging with scFMs (closest prior work)**
- **Kendiukhov 2026, "Inflammation-linked aging signals in frozen single-cell foundation models: donor-aware detection and robustness testing".** *Biogerontology*; https://link.springer.com/article/10.1007/s10522-026-10471-8 (PubMed 42509463; Research Square preprint rs-9289672).
  - Method: frozen Geneformer and scGPT embeddings, donor-aware probes on 5 age-labelled cohorts, plus permutation and randomized-weight controls.
  - Results: the PCA-on-expression baseline matched or beat the best scFM probe in 5 of 5 cohorts. On AIDA phase 1 v2, PCA reached 0.384 donor-aware balanced accuracy against 0.322 for Geneformer. The pretrained-minus-random gap was +0.107. It reports convergent TNF/NF-κB and IFN-γ features.
  - This is the most direct prior work.
- **"Benchmarking single-cell foundation models for aging biology", bioRxiv 2026** (DOI reported as 10.64898/2026.09.21.753191; Zenodo record https://zenodo.org/records/23148336) **[authors and model list unverified]**.
  - Scope: 10 general-purpose scFMs, 3 aging-specific models and conventional methods; more than 2.5M cells; five tasks (chronological age, age-pseudotime, disease age shifts, senescence, regulatory edges); human and mouse.
  - Result: Geneformer was the best scFM for age, but 2,000 highly variable genes (HVG2000) had higher mean performance.
  - **This is a major novelty risk. Read it before choosing a final angle.**
- **Al Amin, Le & Qin 2026, "Single-cell foundation models identify shared and divergent transcriptomic signatures of aging across invertebrates and mammals".** bioRxiv 10.64898/2026.07.24.740647.
  - Fine-tuned scGPT and Geneformer on 1.3M cells from fly, worm, mouse and human.
  - Young/middle/old accuracy was 78.6% and 80.5%. scGPT attributions were dominated by ribosomal genes (RPL12 ranked first in every species).
- **IJMS 2025, "Discovering Candidate Anti-Aging Perturbations Using a Foundation Model for Gene Expression".** https://doi.org/10.3390/ijms262411977
  - Frozen scGPT encoder plus a classification head on AgeAnno age groups.
  - The gap to a linear model was modest; the authors attribute this to a curated set of aging genes.
- **Sehgal, "Universal Single-Cell Transcriptomic Aging Clock powered by LLMs".** *Innovation in Aging*, GSA abstract (doi 10.1093/geroni/igaf122.4305), 2025.
  - A "cell sentence" LLM fine-tuned for age. It claims state of the art, but this is an abstract only **[no full paper]**.
- **sc2bulk (GitHub: arushi-sahai/sc2bulk).** A student project, not peer reviewed.
  - Compares pseudobulk with set encoders, scVI, Geneformer and scGPT for predicting bulk phenotypes, including aging.
  - Pseudobulk matched or beat every representation.
- **SenescenceBench-FM** (ResearchGate, 2026). A specification and audit of 7 scFM families with leakage-aware splits. It recommends reporting age MAE and rank correlation at donor level. It contains no results.

**Single-cell aging clocks that do not use FMs**
- **scAgeClock.** *npj Aging* 2026; https://www.nature.com/articles/s41514-026-00379-5 (bioRxiv 2025.08.29.673183).
  - Gated multi-head attention, trained on CELLxGENE Census human data: 10–16M cells (reported numbers differ between versions), more than 40 tissues.
  - Error is high for donors over 90. A best-cell-type MAE of about 2 years appears in a secondary source **[unverified]**.
- **Li et al. 2025, sc-ImmuAging.** *Nature Aging*, doi 10.1038/s43587-025-00819-z.
  - PBMC clocks for 5 cell types, 1,081 donors aged 18–97.
  - Monocyte age acceleration in COVID-19; CD8 T-cell rejuvenation after BCG vaccination.
- **IDEAL-Age.** *Genome Biology* 2026; https://link.springer.com/article/10.1186/s13059-026-04188-7. An interpretable PBMC immune-age model.

**FM embeddings against simple baselines**
- **Kedzierska, Crawford, Amini & Lu 2025, "Zero-shot evaluation reveals limitations of single-cell foundation models".** *Genome Biology* 26:101; https://link.springer.com/article/10.1186/s13059-025-03574-x
  - Zero-shot Geneformer and scGPT often did worse than HVG, scVI or Harmony on cell-type separation and batch integration.
- **Boiarsky et al.** bioRxiv 2023 ("A Deep Dive into Single-Cell RNA Sequencing Foundation Models"); published in *Nature Machine Intelligence* as "Deeper evaluation of a single-cell foundation model".
  - L1 logistic regression beat scBERT. Against scGPT, results depended on the dataset. It flags sensitivity to fine-tuning settings.
- **Ahlmann-Eltze, Huber & Anders 2025.** *Nature Methods* 22:1657; doi 10.1038/s41592-025-02772-6.
  - For perturbation prediction (scGPT, scFoundation, GEARS, CPA), no model beat additive or mean baselines.
- **Souza & Mehta 2026, "Parameter-free representations outperform single-cell foundation models on downstream benchmarks".** arXiv:2602.16696.
  - Well-normalized simple representations matched or beat scFMs, including out of distribution.
- **"Batch Effects Remain a Fundamental Barrier to Universal Embeddings in Single-Cell Foundation Models".** bioRxiv 10.64898/2025.12.19.695371.
  - Zero-shot embeddings from 8 models (including scFoundation, CellPLM, UCE and Nicheformer) keep strong batch signal.
- **Harmonised benchmark of single-cell and spatial FMs.** arXiv:2607.17227. Six models including Nicheformer and CellPLM; no universal winner.
- **"Benchmarking single-cell foundation models in a zero-shot setting".** bioRxiv 10.64898/2026.08.03.739553. Includes UCE, TranscriptFormer, scGPT and SCimilarity; useful but not universal.
- **Model papers:**
  - TranscriptFormer: bioRxiv 2025.04.25.650731 (CZI; up to 112M cells, 12 species, generative).
  - UCE: Rosen et al., bioRxiv 2023.11.28.568918 (protein-embedding gene tokens, zero-shot).
- I did not find aging-specific results for scFoundation, CellPLM or Nicheformer.

## 2. Open problems and limitations
- Across every frozen-embedding age study I found, scFMs do not beat PCA, HVG2000 or pseudobulk baselines.
- Age is confounded with dataset, assay and donor in atlas data. Most fine-tuned work splits by cell rather than by donor or dataset; Kendiukhov stresses donor-aware splits.
- Batch and donor information persists in embeddings, or is deliberately removed (Census scVI). Nobody I found has worked out what this does to age signal.
- The Census Geneformer embeddings were supervised on development stage, which is effectively the age label. Any age benchmark using them is leaky. I found no paper flagging this **[my inference from the metadata]**.
- Fine-tuned attributions carry encoding artefacts (ribosomal genes dominate in scGPT).
- Error is high at age extremes (over 90). Evaluation mixes classification into age bins with regression.

## 3. Gaps a CPU-only, 2-week study could fill
1. **Donor age with TranscriptFormer (TF-Sapiens vs TF-Exemplar) and UCE.** I found no published donor-age evaluation of either. TF is in 2025-11-08; UCE is only in 2023-12-15. Compare against scVI, NMF-200, PCA/HVG and pseudobulk-expression baselines, using ridge or elastic-net on donor-level mean embeddings.
2. **A leakage and covariate audit of the Census embeddings.** Quantify how much age signal Census scVI loses by modelling donor as batch, compared with TF. Also show how much the development-stage-supervised Geneformer inflates age results, for example by contrasting within-dataset and leave-one-dataset-out results. This is a short, honest and useful paper.
3. **Leave-dataset-out vs leave-donor-out generalization** across Census human datasets with adult ages. This tests whether "age signal" is really dataset identity.
4. **Zero-shot cross-species age transfer in the shared TF-Exemplar space.** Train on mouse age (in months) and test on human rank correlation, or the reverse, against an ortholog-matched HVG baseline.
5. **Release drift.** Check whether scVI age-probe performance is stable across Census releases 2024-07, 2025-01 and 2025-11 on the same donors.

**Feasibility:** this needs only linear probes on about 50–2048 dimensions, with roughly 100–300 cells per donor across a few thousand donors. That fits in 15 GB of RAM on 4 CPUs if rows are read by soma_joinid.

**Novelty risk:** before committing to an angle, check the full texts of Kendiukhov 2026 and the 2026 aging-scFM benchmark to see whether they already cover TranscriptFormer, UCE or Census embeddings. That needs biorxiv.org, zenodo.org, pmc.ncbi.nlm.nih.gov or arxiv.org to be allowed in this session's network settings.