# Methodological pitfalls and evaluation practice in aging clocks: survey report

**How this was done:** 19 web searches. Every attempt to open a page directly failed because the hosts don't resolve from this session (link.springer.com, pmc.ncbi.nlm.nih.gov, arxiv.org). Everything below therefore comes from search-result snippets and abstracts. I did not read any methods sections, so treat specific numbers marked [unverified] with caution.

## 1. Key papers

### A. Single-cell / transcriptomic clocks (the closest competitors)
- **scAgeClock** (Xie et al.). bioRxiv 2025.08.29.673183; npj Aging 2026, https://www.nature.com/articles/s41514-026-00379-5. Code: github.com/gangcai/scageclock.
  - Method: a gated multi-head-attention neural network that predicts age for each cell.
  - Data: CELLxGENE Census 2024-07-01, 10–16M cells, more than 40 tissues, more than 400 cell types. Sequencing assay is a categorical input feature.
  - Result: a review reports MAE of about 2 years for the best cell type and r > 0.9 across 17 tissue–cell types [secondhand, unverified].
  - **Unknown:** whether train/test were split by donor.
  - **Most direct overlap with a Census-based project.**
- **IDEAL-Age** (Genome Biology 2026, https://link.springer.com/article/10.1186/s13059-026-04188-7; bioRxiv 2025.12.25.696528 as "Ensemble-DeepSets").
  - Method: treats each donor as an unordered set of cells (DeepSets) and predicts age at the donor level.
  - Benchmarked the pretrained scAgeClock. Some datasets had to be excluded because scAgeClock requires a known assay token. This is a concrete portability limitation.
- **Zakar-Polyák et al.**, "Profiling the transcriptomic age of single-cells in humans," Communications Biology 7:1397 (2024), https://www.nature.com/articles/s42003-024-07094-5.
  - Method: cell-type-specific clocks for individual cells.
  - Data: about 1.06M blood cells from 508 donors aged 19–75.
  - Result: predicted age tracks senescence and is shifted by COVID-19; embryo cells look rejuvenated.
- **sc-ImmuAging** (Li, Xu, Netea, Li et al.), Nature Aging 2025, https://www.nature.com/articles/s43587-025-00819-z.
  - Data: 5 public PBMC datasets, 1,081 healthy Europeans aged 18–97.
  - Method: LASSO, random forest and PointNet clocks for 5 immune cell types. Test set is a held-out 20% of *individuals*, i.e. split by donor.
  - Result: monocyte age acceleration in COVID-19; effects of BCG vaccination.
- **Buckley et al.**, Nature Aging 3:121–137 (2023), PMC10154228.
  - Data: mouse subventricular zone, 28 mice, 21k cells.
  - Method: lasso / elastic-net clocks per cell type. "BootstrapCell" pseudocells are made by pooling 15 cells of the same cell type from one animal.
  - Result: parabiosis and exercise rejuvenate cells; the authors claim the clocks transfer to other cohorts, brain regions and species.
- **Muralidharan et al.**, human brain cell-type clocks from single-nucleus RNA-seq, Advanced Science 2025 (PMID 40878446; bioRxiv 2025.02.28.640749).
  - Result: bootstrapped-pseudobulk clocks beat single-cell clocks, with higher r and lower MAE. Results across external cohorts were mixed: in one cohort the single-cell clocks were significant and the pseudobulk clocks were not.
- **PBMC single-cell clocks** (Scientific Reports 2024, per the snippet [venue unverified]).
  - Result: generalized to one external dataset (Yoshida et al.) but **not to the others**.
- **Pasta** transcriptomic clock, Advanced Science 2026, https://advanced.onlinelibrary.wiley.com/doi/full/10.1002/advs.76740.
  - Method: tested resolution by pseudobulking 1 to 1,024 cells. Useful design for a resolution/accuracy curve.
- **CpGeneAge** (bioRxiv 2025.06.26.661785).
  - Data: pseudobulk from AIDA (hosted on CELLxGENE).
  - Method: normalized counts per donor sample to reduce batch effects.

### B. Foundation-model embeddings and age
- **Kendiukhov**, "Inflammation-linked aging signals in frozen single-cell foundation models: donor-aware detection and robustness testing," Biogerontology 2026 (PMID 42509463; https://link.springer.com/article/10.1007/s10522-026-10471-8).
  - Data: frozen scGPT and Geneformer embeddings; 5 PBMC datasets, about 2,000 donors, 4–5M cells.
  - Result: best **donor-aware** balanced accuracy is only 0.384. The signal sits in TNF/NF-κB and IFN-γ pathways.
  - A related snippet says the frozen models **did not beat a gene-expression PCA baseline**. Another figure caption says most of the apparent advantage vanished under donor-aware evaluation [versions differ].
  - **Direct prior work on "donor leakage plus foundation-model embeddings" for PBMC.**
- **"Simple models outperform single-cell foundation models on downstream benchmarks,"** arXiv 2602.16696 (2026). General context, not age-specific.

### C. Benchmarks and resources
- **Biolearn** ("A unified framework for systematic curation and evaluation of aging biomarkers"), Nature Aging 5, Nov 2025 (bioRxiv 2023.12.02.569722).
  - Harmonizes 39 epigenetic, transcriptomic and clinical biomarkers.
  - Headline: accuracy at predicting chronological age **does not correlate** with mortality prediction (R = 0.12, P = 0.67).
- **ComputAgeBench** (Skoltech/AIRI), KDD 2025 (bioRxiv 2024.06.06.597715).
  - Evaluates 13 DNA-methylation clocks on whether they predict higher age in patients with defined conditions versus healthy controls.
  - Benchmark datasets are kept out of every clock's training data.
  - 46 training datasets; Python library `computage`.
  - **Methylation only.**
- **ClockBase** (Gladyshev lab), bioRxiv 2023.02.28.530532.
  - Started with about 200k methylation samples. The later "ClockBase Agent" version has about 2.05M GEO samples, including RNA-seq, and 4 transcriptomic clocks. Publication status unverified.
- No benchmark covering **single-cell** clocks across datasets with donor-level splits was found.

### D. Critiques and causal clocks
- **Ying et al.**, "Causality-enriched epigenetic age uncouples damage and adaptation," Nature Aging 2024, https://www.nature.com/articles/s43587-023-00557-0.
  - Method: Mendelian randomization identifies 20,509 causal CpGs, which give the CausAge, DamAge and AdaptAge clocks.
  - Result: DamAge tracks mortality and falls during reprogramming; AdaptAge tracks longevity.
- **Kriukov et al.**, "Do we actually need aging clocks?", npj Aging 12:15 (Dec 2025), PMC12820280.
  - Argues that clocks must be shown to beat expert risk scores, direct outcome predictors and large health models.
- **Rutledge, Oh & Wyss-Coray**, "Measuring biological age using omics data," Nature Reviews Genetics 23:715–727 (2022). A critical review of what omics clocks can actually measure.
- **Probabilistic inference of epigenetic age acceleration from cellular dynamics** (PMC11485233; bioRxiv 2023.03.01.530570).
  - Global methylation drift confounds age-acceleration residuals; the authors model acceleration and bias as separate components.
  - Also notes that residuals have lower reliability (ICC) than predicted age itself.
- **Brain-age literature on residual bias** (the issue transfers directly to clocks):
  - Smith et al., NeuroImage 2019: even with *no* real age signal, the age gap is a linear function of age.
  - de Lange & Cole, "Commentary: Correction procedures in brain-age prediction," NeuroImage: Clinical 26:102229 (2020), PMC7049655.
  - de Lange et al., "Mind the gap" (UCL eprint 10146010): metrics depend on the variance of predictions and on train/test age differences. Bias-corrected metrics inflate the apparent accuracy of poor models.
  - Le et al. 2018 / Liang et al. 2019: regression dilution versus regression toward the mean.
  - Skewed-loss correction (PMC7615262) and correlation-constrained regression (PMC7930839).
- **Sex effects:** blood methylation studies report faster male age acceleration, and most sex-dependent age trajectories are on the X chromosome. Findings depend on which measure is used. Sources are in the search results but I did not attribute individual papers precisely.
- **Training-set size:** one study subsampled training sets from 25 to about 2,750 samples, stratified by age, sex and tissue (PMC10944965, likely). The curve itself was not retrieved.

## 2. Open problems and limitations (stated or evident)
1. **Donor leakage is not handled consistently.** Several single-cell clocks report cell-level metrics, and snippets for some of them show no grouped cross-validation (e.g. 5-fold elastic net on PBMC). For scAgeClock, the largest Census-trained clock, the donor-split design could not be confirmed. Donor-level correlations are much higher than cell-level ones, so it matters which level is reported.
2. **Cross-dataset generalization is weak.** Single-cell PBMC clocks failed on most external datasets, and brain results were mixed. Assay or protocol tokens (as in scAgeClock) tie a model to the technologies it was trained on.
3. **Age is confounded with dataset/batch.** In atlas collections each dataset covers a narrow age band, so a model can learn which dataset a cell came from instead of its age. No one has published a quantification of this for CELLxGENE.
4. **Residual / age-gap bias.** Age acceleration is routinely defined as a residual, but the bias corrections debated in brain-age work are rarely applied or discussed in single-cell clocks.
5. **Chronological accuracy is not biological relevance.** Biolearn shows accuracy is uncorrelated with mortality prediction, and Kriukov et al. demand comparison against baselines.
6. **Unresolved choice of resolution** (single cell vs pseudocell vs pseudobulk) and of **how many donors** are needed. No published donor-count learning curves exist for single-cell clocks.
7. **Foundation-model embeddings** carry only a weak age signal under donor-aware evaluation and may not beat PCA. This has been tested only for PBMC with scGPT and Geneformer.
8. Benchmarks such as ComputAgeBench and Biolearn cover methylation and bulk data; there is **no equivalent for single-cell clocks**.

## 3. Gaps a small CPU-only study could fill (Census data, about 2 weeks)
- **G1. Leakage audit.** For one or two tissues (e.g. blood, lung), compare random cell-level splits, donor-grouped splits and dataset-held-out splits, using the same models (ridge or elastic net on HVGs, and on the Census scVI, Geneformer and UCE embeddings). Report how much each split design inflates MAE and r. Feasible with linear models on CPU.
- **G2. Dataset–age confounding index.** Train a classifier to predict dataset ID from age bins, or measure how far age predictions collapse to each dataset's mean age. Add a "dataset-only" baseline that predicts each dataset's mean donor age, and show what fraction of clock performance it already explains.
- **G3. Embedding comparison with leave-one-dataset-out validation.** Precomputed Census embeddings vs PCA vs HVG pseudobulk, all with donor-level aggregation. This extends Kendiukhov beyond PBMC and beyond scGPT/Geneformer, and tests whether the "simple beats foundation model" result holds for age.
- **G4. Resolution and donor-count learning curves.** Vary pseudobulk size (1 to N cells) and number of training donors, with donor-grouped validation. Gives practical guidance on how many donors a clock needs.
- **G5. Residual-bias diagnostics.** Show that the age-acceleration residuals of single-cell clocks correlate with chronological age and with dataset, and apply the corrections from the brain-age literature. Optionally, permute the donor age labels to reproduce the Smith et al. artefact on real single-cell data.
- **G6. Confounding by sex, and by age-distribution imbalance across datasets.** Use stratified and reweighted evaluation.

**Novelty caution:** before final framing, check scAgeClock's split design (npj Aging full text / GitHub) and Kendiukhov 2026 for overlap with G1 and G3. Both can be opened only if the session's network settings allow link.springer.com, pmc.ncbi.nlm.nih.gov, nature.com and arxiv.org.