# Survey: single-cell and single-nucleus transcriptomic aging clocks (as of 2026-12-17)

**How this was gathered:** 22 WebSearch queries (standard and extended). WebFetch could not reach pmc.ncbi.nlm.nih.gov, www.ncbi.nlm.nih.gov or arxiv.org because they are outside this session's allowed network domains. Only github.com fetched. So the details below come from search snippets and abstracts, not full texts. Exact metrics such as per-cell-type MAE were mostly **not** retrievable and should be checked before citing.

## 1. Key papers

**Mouse / foundational**
- **Buckley, Sun, …, Brunet. "Cell-type-specific aging clocks to quantify aging and rejuvenation in neurogenic regions of the brain." Nature Aging 2023;3:121–137.** https://link.springer.com/article/10.1038/s43587-022-00335-4
  - Data: 10x scRNA-seq of the subventricular zone (SVZ) from 28 male mice, aged 3.3–29 months, in 4 cohorts (about 21k cells).
  - Model: one lasso / elastic-net clock per cell type, predicting chronological age and also a "biological age" defined by neural stem cell proliferation.
  - "BootstrapCell": each pseudocell is 15 cells sampled at random, with 100 pseudocells per cell type per animal.
  - Validation: train on 3 cohorts, test on the 4th. Performance reported as sample-level Pearson R. They also compared against naive pseudobulk + lasso.
  - Interventions: heterochronic parabiosis and exercise reverse transcriptomic age, but in different ways. The clocks are reported to transfer to other brain regions and other species.
- **Sun et al. (Brunet lab). "Spatial transcriptomic clocks reveal cell proximity effects in brain ageing." Nature 2025;638:160–171.** https://ideas.repec.org/a/nat/nature/v638y2025i8049d10.1038_s41586-024-08334-8.html
  - MERFISH panel of 300 genes; about 4.2M cells (preprint) or 2.3M cells (later version) across 20 ages.
  - Interventions: exercise and partial reprogramming.
  - Finding: T cells age their neighbours (likely via IFN-γ) and neural stem cells rejuvenate theirs.
- **Mao et al. "SCALE: a transcriptome-based single-cell biological age model and resource for tissue-specific aging measures." Genome Research 2023;33:1381.** https://genome.cshlp.org/content/33/8/1381
  - Feature selection starts from a curated set of aging genes; applied to Tabula Muris Senis (TMS) across more than 20 tissues.
  - Critique the authors make: earlier single-cell clocks generalize poorly beyond the cell types they were trained on.
- **"Predicting murine age across tissues and cell types using single cell transcriptome data." bioRxiv 2022 (10.1101/2022.10.19.512922).** https://www.biorxiv.org/content/10.1101/2022.10.19.512922.full.pdf
  - One age classifier across tissues and cell types: trained on 33,785 cells from 11 tissues, tested on 23,675 cells including unseen mice and tissues. Accuracy figures not retrieved.
- **Stanley et al. "Microglia single-cell RNA-seq enables robust and applicable markers of biological aging." Aging Cell 2025 (10.1111/acel.70095); preprint bioRxiv 2024.10.05.616811.** https://www.biorxiv.org/content/10.1101/2024.10.05.616811.full.pdf
  - Compares four featurizations: cell-type frequency, single-cell summaries, pseudobulk, and one more not identified in snippets.
  - Mouse data: 34,700 microglia from 47 samples (41 donors). Signals were checked against bulk RNA-seq.
- **Trapp, Kerepesi, Gladyshev. "scAge." Nature Aging 2021;1:1189–1201.** https://www.nature.com/articles/s43587-021-00134-3.pdf
  - Methylation, not transcriptomic. Uses a per-cell maximum-likelihood age over sparse, binary CpG calls.
  - Shows cell-to-cell heterogeneity and a rejuvenation event in early embryogenesis.
  - Related: scEpiAge (Nature Communications 2024), a methylation clock for mouse blood.

**Human blood / immune**
- **Zakar-Polyák, Csordas, Pálovics, Kerepesi. "Profiling the transcriptomic age of single-cells in humans." Communications Biology 2024 (10.1038/s42003-024-07094-5).** https://eprints.sztaki.hu/10819/
  - About 1.06M blood cells from 508 donors aged 19–75; cell-type elastic-net clocks.
  - Applied to COVID-19 and embryo cells and linked to senescence. No public code (according to a TU Delft replication thesis).
- **Li et al. (Y. Li, Netea, Illig). "Single-cell immune aging clocks reveal inter-individual heterogeneity during infection and vaccination" (sc-ImmuAging). Nature Aging 2025 (10.1038/s43587-025-00819-z).** https://twincore.de/publications/single-cell-immune-aging-clocks-reveal-inter-individual-heterogeneity-during-infection-and-vaccination
  - Data: PBMCs from 1,081 healthy Europeans aged 18–97, pooled from 5 datasets.
  - Clocks for monocytes, CD4 T, CD8 T, NK and B cells, using LASSO, random forest and PointNet.
  - Validation: donor-level 80/20 split (864 train / 217 held out) plus an external set of 42 people.
  - Findings: monocyte age acceleration in COVID-19 that fades in recovery; CD8 T-cell rejuvenation after BCG vaccination in people with high baseline interferon gene expression.
  - Code: GitHub CiiM-Bioinformatics-group/scImmuAging.
- **Tomusiak, Lore, …, Verdin. "Tictock: single-cell transcriptomics reveal intrinsic and systemic T cell aging in COVID-19 and HIV." Aging (Albany NY) 2026.** https://www.aging-us.com/article/206353/text (preprint bioRxiv 2024.10.30.621198)
  - About 2M blood cells; classifies a cell into one of 6 T-cell subsets, then applies that subset's age model.
  - Separates **systemic (compositional)** aging from **intrinsic** aging; the test set was 50 donors.
  - The authors state it is not a global PBMC age predictor.
  - Findings: naive CD8 T cells look accelerated in COVID-19; T-cell composition is stable in treated HIV.
- **IDEAL-Age (formerly Ensemble-DeepSets). bioRxiv 10.64898/2025.12.25.696528; possibly Genome Biology 2026 (10.1186/s13059-026-04188-7), not confirmed.** https://github.com/Lzcstan/IDEAL-Age
  - DeepSets-attention over cells plus an AutoGluon ensemble that predicts donor age, on 4 PBMC datasets.
  - **The authors admit the gain over a pseudobulk baseline is "quantitatively modest."**
- Independent replications:
  - TU Delft MSc thesis, "Improving single-cell transcriptomic aging clocks": reimplements elastic net / LightGBM on AIDA PBMCs; cross-cohort generalization stays hard. https://repository.tudelft.nl/file/File_996df35a-73e6-4c98-ab26-2a855093743f
  - Aarhus BiRC MSc 2026: LASSO trained on OneK1K and tested on the Sound Life cohort; links CMV to CD8 acceleration.

**Human tissue**
- **Muralidharan, Zakar-Polyák, et al. "Human brain cell-type-specific aging clocks based on single-nuclei transcriptomics." Advanced Science 2025 (10.1002/advs.202506109).** https://www.biorxiv.org/content/10.1101/2025.02.28.640749v2.full
  - Prefrontal cortex snRNA-seq: 31 donors aged 18–94, 73,941 nuclei.
  - Single-cell and bootstrapped-pseudobulk clocks for 6 cell types; applied to schizophrenia and other disorders.
  - **On the external Velmeshev data, only 15–40% of results matched the single-cell clocks' trends.**
- **"Cellular hallmarks and aging clock of the human lung parenchyma." Nature Communications 2026 (10.1038/s41467-026-75427-5).** https://www.nature.com/articles/s41467-026-75427-5
  - scRNA-seq of 184 samples plus 70 spatial samples. Models built on age-associated modules (interferon, OXPHOS) and claimed to beat bulk-trained models.
  - Companion atlas: "cell type dyssynchrony and increased transcriptional entropy," Nature Communications 2026. https://www.nature.com/articles/s41467-026-68810-9
  - Citation metadata was inconsistent across sources; verify.

**Pan-tissue, foundation models and LLMs**
- **scAgeClock. bioRxiv 2025.08.29.673183** (possibly npj Aging 2026, unconfirmed). https://www.biorxiv.org/content/10.1101/2025.08.29.673183.full.pdf
  - Gated multi-head attention network **trained on normal-tissue human cells from CZ CELLxGENE**; ships MLP, elastic-net and XGBoost alternatives (`pip install scageclock`).
  - Top genes: ribosome, translation, defence response.
  - **So "train a clock on the Census" is already done.**
- **Sehgal. "Universal single-cell transcriptomic aging clock powered by LLMs…" Innovation in Aging 2025 conference abstract (10.1093/geroni/igaf122.4305).**
  - Cells are encoded as gene-ranked sequences and a pretrained language model is fine-tuned to predict age. Abstract only; claims unverified.
- **Kendiukhov. "Inflammation-linked aging signals in frozen single-cell foundation models: donor-aware detection and robustness testing." Biogerontology 2026 (10.1007/s10522-026-10471-8).** https://link.springer.com/article/10.1007/s10522-026-10471-8
  - Frozen scGPT and Geneformer, probed with donor-held-out decoding and sparse autoencoders, on 5 PBMC cohorts (about 4–5M cells, about 2,000 donors).
  - Age signal sits in NF-κB / IFN-γ modules.
  - **A PCA baseline matches or beats the best foundation-model probe in all 5 cohorts.**
  - **This is the closest prior work to any "Census embeddings" idea.**
- **Aging-scFM-Benchmark (GitHub, xiaomin820).** https://github.com/xiaomin820/Aging-scFM-Benchmark
  - 10 single-cell foundation models against aging-specific methods and baselines, on 5 tasks including age prediction, with validation across donors and datasets.
  - The page names no paper, no datasets and no results. **An unpublished, overlapping competitor.**
- **"Single-cell foundation models identify shared and divergent transcriptomic signatures of aging across invertebrates and mammals." bioRxiv 10.64898/2026.07.24.740647.**
  - scGPT and Geneformer fine-tuned on 1.3M cells from fly, worm, mouse and human for a 3-class young/middle/old task: about 79–81% accuracy.
  - Masking ribosomal genes drops accuracy by 22–28 points.
- **Alipour. "Disjointed aging-associated transcriptomic changes and local cell-type fraction shifts across mammals and invertebrates." arXiv 2612.19563 (q-bio.GN, posted about 5 days ago).**
  - The age signal is "local": within a cell type or tissue, not consistent across species.
  - Only 39 of 577 cell-type fraction shifts were significant.
- Also seen, title only: "Simple models outperform single-cell foundation models on downstream benchmarks," arXiv 2602.16696. Content not checked.

## 2. Open problems and limitations, stated or evident

1. **Generalization across studies is poor and rarely measured.** The brain external match rate was 15–40%. PBMC clocks generalized to only some external sets. A search found no systematic leave-one-dataset-out benchmark for human single-cell clocks.
2. **Inconsistent and leaky validation.** Schemes in use include cross-cohort (Buckley), donor 80/20 (sc-ImmuAging), small donor test sets (Tictock, n=50) and plain k-fold (theses). Leakage at the level of dataset, assay or batch is seldom controlled.
3. **Modest gains from deep or foundation models over pseudobulk linear models or PCA.** Stated directly by IDEAL-Age and Kendiukhov.
4. **Composition confounding.** Only Tictock explicitly separates intrinsic aging from compositional aging, and only for T cells.
5. **Ribosomal / translation genes dominate.** Reported by scAgeClock and the scFM preprint. This raises the question of whether clocks track biology or technical factors such as library size and dissociation stress (an inference, not a stated finding).
6. **Few tissues, mostly blood.** Solid-tissue human clocks exist for prefrontal cortex and lung only. Rejuvenation tests are almost entirely in mouse brain (parabiosis, exercise, partial reprogramming), and in humans are limited to infection and BCG.
7. **Weak transfer between mouse and human.** Alipour reports discordant gene directions across species.
8. **Coarse or heterogeneous age labels in atlases.** CELLxGENE `development_stage` uses ontology terms that mix exact years with decades or ranges. This point is my own knowledge of the Census schema, not a finding from these papers; check it against the data.

## 3. Gaps a CPU-only, 2-week, Census-based study could fill

- **A. Leave-one-dataset-out benchmark of donor-age prediction.** Use the Census's *precomputed* embeddings (scVI, Geneformer, UCE, and any others actually hosted; verify) against an HVG-pseudobulk elastic net and a PCA baseline.
  - Ridge or elastic net on donor × cell-type pseudobulks of the embeddings is cheap on CPU.
  - Report MAE / r under random-cell, donor-grouped and dataset-grouped splits to *quantify leakage inflation*.
  - Must clearly differ from Kendiukhov (PBMC only, scGPT/Geneformer, mechanistic) and from Aging-scFM-Benchmark (unpublished): multi-tissue, Census-native embeddings, dataset-level holdout.
- **B. Tictock-style decomposition of compositional vs intrinsic aging across many tissues.** Compare a donor-age model on cell-type proportions alone, one on within-type pseudobulk alone, and one on both, per tissue. This generalizes Tictock beyond T cells.
- **C. Robustness and confounding audit.** Measure how much clock accuracy survives after removing ribosomal and mitochondrial genes, regressing out library size, or restricting to a single assay (10x 3' v3). Compare learned age directions with technical axes.
- **D. Label-noise-aware evaluation.** Treat decade-level `development_stage` labels as interval-censored or ordinal targets, and measure how label granularity limits achievable MAE.
- **E. Cross-species transfer.** Map mouse to human with one-to-one orthologs and test whether cell-type clocks trained on Tabula Muris Senis (mouse, in the Census, using rank-based features) rank human donors by age, compared with Alipour's "local signal" claim.
- **F. External re-scoring of published clocks.** If the packages and weights are installable from PyPI or GitHub, score scAgeClock and sc-ImmuAging on held-out Census datasets for an independent generalization test.

**Novelty risk:** directions A and C overlap partly with Kendiukhov 2026 and the Aging-scFM-Benchmark repository, so they should be positioned as multi-tissue, dataset-held-out and Census-reproducible. B, D and E look the least crowded based on these searches.