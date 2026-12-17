# ML-for-aging landscape (2025–2026) and MBZUAI comp-bio fit

**Access caveat:** WebFetch could not reach arxiv.org, nature.com, pmc.ncbi.nlm.nih.gov or mbzuai.ac.ae (DNS blocked in this session). Everything below comes from 16 WebSearch result snippets and summaries. I did not read any full texts. Numbers marked (snippet) need checking against the paper before you cite them.

## 1. Key papers found

**A. Single-cell transcriptomic aging clocks (CROWDED)**
- **scAgeClock** (Xie G. et al.), bioRxiv 10.1101/2025.08.29.673183 (Aug 2025), apparently published in npj Aging 2026 (https://www.nature.com/articles/s41514-026-00379-5). Gated multi-head-attention network trained on **CELLxGENE Census** data: more than 16M cells, 40+ tissues, 400+ cell types, `is_primary_data=True`. It uses assay, tissue, sex and cell type as covariates. Reports better accuracy than baselines; the exact MAE was not in the snippets. A PyPI package `scageclock` also includes elastic net, XGBoost and CatBoost. **This directly occupies "build a Census-wide single-cell age clock".**
- **Human brain cell-type-specific clocks** (Muralidharan et al.), bioRxiv 10.1101/2025.02.28.640749, later Advanced Science 2025. Prefrontal-cortex snRNA-seq, 31 donors aged 18–94, about 74k nuclei. Single-cell clocks validated poorly (r 0.22–0.54). Bootstrapped-pseudobulk clocks did better (r 0.78–0.89, MAE 8.5–11 y) (snippet). Clock genes were mostly specific to each cell type.
- **IDEAL-Age**, bioRxiv 10.64898/2025.12.25.696528 (v2 2026). Interpretable deep single-cell clock tested on 3 external sets, with z-scoring for batch effects.
- **Universal single-cell clock powered by LLMs** (Sehgal), PMC12761493, Dec 2025, which appears to be a conference abstract. Turns cells into "cell sentences" and fine-tunes an LLM. Claims state-of-the-art accuracy and names target genes; no data in the excerpt.
- **Earlier anchors:** a Communications Biology 2024 paper built cell-type clocks from CELLxGENE (s42003-024-07094-5). It reported MAE about 8.75 y and r about 0.49, and single-cell clocks sometimes gave *negative* correlation on external data, while a cell-proportion clock generalized better (snippet). Others: sc-ImmuAging (1,081 samples), SCALE (Genome Res 2023).

**B. Foundation models (FMs) and aging (HOT, quickly getting crowded)**
- **Inflammation-linked aging signals in frozen single-cell FMs** (Kendiukhov), Biogerontology July 2026, https://link.springer.com/article/10.1007/s10522-026-10471-8. Donor-aware probes on frozen scGPT and Geneformer across 5 cohorts. The signal beats chance, but **50-PC PCA on raw expression matches or beats the best FM probe in all 5 cohorts**. Matching cell-type composition shrinks the effect about 3x.
- **Systematic technical noise and aging representations in pretrained single-cell models**, ScienceOpen preprint, Apr 2026 (https://www.scienceopen.com/hosted-document?doi=10.14293%2FPR2199.003457.v1). Adds controlled technical noise and measures how the age and inflammation representations shift.
- **"Sufficient but Not Necessary: the age readout of a frozen single-cell FM…"** (Feng), SSRN Aug 2026, https://papers.ssrn.com/sol3/papers.cfm?abstract_id=7242778. Dropping curated aging genes barely changes donor-held-out age AUROC compared with random gene sets.
- **Cross-species FM aging signatures**, bioRxiv 10.64898/2026.07.24.740647. Fine-tunes scGPT and Geneformer on 1.3M cells from invertebrates and mammals; young/mid/old classification accuracy 78.6% and 80.5%.
- **Anti-aging perturbations with scGPT**, IJMS Dec 2025 (doi 10.3390/ijms262411977). Fine-tuned on AgeAnno. A linear model performed nearly as well.
- **"Simple models outperform single-cell foundation models on downstream benchmarks"**, arXiv 2602.16696 (2026). General result, not specific to aging.
- **Interpretability and leakage audit**, arXiv 2602.17532. Assay (10x vs Smart-seq2) can be recovered at AUC 0.96–0.99 and donor identity well above chance. A useful template for confound audits.
- **Not found:** any 2026 age-probe study that uses **UCE or Census-hosted scVI** embeddings.

**C. Cross-species and conservation (just covered, Dec 2026)**
- **arXiv 2612.19563** (Alipour, Dec 2026, q-bio.GN), "Disjointed aging-associated transcriptomic changes and local cell-type fraction shifts across mammals and invertebrates". Uses **Census 2025-11-08**, Tabula Muris Senis, Aging Fly Cell Atlas, GTEx and SEA-AD: 127 human tissue × cell-type units, 416 donors, 7 cohorts. Per-gene age slopes are compared against a donor-permutation null. Agreement within a tissue holds in mouse, fly and worm but **not in human**. The sign result is sensitive to the choice of null.
- **Transcriptomic-damage clock**, bioRxiv 10.64898/2026.06.26.734659. Mouse tissues, with transfer to human blood.

**D. Transcriptional noise and heterogeneity (ACTIVE, contested)**
- **arXiv 2610.19029 / PMC13742742.** Virtual knockouts (the "DKO" deep-learning model) show perturbation-response variability rising with age in human, mouse, fly and worm.
- **Transcriptional dyscoordination**, bioRxiv 10.64898/2026.01.24.701460. A noise-corrected measure; the authors say earlier variability methods missed the trend.
- **GTEx inter-individual variability**, bioRxiv 10.64898/2026.04.14.718522. Variability rises with age and correlates with single-cell noise (rho 0.36). Notes that single-cell studies disagree, partly because of technical noise.
- **Lung aging atlas**, Nat Commun Jan 2026 (s41467-026-68810-9). Entropy and noise increase with age in most cell types.

**E. Generalization and bias**
- arXiv 2603.16377, "Age predictors through the lens of generalization, bias mitigation, and interpretability" (2026). I saw the title only.
- MDPI Cells 2026 review of immune aging clocks. Names batch effects across platforms, composition confounding and poor generalization as the main problems.

## 2. Open problems and limitations (stated or evident)
1. **Generalizing across datasets and assays.** Single-cell clocks often fail on external cohorts (Comms Bio 2024; TU Delft thesis; brain-clock validation r ≤ 0.54). In Census, donor age is likely confounded with dataset, assay and tissue because many datasets cover narrow age bands. No 2025 paper found handles batch, donor leakage and cross-dataset transfer together.
2. **Frozen FMs vs simple baselines.** Kendiukhov, Feng and arXiv 2602.16696 all find that PCA or linear models match FMs. The comparison has only been made for scGPT and Geneformer on a few cohorts.
3. **Composition vs intrinsic change.** Composition matching shrinks the FM age signal about 3x. A proportion clock generalized better. No search result tied composition changes to a clock across many human organs; this looks open.
4. **Noise and aging is unsettled** because of technical-noise confounding.
5. **Fairness across ancestry and sex** is not addressed in the single-cell clocks found.

## 3. Gaps a 2-week CPU-only Census study could fill (ranked)

**G1 (recommended): a confound-aware benchmark of Census-hosted embeddings for donor age.** Compare precomputed scVI, Geneformer, UCE and any other Census embeddings against PCA/HVG and random-projection baselines. Use (a) donor-held-out splits, (b) **leave-one-dataset-out** splits, and (c) "metadata-only" baselines: predict age from dataset ID, assay, tissue and cell-type composition alone. Report how much "age signal" survives once dataset and composition are controlled.
- *Novelty:* UCE and scVI are untested for age. Leave-one-dataset-out at Census scale is not done in the frozen-FM papers found.
- *Feasibility:* Linear and GBM probes on pseudobulk or sampled cells run fine on CPU.
- *Risk:* Kendiukhov and Feng are close. Position this as the cross-dataset and confound extension and cite them prominently.

**G2: an ancestry- and sex-stratified audit of single-cell clocks.** Census has `self_reported_ethnicity` and `sex`. Test whether error and age-acceleration differ by group after donor-held-out training. This fits Medvedeva's work on ancestry disparity and age-related disease. *Uncertain:* there may be too few non-European donors once you filter by tissue.

**G3: composition vs intrinsic clocks across many organs.** Compare a clock built from cell-type proportions only, one from within-cell-type pseudobulk, and a combined one, per tissue, with dataset-held-out evaluation. The search found this unaddressed at multi-organ scale.

**Avoid:**
- Another Census-wide age clock (scAgeClock).
- Mouse–human or cross-species conservation (arXiv 2612.19563, Dec 2026; bioRxiv 2026.07.24.740647).
- Fine-tuning FMs (no GPU).
- Single-cell noise metrics unless you control for technical noise rigorously.

## 4. MBZUAI Computational Biology faculty (from search snippets of mbzuai.ac.ae pages; not fetched directly)
- **Eran Segal**: Dean, Biological & Life Sciences Division; department chair. Human Phenotype Project, biological age, GluFormer (glucose FM). Co-author of **arXiv 2510.12384**, "Phenome-Wide Multi-Omics Integration Uncovers Distinct Archetypes of Human Aging" (Oct 2025, MBZUAI): a multi-omics aging clock on about 10k HPP adults aged 40–70, plus clustering into aging subtypes. **Strongest aging alignment.**
- **Imran Razzak** (Assoc. Prof.): GenMI lab. Multimodal medical AI, medical imaging, federated learning. Co-author of 2510.12384.
- **Eduardo Beltrame** (Asst. Prof.): single-cell omics methods, scalable ML, spatial transcriptomics, clinical cohort integration. **Strong fit for G1 and G3.**
- **Yulia Medvedeva** (Asst. Prof.): genomics and single-cell transcriptomics of type 2 diabetes across ancestries; disease disparity, age-related disease, multi-omics integration. **Fit for G2.**
- **Nataša Pržulj** (Prof.): network biology (graphlets), multi-omics data fusion, precision medicine.
- **Aziz Khan** (Asst. Prof.): (epi)genomics, gene regulation in cancer, ML, software.
- **Bin Zhang** (Asst. Prof.): AI for multi-omics, gene regulation, antigen presentation.
- **Jun Wen** (Asst. Prof.): genetics, pharmacogenomics, EHR, disease risk prediction.
- **Affiliated or visiting:** Yu Li, Igor Jurisica, Georgios Pavlopoulos, Rosario Perez. **Nikos Kyrpides** is reported as a new professor (news item). Rosters differ between pages; uncertain.
- **Deadlines:** the MSc page snippet showed Feb 27, 2026 (probably last cycle) and the PhD page showed Dec 15, 2026. **Check the current MSc deadline.**

Sources: the URLs listed inline above, plus MBZUAI pages mbzuai.ac.ae/?p=30808, /study/faculty/{aziz-khan, natasa-przulj, jun-wen, bin-zhang, imran-razzak}, and /news/what-it-takes-to-study-human-biology-at-scale.