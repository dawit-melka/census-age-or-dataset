# Cross-tissue and cross-cell-type aging signatures: literature survey (as of 2026-12-17)

**Access note:** WebFetch could not reach nature.com, elifesciences.org, pmc.ncbi.nlm.nih.gov or arxiv.org (DNS blocked in this session). Everything below comes from search-result snippets and abstracts, not full texts. Anything marked (uncertain) needs checking before it is cited.

## 1. Key papers

**Mouse and rat atlases**
- **Tabula Muris Senis.** "A single-cell transcriptomic atlas characterizes ageing tissues in the mouse." *Nature* 583:590–595, 2020. https://www.nature.com/articles/s41586-020-2496-1
  - Data: FACS/Smart-seq2 and 10x data from 23 tissues across the mouse lifespan. The cell count differs by version (356k cells in the paper, about 530k in the bioRxiv preprint).
  - Findings: cell-type-specific changes, shifts in cell-type composition, and immune and senescence signals.
- **Zhang, Pisco, Darmanis, Zou.** "Mouse aging cell atlas analysis reveals global and cell type-specific aging signatures." *eLife* 2021;10:e62293. https://elifesciences.org/articles/62293
  - Method: differential expression in 76 tissue–cell types from Tabula Muris Senis. "Global aging genes" are those that change in more than 50% of tissue–cell types, with concordant direction. These genes feed a single-cell aging score.
  - Results: in most cell types, more aging genes go down than up. Only about 5% of aging genes per cell type overlap GenAge human markers. A reviewer said the claim linking the score to cell turnover was not well supported.
- **SCALE.** "A transcriptome-based single-cell biological age model and resource for tissue-specific aging measures." *Genome Research* 33:1381, 2023. https://genome.cshlp.org/content/33/8/1381
  - Method: tissue-level aging programs for more than 20 Tabula Muris Senis tissues, built from a literature-curated seed gene set.
  - Result: reported to generalize to muscle stem cells, Alzheimer's disease and parabiosis data.
- **Ma et al.** "Caloric Restriction Reprograms the Single-Cell Transcriptional Landscape of Rattus Norvegicus Aging." *Cell* 180:984, 2020. https://www.pubmed.gov/32109414/
  - Data: 210k cells and nuclei from 9 rat tissues.
  - Results: composition shifts with age in every tissue, more than half of them reversed by calorie restriction. Immune cells increase with age, along with pro-inflammatory ligand–receptor signaling.
- **Mouse brain-wide ageing atlas.** "Brain-wide cell-type-specific transcriptomic signatures of healthy ageing in mice." *Nature* 638, 2025. https://www.nature.com/articles/s41586-024-08350-8
  - Data: about 1.2M cells, young versus aged mice only.

**Human atlases and resources**
- **Tabula Sapiens 2.0.** bioRxiv 2024.12.03.626516 (v2, Aug 2025); also listed in *Cell* 2026 (final text not checked). https://www.biorxiv.org/content/10.1101/2024.12.03.626516v2.full
  - Data: more than 1.1M cells from 28 tissues and 24 donors aged 22–74 (7 under 40, 11 aged 40–60, 6 over 60).
  - Analysis: senescent-like cells (CDKN2A+ MKI67−) across 25 tissues. Shared senescence modules, and aging patterns that differ by organ and cell type.
  - Limitation: very few donors for age inference.
- **HuTAge.** Human tissue- and cell-specific ageing signature atlas. *Bioinformatics Advances* 2025. https://pubmed.ncbi.nlm.nih.gov/40248357/
  - Method: combines GTEx bulk data with Tabula Sapiens.
- **Aging Atlas.** Multi-omics database for aging biology. *Nucleic Acids Research* 49:D825, 2021. https://pmc.ncbi.nlm.nih.gov/articles/PMC7779027
  - Content: curated database, including a single-cell module.

**Conserved programs across mammals and species**
- **"Universal transcriptomic hallmarks of mammalian ageing and mortality."** *Nature*, 2026 (DOI s41586-026-10542-3). https://www.nature.com/articles/s41586-026-10542-3
  - Data: more than 11k **bulk** transcriptomes from more than 25 tissues in mouse, rat, macaque and human.
  - Results: conserved aging and mortality signatures. CDKN1A, LGALS3 and GPNMB are tied to mortality in UK Biobank (via a news summary).
  - Gap: this is bulk data, not single-cell.
- **Al Amin, Le, Qin.** "Single-cell foundation models identify shared and divergent transcriptomic signatures of aging across invertebrates and mammals." bioRxiv 10.64898/2026.07.24.740647, Jul 2026. https://www.biorxiv.org/content/10.64898/2026.07.24.740647v1
  - Method: scGPT and Geneformer fine-tuned on 1.3M cells from fly, worm, mouse and human, classifying cells as young, middle or old.
  - Results: 78.6% and 80.5% accuracy. Ribosomal proteins dominate the attributions (RPL12 ranks first). Masking 51 ribosomal-protein genes costs 22–28 points of accuracy.
  - Concern (uncertain): the split appears to be by cell, not by donor, so the accuracy may be inflated by donor leakage.
- **arXiv 2612.19563 (Dec 2026).** "Disjointed aging-associated transcriptomic changes and local cell-type fraction shifts across mammals and invertebrates." https://arxiv.org/abs/2612.19563
  - Method: donor×cell-type pseudobulk age slopes (donors aged 30+, using CELLxGENE cohorts such as a retina atlas). It tests four criteria: transcriptional concentration, cross-cell-type/tissue/species concordance, cell-fraction shifts, and whole-profile drift.
  - Results: **no shared gene-level signature**. Heart shows no clear change with age, and blood donors become more alike. It mentions a companion paper on transport.
  - **This is the closest competitor to a CELLxGENE cross-tissue study.** Read it in full before choosing a topic.
- **Buckley et al.** "Cell-type-specific aging clocks to quantify aging and rejuvenation in neurogenic regions of the brain." *Nature Aging* 2022. https://www.nature.com/articles/s43587-022-00335-4
  - Method: mouse subventricular-zone single-cell clocks.
  - Result: the oligodendrocyte and astrocyte clocks were applied to human middle temporal gyrus snRNA-seq. This is the one documented mouse→human single-cell clock transfer I found, and it was limited.

**Single-cell clocks in humans**
- **"Profiling the transcriptomic age of single-cells in humans."** *Communications Biology* 2024. https://www.nature.com/articles/s42003-024-07094-5
  - Method: cell-type-specific clocks trained on PBMCs only.
- **Muralidharan et al.** "Human Brain Cell-Type-Specific Aging Clocks Based on Single-Nuclei Transcriptomics." *Advanced Science* 2025. https://pmc.ncbi.nlm.nih.gov/articles/PMC12631854/
  - Data: 31 donors aged 18–94, about 74k nuclei.
  - Results: **single-cell clocks performed poorly; bootstrapped pseudobulk clocks did much better** (r ≈ 0.8 for excitatory neurons and OPCs).
- **scAgeClock.** *npj Aging* 12:75, 2026. https://www.nature.com/articles/s41514-026-00379-5 ; code at github.com/gangcai/scageclock
  - Method: gated multi-head attention clock trained on 10–16M CELLxGENE cells from about 40 tissues and 400 cell types. The cell counts differ between versions.
  - Implication: **pan-tissue cell-level age prediction from CELLxGENE is already published.**
- **IDEAL-Age.** bioRxiv 2025.12.25.696528.
  - Method: interpretable donor-level deep-learning ensemble on PBMCs, compared against pseudobulk baselines.

**Foundation-model embeddings and age**
- **Kendiukhov.** "Inflammation-linked aging signals in frozen single-cell foundation models: donor-aware detection and robustness testing." *Biogerontology* 27:132, 2026. https://link.springer.com/article/10.1007/s10522-026-10471-8
  - Data: frozen scGPT and Geneformer embeddings on 5 PBMC cohorts (4–5M cells, about 2,000 donors).
  - Results: the age signal beats a permutation null but **does not beat PCA on expression**. Best donor-aware balanced accuracy is 0.384 (4 classes). Sparse-autoencoder features converge on TNF/NF-κB and IFN-γ programs.
- **John Feng.** "Sufficient but Not Necessary: The Age Readout of a Frozen Single-Cell Foundation Model Is Redundant and Is Not Carried by Canonical Aging Genes." SSRN preprint. https://papers.ssrn.com/sol3/papers.cfm?abstract_id=7242778
  - Result: removing the top 1,600 genes leaves the age readout within its random null.
- **Kedzierska et al.** "Zero-shot evaluation reveals limitations of single-cell foundation models." *Genome Biology* 2025. https://link.springer.com/article/10.1186/s13059-025-03574-x
  - Result: zero-shot scGPT and Geneformer embeddings are often worse than HVG, scVI or Harmony embeddings.

**Transcriptional noise and cell identity**
- **Marti, Chu, Quake.** "Aging causes changes in transcriptional noise across a diverse set of cell types." bioRxiv 2022.06.23.497402. https://www.biorxiv.org/content/10.1101/2022.06.23.497402
  - Method: a calibrated technical-noise model applied to Tabula Muris Senis.
  - Results: thousands of genes change in noise with age, in both directions. Noise falls in oxidative phosphorylation genes and rises in antigen-presentation genes.
  - Status: peer review not confirmed.
- **Ibañez-Solé et al.** "Lack of evidence for increased transcriptional noise in aged tissues." *eLife* 11:e80380, 2022. https://elifesciences.org/articles/80380
  - Method: Decibel and Scallop tools applied to 7 aging datasets.
  - Results: noise changes vary widely by tissue and dataset, so rising noise is not universal. Composition changes, especially immune ones, are consistent. Loss of identity does not necessarily coincide with rising noise.
- **Bartz et al.** "Progress in Discovering Transcriptional Noise in Aging." *International Journal of Molecular Sciences* 24:3701, 2023 (review). https://www.ncbi.nlm.nih.gov/pmc/articles/PMC9966367/
  - Point: there is no standard noise metric (CV, Fano factor, correlation), and technical noise is a confounder.
- **"Loss of immune cell identity with age inferred from large atlases of single cell transcriptomes."** *Aging Cell* 2024 (doi 10.1111/acel.14306). https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11634704/
  - Data: about 4M PBMCs, 19 cell types, 10 age periods. Validated in OneK1K.
  - Result: effector and cytotoxic cells gradually lose identity with age.
- **Gorelov and Hochedlinger.** "A cellular identity crisis? Plasticity changes during aging and rejuvenation." *Genes & Development* 38:823, 2024 (review). https://genesdev.cshlp.org/content/38/17-20/823

**Inflammaging and immune aging**
- **12-tissue mouse immune aging atlas.** *Nature Aging* 2022 (s43587-021-00148-x). https://www.nature.com/articles/s43587-021-00148-x
  - Result: immune abundance and phenotype shift with age across 12 mouse tissues.
- **Filippov et al.** "An integrated single-cell atlas of blood immune cells in aging." *npj Aging* 2024. https://pubmed.ncbi.nlm.nih.gov/39613786/
  - Data: 7 datasets, more than 1M cells, 103 donors.
  - Result: CD8+ naive T cells show a pro-inflammatory aging signature.
- **AP-1 (Jun/Fos) activation.** "Transcriptional activation of Jun and Fos members of the AP-1 complex is a conserved signature of immune aging that contributes to inflammaging." *Aging Cell* 2023. https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10086525/
  - Caution: Jun/Fos are also known dissociation-stress genes, a confounder.
- **Germ-free ageing atlas.** "Epigenomic and transcriptomic germ-free ageing atlas reveals sterile inflammation as an intrinsic ageing feature." bioRxiv 2025.11.19.689100.
  - Data: 10 tissues.
  - Result: inflammatory expression rises across cell types to the same degree in germ-free and conventional mice.

## 2. Open problems and limitations
1. **"Universal" aging genes are contested.** Zhang et al. (2021) report global genes in mouse. The Dec 2026 arXiv preprint reports none across species. The 2026 *Nature* conserved signature is bulk only, so composition shifts and within-cell-type change are confounded.
2. **The donor is the real unit of inference, but cell-level splits leak.** Many cell-level classifiers (for example the cross-species foundation-model preprint) likely inflate accuracy. Pseudobulk beats single-cell clocks (Muralidharan 2025).
3. **Foundation-model age signal does not beat PCA** (Kendiukhov 2026). Whether foundation models add anything for aging is still open.
4. **Noise and identity loss are measurement-dependent.** There is no standard metric and technical confounds are strong. Results conflict (Marti et al. versus Ibañez-Solé et al.).
5. **Human single-cell aging data are confounded by dataset, assay and tissue.** Tabula Sapiens has only 24 donors. Many CELLxGENE datasets report age only in brackets.
6. **Mouse→human transfer is almost untested at single-cell level.** The only example found is Buckley 2022, for 2 brain cell types. Mouse and human ages are on different scales.
7. **Inflammaging signals overlap dissociation and stress artifacts** (AP-1, heat shock). This is rarely controlled for.

## 3. Gaps a small CPU-only study could fill (CELLxGENE Census)
**Novelty warning:** arXiv 2612.19563, scAgeClock and Kendiukhov 2026 already cover pseudobulk age slopes, pan-tissue CELLxGENE clocks, and foundation-model-versus-PCA on PBMCs. The study needs a sharper angle.

- **(a) Donor-aware, dataset-held-out benchmark across Census embeddings.** Compare scVI, Geneformer, UCE and any other Census embeddings against PCA and HVG baselines. Predict donor age from pseudobulked embeddings, holding out whole datasets (leave-one-dataset-out) across several tissues, not only PBMC. Kendiukhov tested only PBMC and only scGPT/Geneformer; UCE and scVI are untested for aging (uncertain whether anyone has done this; check).
- **(b) Decompose cross-tissue aging into composition and within-cell-type expression.** Use CELLxGENE human data with mixed models (donor random effect, dataset fixed effect), and test whether the Zhang et al. mouse "global aging genes" and the 2026 *Nature* bulk signature replicate *within* human cell types. This directly addresses the bulk-confounding limitation.
- **(c) Mouse→human transfer test.** Train cell-type-specific pseudobulk clocks or signatures on Census mouse data (Tabula Muris Senis is in Census) and score matched human cell types using orthologs. Report rank correlation with donor age (scale-free, which avoids age-scale mismatch). Barely tested beyond Buckley 2022.
- **(d) Noise and identity robustness audit.** Compute several noise metrics (CV², distance-to-centroid, Decibel-style) and identity-loss metrics on Census human data, using downsampling to matched UMI depth and dataset stratification. Test whether reported age effects survive depth matching and exclusion of dissociation genes.
- **(e) Inflammaging artifact control.** Score inflammation modules (NF-κB, IFN-γ) with age across tissues, with and without regressing out a dissociation and stress score.

All of these run in minutes to hours on 4 CPUs if you pull Census embeddings or pseudobulk per donor×cell type rather than full matrices. Statistical honesty means treating the donor as the unit, holding out whole datasets, and controlling false-discovery rate (FDR).