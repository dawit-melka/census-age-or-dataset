# bioRxiv submission: form fields (copy and paste)

All values match `paper/main.pdf` on `main`.

## Title
Age or dataset? Collection-held-out evaluation of donor-age signal in single-cell atlas embeddings

## Author
- Dawit Melka, Rejuve.bio, dawit@rejuve.bio (corresponding author)
- ORCID: add yours if you have one (free at orcid.org). bioRxiv links it to the preprint.

## Article type / subject area
- Article type: New Results
- Subject area: Bioinformatics

## Keywords
aging clock; single-cell foundation models; CELLxGENE Census; batch effects; benchmark; data leakage; transcriptomic age

## Abstract (plain text, 239 words)
Donor-age prediction from aggregated single-cell atlases is increasingly used to build transcriptomic clocks and to judge whether foundation models capture biology, yet donor age is confounded with the study a donor comes from. Using the CZ CELLxGENE Census, we assembled 2,426 healthy adult donor samples from 23 collections in blood, brain and lung. We compared Census-hosted embeddings (scVI, TranscriptFormer Sapiens and Exemplar, and Geneformer where available) with pseudobulk expression, cell-type composition, technical covariates and a dataset prior that predicts each collection’s mean age. Evaluation followed a pre-registered ladder of splits, from random cells to leave-one-collection-out. Under donor-level cross-validation, the dataset prior alone reached R² = 0.37 in blood, 83% of the R² of scVI. With whole collections held out, pooled correlations in blood became negative. A within-held-out-collection rank correlation, immune to collection-level offsets, nevertheless revealed transferable age signal in blood (ρ = 0.48 for pseudobulk, 0.43 for TF-Sapiens) and brain (ρ = 0.59 and 0.52 for scVI; permutation q = 0.011). In the pre-registered linear analysis no embedding outperformed highly-variable-gene pseudobulk; in an exploratory comparison without the two large blood cohorts, TranscriptFormer embeddings did. The scVI age signal in blood resided almost entirely in cell-type-specific means. Composition predicted age within cohorts but carried little signal across collections, and between the two largest blood cohorts absolute ages did not transfer. We recommend collection-held-out evaluation with an offset-immune endpoint for donor-level phenotype prediction from atlases, and release all code and predictions.

## Statements (confirm each before submitting)
- **Competing interests:** you are affiliated with Rejuve.bio. If Rejuve.bio has no commercial interest in the results, write: "The author is affiliated with Rejuve.bio. The author declares no competing interests." Otherwise, describe the interest.
- **Funding:** "This work received no specific funding." (Change this if Rejuve.bio supported it.)
- **Data availability:** "All data are publicly available from the CZ CELLxGENE Census (release 2025-11-08). Code, sampled cell identifiers, fold assignments and out-of-fold predictions are available at https://github.com/dawit-melka/census-age-or-dataset (archived version: https://doi.org/10.5281/zenodo.25370694)."
- **Licence:** CC BY 4.0 (recommended).
- **Human subjects:** the study uses only public, de-identified data, so no ethics approval is needed.
