# bioRxiv submission checklist

## Files
- [ ] `paper/main.pdf`: compiled manuscript, figures embedded. bioRxiv accepts a single PDF.
- [ ] Optional supplementary file: a zip of `results/metrics/*.csv`. This is not required, because everything is in the repository.

## Metadata to enter on the submission form
| Field | Value |
|---|---|
| Title | Age or dataset? Collection-held-out evaluation of donor-age signal in single-cell atlas embeddings |
| Article type | New Results |
| Subject area | Bioinformatics (alternative: Genomics) |
| Authors | **To confirm:** name, affiliation and e-mail as they should appear (currently the macros `\AuthorName`, `\AuthorAffiliation`, `\AuthorEmail` in `scripts/13_stats.py`) |
| Corresponding author | Same as above |
| Abstract | Copy from `paper/sections/abstract.tex`, with the macros resolved. Use the PDF text. |
| Licence | CC BY 4.0 is recommended. It allows reuse and is accepted by most journals. |
| Competing interests | None declared (confirm) |
| Funding | None (confirm) |
| Data/code availability | https://github.com/dawit-melka/census-age-or-dataset. Make the repository **public** before posting, and tag the submitted version (e.g. `v1.0-preprint`). |
| Pre-registration | `ANALYSIS_PLAN.md`, tag `prereg-v1`. This only becomes verifiable once the repository is public. |

## Before posting
- [ ] Author name, affiliation and e-mail confirmed and set in `scripts/13_stats.py`. Then re-run `python scripts/13_stats.py` and `latexmk -pdf main.tex`.
- [ ] Repository made public and the submission tag created.
- [ ] Open items in `research/REFERENCES_TODO.md` checked: the Kendiukhov journal version and the TranscriptFormer volume.
- [ ] The AI-use disclosure in the acknowledgements is acceptable to you. bioRxiv requires that AI tools not be listed as authors.
- [ ] Read the full PDF once.

## After posting
- Cross-post to arXiv (q-bio.GN or q-bio.QM) once you have an endorser, or link the bioRxiv DOI in the application.
