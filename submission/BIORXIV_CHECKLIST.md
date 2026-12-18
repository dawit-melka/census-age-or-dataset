# bioRxiv submission checklist

## Done
- [x] Author name, affiliation and e-mail set: Dawit Melka, Rejuve.bio, dawit@rejuve.bio.
- [x] Repository public; MIT licence added.
- [x] Zenodo archiving switched on.
- [x] AI-use, funding and competing-interest statements in the PDF.
- [x] Sampled cell identifiers and fold assignments released (`results/release/`).
- [x] Three internal review rounds; all confirmed findings fixed.

## Before submitting
- [ ] Create a new GitHub release from the latest `main` (e.g. `v1.1-preprint`). Zenodo archives it as a new version with the final PDF, licence and released files.
- [ ] Put the Zenodo **concept DOI** ("Cite all versions") in the paper and form fields. It always resolves to the newest version, so it never goes stale.
- [ ] Download the final `paper/main.pdf` from `main`.

## Submission form
All values are in `submission/bioRxiv_form_fields.md`.

| Field | Value |
|---|---|
| Article type | New Results |
| Subject area | Bioinformatics |
| Licence | CC BY 4.0 |
| Corresponding author e-mail | dawit@rejuve.bio, to match the PDF (bioRxiv pre-fills your account e-mail) |

## After posting
- Send the bioRxiv DOI; it goes into the README and `CITATION.cff`.
- Optional: on the Zenodo record, add the bioRxiv DOI as a related identifier ("is supplement to").
