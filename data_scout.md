# Data access note (written by main session)
cellxgene_census.open_soma(census_version="stable") FAILS here (census.cellxgene.cziscience.com is blocked).
Use instead:
    import sys; sys.path.insert(0, "/home/user/aging-research/scripts")
    from census_open import open_census   # opens release 2025-11-08 directly from S3
    with open_census() as c: ...
Census 2025-11-08: 217.8M cells total, 125.5M unique; organisms: homo_sapiens, mus_musculus, macaca_mulatta, pan_troglodytes, callithrix_jacchus.
A full donor x tissue x age metadata scan is running; results will appear in
/home/user/aging-research/results/census_{homo_sapiens,mus_musculus}_donor_tissue.csv

## VERIFIED census findings (main session, 2026-12-17)
Human primary, disease=='normal' cells scanned: 62.5M. Adult (>=20y, parsed from development_stage 'N-year-old stage';
'80 year-old and over stage' = censored >=80) donors: 4410 across 357 datasets.
Top tissues (adult donors / datasets): blood 2051/53, brain 547/148, lung 245/23, eye 226/29, skin 187/7, heart 155/15,
breast 144/6, kidney 125/14, colon 119/15, small intestine 95/13, bone marrow 77/10, lymph node 76/10, liver 51/8.
Full table: results/human_adult_tissue_summary.csv ; per donor x dataset x tissue x stage: results/census_homo_sapiens_donor_tissue.csv
Mouse adult (>=2 months) donors: only 289 (brain 93, exocrine gland 50, kidney 43, most tissues ~3-4 distinct ages, 3-20/24mo). Mouse is thin.

Precomputed embeddings (contrib bucket s3://cellxgene-contrib-public/contrib/cell-census/soma/<release>/CxG-czi-N, open with tiledbsoma + census_open.TILEDB_CFG):
 release 2025-11-08: czi-15 scVI human (50d), czi-16 scVI mouse, czi-17 TranscriptFormer TF-Sapiens human (2048d), czi-18 TF-Exemplar human, czi-19 TF-Exemplar mouse
 release 2025-01-30: czi-10 scVI human, czi-11 Geneformer (fine-tuned on Census, multi-task) human 512d, czi-12 TF-Sapiens, czi-13 TF-Exemplar, czi-9/14 mouse
KEY: the Census scVI model was trained with batch keys = assay, dataset, DONOR, suspension type -> donor-level biology (e.g. age) may be partly removed by design.
Fetch timing (scattered joinids, 4 CPU): blood obs (13.8M rows) 8s; scVI 50d for 20k cells 11.5s; TF-Sapiens 2048d for 20k cells 40s
(-> ~200k cells TF in ~7 min). Sampling ~100-200 cells per donor per cell type is feasible; full-tissue fetches are not.
