# Ni et al. 2026, "Benchmarking single-cell foundation models for aging biology" (bioRxiv 10.64898/2026.09.21.753191, posted 2026-09-27, CC-BY 4.0)
Read from the user-supplied PDF on 2026-12-17.

- Authors: Xiaomin Ni, Yunhao Liang, Jialin Zhu, Luoxi Zhang, Xingyu Shen, Min Yang, Ruifeng Xu, Hui Li, Rongrong Ji, Chen Jin, Shiwen Ni (SUAT Shenzhen et al.).
- 10 general scFMs (scGPT, Geneformer, scFoundation, UCE, scPRINT, scLong, TranscriptFormer, CellFM, scCello, SCimilarity), 3 specialised (scAgeClock, DeepScence, SenCID), baselines scVI (fit per cohort, transductive), 2,000 HVGs, 50 PCs.
- Task 1 (age): BRAIN only. Train on 113 healthy ZEBRA donors (0-93 y); test on 30 held-out ZEBRA donors and 33 GSE254569 (orbitofrontal cortex) controls (32-82 y). Up to 2,000 cells per donor x cell type.
- Predictors: MLPs on frozen embeddings; checkpoint chosen on a cell-level 9:1 internal split ("not an independent-donor test").
- Results: cell-level PCC 0.647-0.919 held-out ZEBRA -> 0.080-0.391 GSE254569; cell MAE 6.8-16.7 -> 26.4-35.5 y. Donor-level PCC 0.722-0.943 (ZEBRA) and 0.467-0.718 (GSE254569). Mean donor PCC: Geneformer 0.831 best scFM; HVG2000 0.848 best overall; scAgeClock 0.232.
- No: blood/lung, Census data, Census-hosted embeddings, leave-collection-out across many studies, dataset-prior/QC baselines, within-collection metric, calibration/transfer analysis, Geneformer label-leakage audit.
- Implication for us: H2 (HVG >= embeddings) is a confirmation in new tissues/protocols; our protocol-audit contributions remain novel. Cite their single external cohort drop as consistent with our LOCO findings.
- Also learned: TranscriptFormer published as Pearce et al. 2026 Science 393:aec8514.
