"""Step 3: stream Census-hosted embeddings for sampled cells; accumulate per (donor_unit, coarse) sums.
Also keeps a cell-level subset (<=R0_PER_DONOR cells/donor) for the random-cell (R0) regime.
usage: python 03_fetch_embeddings.py <tissue> <emb_key>
"""
import sys, time, numpy as np, pandas as pd
sys.path.insert(0, "/home/user/aging-research/scripts")
import tiledbsoma as soma
from census_open import TILEDB_CFG
EMB = {"scvi": ("2025-11-08", "CxG-czi-15", 50), "tf_sapiens": ("2025-11-08", "CxG-czi-17", 2048),
       "tf_exemplar": ("2025-11-08", "CxG-czi-18", 2048), "geneformer": ("2025-01-30", "CxG-czi-11", 512)}
R0_PER_DONOR, CHUNK = 30, 10000
tissue, key = sys.argv[1], sys.argv[2]
rel, eid, D = EMB[key]
s = pd.read_parquet(f"data/sample_{tissue}.parquet", columns=["soma_joinid","donor_unit","coarse"] + (["is_cortex"] if tissue == "brain" else []))
if tissue == "brain":  # keep cortex / non-cortex cells separable: group key coarse|ctx or coarse|nonctx
    s["coarse"] = s.coarse + np.where(s.is_cortex.values, "|ctx", "|nonctx"); s = s.drop(columns="is_cortex")
if key == "geneformer":
    m = pd.read_parquet(f"data/gf_map_{tissue}.parquet")  # soma_joinid (2025-11-08) -> gf_joinid (2025-01-30)
    s = s.merge(m, on="soma_joinid", how="inner"); s["fetch_id"] = s.gf_joinid
else:
    s["fetch_id"] = s.soma_joinid
s = s.sort_values("fetch_id").reset_index(drop=True)
grp = s.groupby(["donor_unit","coarse"], sort=True).ngroup().values
gkeys = s.groupby(["donor_unit","coarse"], sort=True).size().reset_index()[["donor_unit","coarse"]]
G = len(gkeys); sums = np.zeros((G, D), np.float64); cnt = np.zeros(G, np.int64)
# R0 subset: deterministic, first R0_PER_DONOR cells per donor in hashed order
h = (s.soma_joinid.values * 2654435761) % 2**32
r0 = pd.Series(h).groupby(s.donor_unit.values).rank(method="first").values <= R0_PER_DONOR
r0_idx = np.where(r0)[0]; r0_pos = -np.ones(len(s), np.int64); r0_pos[r0_idx] = np.arange(len(r0_idx))
R0 = np.zeros((len(r0_idx), D), np.float16)
found = np.zeros(len(s), bool)
ctx = soma.SOMATileDBContext(tiledb_config=TILEDB_CFG)
t0 = time.time()
with soma.open(f"s3://cellxgene-contrib-public/contrib/cell-census/soma/{rel}/{eid}", context=ctx) as arr:
    ids_all = s.fetch_id.values
    for st in range(0, len(s), CHUNK):
        ids = ids_all[st:st+CHUNK]
        tbl = arr.read(coords=(ids,)).tables().concat()
        r = np.searchsorted(ids, tbl["soma_dim_0"].to_numpy()); c = tbl["soma_dim_1"].to_numpy()
        block = np.zeros((len(ids), D), np.float32); block[r, c] = tbl["soma_data"].to_numpy()
        ok = np.zeros(len(ids), bool); ok[np.unique(r)] = True
        rows = np.arange(st, st+len(ids)); found[rows] = ok
        np.add.at(sums, grp[rows][ok], block[ok]); np.add.at(cnt, grp[rows][ok], 1)
        sel = r0_pos[rows] >= 0
        R0[r0_pos[rows][sel]] = block[sel].astype(np.float16)
        if (st // CHUNK) % 10 == 0: print(f"{tissue}/{key}: {st+len(ids):,}/{len(s):,} {time.time()-t0:.0f}s", flush=True)
np.savez_compressed(f"features/emb_{key}_{tissue}.npz", sums=sums.astype(np.float32), counts=cnt,
    donor_unit=gkeys.donor_unit.values.astype(str), coarse=gkeys.coarse.values.astype(str),
    r0=R0, r0_soma_joinid=s.soma_joinid.values[r0_idx], r0_donor_unit=s.donor_unit.values[r0_idx].astype(str),
    r0_found=found[r0_idx], n_cells=len(s), n_found=int(found.sum()))
print(f"DONE {tissue}/{key}: cells={len(s):,} found={int(found.sum()):,} groups={G} in {time.time()-t0:.0f}s", flush=True)
