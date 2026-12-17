"""Step 4: donor pseudobulk raw counts (protein-coding genes) by streaming contiguous X ranges.
Outputs per tissue: sums over (a) sampled cells [matched to embedding features], (b) all eligible cohort cells;
plus a small cell-level CSR subset (R0_PER_DONOR cells/donor, from the sampled cells) for the random-cell regime.
"""
import sys, time, numpy as np, pandas as pd, scipy.sparse as sp
sys.path.insert(0, "/home/user/aging-research/scripts")
from census_open import open_census
from coarse_types import coarse
tissue = sys.argv[1]; SLICE = 20_000; R0_PER_DONOR = 10
var = pd.read_parquet("data/var.parquet"); pc = var[var.feature_type == "protein_coding"].sort_values("soma_joinid")
gene_ids = pc.soma_joinid.values; gcol = -np.ones(int(var.soma_joinid.max()) + 1, np.int64); gcol[gene_ids] = np.arange(len(gene_ids))
don = pd.read_parquet(f"data/donors_{tissue}.parquet")
units = [u + r for u in don.donor_unit for r in (["|ctx","|nonctx"] if tissue == "brain" else [""])]
dindex = {u: i for i, u in enumerate(units)}; donor_ok = set(don.donor_unit)
samp = pd.read_parquet(f"data/sample_{tissue}.parquet", columns=["soma_joinid","donor_unit"] + (["is_cortex"] if tissue == "brain" else []))
if tissue == "brain": samp["donor_unit"] = samp.donor_unit + np.where(samp.is_cortex.values, "|ctx", "|nonctx")
# all eligible cohort cells: same filters as sampling (earliest visit, dedupe, exclude other/platelet)
cells = pd.read_parquet(f"data/cells_{tissue}.parquet", columns=["soma_joinid","collection_name","donor_id","age","cell_type"] + (["tissue"] if tissue == "brain" else []))
cells["donor_unit"] = cells.collection_name.astype(str) + "||" + cells.donor_id.astype(str)
cells = cells[cells.donor_unit.isin(donor_ok)]
first = cells.donor_unit.map(don.set_index("donor_unit").age); cells = cells[cells.age == first]
if tissue == "brain":
    import re
    CORTEX_RE = re.compile(r"cortex|brodmann|frontal|temporal|occipital|parietal|cingulate|insula|(?<!dentate )gyrus", re.I)
    tc = cells.tissue.astype("category"); isc = tc.map({t: bool(CORTEX_RE.search(t)) for t in tc.cat.categories}).astype(bool).values
    cells["donor_unit"] = cells.donor_unit + np.where(isc, "|ctx", "|nonctx"); cells = cells.drop(columns="tissue")
ct = cells.cell_type.astype("category"); cmap = {c: coarse(c, tissue) for c in ct.cat.categories}
cells = cells[~ct.map(cmap).isin(["other","exclude_platelet_ery"]).values]
all_ids = np.sort(cells.soma_joinid.values); all_d = cells.set_index("soma_joinid").loc[all_ids, "donor_unit"].map(dindex).values
s_ids = np.sort(samp.soma_joinid.values); s_d = samp.set_index("soma_joinid").loc[s_ids, "donor_unit"].map(dindex).values
h = (s_ids * 2654435761) % 2**32
r0mask = pd.Series(h).groupby(s_d).rank(method="first").values <= R0_PER_DONOR
r0_ids = s_ids[r0mask]
nD, nG = len(units), len(gene_ids)
sum_all = np.zeros((nD, nG), np.float64); sum_s = np.zeros((nD, nG), np.float64)
n_all = np.zeros(nD, np.int64); n_s = np.zeros(nD, np.int64); r0_blocks = []; r0_rows = []
# contiguous ranges: per run of all_ids with gaps < 20000 merge
breaks = np.where(np.diff(all_ids) > 20000)[0]
starts = np.r_[all_ids[0], all_ids[breaks + 1]]; ends = np.r_[all_ids[breaks], all_ids[-1]]
ranges = [(a, min(a + SLICE - 1, e)) for st, e in zip(starts, ends) for a in range(st, e + 1, SLICE)]
span = sum(b - a + 1 for a, b in ranges); print(f"{tissue}: donors={nD} all_cells={len(all_ids):,} sampled={len(s_ids):,} ranges={len(ranges)} span={span:,}", flush=True)
t0 = time.time(); done = 0
with open_census() as c:
    X = c["census_data"]["homo_sapiens"].ms["RNA"].X["raw"]
    for k, (a, b) in enumerate(ranges):
        rows_l, cols_l, vals_l = [], [], []
        for tbl in X.read(coords=(slice(int(a), int(b)),)).tables():
            r = tbl["soma_dim_0"].to_numpy(); g = gcol[tbl["soma_dim_1"].to_numpy()]; keep = g >= 0
            rows_l.append(r[keep]); cols_l.append(g[keep]); vals_l.append(tbl["soma_data"].to_numpy()[keep])
        if not rows_l: continue
        r = np.concatenate(rows_l); g = np.concatenate(cols_l); v = np.concatenate(vals_l).astype(np.float32)
        loc = a; M = sp.csr_matrix((v, (r - loc, g)), shape=(b - a + 1, nG))
        for ids, dd, S, N in [(all_ids, all_d, sum_all, n_all), (s_ids, s_d, sum_s, n_s)]:
            lo, hi = np.searchsorted(ids, a), np.searchsorted(ids, b, side="right")
            if hi <= lo: continue
            sub = M[ids[lo:hi] - loc]; ind = sp.csr_matrix((np.ones(hi - lo), (dd[lo:hi], np.arange(hi - lo))), shape=(nD, hi - lo))
            S += (ind @ sub).toarray(); np.add.at(N, dd[lo:hi], 1)
        lo, hi = np.searchsorted(r0_ids, a), np.searchsorted(r0_ids, b, side="right")
        if hi > lo: r0_blocks.append(M[r0_ids[lo:hi] - loc]); r0_rows.append(r0_ids[lo:hi])
        done += b - a + 1
        if k % 10 == 0: print(f"  {k+1}/{len(ranges)} span {done:,}/{span:,} {time.time()-t0:.0f}s", flush=True)
R0 = sp.vstack(r0_blocks).tocsr() if r0_blocks else sp.csr_matrix((0, nG))
r0j = np.concatenate(r0_rows) if r0_rows else np.array([], np.int64)
np.savez_compressed(f"features/pseudobulk_{tissue}.npz", sum_all=sum_all.astype(np.float32), sum_sampled=sum_s.astype(np.float32),
    n_all=n_all, n_sampled=n_s, donor_unit=np.array(units), gene_soma_joinid=gene_ids, gene_name=pc.feature_name.values.astype(str))
sp.save_npz(f"features/r0expr_{tissue}.npz", R0); np.save(f"features/r0expr_{tissue}_joinid.npy", r0j)
print(f"DONE {tissue}: all-cells covered={int(n_all.sum()):,}/{len(all_ids):,} sampled covered={int(n_s.sum()):,}/{len(s_ids):,} {time.time()-t0:.0f}s", flush=True)
