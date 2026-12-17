"""Step 4: donor pseudobulk raw counts (protein-coding genes) by streaming contiguous X ranges (memory-lean version).
Outputs per tissue: sums over (a) sampled cells [matched to embedding features], (b) all eligible cohort cells;
plus a small cell-level CSR subset (R0_PER_DONOR cells/donor, from the sampled cells) for the random-cell regime.
Brain units are split into donor|ctx and donor|nonctx (cortex vs other regions).
"""
import sys, re, time, numpy as np, pandas as pd, scipy.sparse as sp
sys.path.insert(0, "/home/user/aging-research/scripts")
from census_open import open_census
from coarse_types import coarse
tissue = sys.argv[1]; SLICE = 20_000; R0_PER_DONOR = 10
CORTEX_RE = re.compile(r"cortex|brodmann|frontal|temporal|occipital|parietal|cingulate|insula|(?<!dentate )gyrus", re.I)
var = pd.read_parquet("data/var.parquet"); pc = var[var.feature_type == "protein_coding"].sort_values("soma_joinid")
gene_ids = pc.soma_joinid.values; gcol = -np.ones(int(var.soma_joinid.max()) + 1, np.int32); gcol[gene_ids] = np.arange(len(gene_ids))
don = pd.read_parquet(f"data/donors_{tissue}.parquet")
regions = ["|ctx", "|nonctx"] if tissue == "brain" else [""]
units = [u + r for u in don.donor_unit for r in regions]; nR = len(regions)
# --- all eligible cells, with integer unit index (no per-row string building)
cells = pd.read_parquet(f"data/cells_{tissue}.parquet", columns=["soma_joinid", "collection_name", "donor_id", "age", "cell_type"] + (["tissue"] if tissue == "brain" else []))
for c in ["collection_name", "donor_id", "cell_type"] + (["tissue"] if tissue == "brain" else []):
    if cells[c].dtype.name != "category": cells[c] = cells[c].astype("category")
key = don[["collection_name", "donor_id", "age"]].copy(); key["didx"] = np.arange(len(don))
gid = cells.groupby(["collection_name", "donor_id"], observed=True).ngroup().values
pair_order = cells[["collection_name", "donor_id"]].assign(g=gid).drop_duplicates("g").sort_values("g")
pair_order = pair_order.assign(cn=pair_order.collection_name.astype(str), di=pair_order.donor_id.astype(str)).merge(
    key.rename(columns={"collection_name": "cn", "donor_id": "di"}), on=["cn", "di"], how="left").sort_values("g")
g2d = pair_order.didx.values; g2age = pair_order.age.values
didx = g2d[gid]; first_age = g2age[gid]
ct = cells.cell_type.cat; bad = np.array([coarse(c, tissue) in ("other", "exclude_platelet_ery") for c in ct.categories])
keep = (~np.isnan(didx)) & (cells.age.values == first_age) & (~bad[ct.codes.values])
if tissue == "brain":
    tc = cells.tissue.cat; isc = np.array([bool(CORTEX_RE.search(t)) for t in tc.categories])[tc.codes.values]
    region_off = np.where(isc, 0, 1)
else:
    region_off = np.zeros(len(cells), int)
all_ids = cells.soma_joinid.values[keep]; all_u = (didx[keep].astype(np.int64) * nR + region_off[keep])
o = np.argsort(all_ids); all_ids, all_u = all_ids[o], all_u[o]
del cells, gid, didx, first_age, keep, region_off
# --- sampled cells
samp = pd.read_parquet(f"data/sample_{tissue}.parquet", columns=["soma_joinid", "donor_unit"] + (["is_cortex"] if tissue == "brain" else []))
dmap = {u: i for i, u in enumerate(don.donor_unit)}
s_u = samp.donor_unit.map(dmap).values.astype(np.int64) * nR + ((~samp.is_cortex.values).astype(int) if tissue == "brain" else 0)
o = np.argsort(samp.soma_joinid.values); s_ids = samp.soma_joinid.values[o]; s_u = s_u[o]
h = (s_ids * 2654435761) % 2**32
r0_ids = s_ids[pd.Series(h).groupby(s_u).rank(method="first").values <= R0_PER_DONOR]
nU, nG = len(units), len(gene_ids)
sum_all = np.zeros((nU, nG), np.float64); sum_s = np.zeros((nU, nG), np.float64)
n_all = np.bincount(all_u, minlength=nU); n_s = np.bincount(s_u, minlength=nU)
r0_rows, r0_cols, r0_vals = [], [], []
breaks = np.where(np.diff(all_ids) > 20000)[0]
starts = np.r_[all_ids[0], all_ids[breaks + 1]]; ends = np.r_[all_ids[breaks], all_ids[-1]]
ranges = [(a, min(a + SLICE - 1, e)) for st, e in zip(starts, ends) for a in range(st, e + 1, SLICE)]
span = sum(b - a + 1 for a, b in ranges)
print(f"{tissue}: units={nU} all_cells={len(all_ids):,} sampled={len(s_ids):,} ranges={len(ranges)} span={span:,}", flush=True)

def add_batch(S, u, g, v):
    """S[u, g] += v for possibly repeated (u, g): bincount over the units present in this batch."""
    uq, ui = np.unique(u, return_inverse=True)
    S[uq] += np.bincount(ui.astype(np.int64) * nG + g, weights=v, minlength=len(uq) * nG).reshape(len(uq), nG)

t0 = time.time(); done = 0
with open_census() as c:
    X = c["census_data"]["homo_sapiens"].ms["RNA"].X["raw"]
    for k, (a, b) in enumerate(ranges):
        for tbl in X.read(coords=(slice(int(a), int(b)),)).tables():
            r = tbl["soma_dim_0"].to_numpy(); g = gcol[tbl["soma_dim_1"].to_numpy()]; v = tbl["soma_data"].to_numpy().astype(np.float32)
            m = g >= 0; r, g, v = r[m], g[m], v[m]
            for ids, uu, S in ((all_ids, all_u, sum_all), (s_ids, s_u, sum_s)):
                pos = np.searchsorted(ids, r); ok = pos < len(ids); ok[ok] = ids[pos[ok]] == r[ok]
                if ok.any(): add_batch(S, uu[pos[ok]], g[ok], v[ok])
            pos = np.searchsorted(r0_ids, r); ok = pos < len(r0_ids); ok[ok] = r0_ids[pos[ok]] == r[ok]
            if ok.any(): r0_rows.append(pos[ok].astype(np.int32)); r0_cols.append(g[ok]); r0_vals.append(v[ok])
            del r, g, v, tbl
        done += b - a + 1
        if k % 20 == 0: print(f"  {k+1}/{len(ranges)} span {done:,}/{span:,} {time.time()-t0:.0f}s", flush=True)
R0 = sp.coo_matrix((np.concatenate(r0_vals), (np.concatenate(r0_rows), np.concatenate(r0_cols))), shape=(len(r0_ids), nG)).tocsr() if r0_rows else sp.csr_matrix((len(r0_ids), nG))
np.savez_compressed(f"features/pseudobulk_{tissue}.npz", sum_all=sum_all.astype(np.float32), sum_sampled=sum_s.astype(np.float32),
    n_all=n_all, n_sampled=n_s, donor_unit=np.array(units), gene_soma_joinid=gene_ids, gene_name=pc.feature_name.values.astype(str))
sp.save_npz(f"features/r0expr_{tissue}.npz", R0); np.save(f"features/r0expr_{tissue}_joinid.npy", r0_ids)
print(f"DONE {tissue}: all-cells={int(n_all.sum()):,} sampled={int(n_s.sum()):,} r0={len(r0_ids):,} nnz_sum_all={int((sum_all>0).sum()):,} {time.time()-t0:.0f}s", flush=True)
