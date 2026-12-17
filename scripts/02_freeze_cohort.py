"""Step 2: freeze donor-level cohorts + cell sampling manifest (memory-safe: integer codes throughout).
Donor unit = (collection_name, donor_id). Longitudinal donors -> earliest visit only.
Qualifying collection: >=8 donor units and age SD >= 8 y. Cross-collection duplicates (same donor_id+sex+age) -> keep larger collection.
"""
import sys, re, json, numpy as np, pandas as pd
sys.path.insert(0, "/home/user/aging-research/scripts")
from coarse_types import coarse
SEED = 20261217
CORTEX_RE = re.compile(r"cortex|brodmann|frontal|temporal|occipital|parietal|cingulate|insula|(?<!dentate )gyrus", re.I)
EXCLUDE_PRIMARY = {"blood": ["Human circulating hematopoietic stem and progenitor cells in aging, cytopenia and MDS"], "brain": [], "lung": []}
MAX_PER_TYPE, MAX_PER_DONOR = 50, 300
COLS = ["soma_joinid","observation_joinid","collection_name","dataset_id","donor_id","age","sex","cell_type","tissue","assay",
        "suspension_type","self_reported_ethnicity","raw_sum","nnz","n_measured_vars"]
def cat_map(series, fn):
    cats = series.cat.categories; vals = np.array([fn(c) for c in cats], dtype=object)
    uniq = sorted(set(vals)); code = {u: i for i, u in enumerate(uniq)}
    lut = np.array([code[v] for v in vals], dtype=np.int16)
    return pd.Categorical.from_codes(lut[series.cat.codes.values], categories=uniq)
summary = {}
for tissue in ["blood", "brain", "lung"]:
    d = pd.read_parquet(f"data/cells_{tissue}.parquet", columns=COLS)
    for c in ["collection_name","donor_id","cell_type","tissue","sex","assay","suspension_type","dataset_id","self_reported_ethnicity"]:
        if d[c].dtype.name != "category": d[c] = d[c].astype("category")
    d["coarse"] = cat_map(d.cell_type, lambda x: coarse(x, tissue))
    if tissue == "brain":
        d["is_cortex"] = cat_map(d.tissue, lambda t: str(bool(CORTEX_RE.search(t)))).astype(str) == "True"
    d["du"] = d.groupby(["collection_name","donor_id"], observed=True).ngroup().astype(np.int32)
    d = d[d.age.values == d.groupby("du").age.transform("min").values]
    g = d.groupby("du")
    don = pd.DataFrame({"collection_name": g.collection_name.first().astype(str), "donor_id": g.donor_id.first().astype(str),
        "age": g.age.first(), "sex": g.sex.first().astype(str), "n_cells": g.size(),
        "assay": g.assay.agg(lambda x: x.value_counts().index[0]).astype(str),
        "suspension_type": g.suspension_type.agg(lambda x: x.value_counts().index[0]).astype(str),
        "n_datasets": g.dataset_id.nunique(), "ethnicity": g.self_reported_ethnicity.first().astype(str)})
    if tissue == "brain": don["frac_cortex_cells"] = g.is_cortex.mean()
    don.index.name = "du"; don = don.reset_index()
    don["donor_unit"] = don.collection_name + "||" + don.donor_id
    key = don.donor_id + "|" + don.sex + "|" + don.age.astype(int).astype(str)
    csize = don.collection_name.map(don.collection_name.value_counts())
    dup = key.duplicated(keep=False); drop = pd.Series(False, index=don.index)
    for k, idx in don[dup].groupby(key[dup]).groups.items():
        keep = csize.loc[idx].idxmax(); drop.loc[idx.difference([keep])] = True
    n_dup = int(drop.sum()); don = don[~drop]
    col = don.groupby("collection_name").age.agg(["size","std"])
    qual = set(col[(col["size"] >= 8) & (col["std"] >= 8)].index)
    don["qualifying"] = don.collection_name.isin(qual)
    don["primary"] = don.qualifying & ~don.collection_name.isin(EXCLUDE_PRIMARY[tissue])
    don.to_parquet(f"data/donors_{tissue}.parquet", index=False)
    d = d[d.du.isin(don.du.values)]
    comp = d.groupby(["du","coarse"], observed=False).size().unstack(fill_value=0)
    comp.index = don.set_index("du").loc[comp.index, "donor_unit"].values; comp.to_parquet(f"data/composition_{tissue}.parquet")
    dd = d[~d.coarse.isin(["other","exclude_platelet_ery"])]
    rng = np.random.default_rng(SEED)
    order = np.argsort(rng.random(len(dd))); dd = dd.iloc[order]
    s = dd.groupby(["du","coarse"], observed=True, sort=False).head(MAX_PER_TYPE)
    s = s.iloc[np.argsort(rng.random(len(s)))].groupby("du", sort=False).head(MAX_PER_DONOR).copy()
    s["donor_unit"] = don.set_index("du").loc[s.du.values, "donor_unit"].values
    keepc = ["soma_joinid","observation_joinid","donor_unit","collection_name","dataset_id","donor_id","age","sex","cell_type","coarse","tissue",
             "assay","suspension_type","raw_sum","nnz","n_measured_vars"] + (["is_cortex"] if tissue == "brain" else [])
    s = s[keepc].sort_values("soma_joinid")
    for c in ["collection_name","dataset_id","donor_id","sex","cell_type","coarse","tissue","assay","suspension_type"]: s[c] = s[c].astype(str)
    s.to_parquet(f"data/sample_{tissue}.parquet", index=False)
    p = don[don.primary]
    summary[tissue] = dict(donor_units=int(len(don)), duplicates_dropped=n_dup, qualifying_collections=len(qual),
        primary_collections=int(p.collection_name.nunique()), primary_donors=int(len(p)), sampled_cells=int(len(s)),
        sampled_cells_primary=int(s.donor_unit.isin(p.donor_unit).sum()), age_mean=round(float(p.age.mean()),1), age_sd=round(float(p.age.std()),1))
    if tissue == "brain": summary[tissue]["primary_donors_cortex_ge50pct"] = int((p.frac_cortex_cells >= 0.5).sum())
    print(tissue, summary[tissue], flush=True)
    del d, dd, s
json.dump(summary, open("results/cohort_summary.json","w"), indent=1)
