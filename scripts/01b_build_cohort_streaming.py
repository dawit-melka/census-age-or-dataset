"""Step 1 (memory-safe variant for large tissues): write each filtered batch as a parquet part file."""
import sys, re, os, pandas as pd, numpy as np
sys.path.insert(0, "/home/user/aging-research/scripts")
from census_open import open_census
COLS = ["soma_joinid","observation_joinid","dataset_id","donor_id","development_stage","sex","tissue","tissue_type",
        "cell_type","assay","suspension_type","self_reported_ethnicity","raw_sum","nnz","n_measured_vars"]
AGE_RE = re.compile(r"^(\d+)-year-old stage$")
ds = pd.read_csv("results/datasets_2025-11-08.csv")[["dataset_id","collection_id","collection_name","dataset_title"]]
tissue = sys.argv[1]; out = f"data/cells_{tissue}"; os.makedirs(out, exist_ok=True)
n_in = n_out = 0
with open_census() as c:
    obs = c["census_data"]["homo_sapiens"].obs
    scout = pd.read_csv("results/census_homo_sapiens_donor_tissue.csv")
    dsets = sorted(scout.loc[scout.tissue_general == tissue, "dataset_id"].unique())
    print(f"{len(dsets)} datasets to scan", flush=True)
    for i, dsid in enumerate(dsets):
        if os.path.exists(f"{out}/part-{i:05d}.parquet"): continue
        df = obs.read(value_filter=f"dataset_id == '{dsid}' and is_primary_data == True and disease == 'normal' and tissue_general == '{tissue}' and tissue_type == 'tissue'", column_names=COLS).concat().to_pandas()
        n_in += len(df)
        if len(df) == 0: continue
        st = df.development_stage.astype("category")
        cat_age = pd.Series(st.cat.categories).str.extract(AGE_RE)[0].astype(float).values
        age = cat_age[st.cat.codes.values]
        keep = age >= 20
        df = df.loc[keep].copy(); df["age"] = age[keep]
        for col in ["dataset_id","donor_id","sex","tissue","cell_type","assay","suspension_type","self_reported_ethnicity","development_stage","tissue_type"]:
            df[col] = df[col].astype(str)
        df = df.merge(ds, on="dataset_id", how="left")
        df.to_parquet(f"{out}/part-{i:05d}.parquet", index=False); n_out += len(df)
        print(i, dsid, len(df), flush=True)
print(f"{tissue}: scanned={n_in:,} kept={n_out:,}", flush=True)
d = pd.read_parquet(out, columns=["collection_name","donor_id","age"])
g = d.groupby(["collection_name","donor_id"]).age.agg(["first","nunique","size"])
print(f"{tissue}: collections={d.collection_name.nunique()} donor-units={len(g)} donors w/ >1 age={int((g['nunique']>1).sum())}")
