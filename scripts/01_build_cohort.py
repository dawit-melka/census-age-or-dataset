"""Step 1: freeze cell-level cohort tables (adult, healthy, primary, exact-age donors) for blood, brain, lung."""
import sys, re, pandas as pd, numpy as np
sys.path.insert(0, "/home/user/aging-research/scripts")
from census_open import open_census
COLS = ["soma_joinid","observation_joinid","dataset_id","donor_id","development_stage","sex","tissue","tissue_type",
        "cell_type","assay","suspension_type","self_reported_ethnicity","raw_sum","nnz","n_measured_vars"]
AGE_RE = re.compile(r"^(\d+)-year-old stage$")
ds = pd.read_csv("results/datasets_2025-11-08.csv")[["dataset_id","collection_id","collection_name","dataset_title"]]
with open_census() as c:
    obs = c["census_data"]["homo_sapiens"].obs
    for tissue in sys.argv[1:]:
        parts = []
        for tbl in obs.read(value_filter=f"is_primary_data == True and disease == 'normal' and tissue_general == '{tissue}'", column_names=COLS):
            df = tbl.to_pandas()
            for col in ["development_stage","tissue_type"]: df[col] = df[col].astype(str)
            df = df[df.tissue_type == "tissue"]
            age = df.development_stage.str.extract(AGE_RE)[0].astype(float)
            df = df[age >= 20].assign(age=age[age >= 20])
            parts.append(df)
        df = pd.concat(parts, ignore_index=True)
        for col in ["dataset_id","donor_id","sex","tissue","cell_type","assay","suspension_type","self_reported_ethnicity","development_stage","tissue_type"]:
            df[col] = df[col].astype(str).astype("category")
        df = df.merge(ds, on="dataset_id", how="left")
        df["collection_name"] = df.collection_name.astype("category"); df["collection_id"] = df.collection_id.astype("category")
        df.to_parquet(f"data/cells_{tissue}.parquet", index=False)
        d = df.groupby(["collection_name","donor_id"], observed=True).agg(age=("age","first"), n_age=("age","nunique"), cells=("soma_joinid","size"))
        print(f"{tissue}: cells={len(df):,} collections={df.collection_name.nunique()} donor-units={len(d)} donors w/ >1 age={int((d.n_age>1).sum())}", flush=True)
