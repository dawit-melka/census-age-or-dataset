import sys, pandas as pd
sys.path.insert(0, "/home/user/aging-research/scripts")
from census_open import open_census
org = sys.argv[1]
cols = ["donor_id","dataset_id","development_stage","tissue_general","sex","assay","cell_type"]
with open_census() as c:
    print("census version info:", c["census_info"]["summary"].read().concat().to_pandas().to_string()[:1500])
    exp = c["census_data"][org]
    agg = {}
    q = exp.obs.read(value_filter="is_primary_data == True and disease == 'normal'", column_names=cols)
    n=0
    for tbl in q:
        df = tbl.to_pandas()
        n += len(df)
        g = df.groupby(["donor_id","dataset_id","development_stage","tissue_general","sex","assay"], observed=True).size()
        for k,v in g.items(): agg[k]=agg.get(k,0)+v
    out = pd.DataFrame([(*k,v) for k,v in agg.items()], columns=["donor_id","dataset_id","development_stage","tissue_general","sex","assay","n_cells"])
    out.to_csv(f"/home/user/aging-research/results/census_{org}_donor_tissue.csv", index=False)
    print(org, "cells scanned:", n, "rows:", len(out))
