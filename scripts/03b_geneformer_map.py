"""Map sampled cells (2025-11-08 soma_joinid) to 2025-01-30 soma_joinid via (dataset_id, observation_joinid) for Geneformer czi-11."""
import sys, numpy as np, pandas as pd
sys.path.insert(0, "/home/user/aging-research/scripts")
import cellxgene_census
from census_open import TILEDB_CFG
URI = "s3://cellxgene-census-public-us-west-2/cell-census/2025-01-30/soma/"
with cellxgene_census.open_soma(uri=URI, tiledb_config=TILEDB_CFG) as c:
    obs = c["census_data"]["homo_sapiens"].obs
    for tissue in sys.argv[1:]:
        s = pd.read_parquet(f"data/sample_{tissue}.parquet", columns=["soma_joinid","observation_joinid","dataset_id"])
        out = []
        for dsid in sorted(s.dataset_id.unique()):
            o = obs.read(value_filter=f"dataset_id == '{dsid}'", column_names=["soma_joinid","observation_joinid"]).concat().to_pandas()
            if len(o) == 0: continue
            o = o.rename(columns={"soma_joinid":"gf_joinid"}); o["dataset_id"] = dsid
            out.append(s[s.dataset_id == dsid].merge(o, on=["dataset_id","observation_joinid"], how="inner")[["soma_joinid","gf_joinid","dataset_id"]])
        m = pd.concat(out, ignore_index=True); m.to_parquet(f"data/gf_map_{tissue}.parquet", index=False)
        print(f"{tissue}: sampled={len(s):,} mapped={len(m):,} datasets_in_2025-01-30={m.dataset_id.nunique()}/{s.dataset_id.nunique()}", flush=True)
