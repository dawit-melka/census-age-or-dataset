# Released analysis inputs

| File | Contents |
|---|---|
| `sampled_cells_{tissue}.parquet` | The sampled cells used for all feature sets except composition. Columns: Census `soma_joinid` (release 2025-11-08), `dataset_id`, `observation_joinid` (stable across releases), `donor_unit` (collection‖donor_id), original `cell_type`, `coarse` class and `tissue`. In brain, embeddings and pseudobulk use only the cortical subset. |
| `folds_{tissue}.parquet` | Fold assignments for the primary donor-level analyses. `r1_fold` is the donor 5-fold (R1) fold (stratified by collection, seed 20261217). For leave-one-collection-out (R2), each donor is held out together with all donors of its `collection`. |

Out-of-fold predictions for every feature set and regime are in `results/oof/`.
