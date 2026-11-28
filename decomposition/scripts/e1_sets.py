# E1 versions (Amendment 1): main = reconstructed set (set B in Sniff credible sets), mean over variants;
# setA = promoted set, mean over variants, own splits (seed +7); cs = the main rows averaged per credible
# set first (D4 splits). load() returns one row per averaging piece (a variant-trait row or a credible set),
# its unit, the published-style and reference-only Z matrices, the splits and the output folder.
import numpy as np
import pandas as pd
from table_fn import group_means, variant_z
from units_fn import assign_units

FZ = "decomposition/data/frozen/"
E1 = "decomposition/results/e1/"
RUNS = ["v8_window", "v8_nearest", "v10_window"]
OUTS = {"main": E1, "setA": E1 + "robust/setA/", "cs": E1 + "robust/cs/"}

def _piece_means(M, codes, k):
    S, n = np.zeros((k, M.shape[1])), np.zeros(k)
    ok = ~np.isnan(M).any(axis=1)
    np.add.at(S, codes[ok], M[ok])
    np.add.at(n, codes[ok], 1)
    with np.errstate(invalid="ignore", divide="ignore"):
        return S / n[:, None]

def load(version):
    if version in ("main", "cs"):
        rows = assign_units(pd.read_csv(FZ + "fig4c_reconstructed_set.csv"))
        splits = pd.read_parquet("decomposition/results/d4/splits.parquet")
    elif version == "setA":
        vt = pd.read_csv(FZ + "variant_traits.csv")
        rows = assign_units(vt[vt["direction"] == "promoted"][["variant", "label"]].reset_index(drop=True))
        splits = pd.read_parquet(E1 + "robust/splits_setA.parquet")
    else:
        raise ValueError(f"unknown version {version}")
    long = pd.read_parquet("decomposition/data/interim/fig_scores_long.parquet")
    zp, dropped = variant_z(group_means(long[long["variant"].isin(rows["variant"])]), ddof=0)
    assert dropped == 0 and rows["variant"].isin(zp.index).all()
    groups = list(zp.columns)
    P = zp.loc[rows["variant"], groups].to_numpy()
    R = {run: pd.read_parquet(f"{E1}variant_z_{run}.parquet")[groups].reindex(rows["variant"]).to_numpy()
         for run in RUNS}
    if version == "cs":
        key = rows["label"] + "#" + rows["cs_sniff"].astype(str)
        assert rows.groupby(key)["unit"].nunique().max() == 1, "a credible set spans two units"
        codes, uniq = pd.factorize(key)
        P = _piece_means(P, codes, len(uniq))
        R = {run: _piece_means(M, codes, len(uniq)) for run, M in R.items()}
        rows = rows.iloc[pd.Series(np.arange(len(rows))).groupby(codes).first().to_numpy()].reset_index(drop=True)
    return rows[["label", "unit"]].reset_index(drop=True), P, R, groups, splits, OUTS[version]