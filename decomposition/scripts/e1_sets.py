# E1/E2 versions (Amendment 1): main = reconstructed set (set B in Sniff credible sets), mean over variants;
# setA = promoted set, mean over variants, own splits (seed +7); cs = the main rows averaged per credible set first
# (D4 splits). Sources: e1 = measured expression (three runs), e2 = the model's own reference prediction.
# load() returns one row per averaging piece (a variant-trait row or a credible set), its unit, the published-style
# and reference-only Z matrices, the splits, the output folder and the run names.
import numpy as np
import pandas as pd
from table_fn import group_means, variant_z
from units_fn import assign_units

FZ = "decomposition/data/frozen/"
E1 = "decomposition/results/e1/"
E2 = "decomposition/results/e2/"
SOURCES = {"e1": {"dir": E1, "runs": ["v8_window", "v8_nearest", "v10_window"], "z": E1 + "variant_z_{run}.parquet"},
           "e2": {"dir": E2, "runs": ["e2"], "z": E2 + "variant_z_e2.parquet"}}
RUNS = SOURCES["e1"]["runs"]

def _piece_means(M, codes, k):
    S, n = np.zeros((k, M.shape[1])), np.zeros(k)
    ok = ~np.isnan(M).any(axis=1)
    np.add.at(S, codes[ok], M[ok])
    np.add.at(n, codes[ok], 1)
    with np.errstate(invalid="ignore", divide="ignore"):
        return S / n[:, None]

def load(version, source="e1"):
    src = SOURCES[source]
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
    R = {run: pd.read_parquet(src["z"].format(run=run))[groups].reindex(rows["variant"]).to_numpy()
         for run in src["runs"]}
    if version == "cs":
        key = rows["label"] + "#" + rows["cs_sniff"].astype(str)
        assert rows.groupby(key)["unit"].nunique().max() == 1, "a credible set spans two units"
        codes, uniq = pd.factorize(key)
        P = _piece_means(P, codes, len(uniq))
        R = {run: _piece_means(M, codes, len(uniq)) for run, M in R.items()}
        rows = rows.iloc[pd.Series(np.arange(len(rows))).groupby(codes).first().to_numpy()].reset_index(drop=True)
    out = src["dir"] if version == "main" else f"{src['dir']}robust/{version}/"
    return rows[["label", "unit"]].reset_index(drop=True), P, R, groups, splits, out, src["runs"]