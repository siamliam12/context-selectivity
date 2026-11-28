# Resampling units (D4 method): trait x LD block (Berisa-Pickrell EUR, hg19); variants outside every
# block become their own unit. make_splits draws half-splits of each trait's units exactly as D4 did.
import numpy as np
import pandas as pd

BLOCKS = "decomposition/data/raw/ldblocks/EUR_fourier_ls-all.bed"

def assign_units(df):
    """df has 'variant' (CHR:BP:A1:A2, hg19) and 'label'. Returns a copy with 'block' and 'unit'."""
    df = df.copy()
    bl = pd.read_csv(BLOCKS, sep=r"\s+")
    df["CHR"] = df["variant"].str.split(":").str[0].astype(int)
    df["BP"] = df["variant"].str.split(":").str[1].astype(int)
    df["block"] = None
    for c, b in bl.groupby("chr"):
        m = df["CHR"].eq(int(c.replace("chr", "")))
        pos, starts, stops = df.loc[m, "BP"].to_numpy(), b["start"].to_numpy(), b["stop"].to_numpy()
        i = np.clip(np.searchsorted(starts, pos, side="right") - 1, 0, None)
        ok = (pos >= starts[i]) & (pos < stops[i])
        df.loc[m, "block"] = np.where(ok, c + ":" + starts[i].astype(str), None)
    df["outside_block"] = df["block"].isna()
    df["block"] = df["block"].fillna("none:" + df["variant"])
    df["unit"] = df["label"] + "|" + df["block"]
    return df

def make_splits(df, seed, n_splits=1000):
    """1,000 random splits of each trait's units into two halves (half 1 gets the smaller half)."""
    rng = np.random.default_rng(seed)
    traits = sorted(df["label"].unique())
    units = df.groupby("label")["unit"].unique()
    rows = []
    for s in range(n_splits):
        for t in traits:
            perm = rng.permutation(units[t])
            k = len(perm) // 2
            rows += [(s, u, 1) for u in perm[:k]] + [(s, u, 2) for u in perm[k:]]
    return pd.DataFrame(rows, columns=["split", "unit", "half"])