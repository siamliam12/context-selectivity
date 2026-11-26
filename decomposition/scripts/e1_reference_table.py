# E1.1: the reference-only table from measured expression (no model, no alleles).
# Per figure locus: summed TPM of the window genes per group -> log(x + 1) -> each group standardized
# across all D5 sample loci (gene deserts included) -> Z across the 31 groups -> per-trait mean over
# the reconstructed set. Zero spread is checked on raw TPM before rescaling (the D5 fix).
# Deterministic: no seed needed.
import hashlib, os
import numpy as np
import pandas as pd
from table_fn import variant_z, trait_table

FZ = "decomposition/data/frozen/"
LOC = "decomposition/data/interim/locus_expression.parquet"
OUT = "decomposition/results/e1/"
os.makedirs(OUT, exist_ok=True)
RUNS = [("v8", "window"), ("v8", "nearest"), ("v10", "window")]          # main first, then the two checks
D5_LEFT_OUT = {("v8", "window"): 5100, ("v8", "nearest"): 11732, ("v10", "window"): 5256}

known = {}
for line in open(FZ + "frozen.sha256"):
    if line.strip():
        h, name = line.split()
        known[os.path.basename(name.lstrip("*"))] = h
for f in ["fig4c_reconstructed_set.csv", "track_map.csv"]:
    assert known[f] == hashlib.sha256(open(FZ + f, "rb").read()).hexdigest(), f"{f} changed since the freeze"
print("frozen files match their fingerprints")

rec = pd.read_csv(FZ + "fig4c_reconstructed_set.csv")
fig_all = set(pd.read_csv(FZ + "variants.csv")["variant"])
groups = sorted(pd.read_csv(FZ + "track_map.csv")["group"].unique())
loc = pd.read_parquet(LOC)
meta = ["variant", "source", "n_genes", "inside_gene", "version", "genes"]
assert len(groups) == 31 and set(loc.columns) - set(meta) == set(groups), "expression groups differ from track groups"
rv = rec["variant"].drop_duplicates()
print(f"reconstructed set: {len(rec):,} rows, {len(rv):,} variants; figure variants: {len(fig_all):,}")

per_trait = {}
for version, genes in RUNS:
    tag = f"{version}_{genes}"
    e = loc[(loc["version"] == version) & (loc["genes"] == genes)]
    ref = e[e["source"] == "d5"].drop_duplicates("variant").set_index("variant")
    fig = e[e["source"] == "fig"]
    assert not fig["variant"].duplicated().any(), "a figure variant appears twice"
    fig = fig.set_index("variant")

    # reference: every D5 locus (pre-reg line 93, same as D5)
    lr = np.log1p(ref[groups])
    mu, sd = lr.mean(), lr.std(ddof=0)
    assert (sd > 0).all(), "a group has no spread across the D5 loci"
    ref_zero = int((ref[groups].std(axis=1, ddof=0) == 0).sum())

    # figure loci: zero spread on raw TPM first, then log, rescale, Z across groups
    ok = fig[groups].std(axis=1, ddof=0) > 0
    resc = (np.log1p(fig.loc[ok, groups]) - mu) / sd
    resc.index.name, resc.columns.name = "variant", "group"
    z, n0 = variant_z(resc, ddof=0)
    assert n0 == 0, "zero spread after rescaling should not happen"
    z.to_parquet(f"{OUT}variant_z_{tag}.parquet")

    missing = sorted(fig_all - set(fig.index))
    reason = ("nearest gene not expressed" if genes == "nearest"
              else np.where(fig.loc[~ok, "n_genes"].to_numpy() == 0, "no gene in window", "genes not expressed"))
    why = pd.concat([pd.DataFrame({"variant": missing, "reason": "no hg38 position"}),
                     pd.DataFrame({"variant": fig.index[~ok], "reason": reason})], ignore_index=True)
    why.to_csv(f"{OUT}left_out_{tag}.csv", index=False)

    tbl = trait_table(z, rec[["variant", "label"]], agg="mean")
    assert len(tbl) == 465, f"expected 465 cells, got {len(tbl)}"
    tbl.to_csv(f"{OUT}table_ref_{tag}.csv", index=False)

    lost = why[why["variant"].isin(rv)]
    per_trait[tag] = rec[~rec["variant"].isin(z.index)].groupby("label").size()
    print(f"\n{tag}")
    print(f"  D5 reference: {len(ref):,} loci, zero raw spread {ref_zero:,} (D5 left out {D5_LEFT_OUT[(version, genes)]:,})")
    print(f"  figure variants used: {len(z):,} of {len(fig_all):,}")
    print(f"  reconstructed set: {int(rv.isin(z.index).sum()):,} of {len(rv):,} variants kept; "
          f"left out: {lost['reason'].value_counts().to_dict()}")

pt = pd.DataFrame(per_trait).reindex(sorted(rec["label"].unique())).fillna(0).astype(int)
pt.insert(0, "rows", rec.groupby("label").size())
pt.to_csv(OUT + "left_out_per_trait.csv")
print("\nreconstructed-set rows left out, per trait")
print(pt.to_string())