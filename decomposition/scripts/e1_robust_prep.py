# E1.5 prep (Amendment 1 robustness): (1) units_fn reproduces D4's units and splits exactly;
# (2) set A (promoted, abs(dPIP) > 0.25): units and 1,000 new splits (seed +7, D4 method);
# (3) per-credible-set version: one chromosome per trait + cs_sniff; credible sets crossing an LD block.
import hashlib, os
import numpy as np
import pandas as pd
from units_fn import assign_units, make_splits

FZ, OUT = "decomposition/data/frozen/", "decomposition/results/e1/robust/"
os.makedirs(OUT, exist_ok=True)
SEED_A = 20261116 + 7

known = {}
for line in open(FZ + "frozen.sha256"):
    if line.strip():
        h, name = line.split()
        known[os.path.basename(name.lstrip("*"))] = h
for f in ["fig4c_reconstructed_set.csv", "variant_traits.csv"]:
    assert known[f] == hashlib.sha256(open(FZ + f, "rb").read()).hexdigest(), f"{f} changed since the freeze"
print("frozen files match their fingerprints")

# (1) the helper must reproduce D4 exactly
rec = assign_units(pd.read_csv(FZ + "fig4c_reconstructed_set.csv"))
d4 = pd.read_parquet("decomposition/results/d4/splits.parquet")
pd.testing.assert_frame_equal(make_splits(rec, 20261116 + 4).reset_index(drop=True),
                              d4.reset_index(drop=True), check_dtype=False)
print(f"helper reproduces D4: {rec['unit'].nunique():,} units, {d4['split'].nunique():,} splits identical")

# (2) set A
vt = pd.read_csv(FZ + "variant_traits.csv")
setA = assign_units(vt[vt["direction"] == "promoted"][["variant", "label"]].reset_index(drop=True))
setA[["variant", "label", "block", "unit"]].to_csv(OUT + "rows_setA.csv", index=False)
spA = make_splits(setA, SEED_A)
spA.to_parquet(OUT + "splits_setA.parquet", index=False)
zr = pd.read_parquet("decomposition/results/e1/variant_z_v8_window.parquet")
print(f"\nset A: {len(setA):,} rows, {setA['variant'].nunique():,} variants, {setA['unit'].nunique():,} units; "
      f"outside every block {int(setA['outside_block'].sum())}")
print(f"  variants also in the reconstructed set: {setA['variant'].isin(rec['variant']).sum():,} rows; "
      f"units shared with the main run: {len(set(setA['unit']) & set(rec['unit'])):,}")
print(f"  variants with expression data (v8 window): {setA['variant'].drop_duplicates().isin(zr.index).sum():,} "
      f"of {setA['variant'].nunique():,}")
print("  units per trait:", setA.groupby("label")["unit"].nunique().to_dict())
print(f"  saved {OUT}splits_setA.parquet: {len(spA):,} rows")

# (3) per-credible-set checks
print(f"\nper credible set: cs_sniff examples {rec['cs_sniff'].head(3).tolist()}")
assert not rec["cs_sniff"].astype(str).str.endswith(":0").any(), "a row is not in a Sniff credible set"
g = rec.groupby(["label", "cs_sniff"])
n_chr, n_unit = g["CHR"].nunique(), g["unit"].nunique()
cross = n_unit[n_unit > 1].index
rows_cross = rec.set_index(["label", "cs_sniff"]).index.isin(cross).sum()
print(f"  credible sets (trait + cs_sniff): {len(n_chr):,}; on more than one chromosome: {int((n_chr > 1).sum())}")
print(f"  crossing an LD block boundary: {len(cross)} credible sets, {int(rows_cross)} rows")
print(f"  pieces (trait + cs_sniff + unit): {rec.groupby(['label', 'cs_sniff', 'unit']).ngroups:,}")
print("  credible sets per trait:", rec.groupby("label")["cs_sniff"].nunique().to_dict())