"""Draws the 300-variant tuning set for choosing the summing window (allele prereg, section 6).
Random D5 SNPs, excluding the figure variants and the 10,000 D5 loci used in E2, so the
window is never tuned on data we report on. Seed master + 11. No model runs, no outcome.
Run from ~/research/main:
  python decomposition/scripts/tune_sample.py | tee decomposition/logs/tune_sample.log
"""
import os
import numpy as np
import pandas as pd
from coord_check import check_table

SEED, N = 20261116 + 11, 300
FZ = "decomposition/data/frozen/"
D5 = "decomposition/data/interim/d5_sample_variants.csv"
E2 = "decomposition/data/interim/e2/loci.csv"
OUT = FZ + "tuning_variants.csv"

d5 = pd.read_csv(D5)
print(f"D5 sample: {len(d5):,}")

fig = pd.read_csv(FZ + "variants.csv")
fig_key = set(zip(fig["CHR"].astype(str), fig["BP_hg19"].astype(int)))
print(f"figure variants: {len(fig):,}")

e2 = pd.read_csv(E2)
print(f"E2 loci file columns: {list(e2.columns)}; rows: {len(e2):,}")
cc = [c for c in e2.columns if c.lower() in ("chr", "chrom", "chromosome")][0]
pc = [c for c in e2.columns if c.lower() in ("pos", "bp", "position", "bp_hg19")][0]
e2_key = set(zip(e2[cc].astype(str).str.replace("chr", "", regex=False), e2[pc].astype(int)))
print(f"E2 loci excluded: {len(e2_key):,} (matched on {cc}, {pc})")

d5["chrn"] = d5["chr"].astype(str).str.replace("chr", "", regex=False)
d5["key"] = list(zip(d5["chrn"], d5["pos"].astype(int)))
pool = d5[
    (~d5["is_indel"].astype(bool))
    & (d5["liftover_status"] == "ok")
    & (~d5["key"].isin(fig_key))
    & (~d5["key"].isin(e2_key))
].copy()
print(f"\npool after SNP, liftover and exclusion filters: {len(pool):,}")
assert len(pool) >= N, "pool too small"

rng = np.random.default_rng(SEED)
pick = pool.iloc[np.sort(rng.choice(len(pool), N, replace=False))].copy().reset_index(drop=True)
pick["BP_hg38"] = pick["BP_hg38"].astype(int)

check_table(pick, chrom_col="chr", pos_col="pos", ref_col="ref", label="tuning hg19", build="hg19")
check_table(pick, chrom_col="chr_hg38", pos_col="BP_hg38", ref_col="ref", label="tuning hg38", build="hg38")

cols = ["variant", "chr", "pos", "ref", "alt", "chr_hg38", "BP_hg38"]
pick[cols].to_csv(OUT, index=False)
print(f"\nsaved {OUT}: {len(pick)} variants, seed {SEED}")
print(pick["chrn"].value_counts().sort_index().to_string())