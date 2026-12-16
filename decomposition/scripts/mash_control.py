"""Counts the positive-control variants: eQTLs that act in one tissue but whose gene is
widely expressed. Rules are those of the allele-test pre-registration, section 10.
Primary set: mash's own tissue level. Strict subset: also specific after averaging into our groups.
Run from ~/research/main:
  python decomposition/scripts/mash_control.py | tee decomposition/logs/mash_control.log
"""
import re
import numpy as np
import pandas as pd
from coord_check import check_table

FZ = "decomposition/data/frozen/"
INT = "decomposition/data/interim/"
OUT = "decomposition/results/control/candidates.csv"
RATIO, LFSR, MIN_TPM, MIN_GROUPS = 2.0, 0.05, 1.0, 24

def norm(s):
    return re.sub(r"[^a-z0-9]", "", str(s).lower())

pm = pd.read_csv(INT + "mash_posterior_means.csv.gz", index_col=0)
lf = pd.read_csv(INT + "mash_lfsr.csv.gz", index_col=0)
assert pm.shape == lf.shape and (pm.index == lf.index).all()
print(f"mash variants: {len(pm):,}; tissues: {pm.shape[1]}")

# mash tissues -> our 31 groups
# GTEx renamed one tissue between releases; mash uses the v6/v8 name.
ALIASES = {"Cells_Cultured_fibroblasts": "Cells_Transformed_fibroblasts"}
tm = pd.read_csv(FZ + "tissue_map.csv")
tm["mash_name"] = tm["subtissue_v10"].replace(ALIASES)
tm["key"] = tm["mash_name"].map(norm)
print("aliases applied:", ALIASES)
mash_key = {norm(c): c for c in pm.columns}
tm["mash"] = tm["key"].map(mash_key)
used = tm.dropna(subset=["mash"])
print(f"our subtissues with a mash tissue: {len(used)} of {len(tm)}")
print("our subtissues with none:", sorted(set(tm.loc[tm['mash'].isna(), 'subtissue_v10'])))
print("mash tissues not in our map:", sorted(set(pm.columns) - set(used['mash'])))
print(f"groups reachable: {used['group'].nunique()} of {tm['group'].nunique()}")

cols = list(used["mash"])
E = pm[cols].to_numpy()
L = lf[cols].to_numpy()
A = np.abs(E)

# rule 1: one tissue more than twice every other
order = np.argsort(-A, axis=1)
top, second = order[:, 0], order[:, 1]
rows = np.arange(len(A))
specific = A[rows, top] > RATIO * A[rows, second]
# rule 2: significant there
sig = L[rows, top] < LFSR
print(f"\nfactor-of-{RATIO:g} specific: {specific.sum():,}; also lfsr < {LFSR}: {(specific & sig).sum():,}")

v = pd.DataFrame({"name": pm.index, "top_tissue": [cols[i] for i in top],
                  "top_effect": E[rows, top], "top_lfsr": L[rows, top],
                  "specific": specific, "sig": sig})
parts = v["name"].str.rsplit("_", n=5, expand=True)
v["gene"] = parts[0]
v["gene_nov"] = v["gene"].str.replace(r"\.\d+$", "", regex=True)
v["chr"] = "chr" + parts[1]
v["pos"] = parts[2].astype(int)
v["ref"], v["alt"] = parts[3], parts[4]
assert (parts[5] == "b37").all(), "not all rows are b37"
v["group"] = v["top_tissue"].map(used.set_index("mash")["group"])

# rule 3: the gene is widely expressed
e = pd.read_csv(INT + "expr_groups_v8_31.csv.gz")
gcols = [c for c in e.columns if c not in ("gene_id", "gene_id_nov", "gene_name")]
e = e.drop_duplicates("gene_id_nov").set_index("gene_id_nov")[gcols]
n_on = (e >= MIN_TPM).sum(axis=1)
v["genes_groups_on"] = v["gene_nov"].map(n_on)
v["wide"] = v["genes_groups_on"] >= MIN_GROUPS
print(f"genes found in the expression table: {v['genes_groups_on'].notna().sum():,} of {len(v):,}")
print(f"expressed in at least {MIN_GROUPS} of 31 groups: {v['wide'].sum():,}")

keep = v[v["specific"] & v["sig"] & v["wide"]].copy()
print(f"\nPRIMARY SET: {len(keep):,} variants, {keep['gene'].nunique():,} genes")

# strict subset: still specific after averaging subtissues into our groups
w = used.copy()
w["w"] = w.groupby("group")["weight"].transform(lambda x: x / x.sum())
W = pd.DataFrame(0.0, index=cols, columns=sorted(w["group"].unique()))
for r in w.itertuples():
    W.loc[r.mash, r.group] = r.w
G = np.abs(E @ W.to_numpy())
gorder = np.argsort(-G, axis=1)
gtop, gsecond = gorder[:, 0], gorder[:, 1]
gspec = G[rows, gtop] > RATIO * G[rows, gsecond]
gname = np.array(W.columns)[gtop]
v["group_consistent"] = gspec & (gname == v["group"].to_numpy())
keep["group_consistent"] = v.loc[keep.index, "group_consistent"]
print(f"STRICT SUBSET (also specific at group level): {int(keep['group_consistent'].sum()):,}")

check_table(keep, chrom_col="chr", pos_col="pos", ref_col="ref", label="control", build="hg19")

print("\nper group:")
t = keep.groupby("group").agg(primary=("name", "size"), strict=("group_consistent", "sum"))
print(t.to_string())
print(f"\ngroups with any: {len(t)}; with at least 10: {(t['primary'] >= 10).sum()}")
print(f"\nPASS the pre-registered minimum of 100: {len(keep) >= 100}")

import pysam
from pyliftover import LiftOver

# the pre-registration is SNPs only; letters must be single bases
snp = (keep["ref"].str.len() == 1) & (keep["alt"].str.len() == 1)
print(f"\nSNPs: {int(snp.sum()):,} of {len(keep):,}")
keep = keep[snp].copy()

lo = LiftOver("decomposition/data/raw/genome/hg19ToHg38.over.chain.gz")

def lift(c, p):
    hits = lo.convert_coordinate(c, int(p) - 1)
    if not hits or len(hits) > 1:
        return None, None, "unmapped" if not hits else "multiple"
    c2, p0, strand, _ = hits[0]
    if c2 != c:
        return None, None, "other_chrom"
    return c2, p0 + 1, "ok" if strand == "+" else "minus_strand"

keep["chr_hg38"], keep["pos_hg38"], keep["liftover_status"] = zip(*[lift(c, p) for c, p in zip(keep["chr"], keep["pos"])])
print("liftover:", keep["liftover_status"].value_counts().to_dict())

ok = keep[keep["pos_hg38"].notna()].copy()
ok["pos_hg38"] = ok["pos_hg38"].astype(int)
fa = pysam.FastaFile("decomposition/data/raw/genome/hg38.fa")
ok["hg38_base"] = [fa.fetch(c, p - 1, p).upper() for c, p in zip(ok["chr_hg38"], ok["pos_hg38"])]
mismatch = ok["hg38_base"] != ok["ref"]
print(f"reference letter differs between builds: {int(mismatch.sum())} dropped")
ok = ok[~mismatch].copy()

check_table(ok, chrom_col="chr_hg38", pos_col="pos_hg38", ref_col="ref", label="control hg38", build="hg38")
print(f"\nUSABLE IN BOTH BUILDS: {len(ok):,} of {len(keep):,}")
print("per group, usable:")
t2 = ok.groupby("group").agg(primary=("name", "size"), strict=("group_consistent", "sum"))
print(t2.to_string())
print(f"groups with at least 10: {(t2['primary'] >= 10).sum()}")

ok.to_csv(OUT, index=False)
print(f"\nsaved {OUT}")