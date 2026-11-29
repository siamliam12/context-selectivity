# E2.1 prep: loci for the model's reference prediction (pre-reg section 6, E2).
# Loci = unique hg19 positions of all 5,704 figure variants (covers every Amendment 1 version) plus a seeded
# random 10,000 unique positions of the D5 sample (the rescaling reference). Each locus is written as a SNP:
# REF = the hg19 base, ALT = another base, so the reference prediction is the plain hg19 window centred on
# the locus. Also writes the 89-track targets file (model outputs 7522-7610, original row numbers kept)
# and splits the VCF into chunks of 100 spread over 4 GPUs.
import hashlib, os
import numpy as np
import pandas as pd
from coord_check import check_table

SEED, CHUNK, N_D5, N_GPU, HALF_IN = 20261116 + 8, 100, 10_000, 4, 262_144
FZ, E2 = "decomposition/data/frozen/", "decomposition/data/interim/e2/"
GENOME = "decomposition/data/raw/genome/hg19.fa"
TARGETS = "decomposition/data/raw/borzoi/targets_human.txt"
os.makedirs(E2 + "vcf", exist_ok=True)

known = {}
for line in open(FZ + "frozen.sha256"):
    if line.strip():
        h, name = line.split()
        known[os.path.basename(name.lstrip("*"))] = h
for f in ["variants.csv", "track_map.csv"]:
    assert known[f] == hashlib.sha256(open(FZ + f, "rb").read()).hexdigest(), f"{f} changed since the freeze"
print("frozen files match their fingerprints")

# figure variants and the D5 sample, position-checked
fv = pd.read_csv(FZ + "variants.csv")
fv["score_chr"] = "chr" + fv["CHR"].astype(str)
check_table(fv, chrom_col="score_chr", pos_col="BP_hg19", ref_col="score_ref", label="figure variants", build="hg19")
d5 = pd.read_csv("decomposition/data/interim/d5_sample_variants.csv")
d5["chr"] = d5["chr"].astype(str)
check_table(d5, chrom_col="chr", pos_col="pos", ref_col="ref", label="D5 sample", build="hg19")

fig_loci = fv[["score_chr", "BP_hg19"]].set_axis(["chr", "pos"], axis=1).drop_duplicates()
d5_all = d5[["chr", "pos"]].drop_duplicates().sort_values(["chr", "pos"]).reset_index(drop=True)
rng = np.random.default_rng(SEED)
d5_loci = d5_all.iloc[np.sort(rng.choice(len(d5_all), N_D5, replace=False))]
loci = (pd.concat([fig_loci.assign(is_fig=True, is_d5=False), d5_loci.assign(is_fig=False, is_d5=True)])
          .groupby(["chr", "pos"], as_index=False)[["is_fig", "is_d5"]].max()
          .sort_values(["chr", "pos"]).reset_index(drop=True))
loci["locus_id"] = loci["chr"] + "_" + loci["pos"].astype(str)

# hg19 base at each locus, read through the .fai index; then checked independently by coord_check
fai = pd.read_csv(GENOME + ".fai", sep="\t", header=None,
                  names=["name", "length", "offset", "linebases", "linewidth"]).set_index("name")
with open(GENOME, "rb") as fh:
    def base(c, p):
        r = fai.loc[c]
        fh.seek(int(r["offset"] + (p - 1) // r["linebases"] * r["linewidth"] + (p - 1) % r["linebases"]))
        return fh.read(1).decode().upper()
    loci["ref"] = [base(c, p) for c, p in zip(loci["chr"], loci["pos"])]
assert loci["ref"].isin(list("ACGT")).all(), "a locus sits on a non-ACGT base"
loci["alt"] = loci["ref"].map({"A": "C", "C": "G", "G": "T", "T": "A"})
check_table(loci, chrom_col="chr", pos_col="pos", ref_col="ref", label="E2 loci", build="hg19")
length = loci["chr"].map(fai["length"])
edge = (loci["pos"] <= HALF_IN) | (loci["pos"] > length - HALF_IN)
print(f"loci: {len(loci):,} (figure {int(loci['is_fig'].sum()):,}, D5 {int(loci['is_d5'].sum()):,}, both "
      f"{int((loci['is_fig'] & loci['is_d5']).sum())}); input window runs off a chromosome end: {int(edge.sum())}")

# targets: the 89 tracks, original row numbers kept (hound_snp uses them to pick model outputs)
tg = pd.read_csv(TARGETS, sep="\t", index_col=0)
tm = pd.read_csv(FZ + "track_map.csv")
want = list(range(7522, 7611))
mcol = [c for c in tm.columns if pd.api.types.is_integer_dtype(tm[c]) and set(tm[c]) == set(want)]
assert len(mcol) == 1, f"no track_map column holds model outputs 7522-7610: {list(tm.columns)}"
sub = tg.loc[want]
idc = [c for c in tm.columns if tm[c].astype(str).isin(sub["identifier"]).all()]
if idc:
    assert dict(zip(tm[mcol[0]], tm[idc[0]])) == dict(zip(sub.index, sub["identifier"])), "track identifiers differ"
    print(f"targets match track_map.csv by identifier (columns {mcol[0]}, {idc[0]})")
else:
    print("NOTE: no identifier column in track_map.csv to cross-check against")
print(f"targets: {len(sub)} rows, e.g. {sub['identifier'].head(2).tolist()} ... {sub['identifier'].tail(2).tolist()}; "
      f"unstranded: {bool((sub['strand_pair'] == sub.index).all())}")
sub.to_csv(E2 + "targets_89.txt", sep="\t")

# VCF chunks and GPU assignment
loci["chunk"] = np.arange(len(loci)) // CHUNK
loci["gpu"] = loci["chunk"] % N_GPU
header = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
chunks = []
for k, d in loci.groupby("chunk"):
    path = f"{E2}vcf/chunk_{k:03d}.vcf"
    with open(path, "w") as f:
        f.write(header)
        for r in d.itertuples():
            f.write(f"{r.chr}\t{r.pos}\t{r.locus_id}\t{r.ref}\t{r.alt}\t.\t.\t.\n")
    chunks.append((path, int(d["gpu"].iloc[0]), len(d)))
pd.DataFrame(chunks, columns=["vcf", "gpu", "n"]).to_csv(E2 + "chunks.csv", index=False)
loci.to_csv(E2 + "loci.csv", index=False)
fv.assign(locus_id=fv["score_chr"] + "_" + fv["BP_hg19"].astype(str))[["variant", "locus_id"]].to_csv(E2 + "fig_variant_locus.csv", index=False)
print(f"{len(chunks)} chunks of up to {CHUNK}; per GPU: {pd.Series([c[1] for c in chunks]).value_counts().sort_index().to_dict()}")