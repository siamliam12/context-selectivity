# E2.2: GPU output -> per-variant Z (pre-reg section 6, E2). Per locus and track: predicted coverage summed over
# the 6,144 bins (196,608 bp) in float64, then log(x + 1); each track standardized across the 10,000 D5 loci;
# mean of tracks per group; Z across the 31 groups per figure variant (table-function steps 1 and 2).
import os
import h5py
import numpy as np
import pandas as pd
from table_fn import variant_z

E2, OUT = "decomposition/data/interim/e2/", "decomposition/results/e2/"
os.makedirs(OUT, exist_ok=True)
F16MAX, HALF_IN = float(np.finfo(np.float16).max), 262_144

chunks = pd.read_csv(E2 + "chunks.csv")
names = [os.path.basename(v)[:-4] for v in chunks["vcf"]]
missing = [n for n in names if not os.path.exists(f"{E2}out32/{n}/DONE")]
assert not missing, f"chunks not finished: {missing}"
tg = pd.read_csv(E2 + "targets_89.txt", sep="\t", index_col=0)

ids, sums, over, bad = [], [], 0, 0
for n in names:
    vcf_ids = pd.read_csv(f"{E2}vcf/{n}.vcf", sep="\t", comment="#", header=None)[2].tolist()
    with h5py.File(f"{E2}out32/{n}/scores.h5", "r") as h:
        assert [x.decode() for x in h["snp"][:]] == vcf_ids, f"{n}: ids not in VCF order"
        assert [x.decode() for x in h["target_ids"][:]] == tg["identifier"].tolist(), f"{n}: track order differs"
        assert h["REF"].dtype == np.float32, f"{n}: not float32"
        x = h["REF"][:, 0].astype(np.float64)               # loci x bins x tracks
    bad += int((~np.isfinite(x)).sum())
    over += int((x > F16MAX).sum())
    ids += vcf_ids
    sums.append(x.sum(axis=1))
assert bad == 0, f"{bad} non-finite values"
S = pd.DataFrame(np.vstack(sums), index=ids, columns=tg.index)
assert S.index.is_unique
print(f"loci read: {len(S):,} from {len(names)} chunks; non-finite values 0; bins above the float16 ceiling (kept): {over:,}")
print(f"summed coverage: min {S.values.min():.4g}, median {np.median(S.values):.4g}, max {S.values.max():.4g}; "
      f"zero sums: {int((S.values == 0).sum())}")
S.set_axis(S.columns.astype(str), axis=1).to_parquet(E2 + "ref_sums.parquet")

# log, then each track standardized across the 10,000 D5 loci
loci = pd.read_csv(E2 + "loci.csv").set_index("locus_id")
assert set(loci.index) == set(S.index), "loci differ from loci.csv"
L = np.log1p(S)
d5 = loci.index[loci["is_d5"].astype(bool)]
mu, sd = L.loc[d5].mean(), L.loc[d5].std(ddof=0)
assert len(d5) == 10_000 and (sd > 0).all()
Zt = (L - mu) / sd

# mean of tracks per group, then Z across the 31 groups per figure variant
tm = pd.read_csv("decomposition/data/frozen/track_map.csv").set_index("model_index")
G = Zt.T.groupby(tm.loc[tg.index, "group"].to_numpy()).mean().T
fvl = pd.read_csv(E2 + "fig_variant_locus.csv")
gm = G.loc[fvl["locus_id"]].set_axis(fvl["variant"])
gm.index.name, gm.columns.name = "variant", "group"
z, n0 = variant_z(gm, ddof=0)
z.to_parquet(OUT + "variant_z_e2.parquet")
print(f"figure variants: {len(z):,} with a profile; zero spread {n0}; groups {G.shape[1]}")

fai = pd.read_csv("decomposition/data/raw/genome/hg19.fa.fai", sep="\t", header=None, usecols=[0, 1],
                  names=["chr", "length"]).set_index("chr")["length"]
lo = pd.read_csv(E2 + "loci.csv")
edge = (lo["pos"] <= HALF_IN) | (lo["pos"] > lo["chr"].map(fai) - HALF_IN)
print(f"edge loci (window runs off a chromosome end): {int(edge.sum())}; of them figure loci "
      f"{int((edge & lo['is_fig'].astype(bool)).sum())}, D5 loci {int((edge & lo['is_d5'].astype(bool)).sum())}")
lo.loc[edge, ["locus_id", "chr", "pos", "is_fig", "is_d5"]].to_csv(OUT + "edge_loci.csv", index=False)