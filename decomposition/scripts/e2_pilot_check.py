# E2 pilot check: opens one chunk's output; checks shape, id order, track order, value range, clipped bins,
# and that the 89 tracks line up with their tissue groups (pipeline check only, not an E2 result).
import sys
import h5py
import numpy as np
import pandas as pd

E2 = "decomposition/data/interim/e2/"
name = sys.argv[1] if len(sys.argv) > 1 else "chunk_000"
F16MAX = np.finfo(np.float16).max
vcf_ids = pd.read_csv(f"{E2}vcf/{name}.vcf", sep="\t", comment="#", header=None)[2].tolist()
tg = pd.read_csv(E2 + "targets_89.txt", sep="\t", index_col=0)

with h5py.File(f"{E2}out/{name}/scores.h5", "r") as h:
    ids = [x.decode() for x in h["snp"][:]]
    tids = [x.decode() for x in h["target_ids"][:]]
    ref = h["REF"][:]
assert ids == vcf_ids, "output ids not in VCF order"
assert tids == tg["identifier"].tolist(), "output tracks not in targets-file order"
n, s, L, T = ref.shape
print(f"REF: {n} loci x {s} shift x {L} bins x {T} tracks; ids in VCF order; tracks in targets order")
assert (s, L, T) == (1, 6144, 89), "unexpected shape"
x = ref[:, 0].astype(np.float64)
print(f"values: min {x.min():.3g}, max {x.max():.3g}; NaN {int(np.isnan(x).sum())}; "
      f"bins at the float16 ceiling {int((ref == F16MAX).sum())}")
S = x.sum(axis=1)                                     # loci x tracks: coverage summed over 196,608 bp
print(f"summed coverage per locus and track: median {np.median(S):.4g}, range {S.min():.4g} to {S.max():.4g}")

# track-to-tissue alignment: predicted vs measured, each group across these loci, locus level removed
tm = pd.read_csv("decomposition/data/frozen/track_map.csv").set_index("model_index")
P = pd.DataFrame(np.log1p(S), index=ids, columns=tm.loc[tg.index, "group"].to_numpy())
P = P.T.groupby(level=0).mean().T
le = pd.read_parquet("decomposition/data/interim/locus_expression.parquet")
le = le[(le["version"] == "v8") & (le["genes"] == "window")]
d5 = pd.read_csv("decomposition/data/interim/d5_sample_variants.csv")
d5["locus_id"] = d5["chr"].astype(str) + "_" + d5["pos"].astype(str)
v2l = pd.concat([pd.read_csv(E2 + "fig_variant_locus.csv"), d5[["variant", "locus_id"]]]).drop_duplicates("variant")
le = le.merge(v2l, on="variant").drop_duplicates("locus_id").set_index("locus_id")
common = [i for i in ids if i in le.index]
E = le.loc[common, P.columns]
E = np.log1p(E[E.std(axis=1) > 0])
P = P.loc[E.index]
def prep(M):
    M = (M - M.mean()) / M.std(ddof=0)
    return M.sub(M.mean(axis=1), axis=0).to_numpy()
C = np.corrcoef(prep(P).T, prep(E).T)[:31, 31:]
off = C[~np.eye(31, dtype=bool)]
print(f"alignment ({len(E)} loci with expression): own group r {np.nanmean(np.diag(C)):.2f} vs other groups "
      f"{np.nanmean(off):.2f}; own group is the best match for {int((np.nanargmax(np.nan_to_num(C, nan=-9), axis=1) == np.arange(31)).sum())} of 31")