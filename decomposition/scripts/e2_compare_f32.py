# Compares one chunk stored as float16 (release REF) and as float32 (wrapper): below the float16 ceiling the
# values must agree to float16 rounding; at the ceiling we see the true values.
import sys
import h5py
import numpy as np

E2 = "decomposition/data/interim/e2/out/"
a, b = sys.argv[1], sys.argv[2]
with h5py.File(f"{E2}{a}/scores.h5", "r") as h1, h5py.File(f"{E2}{b}/scores.h5", "r") as h2:
    assert [x for x in h1["snp"][:]] == [x for x in h2["snp"][:]], "different loci"
    x16, x32 = h1["REF"][:].astype(np.float64), h2["REF"][:].astype(np.float64)
print(f"dtypes: {a} float16, {b} {x32.dtype}; shapes {x16.shape} {x32.shape}")
cap = x16 == float(np.finfo(np.float16).max)
ok = ~cap
rel = np.abs(x32[ok] - x16[ok]) / np.maximum(np.abs(x32[ok]), 1e-3)
print(f"below the ceiling: largest relative difference {rel.max():.2e}, 99.9th percentile {np.percentile(rel, 99.9):.2e}")
print(f"ceiling bins: {int(cap.sum())}; float32 values there: min {x32[cap].min():.4g}, max {x32[cap].max():.4g}; "
      f"inf {int(np.isinf(x32[cap]).sum())}")
s16, s32 = x16.sum(axis=(1, 2)), x32.sum(axis=(1, 2))
d = np.abs(np.log1p(s32) - np.log1p(s16))
print(f"log(summed coverage + 1), float32 minus float16: largest {d.max():.4f} "
      f"(locus-track pairs with any capped bin: {int(cap.any(axis=(1, 2)).sum())})")