"""Offline check on the AlphaGenome pilot. No API calls.
1. Does each of our 31 groups have a GTEx track in AlphaGenome 1?
2. Is the allele effect (S_alt - S_ref) tissue-specific, or one shared shift?
Run from ~/research/main:  python decomposition/scripts/ag_coverage.py | tee decomposition/logs/ag_coverage.log
"""
import re
import numpy as np
import pandas as pd

MAP = "decomposition/data/frozen/tissue_map.csv"
TRACKS = "decomposition/results/ag/smoke/rna_seq_tracks.csv"
RET = "decomposition/results/ag/pilot/returned_tracks.csv"
SUMS = "decomposition/results/ag/pilot/pilot_sums.csv"


def norm(s):
    return re.sub(r"[^a-z0-9]", "", str(s).lower())


tm = pd.read_csv(MAP)
tr = pd.read_csv(TRACKS)
g = tr[tr["gtex_tissue"].notna() & tr["gtex_tissue"].astype(str).str.strip().ne("")]
ag_names = {norm(x): x for x in g["gtex_tissue"].unique()}
print(f"AlphaGenome GTEx tissues: {len(ag_names)}; example values: {list(ag_names.values())[:4]}")

tm["key"] = tm["subtissue_v10"].map(norm)
tm["has_track"] = tm["key"].isin(ag_names)
k562 = tr["biosample_name"].astype(str).str.contains("K562", case=False).sum()
print(f"K562 tracks: {k562}")

print("\n=== 1. COVERAGE OF OUR 31 GROUPS ===")
rows = []
for grp, d in tm.groupby("group"):
    rows.append((grp, len(d), int(d["has_track"].sum()), "; ".join(d.loc[~d["has_track"], "subtissue_v10"])))
cov = pd.DataFrame(rows, columns=["group", "subtissues", "with_track", "missing"])
print(cov.to_string(index=False))
print(f"\ngroups with at least one matching track: {(cov.with_track > 0).sum()} of {len(cov)}")
print(f"groups with none: {list(cov.loc[cov.with_track == 0, 'group'])}")
used = set(tm.loc[tm.has_track, "key"])
print("AlphaGenome tissues not in our map:", [v for k, v in ag_names.items() if k not in used])

print("\n=== 2. IS THE ALLELE EFFECT TISSUE-SPECIFIC? (GTEx tracks only) ===")
ret = pd.read_csv(RET)
gt = ret[ret["gtex_tissue"].notna() & ret["gtex_tissue"].astype(str).str.strip().ne("")]
s = pd.read_csv(SUMS)
s = s[s["track"].isin(set(gt["track"]))].copy()
s["eff"] = s["S_alt"] - s["S_ref"]
print(f"GTEx tracks in the pilot: {gt['track'].nunique()}")
out = []
for loc, d in s.groupby("locus"):
    e = d["eff"].to_numpy()
    c = np.corrcoef(e, d["S_ref"].to_numpy() - d["S_ref"].mean())[0, 1] if e.std() > 0 else np.nan
    out.append((loc, e.mean(), e.std(), np.abs(e).max(), c))
o = pd.DataFrame(out, columns=["locus", "mean_effect", "sd_across_tissues", "max_abs", "corr_with_tissue_level"])
print(o.round(5).to_string(index=False))
sh = (o["mean_effect"].abs() / (o["mean_effect"].abs() + o["sd_across_tissues"])).median()
print(f"\nmedian share of effect that is one shared shift (|mean| / (|mean| + SD across tissues)): {sh:.2f}")
print("near 1 = same shift in every tissue; near 0 = tissue-specific")