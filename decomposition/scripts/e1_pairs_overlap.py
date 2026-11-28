# E1.3: (1) the authors' six pairs (pre-reg section 8): is the pair's group above 0.5 in the full-size
# reference-only table? Count out of 6 vs chance (sum over pairs of the share of that trait's groups labelled).
# (2) Full-size overlap of labelled groups, reference-only vs published-style (description only, section 7).
# (3) Post hoc readable flag: self-agreement interval clear of the luck interval (main measure, from E1.2).
# Deterministic: no seed needed.
import hashlib, os
import numpy as np
import pandas as pd
from table_fn import build_table

FZ, OUT = "decomposition/data/frozen/", "decomposition/results/e1/"
RUNS = ["v8_window", "v8_nearest", "v10_window"]
pd.set_option("display.width", 250)

known = {}
for line in open(FZ + "frozen.sha256"):
    if line.strip():
        h, name = line.split()
        known[os.path.basename(name.lstrip("*"))] = h
for f in ["fig4c_reconstructed_set.csv", "author_pairs.csv"]:
    assert f in known, f"{f} is not in frozen.sha256"
    assert known[f] == hashlib.sha256(open(FZ + f, "rb").read()).hexdigest(), f"{f} changed since the freeze"
print("frozen files match their fingerprints")

# published-style table, full size (reconstructed method)
rec = pd.read_csv(FZ + "fig4c_reconstructed_set.csv")
long = pd.read_parquet("decomposition/data/interim/fig_scores_long.parquet")
pub, _ = build_table(long[long["variant"].isin(rec["variant"])], rec[["variant", "label"]], ddof=0, agg="mean")
P = pub.pivot(index="label", columns="group", values="trait_z")
traits, groups = list(P.index), list(P.columns)
chk = [round(P.loc[t, g], 2) for t, g in [("Cholesterol", "liver"), ("MCH", "bone_marrow"), ("MC", "blood"), ("Diastolic BP", "heart")]]
print(f"published-style check: {chk} (Gate 1 reconstruction: [2.41, 1.06, 1.5, 0.56])")

ap = pd.read_csv(FZ + "author_pairs.csv")
lab = [c for c in ap.columns if ap[c].isin(traits).all()]
grp = [c for c in ap.columns if ap[c].isin(groups).all()]
assert len(lab) == 1 and len(grp) == 1, f"cannot find the trait and group columns: {list(ap.columns)}"
ap = ap[[lab[0], grp[0]]].set_axis(["label", "group"], axis=1)
assert len(ap) == 6, f"expected 6 pairs, got {len(ap)}"

pairs, ov = [], []
for run in RUNS:
    R = pd.read_csv(f"{OUT}table_ref_{run}.csv").pivot(index="label", columns="group", values="trait_z").loc[traits, groups]
    lab_R, lab_P = R > 0.5, P > 0.5
    yes = []
    for t, g in zip(ap["label"], ap["group"]):
        yes.append(bool(lab_R.loc[t, g]))
        pairs.append({"run": run, "pair": f"{t} - {g}", "ref_z": round(R.loc[t, g], 2), "ref_above_0.5": yes[-1],
                      "pub_z": round(P.loc[t, g], 2), "share_of_trait_groups_labelled": round(lab_R.loc[t].mean(), 3)})
    chance = sum(lab_R.loc[t].mean() for t in ap["label"])
    print(f"{run}: author pairs above 0.5 in the reference-only table: {sum(yes)} of 6 (chance {chance:.2f})")
    for t in traits:
        a, b = lab_R.loc[t].to_numpy(), lab_P.loc[t].to_numpy()
        either = int((a | b).sum())
        ov.append({"run": run, "trait": t, "ref_labelled": ", ".join(np.array(groups)[a]),
                   "pub_labelled": ", ".join(np.array(groups)[b]),
                   "overlap": 1.0 if either == 0 else round(int((a & b).sum()) / either, 2)})
pairs, ov = pd.DataFrame(pairs), pd.DataFrame(ov)
pairs.to_csv(OUT + "author_pairs_e1.csv", index=False)
ov.to_csv(OUT + "fullsize_overlap.csv", index=False)
print("\nauthor pairs, main run (v8 window)")
print(pairs[pairs["run"] == "v8_window"].drop(columns="run").to_string(index=False))
print("\nabove 0.5, all runs")
print(pairs.pivot(index="pair", columns="run", values="ref_above_0.5")[RUNS].to_string())
print("\nfull-size overlap, main run (v8 window)")
print(ov[ov["run"] == "v8_window"].drop(columns="run").to_string(index=False))

# post hoc readable flag: self-agreement interval clear of the luck interval (Pearson r)
sp = pd.read_csv(OUT + "readings_splits.csv")
rd = pd.read_csv(OUT + "readings_summary.csv")[["run", "trait", "units", "reading"]]
flag = []
for (run, t), d in sp.groupby(["run", "trait"]):
    s_lo, s_hi = np.nanpercentile(d["self_r"], [2.5, 97.5])
    l_lo, l_hi = np.nanpercentile(d["luck_r"], [2.5, 97.5])
    flag.append({"run": run, "trait": t, "self_low": round(s_lo, 3), "luck_high": round(l_hi, 3),
                 "readable": bool(s_lo > l_hi or s_hi < l_lo)})
flag = rd.merge(pd.DataFrame(flag), on=["run", "trait"])
flag.to_csv(OUT + "readable_flag_posthoc.csv", index=False)
print("\nreadable flag (post hoc), main run (v8 window)")
print(flag[flag["run"] == "v8_window"].drop(columns="run").to_string(index=False))
for run in RUNS:
    f = flag[flag["run"] == run]
    print(f"{run}: readable {int(f['readable'].sum())} of 15; readings among readable: "
          f"{f.loc[f['readable'], 'reading'].value_counts().to_dict()}")