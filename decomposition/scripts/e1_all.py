# E1/E2, every analysis for one version and source (Amendment 1 robustness): readings (as E1.2); author pairs,
# full-size overlap and post hoc readable flag (as E1.3); cell-level test (as E1.4).
# Usage: python decomposition/scripts/e1_all.py main|setA|cs [e1|e2]   (source defaults to e1)
# Same seeds for every source, so E1 and E2 get identical splits, luck shuffles and cell-test shuffles.
# "main e1" must reproduce the committed E1 outputs exactly (afterwards git status shows no change).
import os, sys
import numpy as np
import pandas as pd
from e1_sets import load, FZ

SET = sys.argv[1]
SOURCE = sys.argv[2] if len(sys.argv) > 2 else "e1"
SEED_READ, SEED_CELL, N_SHUF = 20261116 + 6, 20261116 + 9, 10_000
CHECK = [("Cholesterol", "liver"), ("MCH", "bone_marrow"), ("MC", "blood"), ("Diastolic BP", "heart")]
pd.set_option("display.width", 250)

pieces, P, REFM, groups, splits, OUT, RUNS = load(SET, SOURCE)
MAIN = RUNS[0]
os.makedirs(OUT, exist_ok=True)
units, traits = sorted(pieces["unit"].unique()), sorted(pieces["label"].unique())
n_split = splits["split"].nunique()
assert set(units) == set(splits["unit"]), "units differ from the splits"
assert sorted(splits["split"].unique()) == list(range(n_split))
assert (splits.groupby("split").size() == len(units)).all()
u_code = pd.Categorical(pieces["unit"], categories=units).codes
t_of_u = pd.Categorical([u.split("|")[0] for u in units], categories=traits).codes
t_row = t_of_u[u_code]
n_units = np.bincount(t_of_u, minlength=len(traits))
H = np.zeros((n_split, len(units)), int)
H[splits["split"].to_numpy(), pd.Categorical(splits["unit"], categories=units).codes] = splits["half"].to_numpy()
assert (H > 0).all()
REF = {}
for run in RUNS:
    R = REFM[run]
    has = ~np.isnan(R).any(axis=1)
    u_has = np.zeros(len(units), bool)
    np.logical_or.at(u_has, u_code, has)
    REF[run] = (R, has, np.bincount(t_of_u[~u_has], minlength=len(traits)))
print(f"version {SET}, source {SOURCE}: {len(pieces):,} rows, {len(units):,} units, {n_split:,} splits; output {OUT}")

def trait_means(M, t, mask):
    S, n = np.zeros((len(traits), M.shape[1])), np.zeros(len(traits))
    np.add.at(S, t[mask], M[mask])
    np.add.at(n, t[mask], 1)
    with np.errstate(invalid="ignore", divide="ignore"):
        return S / n[:, None]

def rowcorr(A, B):
    a, b = A - A.mean(1, keepdims=True), B - B.mean(1, keepdims=True)
    with np.errstate(invalid="ignore", divide="ignore"):
        return (a * b).sum(1) / np.sqrt((a * a).sum(1) * (b * b).sum(1))

def overlap(A, B):
    a, b = A > 0.5, B > 0.5
    both, either = (a & b).sum(1), (a | b).sum(1)
    o = np.where(either == 0, 1.0, both / np.maximum(either, 1))
    o[np.isnan(A).any(1) | np.isnan(B).any(1)] = np.nan
    return o

# ---------- readings (as E1.2)
rng = np.random.default_rng(SEED_READ)
res = {run: {k: np.zeros((n_split, len(traits))) for k in ["main_r", "luck_r", "main_o", "luck_o"]} for run in RUNS}
self_r, self_o = np.zeros((n_split, len(traits))), np.zeros((n_split, len(traits)))
for s in range(n_split):
    half = H[s][u_code]
    P1, P2 = trait_means(P, t_row, half == 1), trait_means(P, t_row, half == 2)
    self_r[s], self_o[s] = rowcorr(P1, P2), overlap(P1, P2)
    h1 = np.where(H[s] == 1)[0]
    new_t = t_of_u.copy()
    new_t[rng.permutation(h1)] = t_of_u[h1]
    t_luck = new_t[u_code]
    for run in RUNS:
        R, has, _ = REF[run]
        R1, L1 = trait_means(R, t_row, (half == 1) & has), trait_means(R, t_luck, (half == 1) & has)
        res[run]["main_r"][s], res[run]["main_o"][s] = rowcorr(R1, P2), overlap(R1, P2)
        res[run]["luck_r"][s], res[run]["luck_o"][s] = rowcorr(L1, P2), overlap(L1, P2)
if SET == "main":
    d4r = pd.read_csv("decomposition/results/d4/self_agreement_splits.csv").pivot(
        index="split", columns="trait", values="r")[traits].to_numpy()
    assert np.nanmax(np.abs(d4r - self_r)) < 1e-10, "self-agreement differs from D4"
    print("self-agreement matches D4")

def iv(x):
    return np.nanmedian(x), np.nanpercentile(x, 2.5), np.nanpercentile(x, 97.5)
def fmt(t):
    return f"{t[0]:.2f} [{t[1]:.2f}, {t[2]:.2f}]"
def overlaps(a, b):
    return a[1] <= b[2] and b[1] <= a[2]
def reading(m, sf, lk):
    if overlaps(m, lk):
        return "little"
    if m[2] < lk[1]:
        return "below luck (outside the rule)"
    if overlaps(m, sf):
        return "essentially all"
    if m[1] > sf[2]:
        return "above self (outside the rule)"
    return "part"
sb = lambda x: 2 * x / (1 + x)

out, summ = [], []
for run in RUNS:
    r, no_ref = res[run], REF[run][2]
    for i, t in enumerate(traits):
        m, lk, sf = iv(r["main_r"][:, i]), iv(r["luck_r"][:, i]), iv(self_r[:, i])
        mo, lo, so = iv(r["main_o"][:, i]), iv(r["luck_o"][:, i]), iv(self_o[:, i])
        summ.append({"run": run, "trait": t, "units": int(n_units[i]), "units_no_ref": int(no_ref[i]),
                     "main_r": fmt(m), "luck_r": fmt(lk), "self_r": fmt(sf), "reading": reading(m, sf, lk),
                     "position": round((m[0] - lk[0]) / (sf[0] - lk[0]), 2),
                     "main_r_SB": fmt(iv(sb(r["main_r"][:, i]))), "self_r_SB": fmt(iv(sb(self_r[:, i]))),
                     "main_ov": fmt(mo), "luck_ov": fmt(lo), "self_ov": fmt(so), "reading_ov": reading(mo, so, lo),
                     "nan_splits": int(np.isnan(r["main_r"][:, i]).sum() + np.isnan(r["luck_r"][:, i]).sum())})
        out.append(pd.DataFrame({"run": run, "split": np.arange(n_split), "trait": t,
                                 "main_r": r["main_r"][:, i], "luck_r": r["luck_r"][:, i], "self_r": self_r[:, i],
                                 "main_o": r["main_o"][:, i], "luck_o": r["luck_o"][:, i], "self_o": self_o[:, i]}))
sp = pd.concat(out)
sp.to_csv(OUT + "readings_splits.csv", index=False)
summ = pd.DataFrame(summ)
summ.to_csv(OUT + "readings_summary.csv", index=False)
mr = summ[summ["run"] == MAIN].set_index("trait")
print(f"\nREADINGS ({MAIN}): profile correlation, median [95% interval]")
print(mr[["units", "units_no_ref", "main_r", "luck_r", "self_r", "reading", "position", "main_r_SB"]].to_string())
print("\nreadings in all runs")
print(summ.pivot(index="trait", columns="run", values="reading")[RUNS].to_string())
for run in RUNS:
    print(f"overall {run}: {summ.loc[summ['run'] == run, 'reading'].value_counts().to_dict()}")

# ---------- author pairs, full-size overlap, readable flag (as E1.3)
Pdf = pd.DataFrame(trait_means(P, t_row, np.ones(len(pieces), bool)), index=traits, columns=groups)
vals = [round(float(Pdf.loc[t, g]), 2) for t, g in CHECK]
print(f"\npublished-style values {vals} (main reconstruction: [2.41, 1.06, 1.5, 0.56])")
if SET == "main":
    assert vals == [2.41, 1.06, 1.5, 0.56]
else:
    Pdf.stack().reset_index().set_axis(["label", "group", "trait_z"], axis=1).to_csv(OUT + "table_pub.csv", index=False)
ap = pd.read_csv(FZ + "author_pairs.csv")
lab = [c for c in ap.columns if ap[c].isin(traits).all()]
grp = [c for c in ap.columns if ap[c].isin(groups).all()]
assert len(lab) == 1 and len(grp) == 1, f"cannot find the trait and group columns: {list(ap.columns)}"
ap = ap[[lab[0], grp[0]]].set_axis(["label", "group"], axis=1)
RT, pairs, ov = {}, [], []
for run in RUNS:
    R, has, _ = REF[run]
    Rdf = pd.DataFrame(trait_means(R, t_row, has), index=traits, columns=groups)
    RT[run] = Rdf
    if SET == "main" and SOURCE == "e1":
        saved = pd.read_csv(f"{OUT}table_ref_{run}.csv").pivot(index="label", columns="group", values="trait_z").loc[traits, groups]
        assert np.nanmax(np.abs(saved.to_numpy() - Rdf.to_numpy())) < 1e-10, f"{run}: differs from E1.1"
    else:
        Rdf.stack().reset_index().set_axis(["label", "group", "trait_z"], axis=1).to_csv(f"{OUT}table_ref_{run}.csv", index=False)
    lab_R, lab_P = Rdf > 0.5, Pdf > 0.5
    yes = []
    for t, g in zip(ap["label"], ap["group"]):
        yes.append(bool(lab_R.loc[t, g]))
        pairs.append({"run": run, "pair": f"{t} - {g}", "ref_z": round(Rdf.loc[t, g], 2), "ref_above_0.5": yes[-1],
                      "pub_z": round(Pdf.loc[t, g], 2), "share_of_trait_groups_labelled": round(lab_R.loc[t].mean(), 3)})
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
print(pairs[pairs["run"] == MAIN].drop(columns="run").to_string(index=False))

flag = []
for (run, t), d in sp.groupby(["run", "trait"]):
    s_lo, s_hi = np.nanpercentile(d["self_r"], [2.5, 97.5])
    l_lo, l_hi = np.nanpercentile(d["luck_r"], [2.5, 97.5])
    flag.append({"run": run, "trait": t, "self_low": round(s_lo, 3), "luck_high": round(l_hi, 3),
                 "readable": bool(s_lo > l_hi or s_hi < l_lo)})
flag = summ[["run", "trait", "units", "reading"]].merge(pd.DataFrame(flag), on=["run", "trait"])
flag.to_csv(OUT + "readable_flag_posthoc.csv", index=False)
for run in RUNS:
    f = flag[flag["run"] == run]
    print(f"{run}: readable {int(f['readable'].sum())} of 15 ({', '.join(f.loc[f['readable'], 'trait'])}); "
          f"readings among readable: {f.loc[f['readable'], 'reading'].value_counts().to_dict()}")

# ---------- cell-level test (as E1.4)
def cell_table(t_units, U, n):
    M = np.zeros((len(traits), len(units)))
    M[t_units, np.arange(len(units))] = 1
    with np.errstate(invalid="ignore", divide="ignore"):
        return (M @ U) / (M @ n)[:, None]

def bh(p):
    m = len(p)
    order = np.argsort(p)
    q = p[order] * m / np.arange(1, m + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    o = np.empty(m)
    o[order] = np.minimum(q, 1)
    return o

cres, sig = [], {}
for run in RUNS:
    R, has, _ = REF[run]
    U = np.zeros((len(units), len(groups)))
    np.add.at(U, u_code[has], R[has])
    n = np.bincount(u_code[has], minlength=len(units)).astype(float)
    obs = cell_table(t_of_u, U, n)
    assert np.nanmax(np.abs(obs - RT[run].to_numpy())) < 1e-10, f"{run}: cell table differs"
    rng = np.random.default_rng(SEED_CELL)
    ge = np.zeros_like(obs)
    for _ in range(N_SHUF):
        ge += cell_table(t_of_u[rng.permutation(len(units))], U, n) >= obs - 1e-12
    p = (1 + ge) / (1 + N_SHUF)
    q = bh(p.ravel()).reshape(p.shape)
    df = pd.DataFrame({"run": run, "label": np.repeat(traits, len(groups)), "group": groups * len(traits),
                       "trait_z": obs.ravel(), "p": p.ravel(), "q": q.ravel(), "significant": q.ravel() <= 0.05})
    cres.append(df)
    sig[run] = set(zip(df.loc[df["significant"], "label"], df.loc[df["significant"], "group"]))
    print(f"{run}: significant cells {len(sig[run])} of {df.shape[0]}")
cres = pd.concat(cres, ignore_index=True)
cres.to_csv(OUT + "cell_test.csv", index=False)
mc = cres[(cres["run"] == MAIN) & cres["significant"]].sort_values(["label", "trait_z"], ascending=[True, False])
print(f"\nsignificant cells ({MAIN})")
print(mc[["label", "group", "trait_z", "p", "q"]].round(4).to_string(index=False))
for run in RUNS[1:]:
    print(f"{MAIN} significant cells also significant in {run}: {len(sig[MAIN] & sig[run])} of {len(sig[MAIN])}")