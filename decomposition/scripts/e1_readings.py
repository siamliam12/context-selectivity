# E1.2: readings for E1 (pre-reg section 7 as amended). Per trait and split:
#   main = reference-only half 1 vs published-style half 2
#   self = published-style half 1 vs half 2
#   luck = reference-only half 1 after dealing all traits' half-1 units out again at random
#          (each trait keeps its half-1 unit count) vs published-style half 2
# Main measure: Pearson r of 31-group profiles (Amendment 2). Secondary: labelled-tissue overlap.
# Same 1,000 splits as D4. Runs: v8 window (main), v8 nearest and v10 window (checks).
import numpy as np
import pandas as pd
from table_fn import group_means, variant_z

SEED = 20261116 + 6          # Part E readings; E2 reuses it so both get the same luck shuffles
FZ, OUT = "decomposition/data/frozen/", "decomposition/results/e1/"
RUNS = ["v8_window", "v8_nearest", "v10_window"]
pd.set_option("display.width", 250)

# units: exactly as in D4 (trait x LD block, hg19)
rec = pd.read_csv(FZ + "fig4c_reconstructed_set.csv")
bl = pd.read_csv("decomposition/data/raw/ldblocks/EUR_fourier_ls-all.bed", sep=r"\s+")
rec["CHR"] = rec["variant"].str.split(":").str[0].astype(int)
rec["BP"] = rec["variant"].str.split(":").str[1].astype(int)
rec["block"] = None
for c, b in bl.groupby("chr"):
    m = rec["CHR"].eq(int(c.replace("chr", "")))
    pos, starts, stops = rec.loc[m, "BP"].to_numpy(), b["start"].to_numpy(), b["stop"].to_numpy()
    i = np.clip(np.searchsorted(starts, pos, side="right") - 1, 0, None)
    ok = (pos >= starts[i]) & (pos < stops[i])
    rec.loc[m, "block"] = np.where(ok, c + ":" + starts[i].astype(str), None)
rec["block"] = rec["block"].fillna("none:" + rec["variant"])
rec["unit"] = rec["label"] + "|" + rec["block"]

splits = pd.read_parquet("decomposition/results/d4/splits.parquet")
units, traits = sorted(rec["unit"].unique()), sorted(rec["label"].unique())
n_split = splits["split"].nunique()
assert set(units) == set(splits["unit"]), "units differ from the D4 splits"
assert sorted(splits["split"].unique()) == list(range(n_split))
assert (splits.groupby("split").size() == len(units)).all()
u_code = pd.Categorical(rec["unit"], categories=units).codes                      # unit of each row
t_of_u = pd.Categorical([u.split("|")[0] for u in units], categories=traits).codes
t_row = t_of_u[u_code]
n_units = np.bincount(t_of_u, minlength=len(traits))
sp_u = pd.Categorical(splits["unit"], categories=units).codes
H = np.zeros((n_split, len(units)), int)
H[splits["split"].to_numpy(), sp_u] = splits["half"].to_numpy()
assert (H > 0).all()
print(f"units match D4: {len(units):,} units, {n_split:,} splits")

# per-variant Z: published-style (as in D4) and reference-only (from E1.1)
long = pd.read_parquet("decomposition/data/interim/fig_scores_long.parquet")
zp, _ = variant_z(group_means(long[long["variant"].isin(rec["variant"])]), ddof=0)
groups = list(zp.columns)
P = zp.loc[rec["variant"]].to_numpy()
REF = {}
for run in RUNS:
    R = pd.read_parquet(f"{OUT}variant_z_{run}.parquet")[groups].reindex(rec["variant"]).to_numpy()
    has = ~np.isnan(R).any(axis=1)
    u_has = np.zeros(len(units), bool)
    np.logical_or.at(u_has, u_code, has)
    REF[run] = (R, has, np.bincount(t_of_u[~u_has], minlength=len(traits)))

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

rng = np.random.default_rng(SEED)
K = ["main_r", "luck_r", "main_o", "luck_o"]
res = {run: {k: np.zeros((n_split, len(traits))) for k in K} for run in RUNS}
self_r, self_o = np.zeros((n_split, len(traits))), np.zeros((n_split, len(traits)))
for s in range(n_split):
    half = H[s][u_code]
    P1, P2 = trait_means(P, t_row, half == 1), trait_means(P, t_row, half == 2)
    self_r[s], self_o[s] = rowcorr(P1, P2), overlap(P1, P2)
    h1 = np.where(H[s] == 1)[0]                      # luck: deal all half-1 units out again
    new_t = t_of_u.copy()
    new_t[rng.permutation(h1)] = t_of_u[h1]          # each trait keeps its half-1 unit count
    t_luck = new_t[u_code]
    for run in RUNS:
        R, has, _ = REF[run]
        R1 = trait_means(R, t_row, (half == 1) & has)
        L1 = trait_means(R, t_luck, (half == 1) & has)
        res[run]["main_r"][s], res[run]["main_o"][s] = rowcorr(R1, P2), overlap(R1, P2)
        res[run]["luck_r"][s], res[run]["luck_o"][s] = rowcorr(L1, P2), overlap(L1, P2)

d4 = pd.read_csv("decomposition/results/d4/self_agreement_splits.csv")
d4r = d4.pivot(index="split", columns="trait", values="r")[traits].to_numpy()
d4o = d4.pivot(index="split", columns="trait", values="overlap")[traits].to_numpy()
print(f"self-agreement vs D4: largest difference r {np.nanmax(np.abs(d4r - self_r)):.1e}, "
      f"overlap {np.nanmax(np.abs(d4o - self_o)):.1e}")
assert np.nanmax(np.abs(d4r - self_r)) < 1e-10 and np.array_equal(np.isnan(d4r), np.isnan(self_r))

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
pd.concat(out).to_csv(OUT + "readings_splits.csv", index=False)
summ = pd.DataFrame(summ)
summ.to_csv(OUT + "readings_summary.csv", index=False)

main = summ[summ["run"] == "v8_window"].set_index("trait")
print("\nMAIN (v8 window): profile correlation, median [95% interval] over 1,000 half-size splits")
print(main[["units", "units_no_ref", "main_r", "luck_r", "self_r", "reading", "position", "main_r_SB"]].to_string())
print("\nsecondary: labelled-tissue overlap")
print(main[["main_ov", "luck_ov", "self_ov", "reading_ov"]].to_string())
print("\nreadings in all runs")
print(summ.pivot(index="trait", columns="run", values="reading")[RUNS].to_string())
for run in RUNS:
    print(f"overall {run}: {summ.loc[summ['run'] == run, 'reading'].value_counts().to_dict()}")
if summ["nan_splits"].sum():
    print("\nsplits with an undefined correlation:", summ.loc[summ["nan_splits"] > 0, ["run", "trait", "nan_splits"]].to_string(index=False))