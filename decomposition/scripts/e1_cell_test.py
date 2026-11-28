# E1.4: cell-level test (pre-reg section 9). For each of the 465 cells of each reference-only table:
# shuffle units (trait x LD block) across traits, keeping each trait's unit count, 10,000 times;
# p = (1 + shuffles with a value at least as high) / 10,001; Benjamini-Hochberg at 5% within each table.
# Trait value = mean Z over the trait's variant rows (Amendment 1). Same shuffles for all three versions.
import numpy as np
import pandas as pd

SEED, N_SHUF = 20261116 + 9, 10_000
FZ, OUT = "decomposition/data/frozen/", "decomposition/results/e1/"
RUNS = ["v8_window", "v8_nearest", "v10_window"]
pd.set_option("display.width", 250)

# units: exactly as in D4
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
units, traits = sorted(rec["unit"].unique()), sorted(rec["label"].unique())
u_code = pd.Categorical(rec["unit"], categories=units).codes
t_of_u = pd.Categorical([u.split("|")[0] for u in units], categories=traits).codes
print(f"{len(units):,} units, {len(traits)} traits")

def bh(p):
    m = len(p)
    order = np.argsort(p)
    q = p[order] * m / np.arange(1, m + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(m)
    out[order] = np.minimum(q, 1)
    return out

def trait_table(t_units, U, n):
    M = np.zeros((len(traits), len(units)))
    M[t_units, np.arange(len(units))] = 1
    with np.errstate(invalid="ignore", divide="ignore"):
        return (M @ U) / (M @ n)[:, None]

res, sig = [], {}
for run in RUNS:
    zr = pd.read_parquet(f"{OUT}variant_z_{run}.parquet")
    groups = list(zr.columns)
    R = zr.reindex(rec["variant"]).to_numpy()
    has = ~np.isnan(R).any(axis=1)
    U = np.zeros((len(units), len(groups)))            # per unit: sum of Z over its rows with expression data
    np.add.at(U, u_code[has], R[has])
    n = np.bincount(u_code[has], minlength=len(units)).astype(float)

    obs = trait_table(t_of_u, U, n)
    saved = pd.read_csv(f"{OUT}table_ref_{run}.csv").pivot(index="label", columns="group", values="trait_z").loc[traits, groups]
    diff = np.nanmax(np.abs(saved.to_numpy() - obs))
    assert diff < 1e-10, f"{run}: table differs from E1.1 by {diff}"

    rng = np.random.default_rng(SEED)                  # same shuffles for every version
    ge = np.zeros_like(obs)
    for _ in range(N_SHUF):
        T = trait_table(t_of_u[rng.permutation(len(units))], U, n)
        ge += T >= obs - 1e-12
    p = (1 + ge) / (1 + N_SHUF)
    q = bh(p.ravel()).reshape(p.shape)
    df = pd.DataFrame({"run": run, "label": np.repeat(traits, len(groups)), "group": groups * len(traits),
                       "trait_z": obs.ravel(), "p": p.ravel(), "q": q.ravel(), "significant": q.ravel() <= 0.05})
    res.append(df)
    sig[run] = set(zip(df.loc[df["significant"], "label"], df.loc[df["significant"], "group"]))
    print(f"{run}: matches E1.1 (largest difference {diff:.1e}); significant cells {len(sig[run])} of {df.shape[0]}")

res = pd.concat(res, ignore_index=True)
res.to_csv(OUT + "cell_test.csv", index=False)
main = res[(res["run"] == "v8_window") & res["significant"]].sort_values(["label", "trait_z"], ascending=[True, False])
print("\nsignificant cells, main run (v8 window)")
print(main[["label", "group", "trait_z", "p", "q"]].round(4).to_string(index=False))
for run in RUNS[1:]:
    print(f"main-run significant cells also significant in {run}: {len(sig['v8_window'] & sig[run])} of {len(sig['v8_window'])}")