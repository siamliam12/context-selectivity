# E1/E2.6: compares the three versions (Amendment 1: a conclusion is drawn only if it holds in all three):
# main = reconstructed set; setA = promoted set; cs = averaged per credible set. Reads saved results only.
# Usage: python decomposition/scripts/e1_compare.py [e1|e2]   (source defaults to e1)
import os, sys
import pandas as pd
from e1_sets import SOURCES

SOURCE = sys.argv[1] if len(sys.argv) > 1 else "e1"
BASE, RUNS = SOURCES[SOURCE]["dir"], SOURCES[SOURCE]["runs"]
MAIN = RUNS[0]
V = {"main": BASE, "setA": BASE + "robust/setA/", "cs": BASE + "robust/cs/"}
VS = list(V)
OUT = BASE + "compare/"
os.makedirs(OUT, exist_ok=True)
pd.set_option("display.width", 250)

def read(name):
    return pd.concat([pd.read_csv(p + name).assign(version=v) for v, p in V.items()], ignore_index=True)
rs, fl, ap, ct, ov = (read(f) for f in ["readings_summary.csv", "readable_flag_posthoc.csv",
                                       "author_pairs_e1.csv", "cell_test.csv", "fullsize_overlap.csv"])

# 1. overall reading
def most(s):
    c = s.value_counts()
    return f"{c.idxmax()} ({c.max()}/{len(s)})"
tab1 = rs.groupby(["run", "version"])["reading"].agg(most).unstack()[VS].loc[RUNS]
print(f"source {SOURCE}\n1. overall reading (most common)\n" + tab1.to_string())
tab1.to_csv(OUT + "overall_reading.csv")

# 2. per trait, main run
m, f = rs[rs["run"] == MAIN], fl[fl["run"] == MAIN]
tr = m.pivot(index="trait", columns="version", values="reading")[VS]
tr["same_in_all"] = tr.nunique(axis=1) == 1
rd = f.pivot(index="trait", columns="version", values="readable")[VS].astype(bool)
tr["readable_in"] = rd.sum(axis=1)
tab2 = tr.join(m.pivot(index="trait", columns="version", values="position")[VS].add_prefix("pos_"))
print(f"\n2. per trait ({MAIN})\n" + tab2.to_string())
tab2.to_csv(OUT + "per_trait.csv")
r3 = tab2[tab2["readable_in"] == 3]
print(f"readable in all three: {len(r3)} ({', '.join(r3.index)}); same reading in all three: "
      f"{int(r3['same_in_all'].sum())}; readings: {r3['main'].value_counts().to_dict()}")

# 3. author pairs
a = ap[ap["run"] == MAIN]
tab3 = a.pivot(index="pair", columns="version", values="ref_above_0.5")[VS].astype(bool)
tab3["all_three"] = tab3.all(axis=1)
tab3 = tab3.join(a.pivot(index="pair", columns="version", values="ref_z")[VS].add_prefix("z_"))
print(f"\n3. author pairs above 0.5 ({MAIN})\n" + tab3.to_string())
cnt = ap.groupby(["run", "version"])["ref_above_0.5"].apply(lambda s: int(s.astype(bool).sum())).unstack()[VS].loc[RUNS]
chance = ap.groupby(["run", "version"]).apply(lambda d: round(d.drop_duplicates("pair")["share_of_trait_groups_labelled"].sum(), 2),
                                              include_groups=False).unstack()[VS].loc[RUNS]
print("count of 6, per run and version\n" + cnt.to_string() + "\nchance\n" + chance.to_string())
print(f"pairs above 0.5 in all three versions ({MAIN}): {int(tab3['all_three'].sum())} of 6")
tab3.to_csv(OUT + "author_pairs.csv")

# 4. cells significant in all three versions
sig = ct[ct["significant"].astype(bool)]
def cells(run, v):
    d = sig[(sig["run"] == run) & (sig["version"] == v)]
    return set(zip(d["label"], d["group"]))
stable = {run: set.intersection(*[cells(run, v) for v in VS]) for run in RUNS}
c = ct[ct["run"] == MAIN]
z = c.pivot_table(index=["label", "group"], columns="version", values="trait_z")[VS].round(3)
tab4 = z.loc[sorted(stable[MAIN])]
tab4["also_all_runs"] = [all(k in stable[r] for r in RUNS[1:]) for k in tab4.index]
print(f"\n4. cells significant in all three versions ({MAIN}): "
      f"{len(stable[MAIN])}; per version {[len(cells(MAIN, v)) for v in VS]}")
print(tab4.to_string())
print({run: len(s) for run, s in stable.items()}, "| in all three versions and all runs:",
      len(set.intersection(*stable.values())))
tab4.to_csv(OUT + "stable_cells.csv")

# 5. post hoc: published-style labelled tissues that the reference-only test singles out
print(f"\n5. POST HOC: published-style labelled cells (above 0.5) that are significant in the reference-only test ({MAIN})")
for v in VS:
    o = ov[(ov["run"] == MAIN) & (ov["version"] == v)]
    lab = {(t, g) for t, s in zip(o["trait"], o["pub_labelled"].fillna("")) for g in s.split(", ") if g}
    hit, sv = lab & cells(MAIN, v), cells(MAIN, v)
    print(f"  {v}: {len(hit)} of {len(lab)} (chance about {len(lab) * len(sv) / 465:.1f}): "
          + ", ".join(f"{t}-{g}" for t, g in sorted(hit)))