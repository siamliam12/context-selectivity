"""Builds the AlphaGenome track map: our 31 tissue groups -> AlphaGenome RNA-seq tracks.
No API calls. Metadata only, so it reveals no outcome.
Run from ~/research/main:
  python decomposition/scripts/ag_tracks.py | tee decomposition/logs/ag_tracks.log
"""
import re
import pandas as pd

MAP = "decomposition/data/frozen/tissue_map.csv"
TRACKS = "decomposition/results/ag/smoke/rna_seq_tracks.csv"
OUT = "decomposition/data/frozen/ag_track_map.csv"
ASSAY = "polyA plus RNA-seq"   # every GTEx track in AlphaGenome is this assay
STRAND = "."                   # and this strand; K562 is matched the same way

def norm(s):
    return re.sub(r"[^a-z0-9]", "", str(s).lower())

tm = pd.read_csv(MAP)
tr = pd.read_csv(TRACKS)
keep = ["name", "strand", "Assay title", "ontology_curie", "biosample_name", "gtex_tissue"]

sel = tr[(tr["Assay title"] == ASSAY) & (tr["strand"] == STRAND)]
gt = sel[sel["gtex_tissue"].notna() & sel["gtex_tissue"].astype(str).str.strip().ne("")].copy()
gt["key"] = gt["gtex_tissue"].map(norm)
assert gt["key"].is_unique, "more than one track per GTEx tissue"
print(f"AlphaGenome {ASSAY} tracks, strand '{STRAND}': {len(sel)} total, {len(gt)} with a GTEx tissue")

# GTEx subtissues
tm["key"] = tm["subtissue_v10"].map(norm)
rows = tm.merge(gt[["key"] + keep], on="key", how="left")
missing = rows[rows["name"].isna() & rows["group"].ne("bone_marrow")]
print(f"\nGTEx subtissues in our map: {tm['group'].ne('bone_marrow').sum()}; matched: {rows['name'].notna().sum()}")
if len(missing):
    print("unmatched subtissues:")
    print(missing[["group", "subtissue_v10"]].to_string(index=False))

# bone marrow = K562, same assay and strand
k = sel[sel["biosample_name"].astype(str).str.fullmatch("K562", case=False)]
assert len(k) == 1, f"expected one K562 {ASSAY} '{STRAND}' track, found {len(k)}"
print(f"\nbone_marrow track: {k.iloc[0]['name']} ({k.iloc[0]['ontology_curie']})")
print("chosen because the other 30 groups use this assay, and the C3.3 K562 expression")
print("reference was built from ENCODE polyA-plus experiments. Borzoi's two bone_marrow")
print("tracks come from recount3 and their targets file does not state an assay.")
for c in keep:
    rows.loc[rows["group"] == "bone_marrow", c] = k.iloc[0][c]

rows = rows[rows["name"].notna()].copy()

# weights must sum to 1 within each group, over the subtissues we actually have
rows = rows.rename(columns={"weight": "weight_original"})
rows["weight"] = rows.groupby("group")["weight_original"].transform(lambda w: w / w.sum())
changed = rows[(rows["weight"] - rows["weight_original"]).abs() > 1e-9]
print(f"\ngroups whose weights were renormalised: {sorted(changed['group'].unique()) or 'none'}")

out = rows[["group", "subtissue_v8", "subtissue_v10", "weight_original", "weight"] + keep]
out = out.sort_values(["group", "subtissue_v10"]).reset_index(drop=True)

# checks
g = out.groupby("group")
assert out["group"].nunique() == 31, f"{out['group'].nunique()} groups, expected 31"
assert g["weight"].sum().sub(1).abs().max() < 1e-9, "weights do not sum to 1 in some group"
assert not out.duplicated(["name", "strand", "group"]).any(), "a track is used twice in one group"
print(f"\ngroups: {out['group'].nunique()}; rows: {len(out)}; distinct tracks: {out['name'].nunique()}")
print(f"tracks used by more than one group: {sorted(out.groupby('name')['group'].nunique().loc[lambda s: s > 1].index) or 'none'}")

out.to_csv(OUT, index=False)
print(f"\nsaved {OUT}")
print(out.groupby("group").agg(subtissues=("name", "size"), weight=("weight", "sum")).to_string())
