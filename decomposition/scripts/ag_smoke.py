# AlphaGenome smoke test (feasibility only, written 30 Nov 2026, not yet run).
# Uses DeepMind's own example region on chr22, not one of our loci, so it cannot reveal any result.
# Checks: the key works from the server; the model can be pinned to AlphaGenome 1 (all folds);
# which RNA-seq tracks exist and how many carry a GTEx tissue; time and size of one 1 Mb
# reference call and one variant call; whether a repeat call gives identical numbers.
import os, time
import numpy as np
import pandas as pd
import alphagenome
from alphagenome.data import genome
from alphagenome.models.v1 import dna_client

OUT = "decomposition/results/ag/smoke/"
os.makedirs(OUT, exist_ok=True)
KEY = os.environ.get("ALPHA_GENOME_API_KEY")
assert KEY, "run `export ALPHA_GENOME_API_KEY=...` in this shell first; never put the key in a file in the repo"

# 1. Connect, pinned to AlphaGenome 1, all folds
print("client version:", alphagenome.__version__)
print("model versions offered:", [m.name for m in dna_client.ModelVersion])
model = dna_client.create(KEY, model_version=dna_client.ModelVersion.ALL_FOLDS)
print("connected; pinned to AlphaGenome 1, ALL_FOLDS")

# 2. The RNA-seq track list (metadata only)
rna = model.output_metadata(organism=dna_client.Organism.HOMO_SAPIENS).rna_seq
rna.to_csv(OUT + "rna_seq_tracks.csv", index=False)
print(f"\nRNA-seq tracks: {len(rna)}")
print("columns:", list(rna.columns))
if "gtex_tissue" in rna.columns:
    has_gtex = rna["gtex_tissue"].notna() & rna["gtex_tissue"].astype(str).str.strip().ne("")
else:
    has_gtex = pd.Series(False, index=rna.index)
gt = rna[has_gtex]
print(f"tracks with a GTEx tissue: {len(gt)}; distinct GTEx tissues: {gt['gtex_tissue'].nunique() if len(gt) else 0}")
if len(gt):
    print(gt.groupby("gtex_tissue").size().to_string())
names = rna["biosample_name"].astype(str) if "biosample_name" in rna.columns else pd.Series("", index=rna.index)
print(f"K562 tracks (our bone_marrow stand-in): {int(names.str.contains('K562', case=False).sum())}")

# 3. One 1 Mb reference call, twice (time, size, repeatability)
terms = list(gt["ontology_curie"].drop_duplicates()[:2]) if len(gt) else ["UBERON:0001157", "UBERON:0001114"]
print("\nontology terms used for the test calls:", terms)
interval = genome.Interval(chromosome="chr22", start=35677410, end=36725986)   # DeepMind's example region
assert interval.end - interval.start == dna_client.SEQUENCE_LENGTH_1MB

def ref_call():
    t0 = time.perf_counter()
    o = model.predict_interval(interval=interval, requested_outputs=[dna_client.OutputType.RNA_SEQ],
                               ontology_terms=terms)
    return o.rna_seq, time.perf_counter() - t0

a, t1 = ref_call()
b, t2 = ref_call()
va, vb = np.asarray(a.values), np.asarray(b.values)
diff = np.nanmax(np.abs(va.astype(np.float64) - vb.astype(np.float64)))
print(f"\nreference call: {t1:.1f} s, repeat {t2:.1f} s; shape {va.shape}, dtype {va.dtype}, {va.nbytes / 1e6:.1f} MB")
print(f"all finite: {bool(np.isfinite(va).all())}; repeat identical: {bool(np.array_equal(va, vb))}; "
      f"largest repeat difference: {diff:.3g}")
cols = [c for c in ["name", "strand", "ontology_curie", "biosample_name", "gtex_tissue"] if c in a.metadata.columns]
print("tracks returned:")
print(a.metadata[cols].to_string())

# 4. One variant call (DeepMind's example variant)
variant = genome.Variant(chromosome="chr22", position=36201698, reference_bases="A", alternate_bases="C")
t0 = time.perf_counter()
vo = model.predict_variant(interval=interval, variant=variant, requested_outputs=[dna_client.OutputType.RNA_SEQ],
                           ontology_terms=terms)
tv = time.perf_counter() - t0
r, al = np.asarray(vo.reference.rna_seq.values), np.asarray(vo.alternate.rna_seq.values)
print(f"\nvariant call: {tv:.1f} s; REF {r.shape}, ALT {al.shape}")
print(f"its REF equals the plain reference call: {bool(np.array_equal(r, va))}")

# 5. Rough projection (timed with only 2 tissues; the real pilot times the full track set)
per_track_mb = va.nbytes / 1e6 / max(va.shape[1], 1)
print("\nrough projection, one call at a time (times measured with 2 tissues only):")
print(f"  a call with all {len(gt)} GTEx tracks would return about {per_track_mb * len(gt):.0f} MB")
print(f"  15,704 reference calls at {t1:.0f} s each: about {15704 * t1 / 3600:.1f} h")
print(f"  3,446 variant calls at {tv:.0f} s each: about {3446 * tv / 3600:.1f} h")