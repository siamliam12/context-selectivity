# AlphaGenome REF check (feasibility only, 30 Nov 2026, not yet run).
# Question: why did the REF track in a variant call differ from the plain reference call?
# Uses DeepMind's example region on chr22, not our loci. No tissue table is built.
import os
import numpy as np
from alphagenome.data import genome
from alphagenome.models.v1 import dna_client

KEY = os.environ.get("ALPHA_GENOME_API_KEY")
assert KEY, "export ALPHA_GENOME_API_KEY first"
model = dna_client.create(KEY, model_version=dna_client.ModelVersion.ALL_FOLDS)

TERMS = ["EFO:0000572", "EFO:0002009"]            # the two tracks used in the smoke test
interval = genome.Interval(chromosome="chr22", start=35677410, end=36725986)
variant = genome.Variant(chromosome="chr22", position=36201698, reference_bases="A", alternate_bases="C")
RNA = [dna_client.OutputType.RNA_SEQ]

plain = model.predict_interval(interval=interval, requested_outputs=RNA, ontology_terms=TERMS).rna_seq
vo = model.predict_variant(interval=interval, variant=variant, requested_outputs=RNA, ontology_terms=TERMS)
ref, alt = vo.reference.rna_seq, vo.alternate.rna_seq

print("plain interval:   ", plain.interval)
print("variant REF interval:", ref.interval)
print("variant ALT interval:", alt.interval)
print("same interval:", plain.interval == ref.interval == alt.interval)

p, r, a = (np.asarray(x.values, dtype=np.float64) for x in (plain, ref, alt))
print("shapes:", p.shape, r.shape, a.shape)

d = np.abs(p - r)
print(f"\nplain vs variant-REF: largest absolute difference {d.max():.4g}; mean {d.mean():.4g}")
print(f"plain: max {p.max():.4g}, mean {p.mean():.4g}")
rel = d.max() / max(p.max(), 1e-12)
print(f"largest difference / largest plain value: {rel:.3g}")
print(f"share of positions that differ at all: {(d > 0).mean():.4f}; differ by more than 1e-4: {(d > 1e-4).mean():.4f}")
i = np.unravel_index(d.argmax(), d.shape)
print(f"largest difference at position index {i[0]:,} (variant is at index {variant.position - interval.start:,}), track {i[1]}")
for k in range(p.shape[1]):
    c = np.corrcoef(p[:, k], r[:, k])[0, 1]
    print(f"track {k}: correlation plain vs variant-REF = {c:.8f}")

# The same variant call twice: is it repeatable?
vo2 = model.predict_variant(interval=interval, variant=variant, requested_outputs=RNA, ontology_terms=TERMS)
r2, a2 = np.asarray(vo2.reference.rna_seq.values, dtype=np.float64), np.asarray(vo2.alternate.rna_seq.values, dtype=np.float64)
print(f"\nvariant call repeated: REF identical {np.array_equal(r, r2)}, ALT identical {np.array_equal(a, a2)}")

# ALT vs REF: where does the change sit?
ch = np.abs(a - r)
print(f"ALT minus REF: largest change {ch.max():.4g} at index {np.unravel_index(ch.argmax(), ch.shape)[0]:,}; "
      f"share of positions changed {(ch > 0).mean():.4f}")