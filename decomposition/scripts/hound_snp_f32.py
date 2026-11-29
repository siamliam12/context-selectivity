# Runs the release's hound_snp.py unchanged, except that REF predictions are stored as float32 instead of
# float16 (the release clips each bin at 65,504 when saving REF). Model, options and processing unchanged.
# Usage: same arguments as hound_snp.py.
import os, runpy, sys
from baskerville import snps

HOUND = os.path.expanduser("~/research/target1/context-ablation/external/baskerville/src/baskerville/scripts/hound_snp.py")

_compute = snps.compute_scores
def compute_scores(ref_preds, alt_preds, snp_stats, strand_transform=None):
    scores = _compute(ref_preds, alt_preds, [s for s in snp_stats if s != "REF"], strand_transform)
    if "REF" in snp_stats:
        scores["REF"] = ref_preds.astype("float32")
    return scores

_init = snps.initialize_output_h5
def initialize_output_h5(*args, **kwargs):
    out = _init(*args, **kwargs)
    if "REF" in out:
        shape = out["REF"].shape
        del out["REF"]
        out.create_dataset("REF", shape=shape, dtype="float32")
    return out

snps.compute_scores = compute_scores
snps.initialize_output_h5 = initialize_output_h5
sys.argv = [HOUND] + sys.argv[1:]
runpy.run_path(HOUND, run_name="__main__")