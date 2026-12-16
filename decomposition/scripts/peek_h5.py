"""What an E2 output file holds, and how baskerville writes scores."""
import glob, h5py, re, os

f = sorted(glob.glob("decomposition/data/interim/e2/out32/*/*.h5"))[0]
print("file:", f)
with h5py.File(f) as h:
    h.visit(lambda n: print("  ", n, getattr(h[n], "shape", ""), getattr(h[n], "dtype", "")))

src = os.path.expanduser("~/research/target1/context-ablation/external/baskerville/src/baskerville/snps.py")
txt = open(src).read().splitlines()
print("\nsnps.py lines mentioning snp_stats, scores or the h5 writer:")
for i, line in enumerate(txt, 1):
    if re.search(r"snp_stats|scores\[|out_h5|create_dataset|initialize_output_h5", line):
        print(f"{i:5d}  {line.rstrip()}")