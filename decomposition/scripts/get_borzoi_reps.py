"""Downloads Borzoi replicates f1 to f3 (f0 is already in data/raw/borzoi/).
Keeps each replicate in its own folder and records checksums.
Run from ~/research/main:
  python decomposition/scripts/get_borzoi_reps.py | tee decomposition/logs/get_borzoi_reps.log
"""
import hashlib, os
import gcsfs

DEST = "decomposition/data/raw/borzoi/"
fs = gcsfs.GCSFileSystem(token="anon")

# what f0 looks like locally, to check the remote files match in kind
local_f0 = DEST + "model0_best.h5"
print("local f0:", os.path.getsize(local_f0), "bytes")
for f in fs.ls("seqnn-share/borzoi/f0"):
    print("  remote f0:", f, fs.info(f).get("size"))

for rep in ["f1", "f2", "f3"]:
    out_dir = DEST + rep + "/"
    os.makedirs(out_dir, exist_ok=True)
    files = fs.ls(f"seqnn-share/borzoi/{rep}")
    print(f"\n{rep}:", [os.path.basename(f) for f in files])
    for f in files:
        name = os.path.basename(f)
        if not name.endswith(".h5"):
            continue
        dest = out_dir + name
        if os.path.exists(dest):
            print(f"  {name} already here, skipping")
            continue
        size = fs.info(f).get("size")
        print(f"  downloading {name} ({size:,} bytes)", flush=True)
        fs.get(f, dest)
        got = os.path.getsize(dest)
        assert got == size, f"{name}: got {got} bytes, expected {size}"
        h = hashlib.sha256(open(dest, "rb").read()).hexdigest()
        with open(DEST + "borzoi.sha256", "a") as fh:
            fh.write(f"{h}  {dest}\n")
        print(f"  saved {dest}, sha256 {h[:16]}...")

print("\ndone")