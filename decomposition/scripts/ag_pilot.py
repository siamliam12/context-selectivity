# AlphaGenome pilot (feasibility only; 30 Nov 2026). No pre-registration, no tissue table.
# Uses 20 loci from the D5 sample (not the figure loci), SNPs only, drawn from the top 10% by Borzoi
# score magnitude (so that allele effects are large enough to compare against). Only the size of the
# Borzoi scores is used to pick loci, never their tissue pattern.
#
# For each locus: one plain call (predict_interval) and one variant call (predict_variant, gives REF and ALT),
# 1 Mb window, RNA-seq, all GTEx tracks plus the K562 tracks. Each output is summed over +-98,304 bp around
# the variant (float64) and logged: S = log(1 + sum), the same recipe as E2.
#
# Rules set for this pilot (my choice, 30 Nov):
#   1. at least 90% of the loci complete without an error
#   2. gap between call types: 95th percentile |S_ref - S_plain| compared with 95th percentile |S_alt - S_ref|
#        <= 0.25 PASS, <= 1.0 MARGINAL, above that FAIL
#   3. projected one-key run time (15,704 plain calls + 3,446 x 3 variant calls) at most 744 h (31 days)
# Usage: python decomposition/scripts/ag_pilot.py [N_LOCI]     (try 3 first to see the speed)
import glob, os, sys, time
import numpy as np
import pandas as pd
from alphagenome.data import genome
from alphagenome.models.v1 import dna_client

OUT = "decomposition/results/ag/pilot/"
HALF = 98_304                       # same output window as Borzoi: 196,608 bp
SEED = 20261116 + 10                # next free offset from the master seed
RNA = [dna_client.OutputType.RNA_SEQ]
ORG = dna_client.Organism.HOMO_SAPIENS


def pick_loci(n):
    v = pd.read_csv("decomposition/data/interim/d5_sample_variants.csv")
    need = ["variant", "ref", "alt", "is_indel", "chr_hg38", "BP_hg38", "liftover_status"]
    miss = [c for c in need if c not in v.columns]
    assert not miss, f"d5_sample_variants.csv lacks columns {miss}; has {list(v.columns)}"
    v = v[(v["liftover_status"] == "ok") & (~v["is_indel"].astype(bool))
          & v["ref"].str.len().eq(1) & v["alt"].str.len().eq(1)].drop_duplicates("variant").copy()
    s = pd.read_parquet("decomposition/data/interim/d5_scores_long.parquet", columns=["variant", "score"])
    mx = s.assign(a=s["score"].abs()).groupby("variant")["a"].max()
    v = v[v["variant"].isin(mx.index)].copy()
    v["maxabs"] = v["variant"].map(mx)
    top = v[v["maxabs"] >= v["maxabs"].quantile(0.9)]
    top = top.iloc[np.random.default_rng(SEED).permutation(len(top))].reset_index(drop=True)
    print(f"candidate loci (SNPs, top 10% by Borzoi score size): {len(top):,}")
    fa_files = sorted(glob.glob("decomposition/data/raw/genome/hg38*.fa"))
    if fa_files:
        from pyfaidx import Fasta
        fa = Fasta(fa_files[0])
        print("hg38 letter check with", fa_files[0])
        ok, bad = [], 0
        for r in top.itertuples():
            if fa[r.chr_hg38][int(r.BP_hg38) - 1:int(r.BP_hg38)].seq.upper() == r.ref.upper():
                ok.append(r.Index)
            else:
                bad += 1
            if len(ok) >= n:
                break
        print(f"hg38 letter mismatches skipped: {bad}")
        top = top.loc[ok]
    else:
        print("no hg38 fasta found in decomposition/data/raw/genome/; letter check skipped (API will complain if wrong)")
    return top.head(n).reset_index(drop=True)


def choose_terms(model):
    meta = model.output_metadata(ORG).rna_seq
    gtex = meta["gtex_tissue"].notna() & meta["gtex_tissue"].astype(str).str.strip().ne("")
    k562 = meta["biosample_name"].astype(str).str.contains("K562", case=False)
    terms = list(meta.loc[gtex | k562, "ontology_curie"].drop_duplicates())
    print(f"tracks: {int(gtex.sum())} GTEx + {int(k562.sum())} K562; ontology terms requested: {len(terms)}")
    return terms


def window_logsum(values, idx):
    lo, hi = idx - HALF, idx + HALF
    assert lo >= 0 and hi <= len(values), "window falls outside the 1 Mb output"
    return np.log1p(np.asarray(values[lo:hi], dtype=np.float64).sum(axis=0))


def run_one(model, r, terms):
    variant = genome.Variant(chromosome=r.chr_hg38, position=int(r.BP_hg38),
                             reference_bases=r.ref, alternate_bases=r.alt)
    interval = variant.reference_interval.resize(dna_client.SEQUENCE_LENGTH_1MB)
    idx = int(r.BP_hg38 - interval.start)
    t0 = time.perf_counter()
    po = model.predict_interval(interval=interval, requested_outputs=RNA, ontology_terms=terms).rna_seq
    t_plain = time.perf_counter() - t0
    s_plain = window_logsum(po.values, idx)
    meta_df = po.metadata.reset_index(drop=True)
    names = [f"{i:03d}|{n}" for i, n in enumerate(meta_df["name"])]   # key by position: names repeat
    mb = np.asarray(po.values).nbytes / 1e6
    del po
    t0 = time.perf_counter()
    vo = model.predict_variant(interval=interval, variant=variant, requested_outputs=RNA, ontology_terms=terms)
    t_var = time.perf_counter() - t0
    assert list(vo.reference.rna_seq.metadata["name"]) == list(meta_df["name"]), "track order differs between call types"
    assert list(vo.alternate.rna_seq.metadata["name"]) == list(meta_df["name"]), "track order differs between REF and ALT"
    s_ref = window_logsum(vo.reference.rna_seq.values, idx)
    s_alt = window_logsum(vo.alternate.rna_seq.values, idx)
    return names, s_plain, s_ref, s_alt, t_plain, t_var, mb, meta_df


def run_pilot(model, loci):
    terms = choose_terms(model)
    rows, times, errors = [], [], []
    for i, r in enumerate(loci.itertuples(), 1):
        try:
            names, sp, sr, sa, tp, tv, mb, meta_df = run_one(model, r, terms)
            if not os.path.exists(OUT + 'returned_tracks.csv'):
                meta_df.assign(track=names).to_csv(OUT + 'returned_tracks.csv', index=False)
        except Exception as e:                      # keep going; count the failures
            errors.append((r.variant, f"{type(e).__name__}: {e}"))
            print(f"[{i}/{len(loci)}] {r.variant}: ERROR {type(e).__name__}: {str(e)[:150]}", flush=True)
            continue
        times.append((tp, tv, mb))
        rows += [(r.variant, n, a, b, c) for n, a, b, c in zip(names, sp, sr, sa)]
        print(f"[{i}/{len(loci)}] {r.variant}: plain {tp:.1f} s, variant {tv:.1f} s, {mb:.0f} MB per plain call, "
              f"{len(names)} tracks", flush=True)
    df = pd.DataFrame(rows, columns=["locus", "track", "S_plain", "S_ref", "S_alt"])
    return df, times, errors


def analyse(df, times, errors, n_requested):
    pd.set_option("display.width", 200)
    print("\n=== PILOT SUMMARY ===")
    done = df["locus"].nunique()
    print(f"loci completed: {done} of {n_requested}; errors: {len(errors)}")
    for v, e in errors[:5]:
        print("  error:", v, e[:200])
    if df.empty:
        print("nothing to analyse"); return
    gap, eff = df["S_ref"] - df["S_plain"], df["S_alt"] - df["S_ref"]
    q = lambda x: f"median {x.abs().median():.4g}, 95th pct {x.abs().quantile(.95):.4g}, max {x.abs().max():.4g}"
    print(f"\nlocus-track pairs: {len(df):,}; tracks per locus: {df['track'].nunique()}")
    print("gap between call types |S_ref - S_plain|:", q(gap))
    print("allele effect          |S_alt - S_ref|  :", q(eff))
    ratio = gap.abs().quantile(.95) / max(eff.abs().quantile(.95), 1e-12)
    print(f"gap95 / effect95 = {ratio:.3f}")
    print(f"correlation S_plain vs S_ref over all pairs: {np.corrcoef(df['S_plain'], df['S_ref'])[0, 1]:.6f}")
    sd = df.groupby("track")["S_plain"].std().median()
    print(f"median across tracks of the between-locus SD of S_plain: {sd:.4g}; gap95 / that = "
          f"{gap.abs().quantile(.95) / max(sd, 1e-12):.3f}")
    top = df.assign(e=eff.abs()).sort_values("e", ascending=False).head(5)
    print("\nfive largest allele effects:")
    print(top[["locus", "track", "S_plain", "S_ref", "S_alt", "e"]].to_string(index=False))

    tp, tv, mb = (np.mean([t[k] for t in times]) for k in range(3))
    hours = (15704 * tp + 3446 * 3 * tv) / 3600
    print(f"\nmean time: plain call {tp:.1f} s, variant call {tv:.1f} s; {mb:.0f} MB per plain call")
    print(f"projected, one key, one call at a time: {15704 * tp / 3600:.0f} h for 15,704 plain calls + "
          f"{3446 * 3 * tv / 3600:.0f} h for 3,446 x 3 variant calls = {hours:.0f} h ({hours / 24:.1f} days)")

    print("\n=== RULES ===")
    r1 = done >= 0.9 * n_requested
    r2 = "PASS" if ratio <= 0.25 else "MARGINAL" if ratio <= 1.0 else "FAIL"
    r3 = hours <= 744
    print(f"1. at least 90% of loci completed: {'PASS' if r1 else 'FAIL'}")
    print(f"2. call-type gap vs allele effect (<=0.25 pass, <=1.0 marginal): {r2}")
    print(f"3. projected run at most 744 h (31 days): {'PASS' if r3 else 'FAIL'} ({hours:.0f} h)")
    print("\nOVERALL:", "PASS" if (r1 and r2 == "PASS" and r3) else "NOT A CLEAN PASS: see the rules above")


def main(n):
    os.makedirs(OUT, exist_ok=True)
    key = os.environ.get("ALPHA_GENOME_API_KEY")
    assert key, "export ALPHA_GENOME_API_KEY first"
    model = dna_client.create(key, model_version=dna_client.ModelVersion.ALL_FOLDS)
    print("pinned to AlphaGenome 1, ALL_FOLDS; client", __import__("alphagenome").__version__)
    loci = pick_loci(n)
    loci.to_csv(OUT + "pilot_loci.csv", index=False)
    df, times, errors = run_pilot(model, loci)
    df.to_csv(OUT + "pilot_sums.csv", index=False)
    analyse(df, times, errors, len(loci))


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 20)