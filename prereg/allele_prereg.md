# Allele test pre-registration

Written 14 December 2026. Frozen by the git commit that adds this file, timestamped with OpenTimestamps.

Part of the context-selectivity project, Part II. This document follows the Part II pre-registration (frozen 16 November 2026, commit da8bdae) and its Amendments 1 and 2. Where this document says nothing, those rules apply. Changes after the freeze are appended in the amendment log at the end, never edited in above it.

## 1. What we had seen when this was written

- All results of Parts C, D and E: Gate 1, D4, D5, E1 and E2. This includes the released Sniff scores, which are themselves allele effects (Borzoi logD2).
- The AlphaGenome feasibility checks of 30 November 2026: a smoke test on DeepMind's example region, then pilots on 3 and on 20 study loci. The pilots showed timing, the gap between call types, and allele effect sizes summed over 196,608 bp (largest 0.022; the five largest all at one locus, 15:81475107:C:G). They also showed that a median 0.55 of each allele effect was one shift shared by all tissues.
- No allele table, no comparison of allele patterns with neighbourhood patterns, no letter comparison, and no AlphaGenome tissue table exists for any model. No Borzoi allele run exists beyond the released scores.

## 2. Questions

Main: does a variant's predicted effect carry tissue information beyond its neighbourhood?

"Neighbourhood" means the model's prediction for the unchanged DNA around the variant, as in E2.

Second: where a variant's effect has a tissue pattern, does the exact letter matter, or only the position?

Also run with AlphaGenome: repeats of E2 and D5 (section 12), so that those results do not rest on one model.

## 3. Models

Borzoi:
- The average of replicates f0 to f3, for both the normal letter and every changed letter. f0 alone is reported as a check, since E2 and the released scores used f0.
- hg19, the 89 tracks and 31 groups of Part D, release options (--rc, no shifts), float32 wrapper (hound_snp_f32.py).
- Runs on the lab GPUs.

AlphaGenome 1, through the public API:
- Client 2.0.0, `alphagenome.models.v1`, `ModelVersion.ALL_FOLDS`. The model version is recorded on every call.
- One API key only. Runs go in one stretch.
- Full 1 Mb input. hg38 positions from variants.csv.
- We compute our own sums from the raw REF and ALT tracks. The API's ready-made scores are not used.
- Tracks: GTEx RNA-seq tracks matched to tissue_map.csv by subtissue name (30 of 31 groups). Only the subtissues in tissue_map.csv, with its weights.
- Bone marrow: the ENCODE K562 RNA-seq track whose assay best matches Borzoi's K562 tracks. Picked and recorded in a dated, appended note before any run.
- Only variant calls are used. The neighbourhood is always the normal-letter prediction inside a variant call. No plain calls are used, so call types are never mixed.

## 4. Variants

- Allele tests: figure variants, SNPs only. Indels are left out, because letters cannot be swapped for them.
- E2 repeat: all figure variant loci, as in E2.
- Three versions, as in Amendment 1: main (fig4c_reconstructed_set.csv: mean over set B in Sniff credible sets), set A (mean), and per credible set. A conclusion is drawn only if it holds in all three.
- Units and splits: the same 1,000 splits that Part E used for each version. Units left with no SNPs drop out.
- D5 loci: the 10,000 D5 loci that E2 used (seed master + 8). They give the standardisation constants and the D5 repeat.

## 5. Predictions per variant

For each SNP and each model we predict:
- REF: the normal letter
- ALT: the letter people carry
- the two other possible letters
- ALT again, with the input shifted by one base (for the noise measure)

Each prediction is summed per track over a window W centred on the variant (section 6). S is that sum.

Neighbourhood, per track:
- log(1 + S_REF)
- standardised per track across the 10,000 D5 loci
- tracks averaged per group with the tissue_map weights
- Z-scored across the 31 groups

Variant change, per track:
- the absolute value of log(1 + S_letter) minus log(1 + S_REF)
- standardised per track across the 10,000 D5 variants (their ALT changes)
- tracks averaged per group with the tissue_map weights
- Z-scored across the 31 groups

Why these choices:
- The change is on the log scale. In raw numbers, a change of the same percentage in every tissue would look largest where the gene is most active, and would fake a copy of the neighbourhood. On the log scale it is the same everywhere, and the Z-score removes it.
- The change is unsigned. A variant that turns its gene down would otherwise give a mirror image of its neighbourhood, and up and down variants would cancel when averaged over a trait. Sniff's released scores are unsigned too.
- Both sides are standardised per track in the same way, so no tissue tops every trait just because it is always busy or always changes a lot.

Also reported:
- Signed changes, as a check in the letter test.
- Shared share (description only): for each variant, the share of its signed change that is one shift common to all tissues.

Trait tables are built with the existing table function (table_fn.py, mean).

## 6. Window

The window is chosen by a fixed rule before any figure variant is run, separately for each model.

- Sizes tried: 1,024; 4,096; 16,384; 65,536; and 196,608 bp (32, 128, 512, 2,048 and 6,144 Borzoi bins), centred on the variant. 196,608 bp is E2's window.
- Tuning set: 300 random SNPs from the D5 sample, not among the 10,000 D5 loci and not figure variants. Seed master + 11. In tuning, tracks are standardised across the tuning set itself.
- Shift wobble: the shifted ALT change minus the unshifted ALT change.
- Score: for each tuning variant and size, the spread of its ALT change across the 31 groups, divided by the spread of its shift wobble across the groups. A size's score is the median of this ratio over the tuning set.
- The size with the highest score wins. If two sizes are within 5% of each other, the larger one wins, as it is closer to E2.
- The winning size for each model is recorded in a dated, timestamped note appended to this document before any figure variant is run.
- E2's 196,608 bp window is always reported too, as a second comparison.

## 7. Noise floor

From the tuning set, at the chosen window: the spread of the shift wobble across the 31 groups. Its 95th percentile is the floor.

A figure variant whose change varies across groups less than the floor is not readable and is left out. For the letter test, a variant is left out if either transversion's change is below the floor. Counts are reported per trait, model and version.

## 8. Main test: variant versus neighbourhood

Per trait, two tables over the same variants: the variant table V (ALT changes) and the neighbourhood table N.

For each of the 1,000 splits:
- Main: the Pearson correlation between V from half 1 and N from half 2, across the 31 groups.
- Copy line: the highest correlation two true copies could reach, given the noise on both sides. By the correction for attenuation (Spearman 1904): the square root of r(V half 1, V half 2) times r(N half 1, N half 2). If either is 0 or below, the copy line is undefined for that split.
- Luck line: half-1 units shuffled across traits, keeping each trait's unit count, V rebuilt from them, then correlated with N from half 2. Seed master + 10.

Intervals: 95% percentile intervals over the 1,000 splits.

Readable trait: its copy-line interval does not overlap its luck-line interval, and its copy line is defined in at least 95% of splits. Traits that are not readable are reported, with no reading.

Readings for readable traits:
- Copy: the main interval overlaps the copy-line interval. The variant adds no tissue information of its own. The tissue pattern comes from location.
- Own pattern: the main interval overlaps the luck-line interval, or sits below it. The variant carries its own tissue pattern. This does not mean the pattern is biologically right.
- In between: neither. Reported with its position between the lines: (main minus luck) divided by (copy minus luck), using medians.

Check: the same with Spearman correlation. Reported in full. It does not change the readings.

Also reported: the full-size correlation, every trait's unit count, and the same test at E2's 196,608 bp window.

## 9. Letter test

Every SNP has one possible transition and two possible transversions. The two transversions are compared with each other: same chemistry, same position.

Per variant:
- Letter difference: 1 minus the Pearson correlation between the two transversions' change profiles.
- Shift difference: 1 minus the Pearson correlation between the ALT change profile and the shifted ALT change profile.

Per trait: the mean of each over the variants in half 1 of each split, with 95% intervals over the 1,000 splits.

Readings:
- Position only: the two intervals overlap.
- Letter matters: the letter difference is clearly above the shift difference (no overlap).
- If the letter difference is clearly below, this is reported as it is.

Checks and descriptions:
- The same test on signed changes, because two letters can push in opposite directions.
- The same difference between the transition and each transversion (description only).

This test asks whether letters matter. It does not ask whether the letter people carry is special.

## 10. Positive control

Purpose: show that the test can say "not a copy" where we know it should. It tests the model and the method together. The simulation (section 11) tests the method alone.

Source: mash posterior effects from GTEx (Urbut et al. 2018), the same files as Part I's external check. Positions are hg19, lifted to hg38 for AlphaGenome.

Variants:
- SNP eQTLs whose mash effect in one tissue is more than twice their effect in every other tissue. This is mash's own factor-of-two definition of sharing. Only tissues that map to our 31 groups count.
- The effect must be significant in that tissue: mash lfsr below 0.05.
- The gene must be active (TPM at least 1, GTEx v8) in at least 24 of the 31 groups. So the specificity comes from the variant, not the gene.
- One variant per gene: the one with the smallest lfsr. This avoids near-copies.
- The variants are counted, and the count recorded in a dated, appended note, before any run. If fewer than 100 pass, effects strong in one or two tissues are allowed, by the same factor-of-two rule. If there are still fewer than 100, the control is run anyway and labelled underpowered.

eQTLs called "tissue-specific" only because they are significant in one tissue are not used. That often reflects sample size, not real specificity (Arvanitis et al. 2022).

Grouping: variants are grouped by the group of their strong tissue. Each group is read like a trait, with the section 8 pipeline. Units are group x LD block, with 1,000 new splits (seed master + 12). Groups that are too small get the readable rule.

Pass: most readable groups have a main interval clearly below the copy line (not touching it).

How it is read:
- Pass: the model can show tissue-specific variant effects. A copy reading for a Sniff trait then means that, for these variants, the model does not.
- Fail: the model cannot show them even where we know they exist. Copy readings for the Sniff traits then say only that this model cannot separate the variant from its location. The statement that the figure's tissue labels come from location still stands, because it is about what the model's output contains.

## 11. Simulation

Purpose: check that the method works, on fake data with known answers.

For each readable trait (main version), each variant gets a fake profile: a mix of its real neighbourhood profile and an unrelated profile, at 100, 75, 50, 25 and 0% copy. The unrelated profile is the neighbourhood profile of a variant drawn at random from another trait. Noise is added so that the fake table's split-half agreement matches the real V table's. The full section 8 pipeline is run 200 times per level. Seed master + 13.

Pass:
- At 100% copy, the reading is copy in at least 95% of runs.
- At 0% copy, the reading is not copy in at least 80% of runs.
- In between, the median position rises with the copy share.

The simulation uses the real data's noise level, not its readings.

## 12. AlphaGenome repeats of E2 and D5

E2 repeat:
- AlphaGenome's neighbourhood table at the figure loci, at E2's 196,608 bp window: log(1 + S_REF), standardised per track across the 10,000 D5 loci, group means with the tissue_map weights, then Z-scored across the 31 groups.
- Read exactly as in Part E: the e1_all.py pipeline with an AlphaGenome source, in all three versions. That includes the readings, the authors' six pairs, the full-size overlap, the readable flag and the cell-level test.

D5 repeat:
- The 10,000 D5 loci. The score profile is the unsigned change of section 5 at 196,608 bp, for the observed ALT. Variants that the API does not accept are counted and dropped.
- Analysed with the frozen D5 analysis (d5_analysis.py): window genes and GTEx v8 as main, nearest gene and GTEx v10 as checks, and the same subsets.
- For an exact comparison, Borzoi is run the same way on the same 10,000 loci, with the average of f0 to f3. Borzoi's released scores on the same 10,000 are also reported.

## 13. Overall reading

- Per model and version: the most common reading among readable traits. Ties are reported as ties.
- Versions: a trait's reading counts only if it is the same in all three versions. Otherwise it is marked unstable.
- Models: if Borzoi and AlphaGenome agree, the result is stated for this kind of model. If they disagree, it is reported as model-dependent, with no general claim. The claim about the Sniff figure rests on Borzoi, the model the figure used.
- Positive control: read as in section 10.
- E2 and D5 repeats: read with the Part II rules, side by side with Borzoi's results.
- Every trait and group is reported.

## 14. Predictions

Written before any allele result exists.

- P1. Borzoi, main test: most readable traits read in between.
- P2. AlphaGenome, main test: roughly the same as Borzoi.
- P3. Letter test: letters matter.
- P4. Positive control: both models fail.
- P5. Window size: no prediction.
- P6. AlphaGenome repeats of E2 and D5: no prediction.

## 15. Order of work

Before any run (these reveal no outcome; each is recorded in a dated, appended note):
- Count the positive-control variants.
- Map the AlphaGenome tracks and pick the K562 track.
- Read the AlphaGenome API terms.

Then:
1. Tune the window for each model, and append the chosen sizes.
2. AlphaGenome: the 10,000 D5 variant calls; the figure SNPs (three letters plus the shifted ALT); one call at each figure indel locus for the E2 repeat; and the positive control. About 3 to 4 weeks on one key.
3. Borzoi: the same set on the lab GPUs, four replicates.
4. Run the analysis.

## 16. Seeds

Master 20261116. Reused: +8 (the 10,000 D5 loci). New: +10 luck shuffles; +11 tuning sample; +12 positive-control splits; +13 simulation.

## References

- Spearman C (1904). [The proof and measurement of association between two things](https://doi.org/10.2307/1412159). (not read in full)
- Urbut SM et al. (2018). [Flexible statistical methods for estimating and testing effects in genomic studies with multiple conditions](https://doi.org/10.1038/s41588-018-0268-8). (not read in full)
- Arvanitis M et al. (2022). [Redefining tissue specificity of genetic regulation of gene expression in the presence of allelic heterogeneity](https://doi.org/10.1016/j.ajhg.2022.01.002). (not read in full)

## Amendment log

(empty)
