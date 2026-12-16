# Note 1: AlphaGenome track map

15 December 2026. Appended to prereg/allele_prereg.md, section 3. No outcome is revealed.

AlphaGenome's RNA-seq tracks were matched to the 31 tissue groups of tissue_map.csv.

- All 41 GTEx subtissues in the map matched a track, so all 30 GTEx groups are covered.
- Every GTEx track in AlphaGenome is polyA plus RNA-seq, strand ".". No strand rule is needed.
- Bone marrow: "EFO:0002067 polyA plus RNA-seq" (K562, strand "."), the only K562 track of that assay and strand. Chosen because the other 30 groups use the same assay, and because the C3.3 K562 expression reference was built from ENCODE polyA-plus experiments. Borzoi's two bone_marrow tracks come from recount3 and its targets file states no assay, so a direct match to Borzoi was not possible.
- Weights are those of tissue_map.csv. No group needed renormalising.
- Result: 31 groups, 42 subtissue rows, 42 distinct tracks, none shared between groups.

Frozen as decomposition/data/frozen/ag_track_map.csv, checksum in frozen.sha256.
Built by decomposition/scripts/ag_tracks.py, log in decomposition/logs/ag_tracks.log.
