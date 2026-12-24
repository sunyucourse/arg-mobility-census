# Changelog

## v1.1.0 - 2026-12-24

Post-review packaging corrections identified in a full data audit. **No pre-specified result
changes**: all pipeline outputs were generated with the correct inputs; the corrections fix
packaging and labeling only.

### Added
- `data/genus_dichotomy/genus_dichotomy_representatives.tsv` - the representative-genome genus
  habitat table (37,503 genera) that every analysis reads. It supersedes
  `genus_dichotomy_full.tsv` (a superset annotation kept for traceability): the two classify
  1,297 of 37,503 genera differently, including 323 of the 2,771 genera carrying a panel hit
  (Enterobacter, Klebsiella, Acinetobacter, Mycobacterium: host_associated in the full table,
  mixed in the representative table).
- `data/supplementary_tables_tsv/S10_delta_f_locus_unit.tsv` - unique-locus-unit variant of the
  per-family delta_f table (78 families).
- Table S1 (`data/panel/tableS1_family_curation.tsv` and mirror `S1_panel.tsv`): staged
  reconciliation columns `in_analysis_panel_207`, `searched_207`, `with_hits_191`,
  `with_evaluable_hits_190`, `with_evaluable_loci_173`, plus `drop_reason`.
- `CHANGELOG.md`.

### Changed
- `data/supplementary_tables_tsv/S10_delta_f.tsv` replaced with the corrected unique-genus
  counts. The v6 columns summed genera over assembly-quality-tier cells and double-counted
  genera appearing in multiple tiers (51 of 82 rows affected; maximum overcount 40 host and 78
  environmental genera). The v6 values remain in the file as `n_host_genera_published` /
  `n_env_genera_published`. No delta_f value, interval, or verdict changes.
- README: corrected panel-definition paragraph (the 16 families outside the 184-family panel
  were searched and returned no hit at the 80% identity / 80% coverage thresholds; the earlier
  wording implied an occupancy-pair qualification cause), new manuscript title, sole-authorship
  line, repository and Zenodo links, and the release v1.1.0 note.

### Fixed
- Table S1 now documents the complete family chain 407 -> 207 (panel) -> 207 (searched) ->
  191 (with hits) -> 190 (with evaluable hits) -> 173 (with evaluable unique loci), including
  the correct causal wording for the 16 searched-but-hitless families.
- Authorship: Xi Fu removed (adjustment agreed with the original collaborator); Yu Sun is the
  sole and corresponding author.
