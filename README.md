# arg-mobility-census

Code and data tables for the manuscript:

**Host-associated enrichment of structured mobile-element contexts around antibiotic resistance genes is stronger in Gram-positive than Gram-negative bacterial genomes**
Yu Sun (corresponding: sunyu@scau.edu.cn). iMetaBio Correspondence format, manuscript v7 (2026-12).

- GitHub: https://github.com/sunyucourse/arg-mobility-census
- Zenodo archive: https://doi.org/10.5281/zenodo.24575963 (all-versions DOI; mints a new version DOI for release v1.1.0)

## Study in one paragraph

We assembled 184 antibiotic resistance gene (ARG) families with clinical relevance and
published mobility evidence, mapped their homologs (>=80% identity and coverage) across
199,820 quality-filtered bacterial genomes (the GTDB R232 representative set), and measured
(a) mobile genetic element (MGE) context of each homolog with three detectors
(ISEScan, MobileElementFinder, IntegronFinder2) and (b) family-level occupancy of
host-associated versus environmental genera against size-stratified sampling nulls under a
two-boundary discipline. All figures and tables in the manuscript and its supplementary
materials regenerate from the tables in `data/`.

## Repository layout

```
code/
  stage1_name_mapping/        ARG family name harmonization across CARD/ResFinder/AMRFinderPlus
  stage2_genus_dichotomy/     genus habitat labeling (host-associated / environmental / mixed)
  stage2_resource_measurement/ pilot cost measurement (2,000-genome shard)
  s1_occupancy/               frozen S1 null-model code (pre-specified occupancy analysis)
  v4_layers/                  phylum/class resolution, element decomposition, mobileOG function,
                              defense-system census, finished-genome stratification library
  manuscript/                 document builders, supplementary renumbering, validator
notebooks/                    session computational records (executed Jupyter notebooks)
data/
  genome_frame/               build records of the GTDB R232 representative DIAMOND database
                              (199,923 genomes -> 199,820 after quality filtering)
  panel/                      tableS1_family_curation.tsv (all 407 curated candidate rows, with
                              staged reconciliation columns since v1.1.0),
                              arg_panel_184_families.tsv (the pre-specified 184-family panel),
                              candidate evidence, inclusion criteria, query FASTA/manifests
  genus_dichotomy/            genus-level habitat assignments and frozen matching rules.
                              genus_dichotomy_representatives.tsv (added in v1.1.0) is the
                              table every analysis reads; genus_dichotomy_full.tsv is a
                              superset annotation kept for traceability only (see below)
  stage2_resource/            pilot query/genome shards (seeds 23202/23203)
  stage2_search_validation.zip   search validation tables, negative/positive controls,
                              T0 covariate check, null draws
  hits/                       arg_hits_substrate_214715.parquet (master per-hit table,
                              214,715 hits x 25 columns), hits_finished_with_role.parquet
                              (63,177 finished-genome hits with contig role),
                              s2_full_hit_site_context.tsv.gz (per-detector calls per hit),
                              s2_full_calls_parsed.tsv.gz (parsed detector calls)
  s1_occupancy.zip               pre-specified S1 result tables (four-boundary, two-boundary
                              60-cell, pre-specified 16-cell recheck, LOFO, hit similarity,
                              null draws, outcome tables, mixed-mode and negative-control families)
  s2_premeasurement.zip          S2 result tables (verdicts, delta_f per family, permutation null,
                              base rates, bounds/window sensitivity, background calibration,
                              concordance-200 set, detector run statistics, frozen spec receipt)
  s3_covariate_model.zip         covariate model: model spec, verdicts, observed-fold intervals,
                              genus/family features (see note below on the two bulky artifacts)
  supplementary_tables_tsv/   plain-text mirror of the v6 supplementary tables (Tables S1-S19;
                              S1 and S10 updated in v1.1.0, locus-unit variant added)
  v4_layers.zip                  phylum/class deltas, within-phylum occupancy folds, element-type
                              decomposition, mobileOG functional composition, family-feature
                              correlates, defense-system density and verdicts,
                              finished-genome stratification (plasmid/chromosome arms)
figures/
  main/                       Figures 1-5 of the original full-length submission (v6 archive)
  supplementary/              Figures S1-S13 of the original submission (v6 archive)
```

Note: the five file-heavy data collections (s1_occupancy, s2_premeasurement, s3_covariate_model, stage2_search_validation, v4_layers) ship as per-folder .zip archives so that data/ stays under GitHub's 100-file web-upload limit; unpack a zip to restore the original folder with all of its tables.

## Panel definition (counting unit)

The 407-row curation table (`data/panel/tableS1_family_curation.tsv`, = supplementary Table S1)
contains every candidate family considered. `in_analysis_panel_207 = True` (207 rows) marks families
passing C1 (clinical relevance) AND C2 (published mobility evidence) AND C3 (at least one member
sequence): 200 pure-blastp candidates plus 7 mixed-search-mode (blastp+blastx) families
(`s1_mixed_mode_families.tsv`; reported separately, never quantitatively compared with pure
families). All 207 families were searched against the genome set: 191 produced at least one hit at
the pre-specified 80% identity / 80% coverage thresholds (184 pure-blastp plus the 7 mixed-mode
families), while the remaining 16 families - all rare beta-lactamases with one to eight member
sequences - returned no hit at those thresholds and so contributed no query-genus pair
(`drop_reason` records the per-family query count). Of the 191, 190 produced evaluable hits and
173 retained evaluable unique loci. The pre-specified analysis panel of **184 families** = the
pure-blastp families with at least one hit (`arg_panel_184_families.tsv`). All pre-specified
analyses use exactly these 184 families.

## Release v1.1.0 (post-review packaging corrections)

Release v1.1.0 applies four packaging corrections found in a post-review data audit. No
pre-specified result changes: every pipeline output was generated with the correct inputs, and
the corrections fix packaging/labeling only.

1. `data/genus_dichotomy/genus_dichotomy_representatives.tsv` added: the representative-genome
   genus habitat table the pipeline actually reads (37,503 GTDB R232 representative genera;
   columns: category, evidence_tier, qualified_genomes, per-label counts and fractions).
   The previously shipped `genus_dichotomy_full.tsv` is a superset annotation kept for
   traceability; the two files classify 1,297 of 37,503 genera differently, including 323 of
   the 2,771 genera carrying a panel hit (e.g., Enterobacter, Klebsiella, Acinetobacter and
   Mycobacterium are host_associated in the full table but mixed in the representative table).
   Use the representative table to reproduce any reported number.
2. `data/supplementary_tables_tsv/S10_delta_f.tsv` replaced with the corrected unique-genus
   counts (the earlier columns summed genera over assembly-tier cells; 51 of 82 rows affected,
   maximum overcount 40 host and 78 environmental genera; the v6 values are kept alongside as
   `n_host_genera_published`/`n_env_genera_published`). The unique-locus-unit variant is added
   as `S10_delta_f_locus_unit.tsv`. No delta_f value, interval, or verdict changes.
3. `data/panel/tableS1_family_curation.tsv` (and its mirror
   `data/supplementary_tables_tsv/S1_panel.tsv`) gained the staged reconciliation columns
   `in_analysis_panel_207`, `searched_207`, `with_hits_191`, `with_evaluable_hits_190`,
   `with_evaluable_loci_173` and a `drop_reason` column, so the full family chain
   407 -> 207 -> 207 -> 191 -> 190 -> 173 can be reconstructed from Table S1 alone.
4. Authorship and title updated for the Correspondence resubmission (Yu Sun, sole author;
   comparative Gram-positive-versus-Gram-negative title).

Table-numbering note: repository file names keep the v6 supplementary numbering for
traceability; the Correspondence supplement re-numbers tables by order of first citation (the
corrected delta_f table of item 2 is Table S5 there; the family reconciliation of item 3 is
Table S1). See CHANGELOG.md and the release notes for details.

## Data sources and versions

- Genome frame: GTDB R232 representative genomes (official archive
  `gtdb_proteins_aa_reps_r232.tar.gz`, md5 86de3eaaba22288ed6b6712b1c3fcac3; 199,923 genomes,
  618,638,921 proteins), quality-filtered to the 199,820 analyzed genomes; genome metadata
  and contigs from NCBI RefSeq. Database build records: `data/genome_frame/`.
- ARG references: CARD 4.0.2, ResFinder 2.6.0 (database commit eecf0aa), NCBI AMRFinderPlus
  reference catalog; family curation additionally used ISfinder and MGEdb; mobility evidence
  from the published literature (criterion C2).
- Homology search: DIAMOND 2.1.13 database; frozen search template
  `blastp --sensitive --id 80 --query-cover 80 --max-target-seqs 0 --max-hsps 1 --evalue 0.001 --masking 0`.
- MGE detectors: ISEScan 1.7.3, MobileElementFinder, IntegronFinder2; CDS annotation for the
  concordance set: Prodigal V2.6.3 (`-p meta`); window-protein function: mobileOG-db beatrix-1.6
  (strict and relaxed indicators). Frozen detector specification:
  `data/s2_premeasurement/s2_main_spec_receipt.md`.
- Defense systems: DefenseFinder 3.0.0 with defense-finder-models 3.1.0, MacSyFinder 2.1.4,
  CasFinder 3.1.0.

## Pre-specified seeds and null settings

NULL_SEED 23211, N_NULL 9,999 (S1 size-stratified null); S1 family-block bootstrap seed
20261113; S2 bootstrap seed 20261115; S2 label-permutation seed 20261116; S3 split seed
20261111; background-calibration draws seed 20261117; within-phylum (A2) bootstrap 2,000
resamples; pilot shards seeds 23201/23202/23203. Window boundaries +/-5/10/20 kb; the
pre-specified main configuration is +/-10 kb, MGE+IF2 indicator, undetermined hits excluded.

## Reproducibility notes

- Every number in the manuscript traces to a table in `data/`; `code/manuscript/validate_v6.py`
  re-checks 145 headline tokens, citation order, figure hashes, and terminology rules against
  the v6 built document.
- `data/supplementary_tables_tsv/` (loose files) mirrors the v6 supplementary tables as plain
  text, so the values behind every figure and table are readable without Excel.
- Raw detector scan outputs (BLAST/diamond-level) are not included because of size; they are
  regenerable from the query FASTAs in `data/panel/` and the databases listed above.
- Two bulky S3 covariate-model artifacts are omitted so that every file here stays under
  GitHub's 25 MB web-upload limit: the full feature table (~50 MB) and the per-draw
  cross-validated predictions (~86 MB). The model specification, all reported
  predicted-versus-observed values, and the verdicts are preserved in
  `data/s3_covariate_model/` and in Table S8 (`data/supplementary_tables_tsv/S8_S3_covariate_model.tsv`);
  the two artifacts are available from the corresponding author and are regenerable from the
  genome frame plus the frozen model spec.
- The two gzipped TSVs in `data/hits/` decompress to 79 MB and 21 MB.

## License

A license file will be added before the Zenodo archive is minted (code: MIT suggested; data tables: CC-BY-4.0 suggested).

## Contact

Yu Sun (sunyu@scau.edu.cn), State Key Laboratory of Swine and Poultry Breeding Industry,
South China Agricultural University.
