# arg-mobility-census

Code and derived data for the manuscript:

**Mobile-element context of antibiotic resistance genes is enriched in host-associated bacteria only in Gram-positive lineages**
Xi Fu, Yu Sun (corresponding: sunyu@scau.edu.cn). Manuscript draft v6 (2026-11-27).

- GitHub: [TO BE FINALIZED: repository URL after upload]
- Zenodo archive: [TO BE FINALIZED: DOI after archiving the GitHub release]

## Study in one paragraph

We assembled 184 antibiotic resistance gene (ARG) families with clinical relevance and
published mobility evidence, mapped their homologs (>=80% identity and coverage) across
199,820 quality-filtered bacterial genomes (the GTDB R232 representative set), and measured
(a) mobile genetic element (MGE) context of each homolog with three detectors
(ISEScan, MobileElementFinder, IntegronFinder2) and (b) family-level occupancy of
host-associated versus environmental genera against size-stratified sampling nulls under a
two-caliber discipline. All figures and tables in the manuscript and its supplementary
materials regenerate from the tables in `data/`.

## Repository layout

```
code/
  stage1_name_mapping/        ARG family name harmonization across CARD/ResFinder/AMRFinderPlus
  stage2_genus_dichotomy/     genus habitat labeling (host-associated / environmental / mixed)
  stage2_resource_measurement/ pilot cost measurement (2,000-genome shard)
  s1_occupancy/               frozen S1 null-model code (registered occupancy analysis)
  v4_layers/                  phylum/class resolution, element decomposition, mobileOG function,
                              defense-system census, finished-genome stratification library
  manuscript/                 document builders, supplementary renumbering, validator
notebooks/                    session computational records (executed Jupyter notebooks)
data/
  genome_frame/               provenance of the GTDB R232 representative DIAMOND database
                              (199,923 genomes -> 199,820 after quality filtering)
  panel/                      tableS1_family_curation.tsv (all 407 curated candidate rows),
                              arg_panel_184_families.tsv (the registered 184-family panel),
                              candidate evidence, inclusion criteria, query FASTA/manifests
  genus_dichotomy/            genus-level habitat assignments and frozen matching rules
  stage2_resource/            pilot query/genome shards (seeds 23202/23203)
  stage2_search_validation.zip   search validation tables, negative/positive controls,
                              T0 covariate check, null draws
  hits/                       arg_hits_substrate_214715.parquet (master per-hit table,
                              214,715 hits x 25 columns), hits_finished_with_role.parquet
                              (63,177 finished-genome hits with contig role),
                              s2_full_hit_site_context.tsv.gz (per-detector calls per hit),
                              s2_full_calls_parsed.tsv.gz (parsed detector calls)
  s1_occupancy.zip               registered S1 result tables (four-caliber, two-caliber 60-cell,
                              pre-registered 16-cell recheck, LOFO, hit similarity,
                              null draws, outcome tables, mixed-mode and negative-control families)
  s2_premeasurement.zip          S2 result tables (verdicts, delta_f per family, permutation null,
                              base rates, bounds/window sensitivity, background calibration,
                              concordance-200 set, detector run statistics, frozen spec receipt)
  s3_covariate_model.zip         covariate model: model spec, verdicts, observed-fold intervals,
                              genus/family features (see note below on the two bulky artifacts)
  supplementary_tables_tsv/   plain-text mirror of all 19 supplementary tables (Tables S1-S19)
  v4_layers.zip                  phylum/class deltas, within-phylum occupancy folds, element-type
                              decomposition, mobileOG functional composition, family-feature
                              correlates, defense-system density and verdicts,
                              finished-genome stratification (plasmid/chromosome arms)
figures/
  main/                       Figures 1-5 as published in manuscript v6
  supplementary/              Figures S1-S13 as published in supplementary_figures v6
```

Note: the five file-heavy data collections (s1_occupancy, s2_premeasurement, s3_covariate_model, stage2_search_validation, v4_layers) ship as per-folder .zip archives so that data/ stays under GitHub's 100-file web-upload limit; unpack a zip to restore the original folder with all of its tables.

## Panel definition (counting unit)

The 407-row curation table (`data/panel/tableS1_family_curation.tsv`, = supplementary Table S1)
contains every candidate family considered. `in_panel = True` (207 rows) marks families passing
C1 (clinical relevance) AND C2 (published mobility evidence) AND C3 (at least one member
sequence): 200 pure-blastp candidates plus 7 mixed-search-mode (blastp+blastx) families
(`s1_mixed_mode_families.tsv`; reported separately, never quantitatively compared with pure
families). The registered panel of **184 families** = the pure-blastp candidates with at least
one qualified query-sequence x genus occupancy pair (16 of the 200 have zero pairs).
All registered analyses use exactly these 184 families (`arg_panel_184_families.tsv`).

## Data sources and versions

- Genome frame: GTDB R232 representative genomes (official archive
  `gtdb_proteins_aa_reps_r232.tar.gz`, md5 86de3eaaba22288ed6b6712b1c3fcac3; 199,923 genomes,
  618,638,921 proteins), quality-filtered to the 199,820 analyzed genomes; genome metadata
  and contigs from NCBI RefSeq. Database build provenance: `data/genome_frame/`.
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

## Registered seeds and null settings

NULL_SEED 23211, N_NULL 9,999 (S1 size-stratified null); S1 family-block bootstrap seed
20261113; S2 bootstrap seed 20261115; S2 label-permutation seed 20261116; S3 split seed
20261111; background-calibration draws seed 20261117; within-phylum (A2) bootstrap 2,000
resamples; pilot shards seeds 23201/23202/23203. Window calibers +/-5/10/20 kb; the registered
main configuration is +/-10 kb, MGE+IF2 indicator, undetermined hits excluded.

## Reproducibility notes

- Every number in the manuscript traces to a table in `data/`; `code/manuscript/validate_v6.py`
  re-checks 145 headline tokens, citation order, figure hashes, and terminology rules against
  the built document.
- `data/supplementary_tables_tsv/` (loose files) mirrors all 19 supplementary tables as plain text, so the
  values behind every figure and table are readable without Excel.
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

A license file will be added before the Zenodo archive is minted (code: MIT suggested;
derived data: CC-BY-4.0 suggested).

## Contact

Yu Sun (sunyu@scau.edu.cn), State Key Laboratory of Swine and Poultry Breeding Industry,
South China Agricultural University.
