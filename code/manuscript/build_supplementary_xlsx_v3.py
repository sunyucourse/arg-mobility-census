#!/usr/bin/env python3
"""Build supplementary_tables_H1b_v3.xlsx: one workbook, Tables S1-S18 (v3 adds S14-S18),
rule-13 print settings (US Letter, fitToWidth=1 fitToHeight=0, landscape if >10 cols,
col widths 8-22, narrow margins, merged wrapped legend row per sheet)."""
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Font, Alignment
from openpyxl.utils import get_column_letter
from openpyxl.worksheet.properties import PageSetupProperties
from openpyxl.worksheet.page import PageMargins

R = '/mnt/results'
OUT = '/workspace/supplementary_tables_H1b_v3.xlsx'

def load(p, **kw):
    return pd.read_csv(p, sep=kw.pop('sep', '\t'), **kw)

S1 = load(f'{R}/07_H1b_S1_expanded_panel/s1_panel_per_family.tsv')
S2 = load(f'{R}/07_H1b_S1_expanded_panel/s1_same_estimand_two_caliber_60cells.tsv')
S3 = load(f'{R}/07_H1b_S1_expanded_panel/s1_table1_four_caliber_wide.csv', sep=',')
S4 = load(f'{R}/07_H1b_S1_expanded_panel/s1_table2_lofo_wide.csv', sep=',')
S5 = load(f'{R}/07_H1b_S1_expanded_panel/s1_table3_prereg16_wide.csv', sep=',')
S6 = load(f'{R}/09_H1b_S2_premeasurement/s2_base_rates.tsv')
S7 = load(f'{R}/09_H1b_S2_premeasurement/s2_delta_f_per_family.tsv')
S8a = load(f'{R}/09_H1b_S2_premeasurement/s2_verdicts.tsv')
S8b = load(f'{R}/09_H1b_S2_premeasurement/s2_bounds_window_sensitivity.tsv')
S8c = load(f'{R}/09_H1b_S2_premeasurement/s2_permutation_null.tsv')
S9a = load(f'{R}/09_H1b_S2_premeasurement/s2_background_calibration.tsv')
S9b = load(f'{R}/09_H1b_S2_premeasurement/s2_background_calibration_per_genome.tsv')
S10a = load(f'{R}/08_H1b_S3_genus_occupancy/s3_verdict_main.tsv')
S10b = load(f'{R}/08_H1b_S3_genus_occupancy/s3_baseline_comparison.tsv')
A3 = load('/workspace/A3_mobileOG_strict_parallel_delta.tsv')

# A1 mechanism block (recomputed from registered tables)
brf = S6[S6.level == 'family'].rename(columns={'key': 'family'})
ff = load(f'{R}/08_H1b_S3_genus_occupancy/s3_family_features.tsv')
m = brf.merge(ff[['family', 'mechanism']], on='family', how='left')
m['mechanism'] = m['mechanism'].fillna('no_CARD_record')
A1 = m.groupby('mechanism').apply(lambda d: pd.Series({
    'n_families': len(d), 'n_evaluable': int(d.n_evaluable.sum()),
    'n_positive': int(d.n_positive.sum()),
    'rate': d.n_positive.sum() / d.n_evaluable.sum()}), include_groups=False)
A1 = A1.sort_values('rate', ascending=False).reset_index()

# A4 case families (recomputed from registered outcome table)
out = load('/workspace/s2_outcome/s2_outcome_by_hit_site.tsv')
evi = out[out.w10_inc.isin([0, 1])]
fams_a4 = ["ANT(3'')", 'CTX-M beta-lactamase', 'BlaB beta-lactamase', 'TEM beta-lactamase',
           'sulfonamide resistant sul', 'KPC beta-lactamase', 'quinolone resistance protein (qnr)',
           'MCR phosphoethanolamine transferase', 'tetracycline-resistant ribosomal protection protein',
           'vancomycin resistance gene cluster']
A4 = evi[evi.family.isin(fams_a4)].groupby('family').apply(lambda d: pd.Series({
    'n_evaluable': len(d), 'n_positive': int((d.w10_inc == 1).sum()),
    'rate': (d.w10_inc == 1).mean(),
    'n_genera': d.gtdb_genus.nunique(), 'n_genomes': d.genome_id.nunique()}),
    include_groups=False).sort_values('rate', ascending=False).reset_index()
for c in ['n_evaluable', 'n_positive', 'n_genera', 'n_genomes']:
    A4[c] = A4[c].astype(int)
print('A4:'); print(A4.to_string(index=False, float_format=lambda x: f'{x:.3f}'))

wb = Workbook()
wb.remove(wb.active)

def style_sheet(ws, ncols, legend):
    ws.page_setup.paperSize = ws.PAPERSIZE_LETTER
    ws.page_setup.fitToWidth = 1
    ws.page_setup.fitToHeight = 0
    ws.sheet_properties.pageSetUpPr = PageSetupProperties(fitToPage=True)
    ws.page_setup.orientation = 'landscape' if ncols > 10 else 'portrait'
    ws.page_margins = PageMargins(left=0.25, right=0.25, top=0.5, bottom=0.5, header=0.2, footer=0.2)
    ws.merge_cells(start_row=1, start_column=1, end_row=1, end_column=ncols)
    c = ws.cell(row=1, column=1, value=legend)
    c.font = Font(bold=True, size=10, name='Times New Roman')
    c.alignment = Alignment(wrap_text=True, vertical='top')
    ws.row_dimensions[1].height = 42
    # column widths 8-22 from content sample
    for col in range(1, ncols + 1):
        vals = [str(ws.cell(row=r, column=col).value or '') for r in range(2, min(ws.max_row, 80) + 1)]
        w = max([len(v) for v in vals] + [8]) + 2
        ws.column_dimensions[get_column_letter(col)].width = min(max(w, 8), 22)

def write_df(ws, df, start_row, header=True):
    r = start_row
    if header:
        for j, col in enumerate(df.columns, 1):
            c = ws.cell(row=r, column=j, value=str(col))
            c.font = Font(bold=True, size=10, name='Times New Roman')
        r += 1
    for _, row in df.iterrows():
        for j, v in enumerate(row, 1):
            if isinstance(v, float):
                v = round(v, 6)
            c = ws.cell(row=r, column=j, value=v)
            c.font = Font(size=10, name='Times New Roman')
        r += 1
    return r

def add_block(ws, df, start_row, block_title=None):
    r = start_row
    if block_title:
        c = ws.cell(row=r, column=1, value=block_title)
        c.font = Font(bold=True, italic=True, size=10, name='Times New Roman')
        r += 1
    return write_df(ws, df, r) + 1

def sheet(name, blocks, legend):
    ws = wb.create_sheet(name)
    ncols = max(len(b.columns) for b in blocks)
    style_sheet(ws, ncols, legend)
    r = 3
    for b in blocks:
        r = add_block(ws, b, r)
    return ws

sheet('S1_panel', [S1],
      'Table S1 | The 184 antibiotic resistance gene families with documented mobility evidence. '
      'C1 = clinical relevance (CARD/ResFinder/AMRFinderPlus membership); C2 = published mobility evidence; '
      'C3 = at least one member sequence. Evidence class/type and lineage labels as curated.')
sheet('S2_two_caliber_60cells', [S2],
      'Table S2 | Registered two-caliber occupancy table (60 cells). Pair point estimates with pair-caliber '
      '95% CI and add-one tail p (headline caliber), alongside cell-caliber values. A directional verdict '
      'requires both calibers\' 95% CIs to exclude 1 on the same side. Family-block bootstrap, 9,999 resamples, seed 20261113.')
sheet('S3_four_caliber', [S3],
      'Table S3 | Four-caliber headline table (Table0 pooled panel and 48 lineage cells): registered pair fold '
      'and cell-unit fold under the size-stratified null and the effort-only reference null, with bootstrap '
      'medians, 95% CIs, add-one p values, equal-weight folds, and direction flags.')
sheet('S4_LOFO', [S4],
      'Table S4 | Leave-one-family-out analysis: occupancy folds after removing each family, for host-associated, '
      'environmental, and mixed genera, in pair and cell calibers with 95% CIs. pair_share = family share of all pairs.')
sheet('S5_prereg16', [S5],
      'Table S5 | Sixteen pre-registered consistency cells, frozen alongside the headline cells before analysis.')
sheet('S6_base_rates', [S6],
      'Table S6 | Mobile-context base rates (registered indicator: ISEScan + MobileElementFinder + IntegronFinder2, '
      '+/-10 kb, inclusive bound; evaluable hits only): overall, by lineage, descriptively by ecological category, and per family.')
sheet('S7_delta_f', [S7],
      'Table S7 | Per-family host-minus-environment difference in mobile-context fraction (delta_f), site and unit '
      'calibers, with host/environmental positive and evaluable hit counts and occupied genus counts.')
ws8 = wb.create_sheet('S8_S2_verdicts_robustness')
style_sheet(ws8, max(len(S8a.columns), len(S8b.columns), len(S8c.columns)),
            'Table S8 | S2 verdicts and robustness. Block 1: median per-family delta_f verdicts by lineage and caliber '
            '(family-block bootstrap, 9,999 resamples, seed 20261115; two-sided sign test; label-permutation, 9,999 draws, '
            'seed 20261116). Block 2: sensitivity across windows (+/-5/10/20 kb), indicators (+/- IntegronFinder2), and '
            'logical bounds. Block 3: label-permutation null intervals.')
r = 3
r = add_block(ws8, S8a, r, 'Block 1 | Verdicts (site and unit calibers)')
r = add_block(ws8, S8b, r, 'Block 2 | Window x indicator x bound sensitivity (72 configurations)')
r = add_block(ws8, S8c, r, 'Block 3 | Label-permutation null (9,999 permutations)')
ws9 = wb.create_sheet('S9_calibration')
style_sheet(ws9, max(len(S9a.columns), len(S9b.columns)),
            'Table S9 | Background calibration (descriptive, not a headline criterion; 100 random-CDS draws per genome, '
            'seed 20261117). Block 1: per-genome fold summarized by lineage x ecological category. Block 2: per-genome values; '
            'note column records exclusion reasons (no evaluable hits; random positivity 0).')
r = 3
r = add_block(ws9, S9a, r, 'Block 1 | By lineage x category')
r = add_block(ws9, S9b, r, 'Block 2 | Per genome (200 genomes)')
ws10 = wb.create_sheet('S10_S3_covariate_model')
style_sheet(ws10, max(len(S10a.columns), len(S10b.columns)),
            'Table S10 | Covariate model (S3). Block 1: predicted vs observed occupancy folds in the eight pre-registered '
            'cells; verdict OUTSIDE = predicted fold outside the observed 95% interval. Block 2: held-out fit of the full '
            'logistic model vs depth-only baseline (log-loss, AUC) and a gradient-boosting sensitivity model.')
r = 3
r = add_block(ws10, S10a, r, 'Block 1 | Eight pre-registered cells')
r = add_block(ws10, S10b, r, 'Block 2 | Model vs baseline')
ws11 = wb.create_sheet('S11_mechanism_cases_expl')
style_sheet(ws11, max(len(A1.columns), len(A4.columns), len(A3.columns)),
            'Table S11 | Exploratory analyses (all labeled exploratory in the text). Block 1: hit-weighted mobile-context '
            'rate by resistance-mechanism class. Block 2: case families spanning the mobile-to-settled spectrum. '
            'Block 3: per-family host-minus-environment contrast under the mobileOG-strict parallel indicator (exploratory; '
            'simplified protocol without cell balancing).')
r = 3
r = add_block(ws11, A1, r, 'Block 1 | Mechanism gradient (exploratory)')
r = add_block(ws11, A4, r, 'Block 2 | Case families')
r = add_block(ws11, A3, r, 'Block 3 | mobileOG-strict parallel indicator (exploratory)')

# ---------------- v2 upgrade sheets (U1 plasmid stratification; U2 finished-genome test) ----------------
UR = '/workspace/upgrade_results'
U1a = load(f'{UR}/u1a_plasmid_share.tsv')
U1b = load(f'{UR}/u1b_base_rates_by_role.tsv')
U1cv = load(f'{UR}/u1c_verdicts_by_arm.tsv')
U1cp = load(f'{UR}/u1c_permutation_by_arm.tsv')
U1d = load(f'{UR}/u1d_u2b_s1_folds.tsv')
U1dw = load(f'{UR}/u1d_u2b_s1_folds_subsetweights.tsv')
U2av = load(f'{UR}/u2a_verdicts_finished.tsv')
U2ap = load(f'{UR}/u2a_permutation_finished.tsv')
U2as = load(f'{UR}/u2a_sensitivity_finished.tsv')
U2br = load(f'{UR}/u2_base_rates_finished.tsv')
U2c1 = load(f'{UR}/u2c_p1_degraded_only_share.tsv')
U2c2 = load(f'{UR}/u2c_p2_relaxed_pident.tsv')
U2c3 = load(f'{UR}/u2c_p3_window_density.tsv')

ws12 = wb.create_sheet('S12_plasmid_stratification')
style_sheet(ws12, max(len(b.columns) for b in [U1a, U1b, U1cv, U1cp, U1d, U1dw]),
            'Table S12 | Plasmid/chromosome stratification within finished genomes (NCBI assembly levels Complete Genome '
            'or Chromosome; 2,970 hit-carrying genomes, 63,177 hit rows; contig roles from NCBI assembly reports, '
            '365/365 header cross-check agreement). Block 1: plasmid share of ARG hits by lineage x ecological category. '
            'Block 2: structured-element proximity rate by contig role (registered indicator, +/-10 kb). Block 3: S2 '
            'host-minus-environment verdicts recomputed on chromosome-only and plasmid-only arms (family-block bootstrap, '
            'seed 20261115; label permutation, seed 20261116). Block 4: S1 occupancy folds recomputed on each arm under the '
            'frozen full-frame stratified null. Block 5: frame sensitivity — the same folds under nulls re-weighted by '
            'subset-frame genus sampling effort (finished genomes per genus; plasmid-carrying finished genomes per genus '
            'for the plasmid arm).')
r = 3
r = add_block(ws12, U1a, r, 'Block 1 | Plasmid share of hits')
r = add_block(ws12, U1b, r, 'Block 2 | Mobile-context rate by contig role')
r = add_block(ws12, U1cv, r, 'Block 3 | S2 verdicts by arm (chromosome-only / plasmid-only)')
r = add_block(ws12, U1cp, r, 'Block 3b | Label-permutation p values by arm')
r = add_block(ws12, U1d, r, 'Block 4 | S1 folds by arm (frozen full-frame null)')
r = add_block(ws12, U1dw, r, 'Block 5 | S1 folds by arm (subset-frame null; frame sensitivity)')

ws13 = wb.create_sheet('S13_finished_genome_test')
style_sheet(ws13, max(len(b.columns) for b in [U2av, U2ap, U2as, U2br, U2c1, U2c2, U2c3]),
            'Table S13 | Finished-genome degradation test. Block 1: S2 verdicts restricted to finished genomes '
            '(fragmentation excluded by construction). Block 2: label-permutation p values (seed 20261116). '
            'Block 3: window x indicator x logical-bound sensitivity on finished genomes (14 configurations). '
            'Block 4: mobile-context base rates on finished genomes. Block 5: degradation proxy P1 — share of '
            'structured-element-negative hit sites retaining sub-threshold (relaxed mobileOG) mobile signal. '
            'Block 6: degradation proxy P2 — best relaxed-mobileOG identity among those sites. '
            'Block 7: degradation proxy P3 — per-detector call density in +/-10 kb windows (unique hit sites).')
r = 3
r = add_block(ws13, U2av, r, 'Block 1 | S2 verdicts on finished genomes')
r = add_block(ws13, U2ap, r, 'Block 2 | Label-permutation p values')
r = add_block(ws13, U2as, r, 'Block 3 | Sensitivity (14 configurations)')
r = add_block(ws13, U2br, r, 'Block 4 | Base rates on finished genomes')
r = add_block(ws13, U2c1, r, 'Block 5 | P1 degraded-only share')
r = add_block(ws13, U2c2, r, 'Block 6 | P2 relaxed-mobileOG identity')
r = add_block(ws13, U2c3, r, 'Block 7 | P3 per-detector window call density')

# ---------------- v4 sheets (phylum resolution, decomposition, correlates) ----------------
V4 = '/workspace/v4_results'
A2f = load(f'{V4}/a2_within_phylum_s1_folds.tsv')
A1v = load(f'{V4}/a1_phylum_class_verdicts.tsv')
A1d = load(f'{V4}/a1_phylum_class_family_deltas.tsv')
Bd = load(f'{V4}/b_element_type_decomposition.tsv')
Cpos = load(f'{V4}/c_mobileog_positivity.tsv')
Ccomp = load(f'{V4}/c_mobileog_function_composition.tsv')
Dcor = load(f'{V4}/d_family_feature_correlates.tsv')
Dmech = load(f'{V4}/d_delta_by_mechanism.tsv')

sheet('S14_within_phylum_folds', [A2f],
      'Table S14 | Within-phylum occupancy folds (exploratory; pair caliber only). Observed occupancy pairs and the '
      'size-stratified null are both restricted to the phylum\'s own genera, so each fold measures ecological sorting '
      'among genera of the same phylum, separated from between-phylum composition (null seed 23211, 9,999 draws; '
      'bootstrap 2,000 resamples, seed 20261113; add-one tail p). Both evidence tiers shown.')
ws15 = wb.create_sheet('S15_phylum_class_delta_f')
style_sheet(ws15, max(len(A1v.columns), len(A1d.columns)),
            'Table S15 | Phylum- and class-resolved mobile-context coupling (registered estimand recomputed within major '
            'taxa; eligibility: >=8 families with evaluable hits on both habitat arms). Block 1: group verdicts — median '
            'per-family delta_f (site caliber, +/-10 kb, registered indicator), 95% family-block bootstrap interval '
            '(9,999 resamples, seed 20261115), sign counts, exact sign-test p, label-permutation p (9,999 permutations, '
            'seed 20261116). Block 2: per-family values within each group.')
r = 3
r = add_block(ws15, A1v, r, 'Block 1 | Group verdicts')
r = add_block(ws15, A1d, r, 'Block 2 | Per-family delta_f within group')
sheet('S16_element_decomposition', [Bd],
      'Table S16 | Element-type decomposition of window positivity by lineage x habitat (descriptive; row caliber, '
      '+/-10 kb window, membership recomputed from the full-frame detector-call table; reproduces the registered base '
      'rate 46.43% exactly). pct_* = percentage of evaluable hit rows whose window overlaps a call of that detector; '
      'pos_share_* = among rows positive for any structured element, percentage carrying that detector combination. '
      'frame: full = all genomes; finished = finished-genome subset (row caliber; canonical unique-site finished-genome '
      'rates are in Table S13, Block 7).')
ws17 = wb.create_sheet('S17_mobileOG_function')
style_sheet(ws17, max(len(Cpos.columns), len(Ccomp.columns)),
            'Table S17 | Functional composition under the registered mobileOG-strict parallel indicator (exploratory). '
            'Block 1: strict-indicator positivity by lineage x habitat (share of evaluable hit rows). Block 2: '
            'functional-category composition of the best strict mobileOG match per positive row (mobileOG-db categories).')
r = 3
r = add_block(ws17, Cpos, r, 'Block 1 | Positivity by lineage x habitat')
r = add_block(ws17, Ccomp, r, 'Block 2 | Functional-category composition')
ws18 = wb.create_sheet('S18_family_correlates')
style_sheet(ws18, max(len(Dcor.columns), len(Dmech.columns)),
            'Table S18 | Family-level correlates of delta_f (exploratory). Block 1: Kruskal-Wallis across '
            'resistance-mechanism classes and Spearman correlation with median family gene length, by lineage. '
            'Block 2: median delta_f by mechanism class and lineage (descriptive).')
r = 3
r = add_block(ws18, Dcor, r, 'Block 1 | Tests')
r = add_block(ws18, Dmech, r, 'Block 2 | Median delta_f by mechanism')

Everd = load(f'{V4}/e_defense_verdicts.tsv')
Egen = load(f'{V4}/e_defense_density_per_genome.tsv')
Egen = Egen[['genome_id', 'acc', 'level', 'gtdb_phylum', 'gtdb_genus', 'lineage', 'category',
             'genome_size_bp', 'n_systems', 'n_crispr_cas', 'sys_per_mb', 'cas_per_mb']]
ws19 = wb.create_sheet('S19_defense_density')
style_sheet(ws19, max(len(Everd.columns), len(Egen.columns)),
            'Table S19 | Defense-system annotation of finished genomes (DefenseFinder 3.0.0, defense-finder-models '
            '3.1.0, CasFinder 3.1.0; 2,889 of 2,970 finished genomes, exploratory). Block 1: stratum comparisons — '
            'Mann-Whitney on systems per Mb (all systems; CRISPR-Cas separately), negative-binomial and Poisson count '
            'models with log genome size as offset or free covariate (rate ratios with 95% CI), and per-genome Spearman '
            'correlation of defense density with evaluable hit-window positivity (genomes with >=5 evaluable hits). '
            'Block 2: per-genome system counts and densities.')
r = 3
r = add_block(ws19, Everd, r, 'Block 1 | Stratum comparisons and models')
r = add_block(ws19, Egen, r, 'Block 2 | Per-genome densities')

wb.save(OUT)
print('saved', OUT)

# validation
from openpyxl import load_workbook
chk = load_workbook(OUT)
assert len(chk.sheetnames) == 19, chk.sheetnames
for name in chk.sheetnames:
    ws = chk[name]
    assert ws.page_setup.fitToWidth == 1 and ws.page_setup.fitToHeight == 0
    assert ws.page_setup.paperSize == '1' or ws.page_setup.paperSize == 1
    assert ws.cell(row=1, column=1).value.startswith('Table S')
print('sheets:', chk.sheetnames)
print('all print settings OK')
