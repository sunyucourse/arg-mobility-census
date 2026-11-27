"""H1b v4 analyses B/C/D: mechanism layers from registered tables.

B: element-type decomposition of window positivity (ISEScan/MobileElementFinder/
   IntegronFinder2 and combinations) per lineage x habitat, full frame + finished
   subset. Source: s2_full_hit_site_context.tsv merged 1:1 with the outcome table.
C: mobileOG functional composition of the best strict hit per positive site
   (category parsed from the mobileOG subject string), per lineage x habitat.
D: family-feature correlates of delta_f (mechanism: Kruskal-Wallis; gene length:
   Spearman), stratified by lineage. Features: s3_family_features.tsv (registered).
"""
import numpy as np
import pandas as pd
from scipy import stats
import os

OUTDIR = '/workspace/v4_results'
os.makedirs(OUTDIR, exist_ok=True)
S2 = '/mnt/results/09_H1b_S2_premeasurement'
HE = ['host_associated', 'environmental']

# ---------- load ----------
out = pd.read_csv('/workspace/s2_outcome/s2_outcome_by_hit_site.tsv', sep='\t')
ctx = pd.read_csv(f'{S2}/s2_full_hit_site_context.tsv', sep='\t')
site_keys = ['genome_id', 'contig', 'hit_start', 'hit_end']
ctx_u = ctx.drop_duplicates(site_keys)

# ---------- recompute per-site window membership from full parsed calls ----------
# Registered indicator: a detector call overlapping [start-10kb, end+10kb] on the
# same contig marks the hit positive. (s2_full_hit_site_context counts use a
# different rule and are NOT used for B; only for mobileOG best-hit labels in C.)
calls = pd.read_csv(f'{S2}/s2_full_calls_parsed.tsv', sep='\t')
print('calls:', len(calls), '| tools:', calls.tool.unique().tolist())

sites = out[['genome_id', 'contig', 'coordinate_start', 'coordinate_end']].drop_duplicates()
sites['w10_lo'] = sites.coordinate_start - 10000
sites['w10_hi'] = sites.coordinate_end + 10000
for tool in ['ISEScan', 'MobileElementFinder', 'IntegronFinder2']:
    c = calls[calls.tool == tool]
    # per (genome, contig): interval overlap via sorted merge
    mem = []
    cgrp = {k: v[['start', 'end']].to_numpy() for k, v in c.groupby(['genome_id', 'contig'])}
    for (gid, ctg), sgrp in sites.groupby(['genome_id', 'contig']):
        iv = cgrp.get((gid, ctg))
        if iv is None:
            mem.append(pd.Series(0, index=sgrp.index))
            continue
        lo = sgrp.w10_lo.to_numpy()[:, None]; hi = sgrp.w10_hi.to_numpy()[:, None]
        ov = ((sgrp.w10_lo.to_numpy()[:, None] <= iv[:, 1]) & (sgrp.w10_hi.to_numpy()[:, None] >= iv[:, 0])).any(axis=1)
        mem.append(pd.Series(ov.astype(int), index=sgrp.index))
    sites[tool] = pd.concat(mem).sort_index()
    print(tool, 'positive sites:', int(sites[tool].sum()))

m = out.merge(sites, on=['genome_id', 'contig', 'coordinate_start', 'coordinate_end'],
              how='left', validate='m:1')
assert len(m) == len(out)

# validation vs registered indicator
ev = m[(m.w10_inc >= 0)].copy()
ev['any_struct'] = ((ev.ISEScan > 0) | (ev.MobileElementFinder > 0) | (ev.IntegronFinder2 > 0)).astype(int)
base = ev.any_struct.mean()
bylin = ev.groupby('lineage').any_struct.mean()
print(f'recomputed base rate {base:.4f} (registered 0.4643); GN {bylin.get("gram_negative", np.nan):.4f} (0.4733); GP {bylin.get("gram_positive", np.nan):.4f} (0.4208)')
assert abs(base - 0.4643) < 0.002, 'base rate mismatch'

fin_ids = set(pd.read_csv('/workspace/assembly_level_by_genome.tsv', sep='\t')
              .query("level in ['Complete Genome','Chromosome']").genome_id)
ev['finished'] = ev.genome_id.isin(fin_ids)

# ---------- B: element-type decomposition ----------
def decompose(d):
    d = d[d.category.isin(HE)]
    iss, mef, if2 = (d.ISEScan > 0), (d.MobileElementFinder > 0), (d.IntegronFinder2 > 0)
    out = {'n_sites': len(d),
           'pct_any_structured': 100 * (iss | mef | if2).mean(),
           'pct_IS': 100 * iss.mean(), 'pct_MEF': 100 * mef.mean(), 'pct_IF2': 100 * if2.mean()}
    pos = d[(iss | mef | if2)]
    if len(pos):
        c = pd.Series(list(zip((pos.ISEScan > 0), (pos.MobileElementFinder > 0),
                               (pos.IntegronFinder2 > 0)))).value_counts(normalize=True)
        names = {(1, 0, 0): 'IS_only', (0, 1, 0): 'MEF_only', (0, 0, 1): 'IF2_only',
                 (1, 1, 0): 'IS+MEF', (1, 0, 1): 'IS+IF2', (0, 1, 1): 'MEF+IF2', (1, 1, 1): 'all_three'}
        for k, nm in names.items():
            out[f'pos_share_{nm}'] = 100 * c.get(k, 0.0)
    return pd.Series(out)

rows = []
for frame, dd in [('full', ev), ('finished', ev[ev.finished])]:
    for (lin, cat), g2 in dd.groupby(['lineage', 'category']):
        if cat not in HE or lin == 'other_ambiguous':
            continue
        r = decompose(g2)
        r['frame'] = frame; r['lineage'] = lin; r['habitat'] = cat
        rows.append(r)
B = pd.DataFrame(rows)
B.to_csv(f'{OUTDIR}/b_element_type_decomposition.tsv', sep='\t', index=False)
print(B[['frame', 'lineage', 'habitat', 'n_sites', 'pct_any_structured', 'pct_IS', 'pct_MEF', 'pct_IF2']].round(2).to_string())

# ---------- C: mobileOG functional composition (best strict hit per site) ----------
# gate positivity on the REGISTERED w10_mob flag; parse category from context best-hit label
ev = ev.merge(ctx_u[site_keys + ['mobileOG_strict_best']],
              left_on=['genome_id', 'contig', 'coordinate_start', 'coordinate_end'],
              right_on=site_keys, how='left', validate='m:1')
conc_mob = ((ev.mobileOG_strict_best.notna()) == (ev.w10_mob == 1)).mean()
print(f'mobileOG best-label vs registered w10_mob concordance: {conc_mob:.4f}')

def parse_cat(s):
    if pd.isna(s):
        return None
    parts = str(s).split('|')
    return parts[3] if len(parts) > 3 else None

ev['mob_cat'] = ev['mobileOG_strict_best'].map(parse_cat)
mob = ev[(ev.w10_mob == 1) & ev.mob_cat.notna()]
mob = mob[mob.category.isin(HE) & (mob.lineage != 'other_ambiguous')]
comp = (mob.groupby(['lineage', 'category'])['mob_cat']
        .value_counts(normalize=True).rename('share').reset_index())
cnt = (mob.groupby(['lineage', 'category'])['mob_cat']
       .value_counts().rename('n').reset_index())
C = comp.merge(cnt, on=['lineage', 'category', 'mob_cat'])
C.to_csv(f'{OUTDIR}/c_mobileog_function_composition.tsv', sep='\t', index=False)
# positivity rates on the registered flag
pos_rate = (ev[ev.category.isin(HE) & (ev.lineage != 'other_ambiguous')]
            .groupby(['lineage', 'category'])
            .agg(n=('w10_inc', 'size'), mob_strict_pos=('w10_mob', lambda s: (s == 1).mean())))
pos_rate.to_csv(f'{OUTDIR}/c_mobileog_positivity.tsv', sep='\t')
print('\nmobileOG strict positivity (full frame):'); print((pos_rate.mob_strict_pos * 100).round(2))
print('\ntop categories per group:'); print(C.sort_values(['lineage', 'category', 'share'], ascending=[1, 1, 0]).groupby(['lineage', 'category']).head(3).to_string())

# ---------- D: family-feature correlates ----------
fd = pd.read_csv(f'{S2}/s2_delta_f_per_family.tsv', sep='\t')
ff = pd.read_csv('/mnt/results/08_H1b_S3_genus_occupancy/s3_family_features.tsv', sep='\t')
d = fd.merge(ff, on='family', how='left')
d['mechanism'] = d['mechanism'].fillna('no_CARD_record')
rows = []
for lin, g2 in d.groupby('lineage'):
    if lin == 'other_ambiguous':
        continue
    kw_groups = [x.delta_site.values for _, x in g2.groupby('mechanism') if len(x) >= 3]
    kw = stats.kruskal(*kw_groups) if len(kw_groups) >= 2 else None
    sp = stats.spearmanr(g2.gene_len_median, g2.delta_site, nan_policy='omit')
    rows.append({'lineage': lin, 'n_families': len(g2),
                 'kw_stat': kw.statistic if kw else np.nan, 'kw_p': kw.pvalue if kw else np.nan,
                 'n_mech_groups': len(kw_groups),
                 'spearman_len_rho': sp.statistic, 'spearman_len_p': sp.pvalue})
D = pd.DataFrame(rows)
D.to_csv(f'{OUTDIR}/d_family_feature_correlates.tsv', sep='\t', index=False)
print('\nD correlates:'); print(D.round(4).to_string())
# per-mechanism medians for the text
mech = (d[d.lineage != 'other_ambiguous'].groupby(['lineage', 'mechanism'])
        .delta_site.agg(['median', 'size']).reset_index())
mech.to_csv(f'{OUTDIR}/d_delta_by_mechanism.tsv', sep='\t', index=False)
print(mech.round(3).to_string())
