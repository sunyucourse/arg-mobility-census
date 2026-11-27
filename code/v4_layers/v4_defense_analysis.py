"""H1b v4 analysis E: defense-system density in finished genomes.

Per-genome DefenseFinder system counts (all systems; CRISPR-Cas separately),
normalized by genome size (systems per Mb), compared across lineage x habitat
strata. Lineage from GTDB phylum (GP: Bacillota + Actinomycetota; GN: classical
diderm phyla present; atypical/wall-less phyla and Archaea excluded from the
contrast but listed). Habitat from the registered genus ecological category
(union tier; host_associated vs environmental contrast, others descriptive).

Tests:
 1. Mann-Whitney on systems/Mb: GP host vs GP env; GN host vs GN env.
 2. Count model n_systems ~ lineage * habitat + offset(log Mb): Poisson and
    negative-binomial (statsmodels), rate ratios with 95% CI.
 3. Per-genome Spearman: defense density vs evaluable hit-window positivity
    (finished genomes with >=5 evaluable hit rows), per lineage.

Outputs: e_defense_density_per_genome.tsv, e_defense_verdicts.tsv
"""
import sys, os, glob
sys.path.insert(0, '/workspace')
import numpy as np
import pandas as pd
from scipy import stats
import upgrade_lib as U

OUTDIR = '/workspace/v4_results'
RUN = '/mnt/shared-workspace/defense_run'
HE = ['host_associated', 'environmental']

# ---------- per-genome system counts ----------
fin = pd.read_csv(f'{RUN}/finished_genomes.tsv', sep='\t')  # genome_id, acc, level
rows = []
for acc in fin.acc:
    tsv = f'{RUN}/df_out/{acc}_defense_finder_systems.tsv'
    empty = os.path.exists(f'{RUN}/df_out/{acc}_defense_finder_systems.EMPTY')
    if os.path.exists(tsv):
        try:
            d = pd.read_csv(tsv, sep='\t')
            n_sys = d['sys_id'].nunique() if 'sys_id' in d.columns else len(d)
            tcol = d['type'].astype(str) if 'type' in d.columns else pd.Series([], dtype=str)
            n_cas = d.loc[tcol == 'Cas', 'sys_id'].nunique() if len(tcol) else 0
            status = 'ok'
        except Exception as e:
            n_sys, n_cas, status = np.nan, np.nan, f'parse_fail:{e}'
    elif empty:
        n_sys, n_cas, status = 0, 0, 'ok'
    else:
        n_sys, n_cas, status = np.nan, np.nan, 'missing'
    rows.append({'acc': acc, 'n_systems': n_sys, 'n_crispr_cas': n_cas, 'df_status': status})
df = fin.merge(pd.DataFrame(rows), on='acc', how='left')
print(df.df_status.value_counts(dropna=False))

# ---------- metadata ----------
g = pd.read_parquet('/mnt/results/D1a_v1.0/genomes.parquet',
                    columns=['genome_id', 'genome_size_bp', 'gtdb_phylum', 'gtdb_genus'])
df = df.merge(g, on='genome_id', how='left', validate='1:1')
df['gtdb_phylum'] = df['gtdb_phylum'].str.replace('p__', '', regex=False)
df['gtdb_genus'] = df['gtdb_genus'].str.replace('g__', '', regex=False)
gt = U.load_genus_table()[['gtdb_genus', 'category']]
df = df.merge(gt, on='gtdb_genus', how='left')

GP_PHYLA = {'Bacillota', 'Actinomycetota'}
GN_PHYLA = {'Pseudomonadota', 'Bacteroidota', 'Campylobacterota', 'Spirochaetota',
            'Chlamydiota', 'Planctomycetota', 'Verrucomicrobiota', 'Acidobacteriota',
            'Aquificota', 'Bdellovibrionota', 'Chloroflexota', 'Chrysiogenetota',
            'Cyanobacteriota', 'Deinococcota', 'Elusimicrobiota', 'Fusobacteriota',
            'Gemmatimonadota', 'Lentisphaerota', 'Nitrospirota', 'Synergistota',
            'Thermodesulfobacteriota', 'Thermomicrobiota', 'Thermotogota'}
def to_lineage(ph):
    if ph in GP_PHYLA: return 'gram_positive'
    if ph in GN_PHYLA: return 'gram_negative'
    return 'other_excluded'
df['lineage'] = df['gtdb_phylum'].map(to_lineage)
print(df.groupby(['lineage', 'gtdb_phylum']).size().to_string())

ok = df[(df.df_status == 'ok') & df.genome_size_bp.notna()].copy()
ok['size_mb'] = ok.genome_size_bp / 1e6
ok['sys_per_mb'] = ok.n_systems / ok.size_mb
ok['cas_per_mb'] = ok.n_crispr_cas / ok.size_mb
ok['log_mb'] = np.log(ok.size_mb)
ok.to_csv(f'{OUTDIR}/e_defense_density_per_genome.tsv', sep='\t', index=False)
main = ok[ok.lineage.isin(['gram_positive', 'gram_negative']) & ok.category.isin(HE)].copy()
print('analysis set:', len(main), '| strata:', main.groupby(['lineage','category']).size().to_dict())

# ---------- 1. MWU on systems/Mb ----------
out_rows = []
for lin in ['gram_positive', 'gram_negative']:
    a = main[(main.lineage == lin) & (main.category == 'host_associated')].sys_per_mb
    b = main[(main.lineage == lin) & (main.category == 'environmental')].sys_per_mb
    mw = stats.mannwhitneyu(a, b, alternative='two-sided')
    out_rows.append({'layer': 'all_systems', 'lineage': lin, 'test': 'MWU_host_vs_env',
                     'n_host': len(a), 'n_env': len(b),
                     'median_host_per_mb': a.median(), 'median_env_per_mb': b.median(),
                     'mean_host_per_mb': a.mean(), 'mean_env_per_mb': b.mean(), 'p': mw.pvalue})
    ac = main[(main.lineage == lin) & (main.category == 'host_associated')].cas_per_mb
    bc = main[(main.lineage == lin) & (main.category == 'environmental')].cas_per_mb
    mwc = stats.mannwhitneyu(ac, bc, alternative='two-sided')
    out_rows.append({'layer': 'crispr_cas', 'lineage': lin, 'test': 'MWU_host_vs_env',
                     'n_host': len(ac), 'n_env': len(bc),
                     'median_host_per_mb': ac.median(), 'median_env_per_mb': bc.median(),
                     'mean_host_per_mb': ac.mean(), 'mean_env_per_mb': bc.mean(), 'p': mwc.pvalue})

# ---------- 2. count models with size offset ----------
import statsmodels.formula.api as smf
m2 = main.copy()
m2['lineage'] = pd.Categorical(m2['lineage'], categories=['gram_negative', 'gram_positive'])
m2['category'] = pd.Categorical(m2['category'], categories=['environmental', 'host_associated'])
try:
    poi = smf.glm('n_systems ~ lineage * category', data=m2, offset=m2.log_mb,
                  family=__import__('statsmodels.api', fromlist=['families']).families.Poisson()).fit()
    nb_alpha = None
    try:
        import statsmodels.api as sm
        # NB with estimated alpha via discrete model
        nbmod = smf.negativebinomial('n_systems ~ lineage * category', data=m2,
                                     offset=m2.log_mb).fit(disp=0)
        nb_alpha = float(nbmod.params.get('alpha', np.nan))
        nb_ci = nbmod.conf_int()
        for term in ['lineage[T.gram_positive]', 'category[T.host_associated]',
                     'lineage[T.gram_positive]:category[T.host_associated]']:
            out_rows.append({'layer': 'all_systems', 'lineage': 'model', 'test': f'NB:{term}',
                             'n_host': len(m2), 'n_env': np.nan,
                             'median_host_per_mb': np.exp(nbmod.params[term]),
                             'median_env_per_mb': np.nan,
                             'mean_host_per_mb': np.exp(nb_ci.loc[term, 0]),
                             'mean_env_per_mb': np.exp(nb_ci.loc[term, 1]),
                             'p': nbmod.pvalues[term]})
    except Exception as e:
        print('NB failed:', e)
    for term in ['lineage[T.gram_positive]', 'category[T.host_associated]',
                 'lineage[T.gram_positive]:category[T.host_associated]']:
        ci = poi.conf_int()
        out_rows.append({'layer': 'all_systems', 'lineage': 'model', 'test': f'Poisson:{term}',
                         'n_host': len(m2), 'n_env': np.nan,
                         'median_host_per_mb': np.exp(poi.params[term]),
                         'median_env_per_mb': np.nan,
                         'mean_host_per_mb': np.exp(ci.loc[term, 0]),
                         'mean_env_per_mb': np.exp(ci.loc[term, 1]),
                         'p': poi.pvalues[term]})
    print('Poisson deviance/df:', poi.deviance / poi.df_resid)
    # sensitivity: log size as free covariate (scaling exponent estimated, not fixed at 1)
    import statsmodels.api as sm
    nbf = smf.negativebinomial('n_systems ~ log_mb + lineage * category', data=m2).fit(disp=0)
    for term in ['log_mb', 'lineage[T.gram_positive]', 'category[T.host_associated]',
                 'lineage[T.gram_positive]:category[T.host_associated]']:
        ci = nbf.conf_int()
        out_rows.append({'layer': 'all_systems', 'lineage': 'model', 'test': f'NB_freeSize:{term}',
                         'n_host': len(m2), 'n_env': np.nan,
                         'median_host_per_mb': np.exp(nbf.params[term]),
                         'median_env_per_mb': np.nan,
                         'mean_host_per_mb': np.exp(ci.loc[term, 0]),
                         'mean_env_per_mb': np.exp(ci.loc[term, 1]),
                         'p': nbf.pvalues[term]})
    print('NB free-size exponent (log_mb coef):', round(float(nbf.params['log_mb']), 3))
except Exception as e:
    print('GLM failed:', e)

# ---------- 3. per-genome Spearman: defense density vs hit-window positivity ----------
outc = pd.read_csv('/workspace/s2_outcome/s2_outcome_by_hit_site.tsv', sep='\t',
                   usecols=['genome_id', 'w10_inc'])
ev = outc[outc.w10_inc >= 0]
per_g = ev.groupby('genome_id').agg(n_eval=('w10_inc', 'size'),
                                    pos_rate=('w10_inc', lambda s: (s == 1).mean())).reset_index()
m3 = main.merge(per_g, on='genome_id', how='inner')
m3 = m3[m3.n_eval >= 5]
print('spearman set:', len(m3), m3.groupby(['lineage', 'category']).size().to_dict())
for lin in ['gram_positive', 'gram_negative']:
    for cat in HE:
        d = m3[(m3.lineage == lin) & (m3.category == cat)]
        if len(d) >= 20:
            sp = stats.spearmanr(d.sys_per_mb, d.pos_rate)
            out_rows.append({'layer': 'all_systems', 'lineage': lin, 'test': f'Spearman_density_vs_positivity:{cat}',
                             'n_host': len(d), 'n_env': np.nan,
                             'median_host_per_mb': sp.statistic, 'median_env_per_mb': np.nan,
                             'mean_host_per_mb': np.nan, 'mean_env_per_mb': np.nan, 'p': sp.pvalue})

V = pd.DataFrame(out_rows)
V.to_csv(f'{OUTDIR}/e_defense_verdicts.tsv', sep='\t', index=False)
print(V.round(4).to_string())
