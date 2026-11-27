"""H1b upgrade analyses (U1 plasmid/chromosome stratification; U2 finished-genome
degradation test). Replicates the registered S1/S2 machinery verbatim on filtered
hit sets. Registered machinery sources:
- S1 null: s1_null_model_code_archive.py (stratified_null_draws, seed 23211, N=9999)
- S2 spec: s2_main_spec_receipt.md (site-level delta_f, family-block bootstrap
  seed 20261115, permutation seed 20261116)
"""
import numpy as np
import pandas as pd
from scipy import stats

OUTCOME = '/workspace/s2_outcome/s2_outcome_by_hit_site.tsv'
GENUS_TAB = '/mnt/results/04_H1b_stage2_step1_dichotomy/genus_dichotomy_representatives.tsv'
ROLES = '/workspace/contig_role_finished_genomes.tsv'
ASM_LEVEL = '/workspace/assembly_level_by_genome.tsv'

NULL_SEED = 23211
N_NULL = 9999
S2_BOOT_SEED = 20261115
S2_PERM_SEED = 20261116
S1_BOOT_SEED = 20261113

MAIN_CATS = ['host_associated', 'environmental', 'mixed']


def load_outcome():
    return pd.read_csv(OUTCOME, sep='\t')


SCHEME = '/mnt/results/06_H1b_stage2_step3_search_validation/t0_covariate_check/t0_strata_scheme.json'


def load_genus_table():
    import json
    gt = pd.read_csv(GENUS_TAB, sep='\t')
    gt = gt[gt['qualified_genomes'] > 0].reset_index(drop=True)
    # Frozen genus->stratum mapping from the registered scheme (genome-size deciles
    # over the 199,820 qualified reps; genus assigned by median qualified-rep size).
    scheme = json.load(open(SCHEME))
    g2s = {g: int(s) for g, s in scheme['genus_to_stratum'].items()}
    gt['stratum'] = gt['gtdb_genus'].map(g2s)
    assert gt['stratum'].notna().all(), 'genus missing from frozen strata scheme'
    gt['stratum'] = gt['stratum'].astype(int)
    return gt[['gtdb_genus', 'category', 'evidence_tier', 'qualified_genomes', 'stratum']]


def load_roles():
    return pd.read_csv(ROLES, sep='\t')


def finished_genome_ids():
    m = pd.read_csv(ASM_LEVEL, sep='\t', dtype=str)
    return set(m.loc[m['level'].isin(['Complete Genome', 'Chromosome']), 'genome_id'])


# ---------------- S1 machinery ----------------

def stratified_null_draws(obs_pairs, gt, n_null=N_NULL, seed=NULL_SEED):
    """Verbatim port of registered stratified_null_draws (notebook cell 261)."""
    rng = np.random.Generator(np.random.PCG64(seed))
    pools, ps = {}, {}
    for s in sorted(gt['stratum'].unique()):
        p = gt[gt['stratum'] == s]
        pools[s] = p
        w = p['qualified_genomes'].to_numpy(dtype=float)
        ps[s] = w / w.sum()
    rows = []
    for draw in range(n_null):
        cats_all, tiers_all = [], []
        for s in pools:
            n_s = obs_pairs.get(s, 0)
            if n_s == 0:
                continue
            idx = rng.choice(len(pools[s]), size=n_s, replace=True, p=ps[s])
            cats_all.append(pools[s]['category'].to_numpy()[idx])
            tiers_all.append(pools[s]['evidence_tier'].to_numpy()[idx])
        cats = np.concatenate(cats_all) if cats_all else np.array([])
        tiers = np.concatenate(tiers_all) if tiers_all else np.array([])
        dc = pd.Series(cats).value_counts()
        pm = tiers == 'primary'
        pc = pd.Series(cats[pm]).value_counts()
        rows.append({'draw': draw,
                     'host_all': int(dc.get('host_associated', 0)),
                     'env_all': int(dc.get('environmental', 0)),
                     'mixed_all': int(dc.get('mixed', 0)),
                     'unknown_all': int(dc.get('unknown', 0)),
                     'host_primary': int(pc.get('host_associated', 0)),
                     'env_primary': int(pc.get('environmental', 0)),
                     'mixed_primary': int(pc.get('mixed', 0)),
                     'primary_share': float(pm.mean()) if len(pm) else np.nan})
    return pd.DataFrame(rows)


def _folds_from_counts(obs, null_mean):
    return {c: (obs.get(c, 0) / null_mean[c] if null_mean[c] > 0 else np.nan) for c in MAIN_CATS}


def s1_analysis(units, gt, n_null=N_NULL, seed=NULL_SEED, n_boot=2000,
                boot_seed=S1_BOOT_SEED):
    """units: DataFrame with columns [unit_id, gtdb_genus] merged to gt.
    Returns per-outcome dict with point, CI (bootstrap vs fixed null mean),
    add-one p, null mean. Union tier = all; primary tier = primary-evidence genera.
    """
    u = units.merge(gt, on='gtdb_genus', how='left')
    u = u[u['category'].notna()]
    obs_by_stratum = u.groupby('stratum').size().to_dict()
    null = stratified_null_draws(obs_by_stratum, gt, n_null=n_null, seed=seed)
    null_means = {
        'union': {'host_associated': null['host_all'].mean(),
                  'environmental': null['env_all'].mean(),
                  'mixed': null['mixed_all'].mean()},
        'primary': {'host_associated': null['host_primary'].mean(),
                    'environmental': null['env_primary'].mean(),
                    'mixed': null['mixed_primary'].mean()}}
    null_counts = {
        'union': {'host_associated': null['host_all'].to_numpy(),
                  'environmental': null['env_all'].to_numpy(),
                  'mixed': null['mixed_all'].to_numpy()},
        'primary': {'host_associated': null['host_primary'].to_numpy(),
                    'environmental': null['env_primary'].to_numpy(),
                    'mixed': null['mixed_primary'].to_numpy()}}
    rng = np.random.Generator(np.random.PCG64(boot_seed))
    out = {}
    for tier in ['union', 'primary']:
        ut = u if tier == 'union' else u[u['evidence_tier'] == 'primary']
        obs = ut['category'].value_counts().to_dict()
        # bootstrap: resample units within stratum, recompute fold vs fixed null mean
        boots = {c: [] for c in MAIN_CATS}
        by_stratum = {s: g for s, g in ut.groupby('stratum')}
        for _ in range(n_boot):
            parts = []
            for s, g in by_stratum.items():
                parts.append(g.iloc[rng.integers(0, len(g), len(g))])
            b = pd.concat(parts)
            bc = b['category'].value_counts().to_dict()
            for c in MAIN_CATS:
                boots[c].append(bc.get(c, 0) / null_means[tier][c] if null_means[tier][c] > 0 else np.nan)
        for c in MAIN_CATS:
            point = obs.get(c, 0) / null_means[tier][c] if null_means[tier][c] > 0 else np.nan
            ci = (float(np.nanpercentile(boots[c], 2.5)), float(np.nanpercentile(boots[c], 97.5)))
            nv = null_counts[tier][c]
            p_addone = (1 + (nv >= obs.get(c, 0)).sum()) / (len(nv) + 1)  # enrich
            p_depl = (1 + (nv <= obs.get(c, 0)).sum()) / (len(nv) + 1)
            out[(tier, c)] = {'obs': int(obs.get(c, 0)), 'null_mean': float(null_means[tier][c]),
                              'point': float(point), 'ci_lo': ci[0], 'ci_hi': ci[1],
                              'p_enrich': float(p_addone), 'p_deplete': float(p_depl)}
    return out


# ---------------- S2 machinery ----------------

def s2_family_deltas(h):
    """h: outcome-table subset. Site-level (registered primary) and unit-level
    delta_f per family, following s2_main_spec_receipt.md section 3.
    Returns DataFrame: lineage, family, n_qualified_cells, delta_site, delta_unit,
    host_pos, host_n, env_pos, env_n (pooled across cells), n_host_genera, n_env_genera."""
    h = h[h['w10_inc'] >= 0].copy()  # evaluable sites (primary caliber)
    h['pos'] = (h['w10_inc'] > 0).astype(int)
    rows = []
    for (lin, fam), g in h.groupby(['lineage', 'family']):
        if lin == 'other_ambiguous':
            continue
        d_site_cells, d_unit_cells = [], []
        hp = hn = ep = en = 0
        hg_set, eg_set = set(), set()
        for aq, gc in g.groupby('aq_tier'):
            host_u = gc[gc['category'] == 'host_associated'].groupby('gtdb_genus')['pos'].agg(['sum', 'count'])
            env_u = gc[gc['category'] == 'environmental'].groupby('gtdb_genus')['pos'].agg(['sum', 'count'])
            if len(host_u) == 0 or len(env_u) == 0:
                continue
            h_pos, h_n = int(host_u['sum'].sum()), int(host_u['count'].sum())
            e_pos, e_n = int(env_u['sum'].sum()), int(env_u['count'].sum())
            d_site_cells.append(h_pos / h_n - e_pos / e_n)
            d_unit_cells.append((host_u['sum'] / host_u['count']).mean() - (env_u['sum'] / env_u['count']).mean())
            hp += h_pos; hn += h_n; ep += e_pos; en += e_n
            hg_set |= set(host_u.index); eg_set |= set(env_u.index)
        if not d_site_cells:
            continue
        rows.append({'lineage': lin, 'family': fam, 'n_qualified_cells': len(d_site_cells),
                     'delta_site': float(np.mean(d_site_cells)),
                     'delta_unit': float(np.mean(d_unit_cells)),
                     'host_pos': hp, 'host_n': hn, 'env_pos': ep, 'env_n': en,
                     'n_host_genera': len(hg_set), 'n_env_genera': len(eg_set)})
    return pd.DataFrame(rows)


def s2_verdict(fd, hits_full_frame, value_col='delta_site', n_boot=9999, n_perm=9999,
               boot_seed=S2_BOOT_SEED, perm_seed=S2_PERM_SEED):
    """Family-block bootstrap CI + exact binomial sign test + permutation null.
    Permutation: within (lineage x aq_tier x genus-size tier), permute genus
    category labels over all four classes; genus sizes frozen from the supplied
    frame; tiers = median split within (lineage x aq_tier)."""
    out = {}
    for lin, g in fd.groupby('lineage'):
        deltas = g[value_col].to_numpy()
        med = float(np.median(deltas))
        n_pos = int((deltas > 0).sum()); n_neg = int((deltas < 0).sum()); n_zero = int((deltas == 0).sum())
        binom_p = float(stats.binomtest(n_pos, n_pos + n_neg, 0.5).pvalue) if (n_pos + n_neg) else np.nan
        rng = np.random.Generator(np.random.PCG64(boot_seed))
        boots = []
        n = len(deltas)
        for _ in range(n_boot):
            boots.append(float(np.median(deltas[rng.integers(0, n, n)])))
        ci = (float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5)))
        out[lin] = {'n_families': n, 'median': med, 'ci_lo': ci[0], 'ci_hi': ci[1],
                    'n_pos': n_pos, 'n_neg': n_neg, 'n_zero': n_zero, 'binom_p': binom_p}
    return out


CAT4 = ['host_associated', 'environmental', 'mixed', 'unknown']


def s2_permutation(ev_all, lineage, gsize, status_col='w10_inc', B=9999, seed=S2_PERM_SEED):
    """Verbatim port of the registered permutation null (notebook cell 396).
    ev_all: outcome rows (subset as needed); filters status_col>=0 and CAT4.
    gsize: Series genus -> n hit-carrying genomes in the 16,719 frame (frozen).
    Returns dict per caliber: (obs_median, null_medians array, add-one p, n_eligible)."""
    ev = ev_all[(ev_all['lineage'] == lineage) & (ev_all['category'].isin(CAT4))].copy()
    ev['pos'] = (ev_all.loc[ev.index, status_col] == 1).astype(np.int8)
    fams_L = np.sort(ev['family'].unique())
    fidx = {f: i for i, f in enumerate(fams_L)}
    F = len(fams_L)
    sum_site = np.zeros((F, B)); cnt_site = np.zeros((F, B))
    sum_unit = np.zeros((F, B)); cnt_unit = np.zeros((F, B))
    obs_sum_site = np.zeros(F); obs_cnt_site = np.zeros(F)
    obs_sum_unit = np.zeros(F); obs_cnt_unit = np.zeros(F)
    rng = np.random.default_rng(seed)
    for aq, gc in ev.groupby('aq_tier'):
        genera = np.sort(gc['gtdb_genus'].unique())
        gidx = {g: i for i, g in enumerate(genera)}
        G = len(genera)
        gcat = gc.drop_duplicates('gtdb_genus').set_index('gtdb_genus').loc[genera, 'category'].values
        gsz = gsize.reindex(genera).fillna(0).values
        med = np.median(gsz)
        tier = np.where(gsz <= med, 0, 1)  # ties to low
        u = gc.groupby(['family', 'gtdb_genus']).agg(pos=('pos', 'sum'), n=('pos', 'size')).reset_index()
        fi = u['family'].map(fidx).values; gi = u['gtdb_genus'].map(gidx).values
        A_pos = np.zeros((F, G)); A_n = np.zeros((F, G))
        A_pos[fi, gi] = u['pos'].values; A_n[fi, gi] = u['n'].values
        Ind = (A_n > 0).astype(float)
        Uu = np.divide(A_pos, A_n, out=np.zeros_like(A_pos), where=A_n > 0)
        lab_mat = np.empty((G, B), dtype=object)
        for t in [0, 1]:
            blk = np.where(tier == t)[0]
            bl = gcat[blk]
            perms = rng.permuted(np.tile(bl, (B, 1)), axis=1)  # (B, n_blk)
            lab_mat[blk, :] = perms.T
        Hf = (lab_mat == 'host_associated').astype(np.float64)
        Ef = (lab_mat == 'environmental').astype(np.float64)
        host_n = A_n @ Hf; env_n = A_n @ Ef
        host_pos = A_pos @ Hf; env_pos = A_pos @ Ef
        nh = Ind @ Hf; ne = Ind @ Ef
        qual = (nh >= 1) & (ne >= 1)
        with np.errstate(invalid='ignore', divide='ignore'):
            d_site = np.where(qual, host_pos / np.where(host_n > 0, host_n, 1) - env_pos / np.where(env_n > 0, env_n, 1), 0.0)
            d_unit = np.where(qual, np.divide(Uu @ Hf, np.where(nh > 0, nh, 1)) - np.divide(Uu @ Ef, np.where(ne > 0, ne, 1)), 0.0)
        sum_site += d_site; cnt_site += qual
        sum_unit += d_unit; cnt_unit += qual
        Ho = (gcat == 'host_associated').astype(float); Eo = (gcat == 'environmental').astype(float)
        qo = ((Ind @ Ho) >= 1) & ((Ind @ Eo) >= 1)
        obs_sum_site += np.where(qo, (A_pos @ Ho) / np.where(A_n @ Ho > 0, A_n @ Ho, 1) - (A_pos @ Eo) / np.where(A_n @ Eo > 0, A_n @ Eo, 1), 0.0)
        obs_cnt_site += qo
        obs_sum_unit += np.where(qo, np.divide(Uu @ Ho, np.where(Ind @ Ho > 0, Ind @ Ho, 1)) - np.divide(Uu @ Eo, np.where(Ind @ Eo > 0, Ind @ Eo, 1)), 0.0)
        obs_cnt_unit += qo

    def medians(sum_m, cnt_m, obs_sum, obs_cnt):
        with np.errstate(invalid='ignore'):
            D = np.where(cnt_m > 0, sum_m / np.where(cnt_m > 0, cnt_m, 1), np.nan)
        null_med = np.nanmedian(D, axis=0)
        obs_D = np.where(obs_cnt > 0, obs_sum / np.where(obs_cnt > 0, obs_cnt, 1), np.nan)
        obs_med = np.nanmedian(obs_D)
        n_elig = int((~np.isnan(obs_D)).sum())
        p = (1 + int((null_med >= obs_med).sum())) / (1 + B)
        return obs_med, null_med, p, n_elig

    res = {}
    res['d_site'] = medians(sum_site, cnt_site, obs_sum_site, obs_cnt_site)
    res['d_unit'] = medians(sum_unit, cnt_unit, obs_sum_unit, obs_cnt_unit)
    return res

def base_rates(h, by):
    h = h[h['w10_inc'] >= 0].copy()
    h['pos'] = (h['w10_inc'] > 0).astype(int)
    rows = []
    for key, g in h.groupby(by):
        rows.append({'key': key, 'n_evaluable': len(g), 'n_positive': int(g['pos'].sum()),
                     'rate': float(g['pos'].mean())})
    return pd.DataFrame(rows)
