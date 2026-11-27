"""H1b v4 analysis A1/A2: phylum- and class-resolved coupling and occupancy.

A1: per-family delta_f (registered w10_inc, site caliber) recomputed within each
    feasible phylum (>=8 families on both habitat arms) and within classes of the
    two largest phyla; verdict = median + family-block bootstrap CI (9,999, seed
    20261115) + exact sign test + label-permutation null (9,999, seed 20261116).
A2: S1 occupancy folds with the frozen size-stratified null restricted to genera
    within each phylum (null seed 23211, 9,999 draws; bootstrap 2,000, seed
    20261113) — tests whether host enrichment survives phylum composition.

Reuses the validated registered machinery from upgrade_lib; the only adaptation
is replacing the lineage filter with an arbitrary row subset (phylum/class).
"""
import sys
sys.path.insert(0, '/workspace')
import numpy as np
import pandas as pd
from scipy import stats
import upgrade_lib as U

OUTDIR = '/workspace/v4_results'
import os
os.makedirs(OUTDIR, exist_ok=True)

# ---------- data ----------
ev = U.load_outcome()
g = pd.read_parquet('/mnt/results/D1a_v1.0/genomes.parquet',
                    columns=['genome_id', 'gtdb_phylum', 'gtdb_class'])
ev = ev.merge(g, on='genome_id', how='left')
assert ev.gtdb_phylum.notna().all()
ev['gtdb_phylum'] = ev['gtdb_phylum'].str.replace('p__', '', regex=False)
ev['gtdb_class'] = ev['gtdb_class'].str.replace('c__', '', regex=False)

# frozen genus sizes on the 16,719 hit-carrying frame (as in registered S2)
gsize = ev.drop_duplicates(['genome_id']).groupby('gtdb_genus').size()

HE = ['host_associated', 'environmental']


def families_both_arms(df):
    c = df[df.category.isin(HE)].groupby('family')['category'].nunique()
    return set(c[c == 2].index)


def verdict_group(fd, label, group, boot_seed=U.S2_BOOT_SEED, n_boot=9999):
    """Verdict over one family group (fd rows = per-family delta_site)."""
    deltas = fd['delta_site'].to_numpy()
    n = len(deltas)
    med = float(np.median(deltas))
    n_pos = int((deltas > 0).sum()); n_neg = int((deltas < 0).sum()); n_zero = int((deltas == 0).sum())
    binom_p = float(stats.binomtest(n_pos, n_pos + n_neg, 0.5).pvalue) if (n_pos + n_neg) else np.nan
    rng = np.random.Generator(np.random.PCG64(boot_seed))
    boots = [float(np.median(deltas[rng.integers(0, n, n)])) for _ in range(n_boot)]
    return {'group_level': label, 'group': group, 'n_families': n,
            'median_delta': med, 'ci_lo': float(np.percentile(boots, 2.5)),
            'ci_hi': float(np.percentile(boots, 97.5)),
            'n_pos': n_pos, 'n_neg': n_neg, 'n_zero': n_zero, 'binom_p': binom_p}


def permutation_subset(ev_sub, gsize, status_col='w10_inc', B=9999, seed=U.S2_PERM_SEED):
    """Registered permutation null (verbatim logic) without the lineage filter:
    permute genus category labels within (aq_tier x genus-size tier) over the
    row subset; returns (obs_median, add-one p, n_eligible) for d_site."""
    # registered contract: caller supplies evaluable rows only (status_col >= 0);
    # enforce here so undetermined rows never count as negative or create eligibility
    ev = ev_sub[(ev_sub['category'].isin(U.CAT4)) & (ev_sub[status_col] >= 0)].copy()
    ev['pos'] = (ev[status_col] == 1).astype(np.int8)
    fams = np.sort(ev['family'].unique())
    fidx = {f: i for i, f in enumerate(fams)}
    F = len(fams)
    sum_site = np.zeros((F, B)); cnt_site = np.zeros((F, B))
    obs_sum = np.zeros(F); obs_cnt = np.zeros(F)
    rng = np.random.default_rng(seed)
    for aq, gc in ev.groupby('aq_tier'):
        genera = np.sort(gc['gtdb_genus'].unique())
        gidx = {gg: i for i, gg in enumerate(genera)}
        G = len(genera)
        gcat = gc.drop_duplicates('gtdb_genus').set_index('gtdb_genus').loc[genera, 'category'].values
        gsz = gsize.reindex(genera).fillna(0).values
        med = np.median(gsz)
        tier = np.where(gsz <= med, 0, 1)
        u = gc.groupby(['family', 'gtdb_genus']).agg(pos=('pos', 'sum'), n=('pos', 'size')).reset_index()
        fi = u['family'].map(fidx).values; gi = u['gtdb_genus'].map(gidx).values
        A_pos = np.zeros((F, G)); A_n = np.zeros((F, G))
        A_pos[fi, gi] = u['pos'].values; A_n[fi, gi] = u['n'].values
        Ind = (A_n > 0).astype(float)
        lab_mat = np.empty((G, B), dtype=object)
        for t in [0, 1]:
            blk = np.where(tier == t)[0]
            bl = gcat[blk]
            lab_mat[blk, :] = rng.permuted(np.tile(bl, (B, 1)), axis=1).T
        Hf = (lab_mat == 'host_associated').astype(np.float64)
        Ef = (lab_mat == 'environmental').astype(np.float64)
        host_n = A_n @ Hf; env_n = A_n @ Ef
        host_pos = A_pos @ Hf; env_pos = A_pos @ Ef
        nh = Ind @ Hf; ne = Ind @ Ef
        qual = (nh >= 1) & (ne >= 1)
        with np.errstate(invalid='ignore', divide='ignore'):
            d_site = np.where(qual, host_pos / np.where(host_n > 0, host_n, 1)
                              - env_pos / np.where(env_n > 0, env_n, 1), 0.0)
        sum_site += d_site; cnt_site += qual
        Ho = (gcat == 'host_associated').astype(float); Eo = (gcat == 'environmental').astype(float)
        qo = ((Ind @ Ho) >= 1) & ((Ind @ Eo) >= 1)
        obs_sum += np.where(qo, (A_pos @ Ho) / np.where(A_n @ Ho > 0, A_n @ Ho, 1)
                            - (A_pos @ Eo) / np.where(A_n @ Eo > 0, A_n @ Eo, 1), 0.0)
        obs_cnt += qo
    with np.errstate(invalid='ignore'):
        D = np.where(cnt_site > 0, sum_site / np.where(cnt_site > 0, cnt_site, 1), np.nan)
    null_med = np.nanmedian(D, axis=0)
    obs_D = np.where(obs_cnt > 0, obs_sum / np.where(obs_cnt > 0, obs_cnt, 1), np.nan)
    obs_med = np.nanmedian(obs_D)
    n_elig = int((~np.isnan(obs_D)).sum())
    p = (1 + int((null_med >= obs_med).sum())) / (1 + B)
    return obs_med, p, n_elig


# ---------- validation: subset-permutation reproduces registered full-frame S2 ----------
for lin, exp_med, exp_p in [('gram_negative', 0.0, 0.9822), ('gram_positive', 0.2196, 0.0001)]:
    m, p, nq = permutation_subset(ev[ev.lineage == lin], gsize)
    print(f'validate {lin}: obs_median={m:+.4f} (registered {exp_med}), perm_p={p:.4f} (registered {exp_p}), n={nq}')
    assert abs(m - exp_med) < 5e-4, f'median mismatch {lin}'

# ---------- A1: phylum- and class-level delta_f ----------
groups = []
phy_counts = ev[ev.category.isin(HE)].groupby('gtdb_phylum')['family'].nunique()
for ph, n in phy_counts.items():
    sub = ev[ev.gtdb_phylum == ph]
    if len(families_both_arms(sub)) >= 8:
        groups.append(('phylum', ph, sub))
for ph in ['Pseudomonadota', 'Bacillota']:
    sub_ph = ev[ev.gtdb_phylum == ph]
    cls_counts = sub_ph[sub_ph.category.isin(HE)].groupby('gtdb_class')['family'].nunique()
    for cl, n in cls_counts.items():
        sub = sub_ph[sub_ph.gtdb_class == cl]
        if len(families_both_arms(sub)) >= 8:
            groups.append(('class', f'{ph}:{cl}', sub))

print('groups to test:', [(l, n) for l, n, _ in groups])

rows, fd_all = [], []
for level, name, sub in groups:
    fd = U.s2_family_deltas(sub)
    fd['group_level'] = level; fd['group'] = name
    fd_all.append(fd)
    v = verdict_group(fd, level, name)
    obs_med, perm_p, n_elig = permutation_subset(sub, gsize)
    v['perm_obs_median'] = obs_med; v['perm_p'] = perm_p; v['perm_n_eligible'] = n_elig
    rows.append(v)
    print(f'{level} {name}: n={v["n_families"]} median={v["median_delta"]:+.4f} '
          f'[{v["ci_lo"]:+.4f},{v["ci_hi"]:+.4f}] sign {v["n_pos"]}+/{v["n_neg"]}-/{v["n_zero"]}0 '
          f'binom={v["binom_p"]:.2e} perm_p={perm_p:.4f}')

verdicts = pd.DataFrame(rows)
verdicts.to_csv(f'{OUTDIR}/a1_phylum_class_verdicts.tsv', sep='\t', index=False)
pd.concat(fd_all).to_csv(f'{OUTDIR}/a1_phylum_class_family_deltas.tsv', sep='\t', index=False)
print('saved A1')

# ---------- A2: within-phylum S1 folds ----------
gt_full = U.load_genus_table()
# genus -> phylum directly from the registered genus table (has gtdb_phylum)
gt_phylum_map = pd.read_csv(U.GENUS_TAB, sep='\t', usecols=['gtdb_genus', 'gtdb_phylum'])
gt_phylum_map['gtdb_phylum'] = gt_phylum_map['gtdb_phylum'].str.replace('p__', '', regex=False)
g2p = dict(zip(gt_phylum_map.gtdb_genus, gt_phylum_map.gtdb_phylum))
gt_full['phylum'] = gt_full.gtdb_genus.map(g2p)
assert gt_full.phylum.notna().all()

# occupancy units: unique (family, genus) pairs among hits
units_all = ev.drop_duplicates(['family', 'gtdb_genus'])[['family', 'gtdb_genus']]

s1_rows = []
for level, name, sub in groups:
    if level != 'phylum':
        continue
    gt_ph = gt_full[gt_full.phylum == name].reset_index(drop=True)
    units_ph = units_all[units_all.gtdb_genus.isin(set(gt_ph.gtdb_genus))]
    if len(gt_ph) < 10 or len(units_ph) < 50:
        print(f'A2 skip {name}: {len(gt_ph)} genera, {len(units_ph)} pairs')
        continue
    res = U.s1_analysis(units_ph.rename(columns={'family': 'unit_id'}), gt_ph)
    # res: dict keyed by (tier, category) tuples with point/CI/p fields
    for (tier, cat), r in res.items():
        s1_rows.append({'phylum': name, 'tier': tier, 'category': cat, **r})
    print(f'A2 {name}: done, {len(units_ph)} pairs, {len(gt_ph)} genera')

pd.DataFrame(s1_rows).to_csv(f'{OUTDIR}/a2_within_phylum_s1_folds.tsv', sep='\t', index=False)
print('saved A2')
