# S1 计数单位与零模型抽样机制 —— 被引代码存档（2026-11-13）
# 来源 A：持久笔记本 /mnt/results/execution_trace/worker-0.ipynb（S1 阶段运行单元）
# 来源 B：/workspace/h1b_step3/h1b_step3_analysis.py（S1 阶段经 from-import 复用）
# 本文件仅为引用存档；可执行权威版本以源头为准。

# ===== B: h1b_step3_analysis.py 第 17-18 行（冻结常数） =====
# L17: NULL_SEED = 23211
# L18: N_NULL = 9999

# ===== B: h1b_step3_analysis.py 第 87-110 行（努力加权零模型 null_draws） =====
# L87: def null_draws(n_assignments, genus_table, n_null=N_NULL, seed=NULL_SEED, weights=None):
# L88:     gt = genus_table[genus_table.qualified_genomes > 0].reset_index(drop=True)
# L89:     w = weights if weights is not None else gt.qualified_genomes.to_numpy(dtype=float)
# L90:     w = w / w.sum()
# L91:     rng = np.random.Generator(np.random.PCG64(seed))
# L92:     cats = gt.category.to_numpy()
# L93:     tiers = gt.evidence_tier.to_numpy()
# L94:     rows = []
# L95:     for draw in range(n_null):
# L96:         idx = rng.choice(len(gt), size=n_assignments, replace=True, p=w)
# L97:         dc = pd.Series(cats[idx]).value_counts()
# L98:         prim_mask = tiers[idx] == "primary"
# L99:         pc = pd.Series(cats[idx][prim_mask]).value_counts()
# L100:         rows.append({"draw": draw,
# L101:                      "host_all": int(dc.get("host_associated", 0)),
# L102:                      "env_all": int(dc.get("environmental", 0)),
# L103:                      "mixed_all": int(dc.get("mixed", 0)),
# L104:                      "unknown_all": int(dc.get("unknown", 0)),
# L105:                      "host_primary": int(pc.get("host_associated", 0)),
# L106:                      "env_primary": int(pc.get("environmental", 0)),
# L107:                      "mixed_primary": int(pc.get("mixed", 0)),
# L108:                      "primary_share": float(prim_mask.mean())})
# L109:     return pd.DataFrame(rows)
# L110: 

# ===== B: h1b_step3_analysis.py 第 112-126 行（outcome_table） =====
# L112: def outcome_table(obs_counts, null_df, suffix):
# L113:     rows = []
# L114:     for cat, col in [("host_associated", f"host_{suffix}"),
# L115:                      ("environmental", f"env_{suffix}"),
# L116:                      ("mixed", f"mixed_{suffix}")]:
# L117:         null_vals = null_df[col].to_numpy()
# L118:         obs = obs_counts[cat]
# L119:         rows.append({"outcome": cat, "observed": obs,
# L120:                      "null_mean": float(null_vals.mean()),
# L121:                      "null_median": float(np.median(null_vals)),
# L122:                      "fold_vs_null_mean": float(obs / null_vals.mean()) if null_vals.mean() else np.nan,
# L123:                      "quantile_of_observed_in_null": float((null_vals < obs).mean()),
# L124:                      "null_p95": float(np.quantile(null_vals, 0.95)),
# L125:                      "null_max": int(null_vals.max())})
# L126:     return pd.DataFrame(rows)

# ===== A: 笔记本单元 261（分层零模型 stratified_null_draws 定义） =====
# cell261-L1: print('T0 draws columns:', t0draws.columns.tolist(), t0draws.shape)
# cell261-L2: 
# cell261-L3: def stratified_null_draws(obs_pairs, gt, n_null=9999, seed=23211, draw_all_strata=False):
# cell261-L4:     rng = np.random.Generator(np.random.PCG64(seed))
# cell261-L5:     pools, ps = {}, {}
# cell261-L6:     for s in range(10):
# cell261-L7:         p = gt[gt.stratum == s]
# cell261-L8:         pools[s] = p
# cell261-L9:         w = p.qualified_genomes.to_numpy(dtype=float)
# cell261-L10:         ps[s] = w / w.sum()
# cell261-L11:     rows = []
# cell261-L12:     for draw in range(n_null):
# cell261-L13:         cats_all, tiers_all = [], []
# cell261-L14:         for s in range(10):
# cell261-L15:             n_s = obs_pairs.get(s, 0)
# cell261-L16:             if n_s == 0 and not draw_all_strata:
# cell261-L17:                 continue
# cell261-L18:             idx = rng.choice(len(pools[s]), size=n_s, replace=True, p=ps[s])
# cell261-L19:             if n_s:
# cell261-L20:                 cats_all.append(pools[s].category.to_numpy()[idx])
# cell261-L21:                 tiers_all.append(pools[s].evidence_tier.to_numpy()[idx])
# cell261-L22:         cats = np.concatenate(cats_all) if cats_all else np.array([])
# cell261-L23:         tiers = np.concatenate(tiers_all) if tiers_all else np.array([])
# cell261-L24:         dc = pd.Series(cats).value_counts()
# cell261-L25:         pm = tiers == 'primary'
# cell261-L26:         pc = pd.Series(cats[pm]).value_counts()
# cell261-L27:         h, e, m = int(dc.get('host_associated',0)), int(dc.get('environmental',0)), int(dc.get('mixed',0))
# cell261-L28:         rows.append({'draw': draw, 'host_all': h, 'env_all': e, 'mixed_all': m,
# cell261-L29:                      'unknown_all': int(dc.get('unknown', 0)),
# cell261-L30:                      'host_primary': int(pc.get('host_associated', 0)), 'env_primary': int(pc.get('environmental', 0)),
# cell261-L31:                      'mixed_primary': int(pc.get('mixed', 0)),
# cell261-L32:                      'primary_share': float(pm.mean()) if len(pm) else 0.0,
# cell261-L33:                      'classified': h + e + m})
# cell261-L34:     return pd.DataFrame(rows)
# cell261-L35: 
# cell261-L36: cc = [c for c in t0draws.columns if c != 'draw']
# cell261-L37: for variant in (False, True):
# cell261-L38:     rep_draws = stratified_null_draws(obs_pairs_t0, gt, draw_all_strata=variant)
# cell261-L39:     same = rep_draws[cc].reset_index(drop=True).equals(t0draws[cc].reset_index(drop=True))
# cell261-L40:     print(f'draw_all_strata={variant}: exact match = {same}')
# cell261-L41:     if not same:
# cell261-L42:         print('  ours row0:', rep_draws[cc].iloc[0].tolist())
# cell261-L43:         print('  T0   row0:', t0draws[cc].iloc[0].tolist())
# cell261-L44:         print('  ours mean host_all/env_all/mixed_all:', rep_draws[['host_all','env_all','mixed_all']].mean().round(2).tolist())
# cell261-L45:         print('  T0   mean host_all/env_all/mixed_all:', t0draws[['host_all','env_all','mixed_all']].mean().round(2).tolist())

# ===== A: 笔记本单元 262（对定义与池过滤） =====
# cell262-L1: import sys; sys.path.insert(0, '/workspace/h1b_step3')
# cell262-L2: from h1b_step3_analysis import map_subjects_to_genomes
# cell262-L3: 
# cell262-L4: uniq_subj = set(hits.sseqid.unique())
# cell262-L5: print('unique subjects:', len(uniq_subj))
# cell262-L6: subj_map = map_subjects_to_genomes(uniq_subj)
# cell262-L7: print('subjects mapped to genomes:', len(subj_map), f'({len(subj_map)/len(uniq_subj)*100:.2f}%)')
# cell262-L8: 
# cell262-L9: genomes = pd.read_parquet('/mnt/results/D1a_v1.0/genomes.parquet')
# cell262-L10: print('genomes.parquet cols:', genomes.columns.tolist()[:12])
# cell262-L11: genome_to_genus = genomes.set_index('genome_id')['gtdb_genus']
# cell262-L12: 
# cell262-L13: assigned = hits.merge(subj_map, on='sseqid', how='left')
# cell262-L14: assigned['gtdb_genus'] = assigned.genome_id.map(genome_to_genus)
# cell262-L15: pairs = assigned.dropna(subset=['gtdb_genus'])[['qseqid','gtdb_genus']].drop_duplicates()
# cell262-L16: print('query-genus pairs:', len(pairs))
# cell262-L17: cat = rep.set_index('gtdb_genus')['category']
# cell262-L18: pairs_in_pool = pairs[pairs.gtdb_genus.isin(set(gt.gtdb_genus))]
# cell262-L19: print('pairs with genus in qualified pool:', len(pairs_in_pool), f'({len(pairs_in_pool)/len(pairs)*100:.1f}%)')
# cell262-L20: obs_cat = pairs_in_pool.gtdb_genus.map(cat).value_counts()
# cell262-L21: print('observed category counts (union):', obs_cat.to_dict())
# cell262-L22: assigned.to_parquet('/workspace/s1_assigned_hits.parquet')
# cell262-L23: pairs_in_pool.to_parquet('/workspace/s1_pairs_in_pool.parquet')

# ===== A: 笔记本单元 266（全面板零模型调用） =====
# cell266-L1: from h1b_step3_analysis import null_draws, outcome_table, NULL_SEED, N_NULL
# cell266-L2: 
# cell266-L3: # PRIMARY: size-stratified matched null (validated byte-exact against registered T0 draws)
# cell266-L4: null_strat = stratified_null_draws(obs_pairs_s1, gt, n_null=N_NULL, seed=NULL_SEED)
# cell266-L5: null_strat.to_parquet('/workspace/s1_null_draws_size_stratified_9999.parquet')
# cell266-L6: print('stratified null done:', null_strat.shape)
# cell266-L7: print(null_strat[['host_all','env_all','mixed_all','unknown_all','host_primary','env_primary','mixed_primary']].mean().round(1))
# cell266-L8: 
# cell266-L9: # PARALLEL REFERENCE: effort-only representative-count-weighted null (module implementation)
# cell266-L10: n_eff = int(len(pairs_in_pool))
# cell266-L11: null_effort = null_draws(n_eff, rep, n_null=N_NULL, seed=NULL_SEED)
# cell266-L12: null_effort.to_parquet('/workspace/s1_null_draws_effort_weighted_9999.parquet')
# cell266-L13: print('\neffort-only null done:', null_effort.shape)
# cell266-L14: print(null_effort[['host_all','env_all','mixed_all','unknown_all','host_primary','env_primary','mixed_primary']].mean().round(1))

# ===== A: 笔记本单元 269（pure200 池与零模型调用） =====
# cell269-L1: pan = panel[panel.in_panel == True].copy()
# cell269-L2: assert pan.family.nunique() == 207 and len(pan) == 207
# cell269-L3: fam2tax = pan.set_index('family')['tax_label']
# cell269-L4: print('in-panel tax labels:', fam2tax.value_counts().to_dict())
# cell269-L5: 
# cell269-L6: qid2fam = man.set_index('query_fasta_id')['ARG_group']
# cell269-L7: pairs_f = pairs_in_pool.assign(family=pairs_in_pool.qseqid.map(qid2fam))
# cell269-L8: MIXED7 = ['AAC(3)','BIM beta-lactamase','BKC Beta-lactamase','FRI beta-lactamase','SPG beta-lactamase',
# cell269-L9:           'Van ligase;glycopeptide resistance gene cluster','major facilitator superfamily (MFS) antibiotic efflux pump']
# cell269-L10: pairs_f['mode_pure'] = ~pairs_f.family.isin(MIXED7)
# cell269-L11: pairs_f['tax'] = pairs_f.family.map(fam2tax)
# cell269-L12: print('\npairs by family mode purity:', pairs_f.groupby('mode_pure').size().to_dict())
# cell269-L13: print('mixed-7 families tax labels:', pairs_f.loc[~pairs_f.mode_pure].groupby('family').tax.first().to_dict())
# cell269-L14: 
# cell269-L15: # PURE pool = 200 pure-blastp families (headline quantitative pool)
# cell269-L16: pure = pairs_f[pairs_f.mode_pure]
# cell269-L17: obs_pure = pure.gtdb_genus.map(cat).value_counts()
# cell269-L18: prim_pure = pure.gtdb_genus.map(tier) == 'primary'
# cell269-L19: obs_pure_p = pure.loc[prim_pure].gtdb_genus.map(cat).value_counts()
# cell269-L20: obs_pairs_pure = {int(k): int(v) for k, v in pure.gtdb_genus.map(g2s).value_counts().to_dict().items()}
# cell269-L21: print('\nPURE pool pairs:', len(pure), '| union:', obs_pure.to_dict(), '| primary:', obs_pure_p.to_dict())
# cell269-L22: 
# cell269-L23: null_strat_pure = stratified_null_draws(obs_pairs_pure, gt, n_null=N_NULL, seed=NULL_SEED)
# cell269-L24: null_effort_pure = null_draws(len(pure), rep, n_null=N_NULL, seed=NULL_SEED)
# cell269-L25: null_strat_pure.to_parquet('/workspace/s1_null_strat_pure200.parquet'); null_effort_pure.to_parquet('/workspace/s1_null_effort_pure200.parquet')
# cell269-L26: 
# cell269-L27: obs_u = {'host_associated': int(obs_pure.get('host_associated',0)), 'environmental': int(obs_pure.get('environmental',0)), 'mixed': int(obs_pure.get('mixed',0))}
# cell269-L28: obs_p = {'host_associated': int(obs_pure_p.get('host_associated',0)), 'environmental': int(obs_pure_p.get('environmental',0)), 'mixed': int(obs_pure_p.get('mixed',0))}
# cell269-L29: for lbl, nd in (('SIZE-STRATIFIED', null_strat_pure), ('EFFORT-ONLY', null_effort_pure)):
# cell269-L30:     print(f'=== PURE-200 | {lbl} ===')
# cell269-L31:     for sfx, ob in (('union', obs_u), ('primary', obs_p)):
# cell269-L32:         t = outcome_table(ob, nd, 'all' if sfx=='union' else 'primary')
# cell269-L33:         for _, r in t.iterrows():
# cell269-L34:             print(f"  {sfx:7s} {r.outcome:16s} obs={r.observed:6d} null={r.null_mean:9.1f} fold={r.fold_vs_null_mean:6.3f} quantile={r.quantile_of_observed_in_null:.4f}")

# ===== A: 笔记本单元 270（逐谱系层零模型调用） =====
# cell270-L1: strata_results = {}
# cell270-L2: for stratum in ['gram_negative_associated','gram_positive_associated','cross_lineage','undetermined']:
# cell270-L3:     sub = pure[pure.tax == stratum]
# cell270-L4:     nfam = sub.family.nunique()
# cell270-L5:     ob_u = sub.gtdb_genus.map(cat).value_counts()
# cell270-L6:     pm = sub.gtdb_genus.map(tier) == 'primary'
# cell270-L7:     ob_p = sub.loc[pm].gtdb_genus.map(cat).value_counts()
# cell270-L8:     obs_s = {int(k): int(v) for k, v in sub.gtdb_genus.map(g2s).value_counts().to_dict().items()}
# cell270-L9:     print(f"=== {stratum}: families={nfam} pairs={len(sub)} ===")
# cell270-L10:     print(f"  union obs: {ob_u.to_dict()}  | primary obs: {ob_p.to_dict()}")
# cell270-L11:     if len(sub) == 0:
# cell270-L12:         print('  -> no pairs: UNDETERMINABLE'); strata_results[stratum] = None; continue
# cell270-L13:     ns = stratified_null_draws(obs_s, gt, n_null=N_NULL, seed=NULL_SEED)
# cell270-L14:     ne = null_draws(len(sub), rep, n_null=N_NULL, seed=NULL_SEED)
# cell270-L15:     ns.to_parquet(f'/workspace/s1_null_strat_{stratum}.parquet'); ne.to_parquet(f'/workspace/s1_null_effort_{stratum}.parquet')
# cell270-L16:     res = {}
# cell270-L17:     for lbl, nd in (('strat', ns), ('effort', ne)):
# cell270-L18:         for sfx, ob in (('union', ob_u), ('primary', ob_p)):
# cell270-L19:             t = outcome_table({'host_associated': int(ob_u if sfx=='union' else ob_p).get('host_associated',0) if False else int(ob.get('host_associated',0)),
# cell270-L20:                                'environmental': int(ob.get('environmental',0)), 'mixed': int(ob.get('mixed',0))}, nd, 'all' if sfx=='union' else 'primary')
# cell270-L21:             for _, r in t.iterrows():
# cell270-L22:                 res[(lbl, sfx, r.outcome)] = (r.observed, round(r.null_mean,1), round(r.fold_vs_null_mean,3), round(r.quantile_of_observed_in_null,4))
# cell270-L23:     strata_results[stratum] = res
# cell270-L24:     for k, v in res.items():
# cell270-L25:         print(f'  {k[0]:7s} {k[1]:7s} {k[2]:16s} obs={v[0]:6d} null={v[1]:9.1f} fold={v[2]:6.3f} quantile={v[3]:.4f}')
