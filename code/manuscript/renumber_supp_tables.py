#!/usr/bin/env python3
"""Renumber supplementary_tables_H1b_v3.xlsx sheets to first-citation order -> v4.

tab_map (old -> new) from /workspace/supp_renumber_map.json. Only the numeric PREFIX
of each sheet name is remapped (infixes like S2_verdicts / S3_covariate_model are
analysis-stage labels, not table numbers). Cell strings: only 'Table S<n>' tokens are
remapped; analysis-stage labels ('S2 verdicts', 'S1 occupancy folds', DefenseFinder
model ids like 'MR-S7') are untouched. Sheets are reordered S1..S19.
"""
import json, re, openpyxl

tab_map = {int(k): v for k, v in json.load(open('/workspace/supp_renumber_map.json'))['tab_map'].items()}
SRC = '/mnt/results/supplementary_tables_H1b_v3.xlsx'
OUT = '/workspace/supplementary_tables_H1b_v4.xlsx'

wb = openpyxl.load_workbook(SRC)

# 1. remap 'Table S<n>' in cell strings
tok = re.compile(r'\bTable S(\d+)\b')
n_cell = 0
for ws in wb.worksheets:
    for row in ws.iter_rows():
        for c in row:
            if isinstance(c.value, str) and tok.search(c.value):
                c.value = tok.sub(lambda m: f'Table S{tab_map[int(m.group(1))]}', c.value)
                n_cell += 1
print('cells updated:', n_cell)

# 2. rename sheet prefixes (two-pass to avoid collisions)
pref = re.compile(r'^S(\d+)_')
for ws in wb.worksheets:
    m = pref.match(ws.title)
    assert m, ws.title
    ws.title = f'__tmp{tab_map[int(m.group(1))]}_' + ws.title[m.end():]
for ws in wb.worksheets:
    ws.title = ws.title.replace('__tmp', 'S', 1)

# 3. reorder S1..S19
order = sorted(wb.worksheets, key=lambda ws: int(pref.match(ws.title).group(1)))
wb._sheets = order
print('new sheet order:', [ws.title for ws in wb.worksheets])

wb.save(OUT)

# 4. verify
chk = openpyxl.load_workbook(OUT, read_only=True)
names = chk.sheetnames
assert [int(pref.match(n).group(1)) for n in names] == list(range(1, 20)), names
expect = ['S1_panel', 'S2_prereg16', 'S3_base_rates', 'S4_mechanism_cases_expl',
          'S5_two_caliber_60cells', 'S6_four_caliber', 'S7_LOFO', 'S8_S3_covariate_model',
          'S9_element_decomposition', 'S10_delta_f', 'S11_S2_verdicts_robustness',
          'S12_calibration', 'S13_finished_genome_test', 'S14_plasmid_stratification',
          'S15_phylum_class_delta_f', 'S16_within_phylum_folds', 'S17_mobileOG_function',
          'S18_family_correlates', 'S19_defense_density']
assert names == expect, names
for n, snippet in [('S5_two_caliber_60cells', 'Table S5 | Registered two-caliber'),
                   ('S2_prereg16', 'Table S2 | Sixteen pre-registered'),
                   ('S9_element_decomposition', 'Table S13, Block 7'),
                   ('S8_S3_covariate_model', 'Table S8 | Covariate model (S3)'),
                   ('S14_plasmid_stratification', 'S2 verdicts by arm'),
                   ('S19_defense_density', 'Table S19 | Defense-system')]:
    ws = chk[n]
    found = any(isinstance(c, str) and snippet in c for row in ws.iter_rows(values_only=True) for c in row)
    assert found, (n, snippet)
chk.close()
print('verified: 19 sheets in S1-S19 order, titles remapped, analysis-stage labels intact')
print('saved', OUT)
