#!/usr/bin/env python3
"""Renumber supplementary figures (S1-S13) and tables (S1-S19) to first-citation order.

Pass 1: scan the main text (before '# Declarations') of the assembled draft for
kind-led citation groups (Fig./Figs./Figure/Figures/Table/Tables + item list),
recording first-appearance order of every supp item. Items first-cited together in
one group receive consecutive new numbers in within-group order.
Pass 2: rewrite every citation group in the given files with the new numbers,
keeping panel letters, keeping main (non-S) items untouched, sorting pure-supp
groups ascending, and keeping full-set ranges (S1-S13 / S1-S19) as ranges.
"""
import re, sys, json

PARTS = [f'/workspace/drafts/part{i}.md' for i in range(1, 7)]

ITEM = r'S?\d+(?:[a-e](?:,[a-e])*)?'
SEP = r'(?:\s*,\s+|\s+,\s*|\s+and\s+|\s*[\u2013\u2014-]\s*)'  # comma separator requires adjacent whitespace so "S12b,c" panel lists are not split
GROUP = re.compile(r'\b(Figs?\.?|Figures?|Tables?)\s+(' + ITEM + '(?:' + SEP + ITEM + ')*)')
SPLIT = re.compile(SEP)
ITEM_RE = re.compile(r'^(S?)(\d+)((?:[a-e](?:,[a-e])*)?)$')

def parse_group(g):
    """Return list of (is_supp, n, panels, raw) or None if unparseable."""
    toks = [t.strip() for t in SPLIT.split(g)]
    if not toks or any(not t for t in toks):
        return None
    out = []
    for t in toks:
        m = ITEM_RE.match(t)
        if not m:
            return None
        out.append((bool(m.group(1)), int(m.group(2)), m.group(3), t))
    return out

def group_seps(g):
    return SPLIT.findall(g)

# ---------- pass 1: citation order in main text ----------
draft = ''.join(open(p).read() for p in PARTS)
maintext = draft.split('# Declarations')[0]

first = {'F': {}, 'T': {}}   # n -> (char_pos, within_group_index, global_group_counter)
gc = 0
for m in GROUP.finditer(maintext):
    kind = 'F' if m.group(1).lower().startswith(('fig',)) else 'T'
    items = parse_group(m.group(2))
    if items is None:
        print('WARN unparseable group:', m.group(0)[:60]); continue
    # expand ranges for order purposes
    seq = []
    seps = group_seps(m.group(2))
    for i, it in enumerate(items):
        seq.append(it)
        if i < len(seps) and re.match(r'\s*[\u2013\u2014-]\s*$', seps[i]):
            # range: expand endpoints
            a, b = it[1], items[i+1][1]
            seq = seq[:-1] + [(it[0], n, '', '') for n in range(a, b+1)]
            # skip next item (endpoint already included)
    # NOTE: range expansion above replaces handling; simpler robust re-do below
    gc += 1
    for gi, (is_s, n, panels, raw) in enumerate(seq):
        if is_s and n not in first[kind]:
            first[kind][n] = (m.start(), gi, gc)

# The range-expansion inline above is fragile; recompute cleanly with a simpler pass:
first = {'F': {}, 'T': {}}
gc = 0
for m in GROUP.finditer(maintext):
    kind = 'F' if m.group(1).lower().startswith('fig') else 'T'
    g = m.group(2)
    toks = [t.strip() for t in SPLIT.split(g)]
    seps = group_seps(g)
    exp = []
    i = 0
    ok = True
    while i < len(toks):
        mm = ITEM_RE.match(toks[i])
        if not mm: ok = False; break
        is_s, n, panels = bool(mm.group(1)), int(mm.group(2)), mm.group(3)
        if i < len(toks)-1 and i < len(seps) and re.match(r'^\s*[\u2013\u2014-]\s*$', seps[i]):
            mm2 = ITEM_RE.match(toks[i+1])
            if not mm2: ok = False; break
            for nn in range(n, int(mm2.group(2))+1):
                exp.append((is_s, nn))
            i += 2
        else:
            exp.append((is_s, n)); i += 1
    if not ok:
        print('WARN unparseable group:', m.group(0)[:60]); continue
    gc += 1
    for gi, (is_s, n) in enumerate(exp):
        if is_s and n not in first[kind]:
            first[kind][n] = (m.start(), gi, gc)

n_fig = 13
n_tab = 19
assert set(first['F']) == set(range(1, n_fig+1)), ('missing figs', set(range(1, n_fig+1)) - set(first['F']))
assert set(first['T']) == set(range(1, n_tab+1)), ('missing tables', set(range(1, n_tab+1)) - set(first['T']))

fig_order = sorted(first['F'], key=lambda n: first['F'][n])
tab_order = sorted(first['T'], key=lambda n: first['T'][n])
fig_map = {old: i+1 for i, old in enumerate(fig_order)}
tab_map = {old: i+1 for i, old in enumerate(tab_order)}
print('figure map old->new:', fig_map)
print('table  map old->new:', tab_map)

# ---------- pass 2: rewrite ----------
def remap_text(text):
    def repl(m):
        kindword, g = m.group(1), m.group(2)
        kind = 'F' if kindword.lower().startswith('fig') else 'T'
        fmap = fig_map if kind == 'F' else tab_map
        nset = n_fig if kind == 'F' else n_tab
        toks = [t.strip() for t in SPLIT.split(g)]
        seps = group_seps(g)
        items = []
        for t in toks:
            mm = ITEM_RE.match(t)
            if not mm: return m.group(0)  # leave untouched
            items.append((bool(mm.group(1)), int(mm.group(2)), mm.group(3)))
        has_range = any(re.match(r'^\s*[\u2013\u2014-]\s*$', s) for s in seps)
        all_s = all(it[0] for it in items)
        if has_range:
            # only full-set ranges are expected; keep as range (invariant under permutation)
            a, b = items[0][1], items[-1][1]
            assert all_s and a == 1 and b == nset, f'partial range needs manual handling: {m.group(0)}'
            return m.group(0)
        if not all_s:
            # mixed group (main + supp): remap S-items in place, keep order
            out = []
            for is_s, n, panels in items:
                out.append(('S' + str(fmap[n]) + panels) if is_s else (str(n) + panels))
            return kindword + ' ' + ', '.join(out)
        # pure supp group: remap and sort ascending by new number
        remapped = sorted(((fmap[n], panels) for _, n, panels in items))
        return kindword + ' ' + ', '.join('S' + str(n) + p for n, p in remapped)
    return GROUP.sub(repl, text)

for path in PARTS + ['/workspace/validate_v6.py', '/workspace/build_supplementary_figures_docx_v5.py']:
    src = open(path).read()
    new = remap_text(src)
    if new != src:
        open(path, 'w').write(new)
        print('remapped:', path)

json.dump({'fig_map': fig_map, 'tab_map': tab_map}, open('/workspace/supp_renumber_map.json', 'w'), indent=1)
print('map saved to /workspace/supp_renumber_map.json')

# ---------- pass 3: verify monotonic on remapped draft ----------
draft2 = ''.join(open(p).read() for p in PARTS)
main2 = draft2.split('# Declarations')[0]
seen = {'F': [], 'T': []}
for m in GROUP.finditer(main2):
    kind = 'F' if m.group(1).lower().startswith('fig') else 'T'
    for t in SPLIT.split(m.group(2)):
        mm = ITEM_RE.match(t.strip())
        if mm and mm.group(1):
            seen[kind].append(int(mm.group(2)))
for kind, nn in (('F', n_fig), ('T', n_tab)):
    fo = []
    for n in seen[kind]:
        if n not in fo: fo.append(n)
    print(f'{"figs" if kind=="F" else "tables"} first-appearance after remap:', fo,
          '| monotonic:', fo == sorted(fo), '| complete:', sorted(fo) == list(range(1, nn+1)))
