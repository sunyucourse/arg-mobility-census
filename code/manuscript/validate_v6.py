#!/usr/bin/env python3
"""Full validation of manuscript_H1b_ARG_mobility_v6.docx + supplementary_figures_H1b_v6.docx."""
import re, os, zipfile, hashlib
from docx import Document

OUT = '/workspace/manuscript_H1b_ARG_mobility_v6.docx'
NUM = '/workspace/drafts/manuscript_numbered_v6.md'
chk = Document(OUT)
txt = '\n'.join(p.text for p in chk.paragraphs)

# 1. headline tokens (unchanged registered results)
v3_tokens = ['46.43%', '75,334', '162,245', '2.05', '1.57–2.56', '0.64', '0.40–0.78', '1.73', '1.45–2.24',
             '+0.220', '+0.050 to +0.593', '5.1 x 10-4', '0.982', '+0.473', '+0.224 to +0.596', '2 x 10-4',
             '89.5%', '93.7%', '78.2', '72.4', '34.9%', '12.6%', '13.6%', '5.0%', '2.0%', '0.06%',
             '29.3%', '14.9%', '98.6%', '+0.243', '184', '199,820', '16,719', '214,715', '40,363',
             '76,529', '5,881', '32.7%', '1.2%', '2,970', '63,177', '9,703']
v4_tokens = ['52.1%', '16.7%', '56.0%', '50.1%',
             '+0.471', '0.0017', '+0.205', '0.0024', '+0.346', '0.0003', '+0.321', '0.0049',
             '0.985', '0.990', '0.66',
             '4.90-fold', '4.40–5.39', '1.76-fold', '1.56–1.95',
             '1.01-fold', '0.98–1.04', '2.7%', '57.6%',
             '32.1%', '31.1%', '16.1%', '8.0%', '3.5%', '0.95%',
             '43.7%', '30.4%', '42.7%', '35.2%', '17.1%', '21.5%',
             '13.0% integron-only', '21.4% called by all three',
             '39.9%', '14.0%', '70.6%',
             '79.3%', '10.0%', '68.4%', '56.8%',
             '1.03 systems/Mb', '2.39', '1.61', '3.04',
             'rate ratio 1.26, 95% CI 1.15–1.37', 'rho = 0.29', 'p = 0.006',
             '2,889', '97.3%', 'DefenseFinder 3.0.0', 'MacSyFinder 2.1.4',
             'defense-finder-models 3.1.0', 'CasFinder 3.1.0']
v5_carry = ['P = 10-4', 'indicating potential mobility', 'from NCBI RefSeq',
            'ISEScan, MobileElementFinder, IntegronFinder2',
            'KPC and NDM beta-lactamases at 100%', 'BlaB at 0%',
            'among Gram-positive families, 52.1% of homologs in host-associated genera',
            'Figures S1–S13', 'Fig. S12', 'Fig. S10', 'Fig. S3', 'Fig. S4',
            'Tables S5, S6', 'Table S7', 'Table S3', 'Table S10', 'Table S11', 'Table S12', 'Table S8',
            'Fig. S13']
# v6 tokens (points 1-15)
v6_tokens = ['Mobile-element context of antibiotic resistance genes is enriched in host-associated bacteria only in Gram-positive lineages',
             'Manuscript draft v6 (2026-11-27)',
             'Hundreds of antibiotic resistance gene (ARG) families move between bacteria',
             '0.15–0.58', '0.86–2.05', 'post-registered complement',
             'host-associated-genus', 'Fig. 3b', 'Fig. 3c', 'in the union tier',
             'primary-tier values are registered in Table S5',
             'Element carriers of the Gram-positive coupling and the defense-poor environmental baseline',
             'not explained by sampling depth, genome size, GC content, gene length, resistance mechanism',
             'both Gram-positive phyla (Bacillota and Actinomycetota)',
             'tier-by-category combinations',
             'Xi Fu', 'Yu Sun', 'sunyu@scau.edu.cn',
             'Guangdong Pharmaceutical University', 'South China Agricultural University',
             'Use of generative AI', 'Authors\' contributions', '42530702',
             'archived on Zenodo',
             's41522-023-00459-4', 's2666-5247(24)00020-x']
all_tokens = v3_tokens + v4_tokens + v5_carry + v6_tokens
missing = [t for t in all_tokens if t not in txt]
print(f'tokens: {len(all_tokens)-len(missing)}/{len(all_tokens)} present')
if missing: print('MISSING:', missing)
assert not missing

# deleted sentences / superseded strings must be gone
for gone in ['54.04', '42.72', 'The answer is not academic', '36% below expectation',
             'The two-caliber verdict rule qualifies the primary tier honestly',
             'accompany 5.0% of Gram-negative environmental homologs versus 0.06%',
             'for this panel as a whole', 'in any of the eight pre-registered cells',
             'Sensitivity analysis in 2,970 finished genomes',
             'indicating a high environmental mobile-element baseline',
             'conjugative economy rather than integron carriage',
             'not reproduced by sampling depth',
             'for environmental cells', 'Gram-negative mixed cells', 'fails this test decisively',
             'Gram-negative families sort strongly toward host-associated genera',
             'Coupling shows the mirror image',
             'Mobility-documented ARG families are a host-side phenomenon',
             'Host-side enrichment of mobile-element context in antibiotic resistance genes',
             'Manuscript draft v5',
             'not affected by sampling depth',
             '1.21-fold', '1.08–1.34', '0.57- to 0.83-fold', 'p = 0.25',
             'rate ratio 0.75', '0.71–0.79', '0.25 per Mb', '+0.613', '26.1%']:
    assert gone not in txt, f'should be deleted: {gone}'
print('deleted-sentence checks OK')

# 2. references: 54, defense set, monotonic numbering by first appearance
refs = [p.text for p in chk.paragraphs if re.match(r'^\d{1,2}\. ', p.text)]
assert len(refs) == 54, len(refs)
assert any('DefenseFinder' in r for r in refs) and any('MacSyFinder' in r for r in refs) and \
       any('antiviral arsenal' in r.lower() for r in refs)
md = open(NUM).read()
body = md.split('## References')[0]
seen = []
for m in re.finditer(r'\[(\d+(?:\s*[,\u2013\u2014-]\s*\d+)*)\]', body):
    for tok in re.split(r',\s*', m.group(1)):
        rm = re.match(r'^(\d+)\s*[\u2013\u2014-]\s*(\d+)$', tok)
        nums = range(int(rm.group(1)), int(rm.group(2)) + 1) if rm else [int(tok)]
        for n in nums:
            if n not in seen: seen.append(n)
assert seen == sorted(seen) == list(range(1, 55)), f'ref order broken: {seen}'
print('references OK: 54, monotonic by first appearance (ranges expanded)')

# 3. main figures cited in monotonic order (Fig. 1..5 first mentions)
first = {}
for n in range(1, 6):
    m = re.search(rf'\(Fig\. {n}[)abcde]', body)
    assert m, f'Fig. {n} never cited'
    first[n] = m.start()
assert [first[n] for n in range(1, 6)] == sorted(first.values()), first
print('main-figure citation order OK:', first)

# 3b. supplementary figures/tables: first appearance strictly increasing S1..S13 / S1..S19
ITEM = r'S?\d+(?:[a-e](?:,[a-e])*)?'
SEP = r'(?:\s*,\s+|\s+,\s*|\s+and\s+|\s*[\u2013\u2014-]\s*)'
GROUP = re.compile(r'\b(Figs?\.?|Figures?|Tables?)\s+(' + ITEM + '(?:' + SEP + ITEM + ')*)')
SPLIT = re.compile(SEP)
for kind, nn in (('fig', 13), ('tab', 19)):
    fo = []
    for m in GROUP.finditer(body):
        if m.group(1).lower().startswith('fig') != (kind == 'fig'):
            continue
        for t in SPLIT.split(m.group(2)):
            mm = re.match(r'^(S?)(\d+)', t.strip())
            if mm and mm.group(1):
                n = int(mm.group(2))
                if n not in fo:
                    fo.append(n)
    assert fo == list(range(1, nn + 1)), f'supp {kind} first-appearance not strictly increasing: {fo}'
print('supplementary citation order OK: figs S1-S13 and tables S1-S19 strictly increasing by first appearance')

# 4. figures: 5 inline, md5 match to the v6 workspace PNGs (+ registered fig1)
assert len(chk.inline_shapes) == 5
z = zipfile.ZipFile(OUT)
docx_md5 = sorted(hashlib.md5(z.read(n)).hexdigest() for n in z.namelist() if n.startswith('word/media/'))
paths = ['/mnt/results/fig1_design.png', '/workspace/fig2_census_v6.png', '/workspace/fig3_partitioning_v6.png',
         '/workspace/fig4_lineage_split_v6.png', '/workspace/fig5_element_economy_v6.png']
reg_md5 = sorted(hashlib.md5(open(f, 'rb').read()).hexdigest() for f in paths)
assert docx_md5 == reg_md5, 'figure md5 mismatch'
print('figure md5 match OK (5 figures)')

# 5. image above legend
paras = chk.paragraphs
def has_drawing(p): return bool(p._p.xpath('.//w:drawing'))
n_img_leg = 0
for i, p in enumerate(paras):
    if re.match(r'^Fig\. \d \|', p.text):
        assert has_drawing(paras[i-1]), f'no image above legend: {p.text[:40]}'
        n_img_leg += 1
assert n_img_leg == 5
print('image-above-legend OK (5 main figures)')

# 6. italic runs for species/gene names
italics = [r.text for p in chk.paragraphs for r in p.runs if r.italic]
assert any('Paralysiella testudinis' in t for t in italics)
assert any(t.strip() == 'intI' for t in italics)
print(f'italic runs OK ({len(italics)} italic runs total)')

# 7. terminology scan
bans = ['origin', 'provenance', 'ancestr', 'deriv', 'arise', 'arose', 'root', 'resource', '来源']
bad = []
for b in bans:
    for m in re.finditer(b, txt, re.I):
        ctx = txt[max(0, m.start()-45):m.end()+45].replace('\n', ' ')
        if 'isolation source' in ctx.lower(): continue
        bad.append((b, ctx))
print('banned-term hits (review):', len(bad))
for b, c in bad[:12]: print('  ', b, '->', c)

# 8. intentional placeholders only
ph = re.findall(r'\[(?:TO BE COMPLETED|TO BE FINALIZED|VERSION)[^\]]*\]', txt)
print('placeholder lines:', len(ph)); assert 'VERSION' not in str(ph)

# 9. supplementary pointers
for t in ['Tables S1–S19', 'Figures S1–S13']:
    assert t in txt, f'missing pointer {t}'
print('supplementary pointers OK')
print('main docx:', f'{os.path.getsize(OUT):,}', 'bytes;', len(paras), 'paragraphs')

# 10. supplementary figures docx v6 (renumbered to first-citation order)
SUP = '/workspace/supplementary_figures_H1b_v6.docx'
schk = Document(SUP)
stxt = '\n'.join(p.text for p in schk.paragraphs)
assert len(schk.inline_shapes) == 13
sparas = schk.paragraphs
n_checked = 0
for i, p in enumerate(sparas):
    if re.match(r'^Fig\. S\d+ \|', p.text):
        j = i + 1
        while j < len(sparas) and not sparas[j].text.strip() and not has_drawing(sparas[j]): j += 1
        assert has_drawing(sparas[j]), f'image not after title: {p.text[:30]}'
        n_checked += 1
assert n_checked == 13
for t in ['Fig. S12 |', 'Fig. S3 | Mobile-context base rates', 'Fig. S4 | Ecological partitioning by family lineage',
          'Fig. S10 | Finished-genome degradation test', 'main Fig. 4b',
          'Mobile-element context of antibiotic resistance genes is enriched in host-associated']:
    assert t in stxt, t
assert 'Host-side enrichment of mobile-element context' not in stxt, 'old title leaked into supp v5'
# titles must run S1..S13 in order
stitle_order = [int(re.match(r'^Fig\. S(\d+) \|', p.text).group(1)) for p in sparas
                if re.match(r'^Fig\. S\d+ \|', p.text)]
assert stitle_order == list(range(1, 14)), stitle_order
# S9 image must be the regenerated v2 PNG
sz = zipfile.ZipFile(SUP)
s9_titles = [i for i, p in enumerate(sparas) if p.text.startswith('Fig. S9 |')]
assert len(s9_titles) == 1
media = sorted(n for n in sz.namelist() if n.startswith('word/media/'))
v2_md5 = hashlib.md5(open('/workspace/fig_case_contexts_v2.png', 'rb').read()).hexdigest()
assert any(hashlib.md5(sz.read(n)).hexdigest() == v2_md5 for n in media), 'S9 v2 PNG not embedded'
sital = [r.text for p in sparas for r in p.runs if r.italic]
assert any('Paralysiella testudinis' in t for t in sital)
assert any('Acinetobacter' in t for t in sital) and any('Elizabethkingia' in t for t in sital)
assert any(t.strip() == 'intI' for t in sital)
print('supplementary figures docx OK: 13 figures in S1-S13 order, image-above-legend, new title, S9 v2 with italics')
print('ALL VALIDATION PASSED')
