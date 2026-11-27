#!/usr/bin/env python3
"""Build manuscript docx v6: ordered block rendering; References before Figure legends;
figures embedded above their legends; TNR 12pt; continuous line numbers; footer PAGE field.
v6: new host-associated title; abstract/methods/results edits; union-tier Fig. 3 with
host+env covariate cells; reflowed Figs. 4/5 (max 2 panels per row); *italic* run markup."""
import re
from docx import Document
from docx.shared import Pt, Inches, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_BREAK
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

SRC = '/workspace/drafts/manuscript_numbered_v6.md'
OUT = '/workspace/manuscript_H1b_ARG_mobility_v6.docx'
FIGS = {1: '/mnt/results/fig1_design.png',
        2: '/workspace/fig2_census_v6.png',
        3: '/workspace/fig3_partitioning_v6.png',
        4: '/workspace/fig4_lineage_split_v6.png',
        5: '/workspace/fig5_element_economy_v6.png'}
TNR = 'Times New Roman'

# ---------- parse into ordered blocks ----------
blocks = []  # (level, title, [lines])
cur = None
with open(SRC) as f:
    for ln in f.read().split('\n'):
        m = re.match(r'^(#{1,2})\s+(.*)', ln)
        if m:
            if cur: blocks.append(cur)
            cur = (len(m.group(1)), m.group(2).strip(), [])
        elif cur is not None:
            cur[2].append(ln)
if cur: blocks.append(cur)

def paras_from(lines, split_each=False):
    if split_each:
        return [ln.strip() for ln in lines if ln.strip()]
    out, buf = [], []
    for ln in lines:
        if ln.strip() == '':
            if buf: out.append(' '.join(buf)); buf = []
        else:
            buf.append(ln.strip())
    if buf: out.append(' '.join(buf))
    return [p for p in out if p]

# ---------- docx ----------
doc = Document()
sec = doc.sections[0]
sec.page_width, sec.page_height = Inches(8.5), Inches(11)
for m in ('top_margin', 'bottom_margin', 'left_margin', 'right_margin'):
    setattr(sec, m, Inches(1))

st = doc.styles['Normal']
st.font.name = TNR
st.font.size = Pt(12)
st.font.color.rgb = RGBColor(0, 0, 0)
st.element.rPr.rFonts.set(qn('w:eastAsia'), TNR)

sectPr = sec._sectPr
ln = OxmlElement('w:lnNumType')
ln.set(qn('w:countBy'), '1'); ln.set(qn('w:start'), '0')
ln.set(qn('w:distance'), '240'); ln.set(qn('w:restart'), 'continuous')
cols = sectPr.find(qn('w:cols'))
cols.addprevious(ln) if cols is not None else sectPr.append(ln)

footer = sec.footer
footer.is_linked_to_previous = False
fp = footer.paragraphs[0]
fp.alignment = WD_ALIGN_PARAGRAPH.CENTER
def _fld(run_par):
    r1 = run_par.add_run(); f1 = OxmlElement('w:fldChar'); f1.set(qn('w:fldCharType'), 'begin'); r1._element.append(f1)
    r2 = run_par.add_run(); it = OxmlElement('w:instrText'); it.set(qn('xml:space'), 'preserve'); it.text = ' PAGE '; r2._element.append(it)
    r3 = run_par.add_run(); f2 = OxmlElement('w:fldChar'); f2.set(qn('w:fldCharType'), 'end'); r3._element.append(f2)
    for r in (r1, r2, r3):
        r.font.name = TNR; r.font.size = Pt(10)
_fld(fp)

def para(text, size=12, bold=False, italic=False, align=None, space_after=6, space_before=0,
         hanging=False, keep_with_next=False):
    p = doc.add_paragraph()
    pf = p.paragraph_format
    pf.space_after = Pt(space_after); pf.space_before = Pt(space_before)
    pf.line_spacing = 1.5
    if align is not None: p.alignment = align
    if hanging:
        pf.left_indent = Inches(0.35); pf.first_line_indent = Inches(-0.35)
    if keep_with_next: pf.keep_with_next = True
    # nested markup: **bold** (outer split), *italic* (inner split within each chunk)
    for i, chunk in enumerate(re.split(r'\*\*', text)):
        if not chunk: continue
        for j, sub in enumerate(re.split(r'\*', chunk)):
            if not sub: continue
            r = p.add_run(sub)
            r.font.name = TNR; r.font.size = Pt(size)
            r.font.color.rgb = RGBColor(0, 0, 0)
            r.bold = bold or (i % 2 == 1)
            r.italic = italic or (j % 2 == 1)
    return p

def heading(text, level):
    sizes = {1: 14, 2: 12}
    return para(text, size=sizes.get(level, 12), bold=True,
                space_before=14 if level == 1 else 10, space_after=6, keep_with_next=True)

# ---------- title page ----------
para('Mobile-element context of antibiotic resistance genes is enriched in host-associated '
     'bacteria only in Gram-positive lineages', size=16, bold=True, space_after=14)
para('Xi Fu\u00b9, Yu Sun\u00b2,\u002a', size=12, space_after=4)
para('\u00b9 Guangdong-Hong Kong-Macao Joint Laboratory for Contaminants Exposure and Health, '
     'School of Public Health, Guangdong Pharmaceutical University, Guangzhou 510006, China.',
     size=11, italic=True, space_after=2)
para('\u00b2 State Key Laboratory of Swine and Poultry Breeding Industry, Guangdong Provincial Key '
     'Laboratory for the Development Biology and Environmental Adaptation of Agricultural Organisms, '
     'South China Agricultural University, Guangzhou 510642, China.', size=11, italic=True, space_after=4)
para('\u002a Correspondence: sunyu@scau.edu.cn (Yu Sun).', size=11, italic=True, space_after=4)
para('Manuscript draft v6 (2026-11-27). Compiled from registered analyses S1\u2013S3, the finished-genome '
     'stratification (U1/U2), and the phylum-resolution, decomposition, and defense-system layers; '
     'all quantities trace to registered result tables.', size=10, italic=True, space_after=16)

# ---------- render blocks in order, References moved before Figure legends ----------
order = list(range(len(blocks)))
idx = {b[1]: i for i, b in enumerate(blocks)}
if 'References' in idx and 'Figure legends' in idx:
    ri, fi = idx['References'], idx['Figure legends']
    order.remove(ri)
    order.insert(order.index(fi), ri)

skip_titles = {'Title'}  # custom title page already written
for bi in order:
    lvl, title, lines = blocks[bi]
    if title in skip_titles:
        continue
    if title == 'Figure legends':
        pb = doc.add_paragraph(); pb.add_run().add_break(WD_BREAK.PAGE)
        heading('Figure legends', 1)
        for p in paras_from(lines):
            m = re.match(r'\*\*Fig\.\s*(\d)', p)
            # figure above its legend (image first, legend below)
            if m and int(m.group(1)) in FIGS:
                ip = doc.add_paragraph()
                ip.alignment = WD_ALIGN_PARAGRAPH.CENTER
                ip.paragraph_format.space_after = Pt(6)
                ip.paragraph_format.keep_with_next = True
                ip.add_run().add_picture(FIGS[int(m.group(1))], width=Inches(6.3))
            para(p, size=11, space_after=10)
        continue
    if title == 'References':
        heading('References', 1)
        for p in paras_from(lines, split_each=True):
            para(p, size=11, hanging=True, space_after=4)
        continue
    if title == 'Abstract':
        heading('Abstract', 1)
        for p in paras_from(lines):
            if p.startswith('**Keywords:**'):
                para(p, size=11, italic=True, space_before=6)
            else:
                para(p, size=12, space_after=8)
        continue
    heading(title, lvl)
    for p in paras_from(lines):
        para(p)

doc.save(OUT)
print('saved', OUT)

import os
chk = Document(OUT)
txt = '\n'.join(p.text for p in chk.paragraphs)
assert os.path.getsize(OUT) > 5000
n_fig = len(chk.inline_shapes)
assert n_fig == 5, f'expected 5 figures, got {n_fig}'
for token in ['46.43%', '2.05-fold', '0.64-fold', '+0.220', 'Genome collection and quality control',
              'Nearly half', 'covariate model fails', 'TO BE FINALIZED', 'Xi Fu', '42530702',
              'Frost LS', 'Dwass M', 'Fig. 5 |', '0.15\u20130.58', '0.86\u20132.05',
              'post-registered complement',
              'enriched in host-associated bacteria only in Gram-positive lineages']:
    assert token in txt, f'missing {token}'
# italic runs present for species/gene names
italics = [r.text for p in chk.paragraphs for r in p.runs if r.italic]
assert any('Paralysiella testudinis' in t for t in italics), 'no italic Paralysiella testudinis run'
assert any(t.strip() == 'intI' for t in italics), 'no italic intI run'
# references as separate paragraphs
ref_heads = [p.text[:3] for p in chk.paragraphs if re.match(r'^\d{1,2}\. ', p.text)]
assert len(ref_heads) >= 49, f'only {len(ref_heads)} reference paragraphs'
print(f'OK: {os.path.getsize(OUT):,} bytes, {len(chk.paragraphs)} paragraphs, {n_fig} figures, {len(ref_heads)} refs, {len(italics)} italic runs')
