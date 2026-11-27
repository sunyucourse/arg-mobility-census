#!/usr/bin/env python3
"""Build supplementary_figures_H1b_v6.docx: one Word document with Figures S1-S13.
v6: all 13 figures renumbered to strictly increasing first-citation order in the main text
(old -> new: S3->S1, S1->S2, S9->S3, S10->S4, S2->S5, S4->S6, S5->S7, S6->S8, S7->S9,
S12->S10, S11->S11, S13->S12, S8->S13); FIGS list sorted by new number so the document
physically runs S1..S13. Content, images, and legends unchanged apart from the numbers."""
import re
from docx import Document
from docx.shared import Pt, Inches, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_BREAK

OUT = '/workspace/supplementary_figures_H1b_v6.docx'
TNR = 'Times New Roman'

FIGS = [
    ('Fig. S2 | Partitioning survives removal of any top-10 family.',
     'Occupancy folds after removing each of the ten most abundant families (pair caliber; bars: 95% '
     'family-block bootstrap intervals), for host-associated (blue circles) and environmental (green triangles) '
     'genera. Dashed lines: full-panel registered folds (host-associated 2.05; environmental 0.64). Percentages: '
     'family share of all occupancy pairs.',
     '/workspace/sfig1_lofo.png'),
    ('Fig. S5 | Directions are stable under the effort-only reference null.',
     'Table0 occupancy folds (pair caliber, 95% CI) under the registered size-stratified null (blue circles) and '
     'the effort-only reference null (gray squares), for the six tier-by-category cells.',
     '/workspace/sfig2_effort_null.png'),
    ('Fig. S1 | Homologous hits sit far above the similarity threshold.',
     'Percent identity and query coverage of the 214,715 hits (median [interquartile range]), overall and by '
     'ecological category of the carrying genus. Dashed red line: the 80% retention threshold applied to both measures.',
     '/workspace/sfig3_hit_similarity.png'),
    ('Fig. S6 | Gram-positive host-side advantage holds across windows, indicators, and logical bounds.',
     'Median per-family host-minus-environment difference in mobile-context fraction (site caliber; bars: 95% '
     'family-block bootstrap intervals) across three windows (+/-5, 10, 20 kb), two indicators (with and without '
     'IntegronFinder2), and three logical bounds (undetermined hits excluded, counted negative, or counted positive). '
     'Bold row: the registered main configuration (+/-10 kb, MGE+IF2, undetermined excluded).',
     '/workspace/sfig4_s2_sensitivity.png'),
    ('Fig. S7 | Observed Gram-positive shift exceeds the label-permutation null.',
     'Observed median per-family delta_f (diamonds) against the 95% interval of the label-permutation null '
     '(gray bands; 9,999 permutations, seed 20261116), for both detectors sets, lineages, and calibers. '
     'Add-one permutation p values annotated at right.',
     '/workspace/sfig5_s2_permutation.png'),
    ('Fig. S8 | Hit windows sit above the random-CDS mobile-context background.',
     'Per-genome hit-window positivity versus random non-hit CDS window positivity (100 draws per genome, '
     'seed 20261117) for the 152 genomes with evaluable hits; diagonal: equality. Descriptive calibration only, '
     'not a headline criterion.',
     '/workspace/sfig6_s2_calibration.png'),
    ('Fig. S9 | Worked genomic contexts of ANT(3\'\') and BlaB homologs.',
     'Four worked contexts from the 200-genome concordance set: an ANT(3\'\') homolog inside a complete integron '
     '(*Paralysiella testudinis* 26B), an ANT(3\'\') gene cassette between attC sites in a CALIN element (JBFNXJ01 sp.), '
     'and two detector-negative contexts (*Acinetobacter* sp.; *Elizabethkingia* sp.). Gray arrows: predicted CDS; red: '
     'the hit; green: IntegronFinder2 calls (span, attC ticks, *intI* arrow); dashed lines: +/-10 kb from hit start.',
     '/workspace/fig_case_contexts_v2.png'),
    ('Fig. S13 | Host-genus breadth does not explain family mobile-context rate (exploratory).',
     'Family mobile-context rate (+/-10 kb, evaluable hits) versus the number of host-associated genera the family '
     'occupies, by lineage. Spearman rank correlation and p annotated per panel. Exploratory analysis.',
     '/workspace/sfig7_a2_breadth.png'),
    ('Fig. S3 | Mobile-context base rates by lineage and by descriptive ecological stratum.',
     'Fraction of evaluable hits within +/-10 kb of a detected mobile element (ISEScan + MobileElementFinder + '
     'IntegronFinder2; the registered indicator), by family lineage (blue) and by ecological category of the '
     'carrying genus (gray; descriptive strata outside the registered lineage contrast). Parentheses: '
     'positive/evaluable hits.',
     '/workspace/sfig9_base_rates_lineage.png'),
    ('Fig. S4 | Ecological partitioning by family lineage.',
     'Union-tier occupancy folds (pair caliber; bars: 95% family-block bootstrap intervals) for host-associated, '
     'environmental, and mixed genera, computed separately for Gram-negative, Gram-positive, and cross-lineage '
     'families. Directions are consistent across lineage layers: host-associated enrichment and environmental '
     'depletion in all three. All values are registered in Table S5.',
     '/workspace/sfig10_lineage_folds.png'),
    ('Fig. S11 | Plasmid/chromosome stratification within finished genomes.',
     '(a) Plasmid share of ARG hits in host-associated versus environmental genera, per lineage. (b) Structured-element '
     'proximity rate by contig role; plasmid-borne homologs are saturated in both lineages, leaving no contrast to measure. '
     '(c) Per-family host-minus-environment difference in mobile-context fraction (median, 95% family-block bootstrap '
     'interval) recomputed on chromosome-only and plasmid-only arms: the Gram-positive coupling is chromosomal. '
     '(d) Host-associated occupancy fold (union tier) recomputed on each arm under the frozen full-frame stratified null; '
     'finished-genome subsets are compositionally skewed toward clinical genera, so frame-matched nulls are reported in '
     'Table S14 block 5.',
     '/workspace/sfig9_plasmid_stratification.png'),
    ('Fig. S10 | Finished-genome degradation test.',
     '(a) Fraction of hit windows (+/-10 kb) carrying each detector call, by lineage and ecological category, on '
     'finished genomes: Gram-negative host-side windows are detector-rich; the lineage contrast reflects the high '
     'Gram-negative environmental baseline. (b) Share of structured-element-negative hit sites retaining sub-threshold '
     'mobile signal (relaxed mobileOG hit in window; 95% beta intervals). (c) Best relaxed-mobileOG percent identity '
     'among those sites, by lineage and ecological category (box: median and quartiles; whiskers: 5th-95th percentile; '
     'annotations: medians). The median per-family coupling verdicts on the full set versus finished genomes are shown '
     'in main Fig. 4b.',
     '/workspace/sfig12_finished_degradation_v4.png'),
    ('Fig. S12 | Phylum-resolved coupling and within-phylum occupancy sorting.',
     '(a) Median per-family host-minus-environment difference in mobile-context fraction (delta_f; site caliber, '
     '+/-10 kb, registered indicator) recomputed within major phyla and classes; bars: 95% family-block bootstrap '
     'intervals (9,999 resamples, seed 20261115); label-permutation p values (9,999 permutations, seed 20261116) '
     'annotated at right. (b) Within-phylum occupancy folds (union tier, pair caliber; exploratory): observed '
     'family-by-genus occupancy pairs divided by the expectation of the size-stratified null restricted to the '
     'phylum\'s own genera (null seed 23211; bootstrap 2,000 resamples, seed 20261113), for host-associated '
     '(filled circles) and environmental (open squares) genera.',
     '/workspace/sfig11_phylum_coupling.png'),
]

FIGS.sort(key=lambda t: int(re.match(r'Fig\. S(\d+)', t[0]).group(1)))

doc = Document()
sec = doc.sections[0]
sec.page_width, sec.page_height = Inches(8.5), Inches(11)
for m in ('top_margin', 'bottom_margin', 'left_margin', 'right_margin'):
    setattr(sec, m, Inches(1))
st = doc.styles['Normal']
st.font.name = TNR
st.font.size = Pt(11)

def para(text, size=11, bold=False, italic=False, space_after=8, keep_with_next=False):
    p = doc.add_paragraph()
    pf = p.paragraph_format
    pf.space_after = Pt(space_after)
    if keep_with_next: pf.keep_with_next = True
    for i, chunk in enumerate(re.split(r'\*\*', text)):
        if not chunk: continue
        for j, sub in enumerate(re.split(r'\*', chunk)):
            if not sub: continue
            r = p.add_run(sub)
            r.font.name = TNR; r.font.size = Pt(size)
            r.bold = bold or (i % 2 == 1)
            r.italic = italic or (j % 2 == 1)
            r.font.color.rgb = RGBColor(0, 0, 0)
    return p

para('Supplementary Figures', size=16, bold=True, space_after=4)
para('Mobile-element context of antibiotic resistance genes is enriched in host-associated '
     'bacteria only in Gram-positive lineages', size=11, italic=True, space_after=16)

for i, (title, legend, path) in enumerate(FIGS):
    if i > 0:
        doc.add_paragraph().add_run().add_break(WD_BREAK.PAGE)
    para(title, size=12, bold=True, keep_with_next=True)
    ip = doc.add_paragraph()
    ip.alignment = WD_ALIGN_PARAGRAPH.CENTER
    ip.paragraph_format.keep_with_next = True
    ip.add_run().add_picture(path, width=Inches(6.3))
    para(legend, size=10, space_after=10)

doc.save(OUT)
print('saved', OUT)

import os
from docx import Document as D
chk = D(OUT)
assert len(chk.inline_shapes) == 13, len(chk.inline_shapes)
sorder = [int(re.match(r'^Fig\. S(\d+) \|', p.text).group(1)) for p in chk.paragraphs
          if re.match(r'^Fig\. S\d+ \|', p.text)]
assert sorder == list(range(1, 14)), sorder
txt = '\n'.join(p.text for p in chk.paragraphs)
for t in ['Fig. S2', 'Fig. S3', 'Fig. S12', 'CALIN', 'Spearman', 'plasmid', 'within-phylum',
          'positive/evaluable hits', 'main Fig. 4b',
          'enriched in host-associated bacteria only in Gram-positive lineages']:
    assert t in txt, t
italics = [r.text for p in chk.paragraphs for r in p.runs if r.italic]
assert any('Paralysiella testudinis' in t for t in italics), 'no italic Paralysiella testudinis'
assert any('Acinetobacter' in t for t in italics), 'no italic Acinetobacter'
assert any('Elizabethkingia' in t for t in italics), 'no italic Elizabethkingia'
assert any(t.strip() == 'intI' for t in italics), 'no italic intI'
print(f'OK: {os.path.getsize(OUT):,} bytes, {len(chk.inline_shapes)} figures, {len(italics)} italic runs')
