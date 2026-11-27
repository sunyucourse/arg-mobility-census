#!/usr/bin/env python
"""Case-family genomic-context diagrams (rule 2 raw-data check + manuscript Fig 2d / supp).
Extracts +/-12 kb windows around selected hit sites, calls CDS with prodigal,
overlays ISEScan/MEF/IF2 element calls where available (concordance-200 genome),
and draws arrow-map panels."""
import gzip, os, re, subprocess, sys
import pandas as pd
import numpy as np

CONTIG_STORE = '/workspace/s2_full/contig_store'
PRODIGAL = '/workspace/envs/if2/bin/prodigal'
CALLS = '/workspace/s2_c200/wg_calls/calls'
WORK = '/workspace/case_windows'
os.makedirs(WORK, exist_ok=True)

def read_contig(contig):
    """Contig store holds fetched fragments: header 'ACC:gstart-gend ...' (1-based).
    Returns (sequence, fragment_genomic_start_1based)."""
    p = os.path.join(CONTIG_STORE, contig + '.fna.gz')
    if not os.path.exists(p):
        p = os.path.join(CONTIG_STORE, contig.replace('NZ_', '') + '.fna.gz')
    with gzip.open(p, 'rt') as fh:
        lines = fh.read().splitlines()
    hdr = lines[0]
    m = re.match(r'>\S*?:(\d+)-(\d+)', hdr)
    frag_start = int(m.group(1)) if m else 1
    seq = ''.join(l for l in lines if not l.startswith('>'))
    return seq, frag_start

def extract_window(contig, start, end, flank=12000):
    """start/end are 1-based genomic coords of the hit. Window in genomic coords,
    clipped to the available fragment."""
    seq, frag_start = read_contig(contig)
    frag_end = frag_start + len(seq) - 1
    lo = max(frag_start, start - flank)
    hi = min(frag_end, end + flank)
    local = seq[lo - frag_start: hi - frag_start + 1]
    return local, lo, hi

def run_prodigal(name, seq):
    fa = os.path.join(WORK, name + '.fna')
    with open(fa, 'w') as fh:
        fh.write(f'>{name}\n{seq}\n')
    gff = os.path.join(WORK, name + '.gff')
    subprocess.run([PRODIGAL, '-i', fa, '-o', gff, '-f', 'gff', '-p', 'meta'],
                   check=True, capture_output=True)
    cds = []
    for line in open(gff):
        if line.startswith('#') or line.strip() == '':
            continue
        f = line.rstrip('\n').split('\t')
        if len(f) >= 9 and f[2] == 'CDS':
            cds.append(dict(start=int(f[3]), end=int(f[4]), strand=f[6]))
    return pd.DataFrame(cds)

def isescan_calls(acc, contig):
    p = os.path.join(CALLS, f'{acc}__wg_isescan', f'{acc}.fna.tsv')
    if not os.path.exists(p):
        return pd.DataFrame()
    df = pd.read_csv(p, sep='\t')
    return df[df.seqID == contig]

def mef_calls(acc, contig):
    p = os.path.join(CALLS, f'{acc}__wg_mef', 'out.csv')
    if not os.path.exists(p):
        return pd.DataFrame()
    rows = [l for l in open(p) if not l.startswith('#')]
    if not rows:
        return pd.DataFrame()
    from io import StringIO
    df = pd.read_csv(StringIO(''.join(rows)))
    return df[df.contig == contig] if 'contig' in df.columns else pd.DataFrame()

def if2_calls(acc, contig):
    p = os.path.join(CALLS, f'{acc}__wg_if2', f'{acc}.integrons')
    if not os.path.exists(p):
        return pd.DataFrame()
    rows = [l for l in open(p) if not l.startswith('#')]
    if not rows:
        return pd.DataFrame()
    from io import StringIO
    df = pd.read_csv(StringIO(''.join(rows)), sep='\t')
    return df[df.ID_replicon == contig]

if __name__ == '__main__':
    # five case sites: (label, genome, acc_for_calls, contig, hstart, hend, mob)
    sites = [
        ("ANT(3'') positive", 'RS_GCF_016894345.1', 'GCF_016894345.1', 'NZ_CP069798.1', 1462026, 1462817, 1),
        ("ANT(3'') negative", 'RS_GCF_000369045.1', None, 'NZ_KB849797.1', 517589, 518377, 0),
        ('CTX-M positive', 'RS_GCF_902498915.1', None, 'NZ_CABVLQ010000002.1', 32549, 33424, 1),
        ('CTX-M negative', 'RS_GCF_040932435.1', None, 'NZ_JBFQGA010000004.1', 372346, 373221, 0),
        ('BlaB negative', 'RS_GCF_045762675.1', None, 'NZ_JBJDLK010000002.1', 583304, 584053, 0),
    ]
    summary = []
    for label, gid, acc, contig, hs, he, mob in sites:
        seq, lo, hi = extract_window(contig, hs, he)
        name = f'case_{gid.replace(".", "_")}'
        cds = run_prodigal(name, seq)
        cds['gstart'] = cds.start + lo - 1
        cds['gend'] = cds.end + lo - 1
        rec = dict(label=label, genome=gid, contig=contig, hit=[hs, he], mob=mob,
                   win=[lo, hi], n_cds=len(cds))
        els = []
        if acc:
            iss = isescan_calls(acc, contig)
            for _, r in iss.iterrows():
                if r.isEnd >= lo and r.isBegin <= hi:
                    els.append(('IS:' + str(r['family']), int(r.isBegin), int(r.isEnd)))
            mf = mef_calls(acc, contig)
            for _, r in mf.iterrows():
                if r['end'] >= lo and r['start'] <= hi:
                    els.append(('MEF:' + str(r.get('name', '')), int(r['start']), int(r['end'])))
            if2 = if2_calls(acc, contig)
            if len(if2):
                b, e = int(if2.pos_beg.min()), int(if2.pos_end.max())
                els.append(('integron(IF2)', b, e))
        rec['elements'] = els
        summary.append(rec)
        print(label, gid, contig, 'window', lo, hi, 'CDS', len(cds), 'elements', els)
    import json
    json.dump(summary, open(os.path.join(WORK, 'case_summary.json'), 'w'), indent=1)
