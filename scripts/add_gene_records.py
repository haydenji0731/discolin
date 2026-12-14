#!/usr/bin/env python

"""
adds gene records to a GTF that has none (e.g., UCSC GTFs), so it can be used with discolin

each locus of a gene_id gets one gene record spanning all of its records; a locus is a group of
overlapping transcripts with the same gene_id, chromosome and strand
if a gene_id occurs at more than one locus, its loci are enumerated in order of 
first appearance (gene_id.lc1, gene_id.lc2, ...) on the gene record and on every record of that locus,
so gene IDs stay unique (checked; an error is raised otherwise); gene_name is left unchanged
note: tools that strip Ensembl-style version suffixes (everything after the first '.') would merge the loci again
gene_name is copied from the locus' records (falling back to the original gene_id)
gene_biotype is set, per locus, by the first rule that applies:
    1. inherited : if the transcripts carry a biotype attribute (see --tx-biotype-attrs),
                   protein_coding if any transcript is coding (protein_coding / mRNA),
                   otherwise the transcripts' biotype (comma-separated if they differ)
    2. inferred  : protein_coding if any of the locus' records is a CDS, otherwise noncoding
the rules applied, and how many genes each applied to, are reported while running
"""

import argparse
from collections import Counter
import gzip
import os
import re
import sys

CODING_TX_BIOTYPES = {'protein_coding', 'mRNA'}
ATTR_RE = re.compile(r'(\S+) "([^"]*)"')
GENE_ID_RE = re.compile(r'(?<!\S)gene_id "[^"]*"')
LEVEL_COLORS = {'PROGRESS' : '32', 'WARNING' : '33', 'ERROR' : '31'} # green, yellow, red

def log(level : str, msg : str):
    """
    prints '<LEVEL> | msg'; the level is colored when printing to a terminal (unless NO_COLOR is set)
    """
    stream = sys.stderr if level in ('WARNING', 'ERROR') else sys.stdout
    tag = level
    if stream.isatty() and 'NO_COLOR' not in os.environ:
        tag = f'\033[{LEVEL_COLORS[level]}m{level}\033[0m'
    print(f'{tag} | {msg}', file=stream, flush=True)

def parse():
    parser = argparse.ArgumentParser(description="add gene records to a GTF without them")
    parser.add_argument('-i', '--input', type=str, help="input GTF (optionally gzipped)", required=True)
    parser.add_argument('-o', '--output', type=str, help="output GTF (gzipped if it ends in .gz)", required=True)
    parser.add_argument('--tx-biotype-attrs', type=str, nargs='+', help="transcript attributes holding the biotype, in order of preference",
                        default=['transcript_biotype', 'transcript_type'])
    args = parser.parse_args()
    return args

def open_text(file_path : str, mode : str):
    return gzip.open(file_path, mode + 't') if file_path.endswith('.gz') else open(file_path, mode)

def main():
    args = parse()

    if not os.path.exists(args.input):
        raise FileNotFoundError(f'file not found : {args.input}')

    # pass 1 : read records and summarize each transcript
    log('PROGRESS', f"reading {args.input}...")
    lines = []
    n_no_gene_id = 0
    txs = dict() # (gene_id, chr, strand, transcript_id) -> summary of the transcript's records
    with open_text(args.input, 'r') as fh:
        for ln in fh:
            lines.append(ln)
            if ln.startswith('#') or not ln.strip():
                continue
            cols = ln.rstrip('\n').split('\t')
            if cols[2] == 'gene':
                raise ValueError(f'{args.input} already has gene records; nothing to add')
            attrs = dict(ATTR_RE.findall(cols[8]))
            if 'gene_id' not in attrs:
                n_no_gene_id += 1
                continue
            tx_key = attrs.get('transcript_id', f'line{len(lines)}') # records without a transcript_id stand alone
            t = txs.setdefault((attrs['gene_id'], cols[0], cols[6], tx_key), {
                'lines' : [], 'src' : cols[1], 'start' : int(cols[3]), 'end' : int(cols[4]),
                'name' : None, 'has_cds' : False, 'biotype' : None
            })
            t['lines'].append(len(lines) - 1)
            t['start'] = min(t['start'], int(cols[3]))
            t['end'] = max(t['end'], int(cols[4]))
            t['name'] = t['name'] or attrs.get('gene_name')
            t['has_cds'] = t['has_cds'] or cols[2] == 'CDS'
            if cols[2] == 'transcript':
                t['biotype'] = next((attrs[a] for a in args.tx_biotype_attrs if attrs.get(a)), None)

    if n_no_gene_id:
        log('WARNING', f'skipped {n_no_gene_id} records without a gene_id')

    if not txs:
        raise ValueError(f'no records with a gene_id found in {args.input}')

    # group transcripts into loci : overlapping transcripts with the same gene_id, chromosome and strand
    by_gene = dict()
    for (gene_id, chr, strand, _), t in txs.items():
        by_gene.setdefault((gene_id, chr, strand), []).append(t)

    loci = dict() # gene_id -> list of loci
    for (gene_id, chr, strand), ts in by_gene.items():
        for t in sorted(ts, key=lambda x: x['start']):
            cur = loci.get(gene_id, [None])[-1]
            if cur and cur['chr'] == chr and cur['strand'] == strand and t['start'] <= cur['end']:
                cur['end'] = max(cur['end'], t['end'])
                cur['txs'].append(t)
            else:
                loci.setdefault(gene_id, []).append({'chr' : chr, 'strand' : strand, 'start' : t['start'], 'end' : t['end'], 'txs' : [t]})

    # name, biotype and gene_id of each locus
    n_inherited = n_inferred = n_enumerated_ids = n_enumerated_loci = 0
    gene_lines = dict() # index of a locus' first record -> gene line(s) to write before it
    renamed = dict() # line index -> new gene_id
    all_ids = [] # gene_id of every gene record, to check uniqueness
    for gene_id, gene_loci in loci.items():
        for lc in gene_loci:
            lc['first_line'] = min(i for t in lc['txs'] for i in t['lines'])
        gene_loci.sort(key=lambda x: x['first_line'])
        if len(gene_loci) > 1:
            n_enumerated_ids += 1
            n_enumerated_loci += len(gene_loci)

        for k, lc in enumerate(gene_loci, start=1):
            new_id = gene_id if len(gene_loci) == 1 else f'{gene_id}.lc{k}'
            all_ids.append(new_id)
            if new_id != gene_id:
                for t in lc['txs']:
                    for i in t['lines']:
                        renamed[i] = new_id

            tx_biotypes = {t['biotype'] for t in lc['txs'] if t['biotype']}
            if tx_biotypes:
                n_inherited += 1
                biotype = 'protein_coding' if tx_biotypes & CODING_TX_BIOTYPES else ','.join(sorted(tx_biotypes))
            else:
                n_inferred += 1
                biotype = 'protein_coding' if any(t['has_cds'] for t in lc['txs']) else 'noncoding'
            lc['biotype'] = biotype

            name = next((t['name'] for t in lc['txs'] if t['name']), gene_id)
            attrs = f'gene_id "{new_id}"; gene_name "{name}"; gene_biotype "{biotype}";'
            gene_lines.setdefault(lc['first_line'], []).append(
                '\t'.join([lc['chr'], lc['txs'][0]['src'], 'gene', str(lc['start']), str(lc['end']), '.', lc['strand'], '.', attrs]) + '\n'
            )

    dup_ids = sorted(x for x, c in Counter(all_ids).items() if c > 1)
    if dup_ids:
        raise ValueError(f'gene IDs would not be unique ({len(dup_ids)} collisions, e.g. {dup_ids[0]}); nothing written')

    n_genes = sum(len(v) for v in loci.values())
    n_coding = sum(lc['biotype'] == 'protein_coding' for v in loci.values() for lc in v)
    log('PROGRESS', f"found {n_genes} genes (one per locus of each gene_id)")
    if n_enumerated_ids:
        log('PROGRESS', f"{n_enumerated_ids} gene_ids occur at more than one locus; enumerated them as <gene_id>.lc1, <gene_id>.lc2, ... "
              f"across {n_enumerated_loci} loci (gene_name unchanged)")
    if n_inherited:
        log('PROGRESS', f"gene_biotype inherited from transcript biotypes ({' / '.join(args.tx_biotype_attrs)}) for {n_inherited} genes")
    if n_inferred:
        log('PROGRESS', f"no transcript biotype for {n_inferred} genes; gene_biotype inferred from CDS records")
    log('PROGRESS', f"{n_coding} of {n_genes} genes are protein_coding")

    with open_text(args.output, 'w') as fh:
        for i, ln in enumerate(lines):
            for gl in gene_lines.get(i, []):
                fh.write(gl)
            if i in renamed:
                ln = GENE_ID_RE.sub(f'gene_id "{renamed[i]}"', ln, count=1)
            fh.write(ln)
    log('PROGRESS', f"wrote {args.output}")

if __name__ == "__main__":
    try:
        main()
    except (FileNotFoundError, ValueError) as e:
        log('ERROR', str(e))
        sys.exit(1)
