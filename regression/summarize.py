#!/usr/bin/env python

"""
prints one-line summaries of discolin results, for the regression tests to compare against expected values

usage :
    summarize.py genes <annotation>              number of protein coding genes parsed from an annotation
    summarize.py breaks <h0> <h1> <out_dir>      matches, colinear blocks and colinearity breaks before
                                                 alignment-based extension (no genome or alignment needed)
    summarize.py run <out_dir>                   blocks before/after extension, and checksums of the
                                                 matrices and event annotations written by scripts/run_discolin.py
"""

import copy
import hashlib
import os
import sys

from discolin import colin, core, utils

def count_lines(file_path : str) -> int:
    with open(file_path) as fh:
        return sum(1 for ln in fh if ln.strip())

def md5(file_path : str) -> str:
    with open(file_path, 'rb') as fh:
        return hashlib.md5(fh.read()).hexdigest()[:12]

def genes(ann_fp : str):
    gene_order, _ = utils.parse_protein_coding_genes(ann_fp)
    print(f'genes={len(gene_order)}')

def breaks(h0_fp : str, h1_fp : str, out_dir : str):
    os.makedirs(out_dir, exist_ok=True)
    genome_fp = os.path.join(out_dir, 'placeholder.fa') # the genome is only read during alignment
    with open(genome_fp, 'w') as fh:
        fh.write('>placeholder\nACGT\n')

    dplot = core.Dotplot(
        genome_fp = genome_fp,
        ann_fps = [h0_fp, h1_fp],
        temp_dir = os.path.join(out_dir, 'temp'),
        out_dir = out_dir
    )
    mat, n = dplot.build_2d_matrix()
    blocks = colin.find_colinear_blocks(
        mlen_mat = colin.compute_mlen(mat = copy.deepcopy(mat), n = n),
        n = n,
        min_dlen = dplot.min_dlen
    )
    _, blocks = colin.collapse_blocks(blocks = blocks)
    discolins = colin.get_discolins(colin_blocks = blocks)
    print(f'same={int((mat == 1).sum())} opposite={int((mat == 2).sum())} blocks={len(blocks)} breaks={len(discolins)}')

def run(out_dir : str):
    pre = count_lines(os.path.join(out_dir, 'pre_colin_blcks.tsv'))
    post = count_lines(os.path.join(out_dir, 'post_colin_blcks.tsv'))
    pident_fp = os.path.join(out_dir, 'pident.tsv')
    pident = md5(pident_fp) if os.path.exists(pident_fp) else 'none'
    ev = hashlib.md5()
    for f in ('row_events.ann', 'col_events.ann'):
        with open(os.path.join(out_dir, f), 'rb') as fh:
            ev.update(fh.read())
    print(f'blocks_pre={pre} blocks_post={post} mmat_post={md5(os.path.join(out_dir, "mmat.post.tsv"))} pident={pident} events={ev.hexdigest()[:12]}')

if __name__ == '__main__':
    commands = {'genes' : (genes, 1), 'breaks' : (breaks, 3), 'run' : (run, 1)}
    if len(sys.argv) < 2 or sys.argv[1] not in commands or len(sys.argv) - 2 != commands[sys.argv[1]][1]:
        print(__doc__, file=sys.stderr)
        sys.exit(2)
    func, _ = commands[sys.argv[1]]
    func(*sys.argv[2:])
