#!/usr/bin/env python

from discolin import core, colin, utils
import argparse
import os
import pandas as pd

def parse():
    parser = argparse.ArgumentParser(
        description="detect breaks in colinearity between two linear genomic sequences"
    )
    parser.add_argument('-i', '--input', type=str, required=True,
        help="CSV with one comparison per line and no header: prefix,h0_annotation,h1_annotation "
             "(GFF3 or GTF, gzipped files accepted); lines starting with '#' are ignored")
    parser.add_argument('-g', '--genome', type=str, required=True,
        help="FASTA with the sequences of both haplotypes (gzipped files accepted)")
    parser.add_argument('-o', '--out-dir', type=str, required=False, default='out',
        help="output directory; results for each comparison go to <out_dir>/<prefix> (default: %(default)s)")
    parser.add_argument('--min-pident', type=float, default=90.0,
        help="(Dotplot) percent identity a gene pair must exceed to be added as a match after alignment (default: %(default)s)")
    parser.add_argument('--min-diag-len', type=int, default=10,
        help="(Dotplot) minimum number of consecutive colinear matches to form a colinear block (default: %(default)s)")
    parser.add_argument('--pad-len', type=int, default=10,
        help="(Dotplot) number of genes on each side of a colinearity break whose pairs are aligned (default: %(default)s)")
    parser.add_argument('--event-pad', type=int, default=15,
        help="(colin.run) number of genes on each side of a colinearity break annotated with events (default: %(default)s)")
    args = parser.parse_args()

    if not 0 <= args.min_pident <= 100:
        parser.error(f'--min-pident must be between 0 and 100 (got {args.min_pident})')
    for name in ('min_diag_len', 'pad_len', 'event_pad'):
        if getattr(args, name) < 1:
            parser.error(f'--{name.replace("_", "-")} must be at least 1 (got {getattr(args, name)})')
    return args

def load_input(
    file_path : str
):
    df = pd.read_csv(file_path, header=None, comment='#')
    df.columns = [
        "prefix",
        "h0_filepath",
        "h1_filepath"
    ]
    return df
    
def main():
    args = parse()

    missing = [fp for fp in (args.input, args.genome) if not os.path.exists(fp)]
    if missing:
        raise FileNotFoundError(f'file(s) not found : {", ".join(missing)}')

    os.makedirs(args.out_dir, exist_ok=True)

    in_df = load_input(args.input)

    for _, row in in_df.iterrows():
        prefix = row['prefix']
        h0_fp = row['h0_filepath']
        h1_fp = row['h1_filepath']
        print(f"currently processing...\nh0 : {h0_fp}\nh1 : {h1_fp}")
        
        missing = [fp for fp in (h0_fp, h1_fp) if not os.path.exists(fp)]
        if missing:
            raise FileNotFoundError(f'annotation file(s) not found : {", ".join(missing)}')

        wkdir = os.path.join(args.out_dir, prefix)
        temp_dir = os.path.join(wkdir, 'temp')
        
        dplot = core.Dotplot(
            genome_fp = args.genome,
            ann_fps = [
                h0_fp,
                h1_fp
            ],
            temp_dir = temp_dir,
            out_dir = wkdir,
            min_pident = args.min_pident,
            min_diag_len = args.min_diag_len,
            pad_len = args.pad_len
        )
        mat, n = dplot.build_2d_matrix()
    
        utils.save_2d_matrix(mat, os.path.join(wkdir, 'mmat.pre.tsv'))

        utils.plot_2d_matrix(
            mat = mat,
            pident_mat = None,
            x_gene_order = dplot.x_gene_order,
            y_gene_order=dplot.y_gene_order,
            n = n,
            is_interactive=False,
            save=True,
            out_file_path = os.path.join(wkdir, 'full.pre.png')
        )

        _, _, _ = colin.run(
            mat = mat,
            dplot = dplot,
            n = n,
            out_dir = wkdir,
            event_pad = args.event_pad,
            verbose = True
        )

        utils.save_2d_matrix(mat, os.path.join(wkdir, 'mmat.post.tsv'))

        utils.plot_2d_matrix(
            mat = mat,
            pident_mat = None,
            x_gene_order = dplot.x_gene_order,
            y_gene_order=dplot.y_gene_order,
            n = n,
            is_interactive=False,
            save=True,
            out_file_path = os.path.join(wkdir, 'full.post.png')
        )

        # NOTE: if no discolin is detected, then no pident_mat is constructed (i.e., pairwise alignment not executed)
        if dplot.pident_mat is None:
            print(f"percent identity matrix not present; skipping the save() operation")
        else:
            utils.save_2d_matrix(dplot.pident_mat, os.path.join(wkdir, 'pident.tsv'))

if __name__ == "__main__":
    main()