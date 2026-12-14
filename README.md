# 🪩 discolin

`discolin` is a Python library for detecting breaks in colinearity between the two haplotypes of a haplotype-resolved genome assembly, based on the order of protein-coding genes.

## How it works

1. **Gene orders.** Protein-coding genes are read from one annotation per haplotype (h0, h1) and ordered by start position.
2. **Match matrix.** Genes are matched by name across haplotypes, giving a gene-level dot plot: same-strand matches are `1`, opposite-strand matches `2`. h0 genes are the columns (x), h1 genes the rows (y).
3. **Colinear blocks.** Diagonal runs of at least 10 consecutive same-strand matches form colinear blocks; neighboring blocks that overlap by more than half are merged.
4. **Colinearity breaks.** Each region between two consecutive colinear blocks is a colinearity break (a *discolin*).
5. **Extension.** Around each break (±10 genes), unmatched gene pairs are aligned at the nucleotide level with [A\*PA2](https://github.com/RagnarGrootKoerkamp/astar-pairwise-aligner); pairs above 90% identity are added as matches, and blocks and breaks are recomputed.
6. **Events.** Genes in and around each remaining break (±15 genes) are annotated as colinear matches, inversions, duplications, non-colinear matches or insertions.

## Installation

Requires Python ≥ 3.13.

```bash
git clone https://github.com/haydenji0731/discolin.git
cd discolin
uv sync                 # or: pip install .
```

`uv sync` installs the exact dependency versions in `uv.lock`, including the annotation parser
[mjol](https://github.com/haydenji0731/mjol) (pinned to a commit in `pyproject.toml`).

The extension step needs the A\*PA2 command-line aligner, `pa-bin`, on your `PATH`. A\*PA2 has no
releases; `discolin` was developed and tested with commit `156079a`:

```bash
cargo install --git https://github.com/RagnarGrootKoerkamp/astar-pairwise-aligner \
    --rev 156079a7b082802bbd224bfa9c2fc0f3ac301f2e pa-bin
```

A\*PA2 builds with a nightly Rust toolchain (`rustc 1.94.0-nightly`, 2025-12-31, was used); newer
nightlies may fail to build this commit.

## Input

**Gene annotations** (one per haplotype): GFF3 or GTF, optionally gzipped (`.gff`, `.gff3`, `.gtf`, `.gz`).
Each file needs:

- `gene` records
- a gene ID: `ID` (GFF3) or `gene_id` (GTF)
- a `gene_name` attribute (used to match genes across haplotypes)
- a biotype of `protein_coding`: `gene_biotype` (e.g. RefSeq, Ensembl, Liftoff) or `gene_type` (e.g. GENCODE)

`discolin` stops with an error if a file has no gene records or no protein-coding genes. GTFs without
gene records, such as UCSC GTFs, can be converted with `scripts/add_gene_records.py`, which builds
gene records from transcripts and reports how each gene's biotype was set:

```bash
python scripts/add_gene_records.py -i hg38.ncbiRefSeq.gtf.gz -o hg38.ncbiRefSeq.w_genes.gtf.gz
```

**Genome**: a FASTA file (optionally gzipped) containing the sequences of both haplotypes, with names
matching the annotations' chromosome column (e.g. `chr16_MATERNAL`, `chr16_PATERNAL`).

**Input table** (for `scripts/run_discolin.py`): a CSV with one comparison per line and no header,
`prefix,h0_annotation,h1_annotation`; lines starting with `#` are ignored.

```
chr16,data/hg002v1.1_chr16_MATERNAL.gff.gz,data/hg002v1.1_chr16_PATERNAL.gff.gz
```

## Usage

```bash
python scripts/run_discolin.py -i input.csv -g genome.fa.gz -o out
```

Results for each line of the input table are written to `out/<prefix>/`. For step-by-step use from
Python, including interactive dot plots, see [`notebooks/demo.ipynb`](notebooks/demo.ipynb). The
thresholds above are defaults of `discolin.core.Dotplot` (`min_pident=90.0`, `min_diag_len=10`,
`pad_len=10`) and `discolin.colin.run` (`event_pad=15`).

To try it on the bundled HG002 v1.1 chr16 test data, see [`data/README.md`](data/README.md).

## Output

Genes are referred to by their index in each haplotype's gene order (0-based).

| File | Contents |
|---|---|
| `h0_gene_order.csv`, `h1_gene_order.csv` | gene order per haplotype: `index,gene_name,gene_id,start,end,strand` |
| `mmat.pre.tsv`, `mmat.post.tsv` | match matrix before and after extension (`0` none, `1` same strand, `2` opposite strand); rows are h1 genes, columns h0 genes |
| `pre_colin_blcks.tsv`, `post_colin_blcks.tsv` | colinear blocks before and after extension, one per line as `x,y` start and end (end exclusive) |
| `pident.tsv` | percent identity of each aligned gene pair (`0` if not aligned); written only if breaks were found |
| `row_events.ann`, `col_events.ann` | event annotations for each h1 (row) and h0 (column) gene: `index<TAB>events` |
| `full.pre.png`, `full.post.png` | dot plots of the whole match matrix before and after extension |
| `temp/<i>/bp_<i>_pre.png`, `bp_<i>_post.png` | dot plots of break `i` before and after extension |

Event codes in `*_events.ann` (`:j` is the index of the matching gene on the other haplotype; genes
outside break regions have no events):

| Code | Meaning |
|---|---|
| `COLIN_MATCH:j` | match on the colinear diagonal |
| `INV_BLCK:j` | part of an inverted block (≥ 2 consecutive opposite-strand matches along an anti-diagonal); the block's first gene also carries `INV_BLCK_INFO:(x,y)-(x',y')` |
| `MATCH:j`, `INV_MATCH:j` | non-colinear same- or opposite-strand match, for a gene without a colinear match |
| `DUP:j`, `INV_DUP:j` | additional same- or opposite-strand match for a gene that has a colinear match (duplication) |
| `INS` | no match on the other haplotype |

## Testing

A regression suite checks results on the test data after code changes; see
[`regression/README.md`](regression/README.md).

## Citation

If you use `discolin`, please cite:

> *Manuscript in preparation.* Software: discolin vX.Y.Z, doi:[10.5281/zenodo.XXXXXXX](https://doi.org/10.5281/zenodo.XXXXXXX)

Please also cite [A\*PA2](https://github.com/RagnarGrootKoerkamp/astar-pairwise-aligner), used for the alignment step.

## License

GPL-3.0; see [LICENSE](LICENSE).
