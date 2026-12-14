# Test data

This directory holds small inputs for trying out `discolin`, using the **HG002 v1.1** genome and gene annotations. The chr16 test genome FASTA file is archived on Zenodo (DOI: [10.5281/zenodo.XXXXXXX](https://doi.org/10.5281/zenodo.XXXXXXX)) instead of being pushed to git.

| File | Where | Description |
|---|---|---|
| `hg002v1.1_chr16_MATERNAL.gff.gz` | git | HG002 v1.1 gene annotation, chr16 maternal haplotype (GFF3) |
| `hg002v1.1_chr16_PATERNAL.gff.gz` | git | HG002 v1.1 gene annotation, chr16 paternal haplotype (GFF3) |
| `hg002v1.1_discolin_input.test.csv` | git | input for `scripts/run_discolin.py` pointing at the two files above |
| `hg002v1.1_chr16.fa.gz` | [Zenodo](https://doi.org/10.5281/zenodo.XXXXXXX) | HG002 v1.1 chr16, both haplotypes (`chr16_MATERNAL`, `chr16_PATERNAL`) |

## Downloading the test genome FASTA

```bash
curl -L -o data/hg002v1.1_chr16.fa.gz \
    https://zenodo.org/records/XXXXXXX/files/hg002v1.1_chr16.fa.gz
md5sum data/hg002v1.1_chr16.fa.gz   # 03570855ff3815c27db994f19fa0fa94
```

Paths in the test CSV are relative to the repository root, so
run from there:

```bash
python scripts/run_discolin.py \
    -i data/hg002v1.1_discolin_input.test.csv \
    -g data/hg002v1.1_chr16.fa.gz \
    -o out
```

## How test data files were prepared

For reproducibility, these are the sources and commands used to make the test files.

### Genome

The genome is the HG002 v1.1 assembly from [marbl/HG002](https://github.com/marbl/HG002)
([`hg002v1.1.fasta.gz`](https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/HG002/assemblies/hg002v1.1.fasta.gz)),
which contains all 46 chromosomes, with the haplotype in each sequence name (`chr16_MATERNAL`,
`chr16_PATERNAL`, ...). v1.1 was used rather than the newer v1.2 because the gene annotations
were made on v1.1, and v1.2 applies patches that shift coordinates.

The chr16 test genome on Zenodo was extracted with `samtools`:

```bash
wget https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/HG002/assemblies/hg002v1.1.fasta.gz
gzip -d hg002v1.1.fasta.gz
samtools faidx hg002v1.1.fasta chr16_MATERNAL chr16_PATERNAL | gzip > data/hg002v1.1_chr16.fa.gz
```

### Gene annotation

The gene annotations are the JHU Liftoff annotation **v0.6**, downloaded from the JHU CCB FTP
server (ftp://ftp.ccb.jhu.edu/pub/data/hg002-q100/v0.6):

- `hg002.v1.1.loff.v0.6.mat.gff.gz` (maternal, ~27 MB)
- `hg002.v1.1.loff.v0.6.pat.gff.gz` (paternal, ~26 MB)

The chr16 annotation files in this directory were extracted with the commands below:

```bash
B=ftp://ftp.ccb.jhu.edu/pub/data/hg002-q100/v0.6
wget $B/hg002.v1.1.loff.v0.6.mat.gff.gz
wget $B/hg002.v1.1.loff.v0.6.pat.gff.gz
zcat hg002.v1.1.loff.v0.6.mat.gff.gz | awk -F'\t' '$1 == "chr16_MATERNAL"' | gzip > data/hg002v1.1_chr16_MATERNAL.gff.gz
zcat hg002.v1.1.loff.v0.6.pat.gff.gz | awk -F'\t' '$1 == "chr16_PATERNAL"' | gzip > data/hg002v1.1_chr16_PATERNAL.gff.gz
```