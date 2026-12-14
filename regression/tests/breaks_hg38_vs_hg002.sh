#!/bin/sh -e
# hg38 chr16 (GTF) vs HG002 chr16 maternal (GFF3): gene names must match across formats
ACTUAL="$("${PYTHON}" "${SUMMARIZE}" breaks "${DATA}/hg38.ncbiRefSeq.chr16.w_genes.gtf.gz" "${DATA}/hg002v1.1_chr16_MATERNAL.gff.gz" "${RESULTS}")"
"${REPORT}" "same=825 opposite=21 blocks=10 breaks=9" "${ACTUAL}"
