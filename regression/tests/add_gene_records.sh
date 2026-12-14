#!/bin/sh -e
# scripts/add_gene_records.py on the hg38 chr16 UCSC GTF must reproduce data/hg38.ncbiRefSeq.chr16.w_genes.gtf.gz
"${PYTHON}" "${REPO}/scripts/add_gene_records.py" -i "${DATA}/hg38.ncbiRefSeq.chr16.gtf.gz" -o "${RESULTS}/w_genes.gtf"
EXPECTED="$(gzip -dc "${DATA}/hg38.ncbiRefSeq.chr16.w_genes.gtf.gz" | md5sum | cut -c1-12)"
ACTUAL="$(md5sum < "${RESULTS}/w_genes.gtf" | cut -c1-12)"
"${REPORT}" "md5=${EXPECTED}" "md5=${ACTUAL}"
