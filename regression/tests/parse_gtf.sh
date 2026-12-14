#!/bin/sh -e
# protein coding genes parsed from the hg38 chr16 GTF with gene records (quoted attribute values, gene_id fallback)
ACTUAL="$("${PYTHON}" "${SUMMARIZE}" genes "${DATA}/hg38.ncbiRefSeq.chr16.w_genes.gtf.gz")"
"${REPORT}" "genes=850" "${ACTUAL}"
