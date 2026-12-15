#!/bin/sh -e
# full scripts/run_discolin.py run with the hg38 chr16 GTF as both haplotypes: one block, no breaks, no alignment
printf 'hg38_self,%s,%s\n' "${DATA}/hg38.ncbiRefSeq.chr16.w_genes.gtf.gz" "${DATA}/hg38.ncbiRefSeq.chr16.w_genes.gtf.gz" > "${RESULTS}/input.csv"
"${PYTHON}" "${REPO}/scripts/run_discolin.py" -i "${RESULTS}/input.csv" -g "${DATA}/hg38.chr16.fa.gz" -o "${RESULTS}/out"
ACTUAL="$("${PYTHON}" "${SUMMARIZE}" run "${RESULTS}/out/hg38_self")"
"${REPORT}" "blocks_pre=1 blocks_post=1 mmat_post=e373fec7b5fc pident=none events=6bb87ce27bfa" "${ACTUAL}"
