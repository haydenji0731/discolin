#!/bin/sh -e
# protein coding genes parsed from the HG002 chr16 GFF3 annotations
MAT="$("${PYTHON}" "${SUMMARIZE}" genes "${DATA}/hg002v1.1_chr16_MATERNAL.gff.gz")"
PAT="$("${PYTHON}" "${SUMMARIZE}" genes "${DATA}/hg002v1.1_chr16_PATERNAL.gff.gz")"
"${REPORT}" "maternal genes=851 paternal genes=849" "maternal ${MAT} paternal ${PAT}"
