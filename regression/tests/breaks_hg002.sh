#!/bin/sh -e
# HG002 chr16 maternal vs paternal (GFF3 vs GFF3): matches, colinear blocks and breaks before extension
ACTUAL="$("${PYTHON}" "${SUMMARIZE}" breaks "${DATA}/hg002v1.1_chr16_MATERNAL.gff.gz" "${DATA}/hg002v1.1_chr16_PATERNAL.gff.gz" "${RESULTS}")"
"${REPORT}" "same=852 opposite=5 blocks=9 breaks=8" "${ACTUAL}"
