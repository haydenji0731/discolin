#!/bin/sh -e
# full scripts/run_discolin.py run on the HG002 chr16 test input, including alignment-based block extension
# needs data/hg002v1.1_chr16.fa.gz (from Zenodo; see data/README.md) and pa-bin (A*PA2) on PATH
"${PYTHON}" "${REPO}/scripts/run_discolin.py" -i "${DATA}/hg002v1.1_discolin_input.test.csv" -g "${DATA}/hg002v1.1_chr16.fa.gz" -o "${RESULTS}/out"
ACTUAL="$("${PYTHON}" "${SUMMARIZE}" run "${RESULTS}/out/chr16")"
"${REPORT}" "blocks_pre=9 blocks_post=7 mmat_post=420b02c99704 pident=fbe64c94a76c events=f32d822286a5" "${ACTUAL}"
