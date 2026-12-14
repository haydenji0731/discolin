#!/bin/sh -e
# discolin regression tests, modeled on MMseqs2-Regression (https://github.com/soedinglab/MMseqs2-Regression)
#
# usage : regression/run_regression.sh [scratch_dir] [TEST_NAME]
#   scratch_dir defaults to regression/tmp (created automatically)
#
# each test in regression/tests/ runs discolin on the test data in data/ and writes
# <scratch_dir>/<TEST_NAME>.report : GOOD or BAD on the first line, then the expected and actual values
# expected values are the results of the current code; when a logic change alters a result on purpose,
# update the expected value in that test
# the output of a passing test is removed; the output of a failing test is kept for inspection
# the exit status is the number of failed tests
#
# python : the repository's .venv by default; set PYTHON to use another interpreter
# skipping : set SKIP to test names to leave out, separated by spaces or commas (e.g. SKIP=RUN_HG002)

BASE="$(cd "$(dirname "$0")" && pwd)"
REPO="$(dirname "${BASE}")"
mkdir -p "${1:-${BASE}/tmp}"
SCRATCH="$(cd "${1:-${BASE}/tmp}" && pwd)"
RUN_ONLY="${2:-""}"
SKIP="$(echo "${SKIP:-}" | tr ',' ' ')"

export REPO
export DATA="${REPO}/data"
export PYTHON="${PYTHON:-${REPO}/.venv/bin/python}"
export SUMMARIZE="${BASE}/summarize.py"
export REPORT="${BASE}/report.sh"
cd "${REPO}"

TESTS=""
SKIPPED=""
run_test() {
    NAME="$1"
    FILE="$2"
    if [ -n "${RUN_ONLY}" ] && [ "${RUN_ONLY}" != "${NAME}" ]; then
        return
    fi
    case " ${SKIP} " in
        *" ${NAME} "*) SKIPPED="${SKIPPED} ${NAME}"; return ;;
    esac
    TESTS="${TESTS} ${NAME}"
    export RESULTS="${SCRATCH}/${NAME}"
    rm -rf "${RESULTS}" "${RESULTS}.report"
    mkdir -p "${RESULTS}"
    printf "running %s...\n" "${NAME}"
    START="$(date +%s)"
    "${BASE}/tests/${FILE}" > "${RESULTS}.log" 2>&1
    END="$(date +%s)"
    if [ -f "${RESULTS}.report" ] && [ "$(head -n 1 "${RESULTS}.report")" = "GOOD" ]; then
        rm -rf "${RESULTS}" "${RESULTS}.log"
    fi
    eval "${NAME}_TIME"="$((END - START))"
}

# continue if a test fails
set +e
run_test PARSE_GFF "parse_gff.sh"
run_test PARSE_GTF "parse_gtf.sh"
run_test ADD_GENE_RECORDS "add_gene_records.sh"
run_test BREAKS_HG002 "breaks_hg002.sh"
run_test BREAKS_HG38_VS_HG002 "breaks_hg38_vs_hg002.sh"
run_test RUN_HG38_SELF "run_hg38_self.sh"
run_test RUN_HG002 "run_hg002.sh"

set -e
if [ -z "${TESTS}" ] && [ -z "${SKIPPED}" ]; then
    echo "no test named ${RUN_ONLY}"
    exit 1
fi

printf "\n"
ERR=0
for i in ${TESTS}; do
    eval TIME="\$${i}_TIME"
    printf "\033[1m%s (Time: %ss)\033[0m\n" "${i}" "${TIME}"
    if [ ! -s "${SCRATCH}/${i}.report" ]; then
        printf "\033[33mTEST FAILED (NO REPORT; see %s.log)\033[0m\n\n" "${SCRATCH}/${i}"
        ERR=$((ERR + 1))
        continue
    fi
    if [ "$(head -n 1 "${SCRATCH}/${i}.report")" != "GOOD" ]; then
        printf "\033[31mTEST FAILED\033[0m\n"
        ERR=$((ERR + 1))
    else
        printf "\033[32mTEST SUCCESS\033[0m\n"
    fi
    tail -n +2 "${SCRATCH}/${i}.report"
    printf "\n"
done

if [ -n "${SKIPPED}" ]; then
    printf "\033[33mSKIPPED:%s\033[0m\n\n" "${SKIPPED}"
fi

exit "${ERR}"
