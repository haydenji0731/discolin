#!/bin/sh -e
# usage : report.sh <expected> <actual>
# writes ${RESULTS}.report : GOOD or BAD on the first line, then the expected and actual values
if [ "$1" = "$2" ]; then STATUS="GOOD"; else STATUS="BAD"; fi
printf '%s\nExpected: %s\nActual:   %s\n' "${STATUS}" "$1" "$2" > "${RESULTS}.report"
