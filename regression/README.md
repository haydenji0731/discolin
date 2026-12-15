# Regression tests

A small regression suite to make sure `discolin`'s behavior did not change from expected.

## Running

```bash
regression/run_regression.sh                      # all tests, results in regression/tmp/
regression/run_regression.sh /some/dir            # all tests, results in /some/dir
regression/run_regression.sh "" BREAKS_HG002      # one test, default results folder
SKIP=RUN_HG002 regression/run_regression.sh       # all tests except RUN_HG002
SKIP=RUN_HG002,RUN_HG38_SELF regression/run_regression.sh   # skip several (comma- or space-separated)
```

Skipped tests are listed at the end of the summary and don't count as failures.

The script can be run from any directory. It uses the repository's `.venv` by default; set
`PYTHON=/path/to/python` to use another interpreter.

Each test prints `TEST SUCCESS` or `TEST FAILED` with its expected and actual values and run time.
The exit status is the number of failed tests (`0` means all passed). The output of a passing test
is removed; a failing test keeps `<results>/<TEST>/` and `<results>/<TEST>.log` for inspection.

## Tests

| Test | Checks | Inputs |
|---|---|---|
| `PARSE_GFF` | protein-coding genes parsed from the HG002 chr16 maternal and paternal GFF3 files | data in git |
| `PARSE_GTF` | protein-coding genes parsed from the hg38 chr16 GTF with gene records | data in git |
| `ADD_GENE_RECORDS` | `scripts/add_gene_records.py` reproduces `data/hg38.ncbiRefSeq.chr16.w_genes.gtf.gz` | data in git |
| `BREAKS_HG002` | HG002 maternal vs paternal | data in git |
| `BREAKS_HG38_VS_HG002` | hg38 (GTF) vs HG002 maternal (GFF3) | data in git |
| `RUN_HG38_SELF` | full `scripts/run_discolin.py` run with the hg38 GTF as both haplotypes (blocks, match matrix, event annotations) | data in git & hg38 chr16 FASTA from UCSC |
| `RUN_HG002` | full `scripts/run_discolin.py` run on the HG002 test input (blocks, match matrix, percent identities, event annotations) | data in git & HG002 chr16 FASTA from Zenodo & `pa-bin` (A*PA2) on `PATH` |

The two genome FASTA files are not in git; see [`data/README.md`](../data/README.md) for how to
download them. Without them, skip the two `RUN_*` tests (`SKIP=RUN_HG002,RUN_HG38_SELF`).

## Updating expected values

Expected values are the results of the code at the time each test was written. When a change
alters a result on purpose, update the expected string in that test's script under
`regression/tests/` (the failing report shows the new actual value).

## Layout

- `run_regression.sh`: runs the tests and prints the summary
- `tests/*.sh`: one script per test; each writes `<results>/<TEST>.report` (`GOOD` or `BAD`, then the expected and actual values)
- `summarize.py`: prints one-line summaries of discolin results for the tests to compare
- `report.sh`: writes a test's report
