#!/bin/bash
# Regenerate *_cigardata.tab.gz with parklab/SCAN2 scripts/pregenotyping.R.
# Usage (from the repository root): regenerate_cigardata.sh <path to SCAN2 checkout>
set -euo pipefail
SCAN2=$1
cd inst/extdata
for td in legacy_tiny legacy_chr22; do
    rm -f ${td}_cigardata.tab.gz ${td}_cigardata.tab.gz.tbi
    Rscript $SCAN2/scripts/pregenotyping.R ${td}_config.yaml h25 \
        ${td}_integrated_table.tab.gz \
        ${td}_sc_combined_4_files_cigars.tab.gz ${td}_bulk_combined_4_files_cigars.tab.gz \
        ${td}_cigardata.tab.gz
done
