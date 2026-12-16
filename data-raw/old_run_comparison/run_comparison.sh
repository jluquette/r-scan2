#!/bin/bash
# Compare the modernized scan2 package with a pre-modernization pipeline run.
# See compare_with_old_run.R for what is compared.
#
# Usage: run_comparison.sh old_run_dir work_dir n_cores [ steps ]
#
# Needs: Rscript with the modernized scan2 first on .libPaths() (e.g. via
# R_LIBS), bcftools built with the +mutsigs plugin (BCFTOOLS,
# BCFTOOLS_PLUGINS; see add_mutsig_column.sh), bedtools, bgzip and tabix.
set -euo pipefail
# One BLAS/OpenMP thread: multithreaded BLAS changes results in the last bits
# from run to run (see README).
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
here=$(cd "$(dirname "$0")" && pwd)
old=$(cd "$1" && pwd); work=$2; cores=$3; steps=${4:-}
prep=$work/prepared
mkdir -p "$prep"

ref=$(awk '$1 == "ref:" { print $2 }' "$old/scan.yaml")
chroms=$(awk '/^analysis_regions:/ { r=1; next } r && /^- / { sub(/^- /, ""); sub(/:.*/, ""); print; next } r { exit }' "$old/scan.yaml" | sort -u)

# The modernized package reads mutation signature channels from the tables.
for t in mmq60 mmq1; do
    [ -e "$prep/$t.tab.gz" ] || "$here/add_mutsig_column.sh" "$old/call_mutations/$t.tab.gz" "$ref" "$prep/$t.tab.gz"
done

# The pipeline's sensitivity_covariates_chrom_bed rule (a temp file there).
for c in $chroms; do
    f=$prep/covariate_windows.$c.bed.gz
    [ -e "$f" ] || awk -v c="$c" '$1 == c' "$ref.fai" \
        | bedtools makewindows -w 1000 -g /dev/stdin \
        | awk 'BEGIN { OFS="\t" } { print $1, $2+1, $3+1 }' \
        | bgzip -c > "$f"
done

Rscript "$here/compare_with_old_run.R" "$old" "$prep" "$work/out" "$cores" $steps
