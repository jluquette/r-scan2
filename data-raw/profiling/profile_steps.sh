#!/bin/bash
# Time and peak memory of each R step of the SCAN2 pipeline, one cell, at two
# sizes (analysis regions starting at or before HALF, and all regions), each
# in a fresh R process. Writes OUT/steps.tsv.
#
# Usage: profile_steps.sh old_run_dir prepared_dir out_dir cell n_cores half
# Needs: Rscript with the scan2 to profile first on .libPaths().
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
old=$1; prep=$2; out=$3; cell=$4; cores=$5; half=$6
mkdir -p "$out"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
tsv=$out/steps.tsv
echo -e "step\tsize\tcell\tcores\tregions\tload_s\telapsed_s\tuser_s\tsys_s\tchild_user_s\theap_peak_mb\tmax_rss_mb" > "$tsv"
for step in noop integrate pregenotype ab_ests excess_cigar abmodel_covariates genotype summary; do
    sizes="half all"
    case $step in noop|summary) sizes=all ;; esac   # neither depends on the regions
    for size in $sizes; do
        ms=Inf; [ "$size" = half ] && ms=$half
        log=$out/$step.$size.log
        # macOS /usr/bin/time -l: peak RSS in bytes; GNU time -v would be in KB
        /usr/bin/time -l Rscript "$here/profile_step.R" "$old" "$prep" "$out/files/$size" "$step" "$cell" "$cores" "$ms" false > "$log" 2>&1
        rss=$(awk '/maximum resident set size/ { printf "%.0f", $1/1048576 }' "$log")
        grep '^PROFILE' "$log" | awk -v size="$size" -v rss="$rss" -F'\t' '{
            for (i=2; i<=NF; i++) { split($i, kv, "="); v[kv[1]]=kv[2] }
            print v["step"] "\t" size "\t" v["cell"] "\t" v["cores"] "\t" v["regions"] "\t" v["load_s"] "\t" v["elapsed_s"] "\t" v["user_s"] "\t" v["sys_s"] "\t" v["child_user_s"] "\t" v["heap_peak_mb"] "\t" rss }' >> "$tsv"
        tail -1 "$tsv"
    done
done
