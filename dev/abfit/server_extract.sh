#!/usr/bin/env bash
# dev/abfit/server_extract.sh RUN_DIR OUT_DIR [CELL ...]
# Gathers what the AB-model fit test needs from an old SCAN2 pipeline run. Needs only bash, gzip and awk
# (no R, no scan2).
#   RUN_DIR: the pipeline's output directory (holds scan.yaml and call_mutations/); only read.
#   OUT_DIR: a new directory to write to.
#   CELL:    optional single-cell sample names (as in scan.yaml's sc_bams); default: every single cell in the run.
# Writes, per cell, OUT_DIR/<cell>.hsnps.tsv.gz with the training hSNPs exactly as scan2's
# read.training.hsnps() makes them (training.site TRUE, muttype snv; hap1/hap2 are the cell's ref/alt read
# counts ordered by phased.gt): columns chr, pos, hap1, hap2. The fitting tiles are recomputed from these.
# Also copies ab_model/<cell>/ (and ab_model_gradient/<cell>/ if present), minus nothing: logs are small.
set -euo pipefail
run=$1; out=$2; shift 2
tab=$run/call_mutations/integrated_table.tab.gz
mkdir -p "$out"
if [ $# -gt 0 ]; then cells="$*"; else
  # sc_bams: block of scan.yaml, one "  name: path" line per cell
  cells=$(awk '/^sc_bams:/{s=1; next} s && /^[^ ]/{exit} s && /:/{sub(/^ +/, ""); sub(/:.*/, ""); print}' "$run/scan.yaml")
fi
for c in $cells; do
  gzip -dc "$tab" | awk -F'\t' -v OFS='\t' -v cell="$c" '
    NR == 1 { for (i = 1; i <= NF; i++) { h[$i] = i; if ($i == cell) k = i }
              if (!k) { print "cell " cell " not in the integrated table" > "/dev/stderr"; exit 1 }
              ts = h["training.site"]; mt = h["muttype"]; pg = h["phased.gt"]
              print "chr", "pos", "hap1", "hap2"; next }
    $ts == "TRUE" && $mt == "snv" { r = $(k+1); a = $(k+2)
              if ($pg == "0|1") print $1, $2, r, a; else print $1, $2, a, r }' | gzip -c > "$out/$c.hsnps.tsv.gz"
  for d in ab_model ab_model_gradient; do
    [ -d "$run/$d/$c" ] && mkdir -p "$out/$d" && cp -r "$run/$d/$c" "$out/$d/"
  done
  echo "$c: $(($(gzip -dc "$out/$c.hsnps.tsv.gz" | wc -l) - 1)) training hSNPs"
done
