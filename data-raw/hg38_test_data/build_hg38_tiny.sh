#!/usr/bin/env bash
# Build the hg38_tiny test set (chr22:30-32 Mb) from a parklab/SCAN2
# call_mutations run on hg38 (h25 vs hunamp). See README.md.
#
# Usage (from the repository root):
#   build_hg38_tiny.sh <call_mutations analysis dir> <makepanel analysis dir> <SCAN2 resources dir>
# Needs tabix/bgzip (htslib) on PATH.
set -euo pipefail
C=$1; M=$2; RES=$3
OUT=inst/extdata/hg38_tiny
REGION=chr22:30000001-32000000

# Per-site tables: keep the test region only.
site() {  # <source> <dest suffix>
    tabix -h "$1" "$REGION" | bgzip -c > "${OUT}_$2"
    tabix -f -p vcf -S 1 "${OUT}_$2"
}
site "$C/call_mutations/mmq60.tab.gz" mmq60.tab.gz
site "$C/call_mutations/mmq1.tab.gz" mmq1.tab.gz
site "$C/call_mutations/phase_info.tab.gz" phase_info.tab.gz
site "$M/panel/panel.tab.gz" cross_sample_panel.tab.gz
site "$C/call_mutations/h25/cigars.tab.gz" sc_combined_4_files_cigars.tab.gz
site "$C/call_mutations/hunamp/cigars.tab.gz" bulk_combined_4_files_cigars.tab.gz
site "$C/call_mutations/h25/cigardata.tab.gz" cigardata.tab.gz

# Bin tables: all of chr22, as SCAN2 does for config['chrs'].
bins() {  # <source> <dest suffix>
    tabix -h "$1" chr22 | bgzip -c > "${OUT}_$2"
    tabix -f -p bed -S 1 "${OUT}_$2"
}
bins "$C/depth_profile/binned_counts/h25.tab.gz" sc_binned_counts.tab.gz
bins "$C/depth_profile/binned_counts/hunamp.tab.gz" bulk_binned_counts.tab.gz
bins "$RES/binned_counts/hg38/gc_content.tab.gz" gc_content_bins.tab.gz
bins "$C/call_mutations/h25/abmodel_covariates.tab.gz" abmodel_covariates.tab.gz
bins "$C/call_mutations/h25/depth_covariates.tab.gz" depth_covariates.tab.gz

cp "$C/ab_model/h25/fits.rda" "${OUT}_fits.rda"
cp "$C/depth_profile/h25_depth_table.rda" "${OUT}_sc_dptab.rda"
