#!/bin/bash
# Usage (from the repository root; absolute paths): gen_depth_inputs.sh <h25.bam> <hunamp.bam> <SCAN2 resources dir>
# Prints the directory holding intermediates (covariate_windows.bed.gz is needed by abmodel_covariates.R).
# Generate the run_pipeline() inputs missing from the legacy test data, using
# the same commands as the parklab/SCAN2 Snakemake rules (cited per step).
# Depth-derived files cover all of chr22 (as SCAN2 does: config['chrs']), and
# so are identical for legacy_tiny and legacy_chr22.
set -euo pipefail


# Requires samtools, bedtools, htslib and GNU awk on PATH.
RES=$3/binned_counts/hs37d5
OUT=$(mktemp -d)
mkdir -p $OUT
cd $OUT

SC_BAM=$1      # SM:h25
BULK_BAM=$2   # SM:hunamp
CHROM=22

# bedtools genome file. SCAN2: `cut -f1,2 ref.fai` (rule binned_counts_make_genome_file).
# The FASTA index isn't available; the BAM @SQ lines come from the same
# reference (human_g1k_v37_decoy) and give the identical name/length columns.
samtools view -H $SC_BAM | awk -F'\t' '$1=="@SQ" { sub("SN:","",$2); sub("LN:","",$3); print $2"\t"$3 }' > genome.txt

# Bins and GC content restricted to chr22 (package size; see notes).
gzip -dc $RES/bins_mapq60_width1000.bed.gz | awk -v c=$CHROM '$1==c' | bgzip -c > bins_chr22.bed.gz
gzip -dc $RES/gc_content.tab.gz | awk -v c=$CHROM 'NR==1 || $1==c' | bgzip -c > gc_content_bins.tab.gz
tabix -f -p bed -S 1 gc_content_bins.tab.gz

# Binned counts (rule binned_counts_profile).
for s in sc bulk; do
    bam=$([ $s = sc ] && echo $SC_BAM || echo $BULK_BAM)
    rm -f ${s}_binned_counts.tab.gz ${s}_binned_counts.tab.gz.tbi
    (echo "#chr start end count" | tr ' ' '\t' ;
     samtools view -f 2 -F 3856 --min-MQ 60 $bam $CHROM \
     | awk 'BEGIN { OFS="\t"; }{ print $3, $4-1, $4, NR; }' \
     | bedtools intersect -sorted -c -a bins_chr22.bed.gz -b /dev/stdin -g genome.txt \
     | cut -f1-3,5 ) \
    | bgzip -c > ${s}_binned_counts.tab.gz
    tabix -p bed ${s}_binned_counts.tab.gz
done

# Joint depth matrix (rule samtoolsdepth_depth_profile_scatter + depth_profile_gather;
# depth_method=samtoolsdepth is the SCAN2 default). Not shipped; input to depth covariates.
printf "%s\n%s\n" $SC_BAM $BULK_BAM > bam_arg_file.txt
rm -f joint_depth_matrix.tab.gz joint_depth_matrix.tab.gz.tbi
(echo -n "#chr pos " | tr ' ' '\t' ;
 cat bam_arg_file.txt | samtools samples | cut -f1 | tr '\n' '\t' | sed -e 's/\t$//' ;
 echo "" ;
 samtools depth -a -f bam_arg_file.txt -r $CHROM --min-MQ 60 \
    --excl-flags UNMAP,SECONDARY,QCFAIL,DUP,SUPPLEMENTARY ) \
| bgzip -c > joint_depth_matrix.tab.gz
tabix -p vcf -S 1 joint_depth_matrix.tab.gz

# Covariate windows (rule sensitivity_covariates_chrom_bed).
awk -v c=$CHROM '$1 == c' genome.txt \
| bedtools makewindows -w 1000 -g /dev/stdin \
| awk 'BEGIN { OFS="\t";}  { print $1, $2+1, $3+1; }' \
| bgzip -c > covariate_windows.bed.gz

# Depth covariates (rule sensitivity_depth_covariates_scatter). Thresholds are
# identical in both legacy configs: snv/indel min sc dp 6, min bulk dp 11.
rm -f depth_covariates.tab.gz depth_covariates.tab.gz.tbi
( echo "#chr start end mean.sc.dp mean.bulk.dp bases.gt.snv.sc.min.dp bases.gt.snv.bulk.min.dp bases.gt.indel.sc.min.dp bases.gt.indel.bulk.min.dp" | tr " " "\t" ;
tabix --print-header joint_depth_matrix.tab.gz $CHROM \
| awk 'BEGIN { OFS="\t"; } \
    NR==1 { for (i = 1; i <= NF; ++i) { if ($i == bulk_sample) bcol=i; if ($i == sc_sample) scol=i; } } \
    NR>1 { print $1, $2, $2+1, $scol, $bcol, $scol >= 6, $bcol >= 11, $scol >= 6, $bcol >= 11; }' \
    bulk_sample=hunamp sc_sample=h25 \
| bedtools map -a covariate_windows.bed.gz -b /dev/stdin \
    -c 4,5,6,7,8,9 \
    -o mean,mean,sum,sum,sum,sum \
| awk 'BEGIN { OFS="\t"; } { $3=$3-1; print $0; }' ) \
| bgzip -c > depth_covariates.tab.gz
tabix -p bed depth_covariates.tab.gz



# Install into inst/extdata (one copy per test set; joint depth matrix is not shipped).
cd - > /dev/null
for td in legacy_tiny legacy_chr22; do
    for f in sc_binned_counts bulk_binned_counts gc_content_bins depth_covariates; do
        cp $OUT/$f.tab.gz inst/extdata/${td}_$f.tab.gz
        cp $OUT/$f.tab.gz.tbi inst/extdata/${td}_$f.tab.gz.tbi
    done
done
echo "intermediate files (incl. covariate_windows.bed.gz): $OUT"
