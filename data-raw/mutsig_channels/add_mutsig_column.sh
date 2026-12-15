#!/bin/bash
# Add the mutation signature channel column (`mutsig`, column 6, after `altnt`)
# to the test mmq60 and mmq1 tables, as the SCAN2 pipeline's `tablefy_sites`
# rule will once it runs the bcftools +mutsigs plugin
# (https://github.com/jluquette/bcftools-mutsigs).
#
# A site's channel depends only on chr, pos, REF, ALT and the reference, so a
# sites-only VCF made from a table's first five columns gives the same labels
# as running the plugin on the BCF the table was made from.
#
# Values are the plugin's VCF spelling: the SBS96 label for SNVs
# (`G[C>T]T`), the ID83 label for indels (`1_Del_C_0`), `.` for none.
# annotate_gatk() converts them to scan2's labels (`GCT:C>T`, `1:Del:C:0`).
#
# Needs bcftools built with the plugin (BCFTOOLS, BCFTOOLS_PLUGINS) and a
# FASTA of chr22 of each genome, made from the BSgenome packages the old
# labels came from:
#   Biostrings::writeXStringSet(setNames(Biostrings::DNAStringSet(
#       BSgenome.Hsapiens.1000genomes.hs37d5[["22"]]), "22"), "hs37d5_chr22.fa")
#   (and BSgenome.Hsapiens.UCSC.hg38[["chr22"]] as "chr22" for hg38_chr22.fa)
# then `samtools faidx` each.
#
# Usage, from the repository root:
#   add_mutsig_column.sh hs37d5_chr22.fa hg38_chr22.fa
set -euo pipefail
: "${BCFTOOLS:=bcftools}"
hs37d5_fa=$(realpath "$1"); hg38_fa=$(realpath "$2")
cd inst/extdata
for td in legacy_tiny legacy_chr22 hg38_tiny; do
    fa=$hs37d5_fa; [ $td = hg38_tiny ] && fa=$hg38_fa
    for mmq in mmq60 mmq1; do
        tab=${td}_${mmq}.tab.gz
        gzip -dc $tab | head -1 | cut -f6 | grep -qx mutsig && { echo "$tab already has mutsig"; continue; }
        {
            printf '##fileformat=VCFv4.2\n'
            awk '{ printf "##contig=<ID=%s,length=%s>\n", $1, $2 }' "$fa.fai"
            printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
            gzip -dc $tab | awk 'BEGIN { OFS="\t" } !/^#/ { print $1, $2, ".", $4, $5, ".", ".", "." }'
        } | "$BCFTOOLS" +mutsigs -Ou -- -f "$fa" --info \
          | "$BCFTOOLS" query -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/SBS96\t%INFO/ID83\n' > $tab.channels
        # Join by line: the plugin keeps the table's row order. Stop on any mismatch.
        gzip -dc $tab | awk 'BEGIN { FS=OFS="\t" }
            NR == FNR { k[FNR] = $1 FS $2 FS $3 FS $4; ch[FNR] = ($5 != ".") ? $5 : $6; n = FNR; next }
            FNR == 1 { $5 = $5 OFS "mutsig"; print; next }
            {   i = FNR - 1
                if (k[i] != $1 FS $2 FS $4 FS $5) { print "row " i " does not match the channels" > "/dev/stderr"; exit 1 }
                $5 = $5 OFS ch[i]; print }
            END { if (FNR - 1 != n) { print "row count differs" > "/dev/stderr"; exit 1 } }' $tab.channels - \
          | bgzip -c > $tab.new
        mv $tab.new $tab
        rm $tab.channels
        tabix -f -p vcf -S 1 $tab
    done
done
