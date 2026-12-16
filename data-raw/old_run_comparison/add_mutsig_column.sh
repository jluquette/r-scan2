#!/bin/bash
# Add the mutation signature channel column (`mutsig`, after `altnt`) to a
# SCAN2 pipeline table (call_mutations/mmq60.tab.gz or mmq1.tab.gz), as the
# pipeline's `tablefy_sites` rule will once it runs the bcftools +mutsigs
# plugin (https://github.com/jluquette/bcftools-mutsigs). Whole-genome
# version of data-raw/mutsig_channels/add_mutsig_column.sh: it streams the
# table instead of holding it in memory, and writes a new file.
#
# A site's channel depends only on chr, pos, REF, ALT and the reference, so a
# sites-only VCF made from the table's first five columns gives the same
# labels as running the plugin on the BCF the table was made from.
#
# Needs bcftools built with the plugin (BCFTOOLS, BCFTOOLS_PLUGINS), bgzip
# and tabix, and the indexed reference FASTA the pipeline used.
#
# Usage: add_mutsig_column.sh in.tab.gz reference.fa out.tab.gz
set -euo pipefail
: "${BCFTOOLS:=bcftools}"
in=$1; fa=$2; out=$3
[ -e "$out" ] && { echo "$out already exists, please delete it first" >&2; exit 1; }
[ -e "$fa.fai" ] || { echo "$fa.fai not found; run samtools faidx $fa" >&2; exit 1; }
gzip -dc "$in" | head -1 | cut -f6 | grep -qx mutsig && { echo "$in already has a mutsig column" >&2; exit 1; }

channels=$(mktemp "${out}.channels.XXXXXX")
trap 'rm -f "$channels"' EXIT
{
    printf '##fileformat=VCFv4.2\n'
    awk '{ printf "##contig=<ID=%s,length=%s>\n", $1, $2 }' "$fa.fai"
    printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
    gzip -dc "$in" | awk 'BEGIN { OFS="\t" } NR > 1 { print $1, $2, ".", $4, $5, ".", ".", "." }'
} | "$BCFTOOLS" +mutsigs -Ou -- -f "$fa" --info \
  | "$BCFTOOLS" query -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/SBS96\t%INFO/ID83\n' > "$channels"

# The plugin keeps the table's row order, so join line by line (constant
# memory). Stop on any mismatch.
gzip -dc "$in" | awk 'BEGIN { FS=OFS="\t"; ch = ARGV[1]; ARGV[1] = "" }
    NR == 1 { $5 = $5 OFS "mutsig"; print; next }
    {   if ((getline line < ch) <= 0) { print "fewer channel rows than table rows" > "/dev/stderr"; exit 1 }
        split(line, c, "\t")
        if (c[1] != $1 || c[2] != $2 || c[3] != $4 || c[4] != $5) {
            print "table row " NR - 1 " does not match the channels" > "/dev/stderr"; exit 1 }
        $5 = $5 OFS ((c[5] != ".") ? c[5] : c[6]); print }
    END { if ((getline line < ch) > 0) { print "more channel rows than table rows" > "/dev/stderr"; exit 1 } }' "$channels" \
  | bgzip -c > "$out"
tabix -p vcf -S 1 "$out"
