#!/bin/bash
# Convert the legacy phased VCFs to the phase_info table format read by
# annotate_gatk_phasing(). Same command as SCAN2 rule `phasing_tablefy`.
# Run from the repository root.
set -euo pipefail
cd inst/extdata
for td in legacy_tiny legacy_chr22; do
    (echo "#chr pos refnt altnt phasedgt" | tr ' ' '\t'
     bcftools query -f "%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n" ${td}_phased_all.vcf.gz) \
    | bgzip -c > ${td}_phase_info.tab.gz
    tabix -p vcf -S 1 ${td}_phase_info.tab.gz
done
