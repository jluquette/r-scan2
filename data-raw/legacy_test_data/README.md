# Legacy test data (`inst/extdata/legacy_{tiny,chr22}_*`)

The `legacy_tiny` (chr22:30-32 Mb) and `legacy_chr22` (all of chr22) test sets
run the full `run_pipeline()` for single cell **h25** (MDA) and bulk **hunamp**
with `mimic_legacy: true`, and `test_output()` compares the result to the
original SCAN-SNV calls (`*_snv_somatic_genotypes.rda`,
`*_indel_somatic_genotypes.rda`).

Several files fell out of step with the code during 2024 and were regenerated
in December 2026. This file records what changed and how to regenerate them.
Wherever possible the commands are the ones used by the parklab/SCAN2
Snakemake pipeline; the rule or script is named for each file.

## Inputs used to regenerate

| Input | Source |
|---|---|
| h25 BAM | `il-12.chr22.bam` (read group `SM:h25`), aligned to human_g1k_v37_decoy |
| hunamp BAM | `hunamp.chr22.bam` (`SM:hunamp`) |
| Bins, GC content | parklab/SCAN2 `resources/binned_counts/hs37d5/` |
| SigProfilerMatrixGenerator reference | GRCh37 (`genInstall.install('GRCh37')`) |
| Tools | samtools 1.25, bcftools 1.24, htslib 1.25, bedtools 2.31.1, GNU awk 5.4 |

## Changes

| File(s) | Change | Why |
|---|---|---|
| `*_config.yaml` | `gatk_regions` renamed `analysis_regions`; added `amplification: {h25: MDA}` | Renamed in 1c22c5a (2024-02); amplification required since 42e76ea (2024-03) |
| `*_phased_all.vcf.gz` replaced by `*_phase_info.tab.gz` | 5-column table `chr pos refnt altnt phasedgt` | `annotate_gatk_phasing()` reads this format since 6828c10 (2024-03). Made with the SCAN2 rule `phasing_tablefy` (`bcftools query`); see `convert_phasing.sh` |
| `*_integrated_table.tab.gz`, `*_resampling_details.rda` | Rebuilt with `make_integrated_table()` | Old tables predate 05270c8 (2024-03) and had a wrong `tcells` value (1 where `talt` = 0) at 97 (tiny) / 3,439 (chr22) sites. See `rebuild_integrated_table.R` |
| `*_sc_dptab.rda` | Added `dptabs.sex <- list()` | Required since b0ef0cb (2024-03). Production writes an empty list when the analysis regions contain no sex chromosomes. `dptab` and `clamp.dp` unchanged |
| `*_cigardata.tab.gz` | Regenerated with SCAN2 `scripts/pregenotyping.R` | Old file lacked the `id.score*`/`hs.score*` columns that production writes, so all excess-CIGAR scores were NaN. Count columns are unchanged |
| `*_sc_binned_counts.tab.gz`, `*_bulk_binned_counts.tab.gz`, `*_gc_content_bins.tab.gz` | New | `run_pipeline()` inputs since b0ef0cb. SCAN2 rule `binned_counts_profile`; restricted to chr22 bins to keep the package small |
| `*_depth_covariates.tab.gz` | New | Since 1bc5ce7 (2024-04). SCAN2 rules `samtoolsdepth_depth_profile_scatter`, `sensitivity_covariates_chrom_bed`, `sensitivity_depth_covariates_scatter` |
| `*_abmodel_covariates.tab.gz` | New | Since 1bc5ce7. SCAN2 `snakemake/scripts/abmodel_covariates.R` |
| `*_mmq60.tab.gz`, `*_mmq1.tab.gz` | Added `mutsig` as column 6 (plan Phase 9) | Signature channels now come from the bcftools +mutsigs plugin in the pipeline instead of BSgenome and SigProfilerMatrixGenerator in R. Labels identical to the old ones at every site. See `data-raw/mutsig_channels/add_mutsig_column.sh` (also used for `hg38_tiny`) |

Binned counts, GC content and depth covariates cover all of chr22 (as SCAN2
does for `config['chrs']`) and are identical for both test sets; a copy is
kept per set because `testpipe()` names files by test set.

## Regenerating

Run from the repository root with scan2 installed from this checkout, in this order:

1. `convert_phasing.sh`
2. `Rscript rebuild_integrated_table.R legacy_tiny .` (and `legacy_chr22`)
3. `pregenotyping.R` from parklab/SCAN2 for each set (see `regenerate_cigardata.sh`)
4. `gen_depth_inputs.sh <h25.bam> <hunamp.bam> <SCAN2 resources dir>`
5. `Rscript abmodel_covariates.R legacy_tiny . <dir printed by step 4>` (and `legacy_chr22`)

`awk` must be GNU awk: macOS awk cannot parse the depth-covariate program.
The shell scripts here assume paths without spaces.
