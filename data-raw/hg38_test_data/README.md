# hg38 test data (`inst/extdata/hg38_tiny_*`)

`hg38_tiny` exercises the parts of the package that depend on the genome:
the `hg38` genome object, `chr`-prefixed contig names, and the hg38 BSgenome
and SigProfilerMatrixGenerator GRCh38 reference used to build integrated
tables. It has the same cells and region size as `legacy_tiny`:
single cell **h25** (MDA), bulk **hunamp**, chr22:30-32 Mb.

The data is meant for tests only. The reads were realigned without
best-practice care (no BQSR, singletons dropped), and the cross-sample panel
has one donor. There are no original SCAN-SNV calls for hg38, so
`test.output()` does not apply; `tests/testthat/test-baselines.R` compares
`testpipe("hg38_tiny")` with recorded baselines in both modes.

## How it was made

1. **Alignment.** The chr22 BAMs used for the legacy sets (b37 + decoy:
   `hunamp`, `il-11` = h24, `il-12` = h25) were converted back to reads and
   aligned to the Broad hg38 reference (`Homo_sapiens_assembly38.fasta`, the
   Broad bwa index): `samtools collate | samtools fastq -F 0x900 |
   bwa mem -Y -R <original @RG> | samtools fixmate -m | samtools sort`, then
   Picard MarkDuplicates. Read groups are unchanged. Tools: bwa 0.7.19,
   samtools 1.25, Picard 3.5.0.
2. **Cross-sample panel.** parklab/SCAN2 (f0c8f3f) `scan2 makepanel` on
   hunamp (bulk), h24 and h25 (MDA), one donor, `--gatk gatk4_joint`,
   chr22:16-50 Mb in 1 Mb regions.
3. **Mutation calling.** parklab/SCAN2 `scan2 call_mutations` for h25 vs
   hunamp: `--gatk gatk4_joint --genome hg38 --phaser eagle` (Eagle 2.4.1,
   1000 Genomes chr22 panel, `genetic_map_hg38_withX.txt.gz`), the panel from
   step 2, dbSNP b151 common (chr22, `chr` prefix added), sex female. The AB
   model search was made smaller than the default
   (`--abmodel-hsnp-tile-size 100 --abmodel-samples-per-step 1000
   --abmodel-refine-steps 2`). The pipeline ran this package's `modernize`
   branch.
4. **Test set.** `build_hg38_tiny.sh` copies the pipeline's inputs to
   `run.pipeline()` into `inst/extdata`, keeping per-site tables for
   chr22:30-32 Mb and bin tables for all of chr22 (as for `legacy_tiny`).
   `hg38_tiny_config.yaml` uses the run's parameters with
   `mimic_legacy: true`, like the legacy configs; `testpipe(legacy=FALSE)`
   switches it off.
5. **Integrated tables.** Built from the test set with
   `../legacy_test_data/rebuild_integrated_table.R hg38_tiny .` (legacy mode)
   and `../legacy_test_data/build_production_integrated_table.R hg38_tiny .`
   (production mode), on x86-64 like the baselines: `bulk.binom.prob`
   differs in the last bit on arm64, and the baseline tests compare the
   prebuilt tables' results exactly.

| File | Pipeline output |
|---|---|
| `mmq60`, `mmq1`, `phase_info` | `call_mutations/{mmq60,mmq1,phase_info}.tab.gz` |
| `cross_sample_panel` | makepanel `panel/panel.tab.gz` |
| `sc_combined_4_files_cigars`, `bulk_combined_4_files_cigars` | `call_mutations/{h25,hunamp}/cigars.tab.gz` |
| `cigardata` | `call_mutations/h25/cigardata.tab.gz` |
| `sc_binned_counts`, `bulk_binned_counts` | `depth_profile/binned_counts/{h25,hunamp}.tab.gz` |
| `gc_content_bins` | SCAN2 `resources/binned_counts/hg38/gc_content.tab.gz` |
| `abmodel_covariates`, `depth_covariates` | `call_mutations/h25/{abmodel,depth}_covariates.tab.gz` |
| `fits.rda` | `ab_model/h25/fits.rda` |
| `sc_dptab.rda` | `depth_profile/h25_depth_table.rda` |

## SCAN2 pipeline problems found on the way

Worked around in the local install only; parklab/SCAN2 is unchanged. To fix
there:

- `bin/scan2`: `warning()` exits with status 1, so `scan2 validate` fails on
  the single-donor makepanel warning.
- `scan2 validate` requires Eagle panels for chr1-22 and chrX even when only
  some chromosomes are analyzed.
- `scan2 config --resources` defaults to `<prefix>/lib/scan2`, but
  `recipes/scan2/build.sh` installs the resources in
  `<prefix>/lib/scan2/resources`.
- `recipes/scan2/build.sh` does not install `scripts/*.awk`
  (`summarize_depth_scatter.awk` is needed), and the recipe does not list
  GNU awk, which the depth rules need.
- `scripts/summarize_depth_gather.R` requires at least two depth tables, so
  an analysis of one chromosome cannot finish.
- The README's hg38 reference URLs
  (`storage.googleapis.com/genomics-public-data/...`) return 403; the same
  files are in `gcp-public-data--broad-references/hg38/v0`.
