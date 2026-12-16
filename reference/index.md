# Package index

## SCAN2 objects

Build a SCAN2 object for one single cell and run the pipeline steps on
it.

- [`SCAN2-class`](https://jluquette.github.io/r-scan2/reference/SCAN2-class.md)
  : The SCAN2 analysis object
- [`add_ab_fits()`](https://jluquette.github.io/r-scan2/reference/add_ab_fits.md)
  : Add allele balance model fits to a SCAN2 object
- [`add_binned_counts()`](https://jluquette.github.io/r-scan2/reference/add_binned_counts.md)
  : Add binned read counts to a SCAN2 object
- [`add_cigar_data()`](https://jluquette.github.io/r-scan2/reference/add_cigar_data.md)
  : Add CIGAR operation counts to a SCAN2 object
- [`add_depth_profile()`](https://jluquette.github.io/r-scan2/reference/add_depth_profile.md)
  : Add the depth profile to a SCAN2 object
- [`add_sensitivity_covariates()`](https://jluquette.github.io/r-scan2/reference/add_sensitivity_covariates.md)
  : Add the covariates for spatial sensitivity models
- [`call_mutations()`](https://jluquette.github.io/r-scan2/reference/call_mutations.md)
  : Call somatic mutations
- [`compute_ab_estimates()`](https://jluquette.github.io/r-scan2/reference/compute_ab_estimates.md)
  : Estimate the local allele balance at every site
- [`compute_ab_fits()`](https://jluquette.github.io/r-scan2/reference/compute_ab_fits.md)
  : Fit the allele balance model
- [`compute_excess_cigar_scores()`](https://jluquette.github.io/r-scan2/reference/compute_excess_cigar_scores.md)
  : Score sites for excess CIGAR operations
- [`compute_fdr()`](https://jluquette.github.io/r-scan2/reference/compute_fdr.md)
  : Compute the false discovery rate at every site
- [`compute_fdr_prior_data()`](https://jluquette.github.io/r-scan2/reference/compute_fdr_prior_data.md)
  : Estimate the data for FDR priors
- [`compute_models()`](https://jluquette.github.io/r-scan2/reference/compute_models.md)
  : Test every site against the mutation and artifact models
- [`compute_mutburden()`](https://jluquette.github.io/r-scan2/reference/compute_mutburden.md)
  [`compute_mutburden_helper()`](https://jluquette.github.io/r-scan2/reference/compute_mutburden.md)
  : Extrapolate genome-wide somatic mutation burdens
- [`compute_sensitivity_models()`](https://jluquette.github.io/r-scan2/reference/compute_sensitivity_models.md)
  : Model spatial sensitivity and estimate burden from it
- [`compute_static_filters()`](https://jluquette.github.io/r-scan2/reference/compute_static_filters.md)
  : Apply the static filters to every site
- [`concat()`](https://jluquette.github.io/r-scan2/reference/concat.md)
  : Join chunked SCAN2 objects
- [`get_rscan2_version()`](https://jluquette.github.io/r-scan2/reference/get_rscan2_version.md)
  : Version of the installed scan2 package
- [`make_scan()`](https://jluquette.github.io/r-scan2/reference/make_scan.md)
  : Create an empty SCAN2 object
- [`read_config()`](https://jluquette.github.io/r-scan2/reference/read_config.md)
  : Read a SCAN2 configuration file
- [`read_integrated_table()`](https://jluquette.github.io/r-scan2/reference/read_integrated_table.md)
  : Read the integrated table into a SCAN2 object
- [`update_static_filter_params()`](https://jluquette.github.io/r-scan2/reference/update_static_filter_params.md)
  : Change static filter parameters and redo the later steps

## Running the pipeline

Entry points used by the SCAN2 Snakemake pipeline.

- [`make_integrated_table()`](https://jluquette.github.io/r-scan2/reference/make_integrated_table.md)
  : Build the integrated table of all cells of an individual
- [`mutsig_rescue()`](https://jluquette.github.io/r-scan2/reference/mutsig_rescue.md)
  : Mutation signature-based rescue for a batch of cells
- [`run_chunked_pipeline()`](https://jluquette.github.io/r-scan2/reference/run_pipeline.md)
  [`run_pipeline()`](https://jluquette.github.io/r-scan2/reference/run_pipeline.md)
  : Run the SCAN2 analysis of one single cell

## Data access

Get calls, tables and model fits out of SCAN2 objects.

- [`ab_distn()`](https://jluquette.github.io/r-scan2/reference/ab_distn.md)
  [`helper_ab_distn()`](https://jluquette.github.io/r-scan2/reference/ab_distn.md)
  : Distribution of allele balance at germline heterozygous SNPs
- [`ab_fits()`](https://jluquette.github.io/r-scan2/reference/ab_fits.md)
  [`helper_ab_fits()`](https://jluquette.github.io/r-scan2/reference/ab_fits.md)
  : Allele balance model parameters
- [`abmodel_cov()`](https://jluquette.github.io/r-scan2/reference/abmodel_cov.md)
  [`helper_abmodel_cov()`](https://jluquette.github.io/r-scan2/reference/abmodel_cov.md)
  : Allele balance correlation between germline sites by distance
- [`analyzable_basepairs()`](https://jluquette.github.io/r-scan2/reference/analyzable_basepairs.md)
  [`helper_analyzable_basepairs()`](https://jluquette.github.io/r-scan2/reference/analyzable_basepairs.md)
  : Number of base pairs with enough depth to call mutations
- [`binned_counts()`](https://jluquette.github.io/r-scan2/reference/binned_counts.md)
  [`helper_binned_counts()`](https://jluquette.github.io/r-scan2/reference/binned_counts.md)
  : Binned read counts and copy number along the genome
- [`callstats()`](https://jluquette.github.io/r-scan2/reference/callstats.md)
  [`helper_callstats()`](https://jluquette.github.io/r-scan2/reference/callstats.md)
  : Calling statistics: sensitivity, analyzable genome and estimated FDR
- [`config()`](https://jluquette.github.io/r-scan2/reference/config.md)
  : Configuration used to make a SCAN2 object
- [`dat(`*`<SCAN2>`*`)`](https://jluquette.github.io/r-scan2/reference/dat.md)
  [`dat(`*`<summary.SCAN2>`*`)`](https://jluquette.github.io/r-scan2/reference/dat.md)
  [`dat(`*`<list>`*`)`](https://jluquette.github.io/r-scan2/reference/dat.md)
  [`helper_dat()`](https://jluquette.github.io/r-scan2/reference/dat.md)
  : Table of all candidate sites and their metrics
- [`dp_distn()`](https://jluquette.github.io/r-scan2/reference/dp_distn.md)
  [`helper_dp_distn()`](https://jluquette.github.io/r-scan2/reference/dp_distn.md)
  : Distribution of single cell read depth
- [`dptab()`](https://jluquette.github.io/r-scan2/reference/dptab.md) :
  Joint depth table of the single cell and bulk
- [`gc_bias()`](https://jluquette.github.io/r-scan2/reference/gc_bias.md)
  [`helper_gc_bias()`](https://jluquette.github.io/r-scan2/reference/gc_bias.md)
  : GC content bias of read depth
- [`mapd()`](https://jluquette.github.io/r-scan2/reference/mapd.md) :
  MAPD, a measure of amplification noise
- [`mean_coverage()`](https://jluquette.github.io/r-scan2/reference/mean_coverage.md)
  [`helper_mean_coverage()`](https://jluquette.github.io/r-scan2/reference/mean_coverage.md)
  : Mean sequencing depth of a single cell and its bulk
- [`mnv()`](https://jluquette.github.io/r-scan2/reference/mnv.md)
  [`helper_combine_mnv()`](https://jluquette.github.io/r-scan2/reference/mnv.md)
  [`helper_mnv()`](https://jluquette.github.io/r-scan2/reference/mnv.md)
  : Multi-nucleotide variants from adjacent SNV calls
- [`mutburden()`](https://jluquette.github.io/r-scan2/reference/mutburden.md)
  [`helper_mutburden()`](https://jluquette.github.io/r-scan2/reference/mutburden.md)
  : Somatic mutation burden per genome
- [`mutsig()`](https://jluquette.github.io/r-scan2/reference/mutsig.md)
  [`helper_mutsig()`](https://jluquette.github.io/r-scan2/reference/mutsig.md)
  : Mutation spectrum of the somatic calls
- [`name()`](https://jluquette.github.io/r-scan2/reference/name.md)
  [`amp()`](https://jluquette.github.io/r-scan2/reference/name.md)
  [`bulk()`](https://jluquette.github.io/r-scan2/reference/name.md)
  [`sex()`](https://jluquette.github.io/r-scan2/reference/name.md) :
  Sample names, amplification, bulk and sex of SCAN2 objects
- [`passing()`](https://jluquette.github.io/r-scan2/reference/passing.md)
  [`rescued()`](https://jluquette.github.io/r-scan2/reference/passing.md)
  [`all_calls()`](https://jluquette.github.io/r-scan2/reference/passing.md)
  : Somatic mutation calls
- [`rescue_candidates()`](https://jluquette.github.io/r-scan2/reference/rescue_candidates.md)
  [`helper_rescue_candidates()`](https://jluquette.github.io/r-scan2/reference/rescue_candidates.md)
  : Candidates for rescue by mutation signature
- [`shared()`](https://jluquette.github.io/r-scan2/reference/shared.md)
  : Mutations shared between cells
- [`target_fdr()`](https://jluquette.github.io/r-scan2/reference/target_fdr.md)
  : Target false discovery rate used to call mutations
- [`training()`](https://jluquette.github.io/r-scan2/reference/training.md)
  [`helper_training()`](https://jluquette.github.io/r-scan2/reference/training.md)
  : Germline heterozygous sites used to train the allele balance model
- [`version()`](https://jluquette.github.io/r-scan2/reference/version.md)
  : Package and pipeline versions that made a SCAN2 object

## Printing

- [`show(`*`<SCAN2>`*`)`](https://jluquette.github.io/r-scan2/reference/show_gatk.md)
  [`show_gatk()`](https://jluquette.github.io/r-scan2/reference/show_gatk.md)
  [`show_abmodel_training_sites()`](https://jluquette.github.io/r-scan2/reference/show_gatk.md)
  [`show_abmodel_params()`](https://jluquette.github.io/r-scan2/reference/show_gatk.md)
  [`show_abmodel_ab_distn()`](https://jluquette.github.io/r-scan2/reference/show_gatk.md)
  [`show_abmodel()`](https://jluquette.github.io/r-scan2/reference/show_gatk.md)
  [`show_mut_models()`](https://jluquette.github.io/r-scan2/reference/show_gatk.md)
  [`show_cigar_data()`](https://jluquette.github.io/r-scan2/reference/show_gatk.md)
  [`show_static_filters()`](https://jluquette.github.io/r-scan2/reference/show_gatk.md)
  [`show_fdr_prior()`](https://jluquette.github.io/r-scan2/reference/show_gatk.md)
  [`show_depth_profile()`](https://jluquette.github.io/r-scan2/reference/show_gatk.md)
  [`show_call_mutations()`](https://jluquette.github.io/r-scan2/reference/show_gatk.md)
  [`show_one_mutburden()`](https://jluquette.github.io/r-scan2/reference/show_gatk.md)
  [`show_mutburden()`](https://jluquette.github.io/r-scan2/reference/show_gatk.md)
  [`show_mutsig_rescue()`](https://jluquette.github.io/r-scan2/reference/show_gatk.md)
  [`show_spatial_sensitivity()`](https://jluquette.github.io/r-scan2/reference/show_gatk.md)
  : Print one section of a SCAN2 object

## Summary objects

Small summaries of SCAN2 objects, for analyses of many cells.

- [`approxify()`](https://jluquette.github.io/r-scan2/reference/approxify.md)
  [`unapproxify()`](https://jluquette.github.io/r-scan2/reference/approxify.md)
  [`approxify_to_density()`](https://jluquette.github.io/r-scan2/reference/approxify.md)
  : Store a distribution as a frequency table
- [`compress_dt()`](https://jluquette.github.io/r-scan2/reference/compress_dt.md)
  [`decompress_dt()`](https://jluquette.github.io/r-scan2/reference/compress_dt.md)
  : Compress tables stored in summary objects
- [`compress_spatial_sens()`](https://jluquette.github.io/r-scan2/reference/compress_spatial_sens.md)
  [`decompress_spatial_sens()`](https://jluquette.github.io/r-scan2/reference/compress_spatial_sens.md)
  [`compress_spatial_training()`](https://jluquette.github.io/r-scan2/reference/compress_spatial_sens.md)
  [`decompress_spatial_training()`](https://jluquette.github.io/r-scan2/reference/compress_spatial_sens.md)
  : Compress the spatial sensitivity tables of summary objects
- [`load_summary()`](https://jluquette.github.io/r-scan2/reference/load_summary.md)
  : Load saved summary objects
- [`summary(`*`<SCAN2>`*`)`](https://jluquette.github.io/r-scan2/reference/make_summary_scan2.md)
  [`make_summary_scan2()`](https://jluquette.github.io/r-scan2/reference/make_summary_scan2.md)
  : Summarize a SCAN2 object
- [`quantize_raw1()`](https://jluquette.github.io/r-scan2/reference/quantize_raw1.md)
  [`unquantize_raw1()`](https://jluquette.github.io/r-scan2/reference/quantize_raw1.md)
  [`quantize_raw2()`](https://jluquette.github.io/r-scan2/reference/quantize_raw1.md)
  [`unquantize_raw2()`](https://jluquette.github.io/r-scan2/reference/quantize_raw1.md)
  : Lossy compression of numeric vectors into bytes
- [`summarize_call_mutations_and_mutburden()`](https://jluquette.github.io/r-scan2/reference/summarize_call_mutations_and_mutburden.md)
  : Summarize calls and burden over a grid of calling parameters
- [`show(`*`<summary.SCAN2>`*`)`](https://jluquette.github.io/r-scan2/reference/summary.SCAN2-class.md)
  : The summary of a SCAN2 analysis

## Plotting

- [`plot_ab_distn()`](https://jluquette.github.io/r-scan2/reference/plot_ab_distn.md)
  [`helper_plot_ab_distn()`](https://jluquette.github.io/r-scan2/reference/plot_ab_distn.md)
  : Plot the allele balance distribution
- [`plot_abmodel_cov()`](https://jluquette.github.io/r-scan2/reference/plot_abmodel_cov.md)
  [`helper_plot_abmodel_cov()`](https://jluquette.github.io/r-scan2/reference/plot_abmodel_cov.md)
  : Plot allele balance correlation against distance
- [`plot_binned_counts()`](https://jluquette.github.io/r-scan2/reference/plot_binned_counts.md)
  [`helper_plot_binned_counts()`](https://jluquette.github.io/r-scan2/reference/plot_binned_counts.md)
  : Plot binned read depth and copy number along the genome
- [`plot_depth_profile()`](https://jluquette.github.io/r-scan2/reference/plot_depth_profile.md)
  [`helper_plot_depth_profile()`](https://jluquette.github.io/r-scan2/reference/plot_depth_profile.md)
  : Plot single cell depth against bulk depth
- [`plot_dp_distn()`](https://jluquette.github.io/r-scan2/reference/plot_dp_distn.md)
  [`helper_plot_dp_distn()`](https://jluquette.github.io/r-scan2/reference/plot_dp_distn.md)
  : Plot the single cell depth distribution
- [`plot_gc_bias()`](https://jluquette.github.io/r-scan2/reference/plot_gc_bias.md)
  [`helper_plot_gc_bias()`](https://jluquette.github.io/r-scan2/reference/plot_gc_bias.md)
  : Plot GC content bias of read depth
- [`plot_gp_confidence()`](https://jluquette.github.io/r-scan2/reference/plot_gp_confidence.md)
  : Draw an allele balance estimate with a confidence band
- [`plot_mapd()`](https://jluquette.github.io/r-scan2/reference/plot_mapd.md)
  [`helper_plot_mapd()`](https://jluquette.github.io/r-scan2/reference/plot_mapd.md)
  : Plot MAPD, a measure of amplification uniformity
- [`plot_mutburden()`](https://jluquette.github.io/r-scan2/reference/plot_mutburden.md)
  [`helper_plot_mutburden()`](https://jluquette.github.io/r-scan2/reference/plot_mutburden.md)
  : Plot how the target FDR changes the mutation burden
- [`plot_mutsig_rescue()`](https://jluquette.github.io/r-scan2/reference/plot_mutsig_rescue.md)
  [`helper_plot_mutsig_rescue()`](https://jluquette.github.io/r-scan2/reference/plot_mutsig_rescue.md)
  : Plot an overview of mutation signature-based rescue
- [`plot_region()`](https://jluquette.github.io/r-scan2/reference/plot_region.md)
  [`helper_plot_region()`](https://jluquette.github.io/r-scan2/reference/plot_region.md)
  : Plot the allele balance model around a site
- [`plot_sbs96()`](https://jluquette.github.io/r-scan2/reference/plot_sbs96.md)
  [`plot_id83()`](https://jluquette.github.io/r-scan2/reference/plot_sbs96.md)
  [`prehelper_plot_mutsig()`](https://jluquette.github.io/r-scan2/reference/plot_sbs96.md)
  [`helper_plot_mutsig()`](https://jluquette.github.io/r-scan2/reference/plot_sbs96.md)
  [`helper_plot_mutsig_one()`](https://jluquette.github.io/r-scan2/reference/plot_sbs96.md)
  : Plot SBS96 and ID83 mutation spectra
- [`plot_sensitivity()`](https://jluquette.github.io/r-scan2/reference/plot_sensitivity.md)
  [`helper_plot_sensitivity()`](https://jluquette.github.io/r-scan2/reference/plot_sensitivity.md)
  : Plot predicted against measured somatic sensitivity
- [`plot_sensitivity_covs()`](https://jluquette.github.io/r-scan2/reference/plot_sensitivity_covs.md)
  [`helper_plot_sensitivity_covs()`](https://jluquette.github.io/r-scan2/reference/plot_sensitivity_covs.md)
  : Plot somatic sensitivity along each covariate
- [`plot_shared()`](https://jluquette.github.io/r-scan2/reference/plot_shared.md)
  [`helper_plot_shared()`](https://jluquette.github.io/r-scan2/reference/plot_shared.md)
  : Plot mutations shared between cells
- [`plot_target_fdr_effect()`](https://jluquette.github.io/r-scan2/reference/plot_target_fdr_effect.md)
  [`helper_plot_target_fdr_effect()`](https://jluquette.github.io/r-scan2/reference/plot_target_fdr_effect.md)
  [`helper_plot_ideal_fdr_interpretation()`](https://jluquette.github.io/r-scan2/reference/plot_target_fdr_effect.md)
  : Plot how the target FDR changes the calls

## Sensitivity and mutation burden

- [`assess_covariate()`](https://jluquette.github.io/r-scan2/reference/assess_covariate.md)
  : Measured and predicted sensitivity by covariate value
- [`count_germline_sites_for_sens()`](https://jluquette.github.io/r-scan2/reference/count_germline_sites_for_sens.md)
  [`count_somatic_sites_for_sens()`](https://jluquette.github.io/r-scan2/reference/count_germline_sites_for_sens.md)
  : Count germline training sites and somatic calls per window
- [`estimate_burden_by_spatial_sensitivity()`](https://jluquette.github.io/r-scan2/reference/estimate_burden_by_spatial_sensitivity.md)
  : Experimental mutation burden estimates from spatial sensitivity
- [`experimental_mutburden_estimators()`](https://jluquette.github.io/r-scan2/reference/experimental_mutburden_estimators.md)
  [`compare_mutburden_estimators()`](https://jluquette.github.io/r-scan2/reference/experimental_mutburden_estimators.md)
  : Compare the experimental and standard mutation burden estimates
- [`model_somatic_sensitivity()`](https://jluquette.github.io/r-scan2/reference/model_somatic_sensitivity.md)
  : Model somatic sensitivity across the genome
- [`select_muttype_and_alleletype()`](https://jluquette.github.io/r-scan2/reference/select_muttype_and_alleletype.md)
  [`assess_predicted_somatic_sensitivity()`](https://jluquette.github.io/r-scan2/reference/select_muttype_and_alleletype.md)
  [`stratify_tiles_by_somatic_sensitivity()`](https://jluquette.github.io/r-scan2/reference/select_muttype_and_alleletype.md)
  : Spatial sensitivity by predicted sensitivity stratum
- [`sim_negbin_estimator()`](https://jluquette.github.io/r-scan2/reference/sim_negbin_estimator.md)
  [`poisson_estimator()`](https://jluquette.github.io/r-scan2/reference/sim_negbin_estimator.md)
  [`negbin_estimator()`](https://jluquette.github.io/r-scan2/reference/sim_negbin_estimator.md)
  [`mean_estimator()`](https://jluquette.github.io/r-scan2/reference/sim_negbin_estimator.md)
  : Experimental mutation burden estimators from sensitivity strata
- [`somatic_sensitivity()`](https://jluquette.github.io/r-scan2/reference/somatic_sensitivity.md)
  : Genome-wide somatic sensitivity summary

## Mutation signatures and signature-based rescue

- [`artifact_signatures`](https://jluquette.github.io/r-scan2/reference/artifact_signatures.md)
  [`snv.artifact.signature.v3`](https://jluquette.github.io/r-scan2/reference/artifact_signatures.md)
  [`indel.artifact.signature.v1`](https://jluquette.github.io/r-scan2/reference/artifact_signatures.md)
  : Artifact mutation signatures for signature-based rescue
- [`as_spectrum()`](https://jluquette.github.io/r-scan2/reference/as_spectrum.md)
  : Count mutation signature channels into a spectrum
- [`compute_filter_reasons()`](https://jluquette.github.io/r-scan2/reference/compute_filter_reasons.md)
  : Reasons each site was or was not called
- [`get_high_quality_mutations()`](https://jluquette.github.io/r-scan2/reference/get_high_quality_mutations.md)
  : High quality mutations for building the true mutation signature
- [`get_sig_score()`](https://jluquette.github.io/r-scan2/reference/get_sig_score.md)
  : Score mutation channels as true or artifact by signature fitting
- [`mutsig_rescue_one()`](https://jluquette.github.io/r-scan2/reference/mutsig_rescue_one.md)
  : Rescue mutations in one cell by mutation signature
- [`reduce_table()`](https://jluquette.github.io/r-scan2/reference/reduce_table.md)
  : Candidate sites for mutation signature rescue
- [`sbs96()`](https://jluquette.github.io/r-scan2/reference/sbs96.md)
  [`is_sbs96()`](https://jluquette.github.io/r-scan2/reference/sbs96.md)
  [`id83()`](https://jluquette.github.io/r-scan2/reference/sbs96.md)
  [`is_id83()`](https://jluquette.github.io/r-scan2/reference/sbs96.md)
  : Mutation signature channel factors (SBS96 and ID83)
- [`sig_homogeneity_test()`](https://jluquette.github.io/r-scan2/reference/sig_homogeneity_test.md)
  [`sig_homogeneity_test_vs_sig()`](https://jluquette.github.io/r-scan2/reference/sig_homogeneity_test.md)
  : Test whether a cell's mutation spectrum fits the true signature

## Parameter sweeps

See how calls and burdens change with calling parameters.

- [`vary_get_metrics()`](https://jluquette.github.io/r-scan2/reference/vary_get_metrics.md)
  [`vary_get_calls()`](https://jluquette.github.io/r-scan2/reference/vary_get_metrics.md)
  : Call counts and burden of a parameter setting
- [`vary_static_filter_param()`](https://jluquette.github.io/r-scan2/reference/vary_static_filter_param.md)
  : Sweep a static filter parameter
- [`vary_target_fdr()`](https://jluquette.github.io/r-scan2/reference/vary_target_fdr.md)
  : Sweep the target FDR

## Shared mutations

- [`shared_classifier()`](https://jluquette.github.io/r-scan2/reference/shared_classifier.md)
  : Classify mutations as shared or private between two cells

## Permutations

- [`bedtools_permute()`](https://jluquette.github.io/r-scan2/reference/bedtools_permute.md)
  : Random genome positions within callable regions
- [`concat_perms()`](https://jluquette.github.io/r-scan2/reference/concat_perms.md)
  : Concatenate permutations made in chunks
- [`make_perms()`](https://jluquette.github.io/r-scan2/reference/make_perms.md)
  : Make permutations of a set of mutations
- [`make_snv_perms_helper()`](https://jluquette.github.io/r-scan2/reference/make_snv_perms_helper.md)
  [`make_indel_perms_helper()`](https://jluquette.github.io/r-scan2/reference/make_snv_perms_helper.md)
  : Generate random SNV or indel sites with a given spectrum (removed)
- [`select_perms()`](https://jluquette.github.io/r-scan2/reference/select_perms.md)
  : Select random sites that match a mutation spectrum

## Allele balance model, Gaussian process fitting

- [`K_func()`](https://jluquette.github.io/r-scan2/reference/K_func.md)
  : Covariance function of the allele balance model
- [`infer_gp_block()`](https://jluquette.github.io/r-scan2/reference/infer_gp1.md)
  [`infer_gp()`](https://jluquette.github.io/r-scan2/reference/infer_gp1.md)
  [`infer_gp1()`](https://jluquette.github.io/r-scan2/reference/infer_gp1.md)
  : Estimate allele balance at candidate sites

## Allele balance model, estimates at candidate sites

- [`approx_abmodel_covariance()`](https://jluquette.github.io/r-scan2/reference/approx_abmodel_covariance.md)
  : Empirical correlation of allele balance between neighboring SNPs
- [`compute_nearest()`](https://jluquette.github.io/r-scan2/reference/compute_nearest.md)
  : Distance from each mutation to the nearest other mutation

## Mutation models and FDR

- [`dreads()`](https://jluquette.github.io/r-scan2/reference/dreads.md)
  : Probability of the number of alt reads given an allele balance
  estimate
- [`mut_model_tables()`](https://jluquette.github.io/r-scan2/reference/mut_model_tables.md)
  : Read count distributions under the mutation and artifact models

## CIGAR filters

## Depth and callable regions

## Copy number (binned counts)

- [`collapse_binned_counts()`](https://jluquette.github.io/r-scan2/reference/collapse_binned_counts.md)
  : Merge adjacent bins of a binned count table
- [`compute_mapd()`](https://jluquette.github.io/r-scan2/reference/compute_mapd.md)
  [`compute_mapds()`](https://jluquette.github.io/r-scan2/reference/compute_mapd.md)
  : Median absolute pairwise difference (MAPD) of binned read depth
- [`gc_correct()`](https://jluquette.github.io/r-scan2/reference/gc_correct.md)
  : Correct binned read counts for GC bias
- [`mimic_ginkgo()`](https://jluquette.github.io/r-scan2/reference/mimic_ginkgo.md)
  : Integer copy numbers as Ginkgo assigns them
- [`process_binned_counts()`](https://jluquette.github.io/r-scan2/reference/process_binned_counts.md)
  : Copy number profile of a single cell
- [`read_binned_counts()`](https://jluquette.github.io/r-scan2/reference/read_binned_counts.md)
  : Read binned read counts with GC content
- [`segment_cbs()`](https://jluquette.github.io/r-scan2/reference/segment_cbs.md)
  : Segment binned read depth with circular binary segmentation

## Genomes and regions

- [`analysis_set_tiling()`](https://jluquette.github.io/r-scan2/reference/analysis_set_tiling.md)
  [`analysis_set_tiling_helper()`](https://jluquette.github.io/r-scan2/reference/analysis_set_tiling.md)
  : Tile the analyzed regions into fixed-width windows
- [`analysis_set_tiling_for_parallelization()`](https://jluquette.github.io/r-scan2/reference/analysis_set_tiling_for_parallelization.md)
  [`analysis_set_tiling_for_parallelization_helper()`](https://jluquette.github.io/r-scan2/reference/analysis_set_tiling_for_parallelization.md)
  : Tile the analyzed regions for parallel processing
- [`genome_string_to_chroms()`](https://jluquette.github.io/r-scan2/reference/genome_string_to_chroms.md)
  : Chromosome names of a genome, by group
- [`genome_string_to_seqinfo_object()`](https://jluquette.github.io/r-scan2/reference/genome_string_to_seqinfo_object.md)
  : Sequence information for a supported genome
- [`genome_string_to_tiling()`](https://jluquette.github.io/r-scan2/reference/genome_string_to_tiling.md)
  : Tile a whole genome into fixed-width windows
- [`get_gbp_by_genome()`](https://jluquette.github.io/r-scan2/reference/get_gbp_by_genome.md)
  : Diploid autosomal genome size, in billions of base pairs
- [`haploid_chroms()`](https://jluquette.github.io/r-scan2/reference/haploid_chroms.md)
  [`get_autosomes()`](https://jluquette.github.io/r-scan2/reference/haploid_chroms.md)
  [`get_sex_chroms()`](https://jluquette.github.io/r-scan2/reference/haploid_chroms.md)
  : Chromosome sets of a SCAN2 analysis

## Reading input tables

- [`chunked_fread()`](https://jluquette.github.io/r-scan2/reference/chunked_fread.md)
  : Parse text lines into a data.table in chunks
- [`read_tabix_header()`](https://jluquette.github.io/r-scan2/reference/read_tabix_data.md)
  [`tabix_read_only_cols()`](https://jluquette.github.io/r-scan2/reference/read_tabix_data.md)
  [`read_tabix_data()`](https://jluquette.github.io/r-scan2/reference/read_tabix_data.md)
  : Read a tabix-indexed table into a data.table

## Writing files

- [`helper_vcf_header()`](https://jluquette.github.io/r-scan2/reference/write_vcf.md)
  [`helper_build_info_string()`](https://jluquette.github.io/r-scan2/reference/write_vcf.md)
  [`write_vcf()`](https://jluquette.github.io/r-scan2/reference/write_vcf.md)
  [`helper_write_vcf()`](https://jluquette.github.io/r-scan2/reference/write_vcf.md)
  : Write SCAN2 results as a VCF file

## Testing

- [`example_scan2()`](https://jluquette.github.io/r-scan2/reference/example_scan2.md)
  : Small SCAN2 objects for examples
- [`test_output()`](https://jluquette.github.io/r-scan2/reference/test_output.md)
  : Compare test pipeline results with the original SCAN-SNV calls
- [`testpipe()`](https://jluquette.github.io/r-scan2/reference/testpipe.md)
  : Run the SCAN2 pipeline on a shipped test data set
