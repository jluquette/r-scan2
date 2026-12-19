/* Registers scan2's native routines with R, so .Call finds them directly
 * and does not search every loaded library for a matching symbol. */
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

extern SEXP laplace_approx_chunk_cpu(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
    SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP infer_gp_sites(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP abmodel_logp_many(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP fdr_prior_fraction_embedded(SEXP, SEXP, SEXP, SEXP);
extern SEXP mut_model_pvs(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP cigar_emp_scores(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP callable_runs_regions(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP depth_table_regions(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP tabix_read_chunks(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP ab_logq(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP ab_fit_gradient(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP ab_kalman_predict(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);

static const R_CallMethodDef CallEntries[] = {
    {"laplace_approx_chunk_cpu", (DL_FUNC) &laplace_approx_chunk_cpu, 15},
    {"infer_gp_sites", (DL_FUNC) &infer_gp_sites, 10},
    {"abmodel_logp_many", (DL_FUNC) &abmodel_logp_many, 8},
    {"fdr_prior_fraction_embedded", (DL_FUNC) &fdr_prior_fraction_embedded, 4},
    {"mut_model_pvs", (DL_FUNC) &mut_model_pvs, 8},
    {"cigar_emp_scores", (DL_FUNC) &cigar_emp_scores, 7},
    {"callable_runs_regions", (DL_FUNC) &callable_runs_regions, 10},
    {"depth_table_regions", (DL_FUNC) &depth_table_regions, 6},
    {"tabix_read_chunks", (DL_FUNC) &tabix_read_chunks, 8},
    {"ab_logq", (DL_FUNC) &ab_logq, 8},
    {"ab_fit_gradient", (DL_FUNC) &ab_fit_gradient, 10},
    {"ab_kalman_predict", (DL_FUNC) &ab_kalman_predict, 7},
    {NULL, NULL, 0}
};

extern void scantk_r_init(void);

void R_init_scan2(DllInfo *dll) {
    scantk_r_init();
    R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
}
