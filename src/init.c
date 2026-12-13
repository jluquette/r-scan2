/* Registers scan2's native routines with R, so .Call finds them directly
 * and does not search every loaded library for a matching symbol. */
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

extern SEXP laplace_approx_chunk_cpu(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
    SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);

static const R_CallMethodDef CallEntries[] = {
    {"laplace_approx_chunk_cpu", (DL_FUNC) &laplace_approx_chunk_cpu, 14},
    {NULL, NULL, 0}
};

void R_init_scan2(DllInfo *dll) {
    R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
}
