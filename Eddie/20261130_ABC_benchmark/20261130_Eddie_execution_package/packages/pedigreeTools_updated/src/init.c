#include "pedigree.h"
#include <R_ext/Rdynload.h>

extern SEXP _pedigreeTools_inbreedingMeta(SEXP, SEXP);
extern SEXP gx_valid_bed(SEXP, SEXP);
extern SEXP gx_available_memory(void);
extern SEXP gx_center_block(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);

static const R_CallMethodDef CallEntries[] = {
    {"pedigree_chol", (DL_FUNC) &pedigree_chol, 2},
    {"pedigree_inbreeding", (DL_FUNC) &pedigree_inbreeding, 1},
    {"_pedigreeTools_inbreedingMeta", (DL_FUNC) &_pedigreeTools_inbreedingMeta, 2},
    {"gx_valid_bed", (DL_FUNC) &gx_valid_bed, 2},
    {"gx_available_memory", (DL_FUNC) &gx_available_memory, 0},
    {"gx_center_block", (DL_FUNC) &gx_center_block, 6},
    {NULL, NULL, 0}
};

void R_init_pedigreeTools(DllInfo *dll)
{
    R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
}
