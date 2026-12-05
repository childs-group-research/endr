#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include <R_ext/Visibility.h>

extern "C" {
SEXP endr_prepare(SEXP, SEXP, SEXP);
SEXP endr_plan_layout(SEXP);
SEXP endr_rates(SEXP, SEXP, SEXP);

static const R_CallMethodDef call_methods[] = {
    {"endr_prepare", (DL_FUNC) &endr_prepare, 3},
    {"endr_plan_layout", (DL_FUNC) &endr_plan_layout, 1},
    {"endr_rates", (DL_FUNC) &endr_rates, 3},
    {NULL, NULL, 0}
};

void attribute_visible R_init_endr(DllInfo* dll) {
    R_registerRoutines(dll, NULL, call_methods, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
}
}
