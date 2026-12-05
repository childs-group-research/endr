#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include <R_ext/Visibility.h>

extern "C" {
SEXP endr_prepare(SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP endr_plan_info(SEXP);
SEXP endr_plan_layout(SEXP);
SEXP endr_plan_bytes(SEXP);
SEXP endr_plan_alive(SEXP);
SEXP endr_rates(SEXP, SEXP, SEXP);

SEXP endr_segment(SEXP, SEXP, SEXP, SEXP);
SEXP endr_bound_segment();
SEXP endr_bind_segment(SEXP);
SEXP endr_segment_values(SEXP, SEXP, SEXP);
SEXP endr_segment_counts(SEXP);

void endr_rhs(int*, double*, double*, double*, double*, int*);
void endr_root_lsodar(int*, double*, double*, int*, double*, double*, int*);
void endr_root_radau(int*, double*, double*, int*, double*);

static const R_CMethodDef c_methods[] = {
    {"endr_rhs", (DL_FUNC) &endr_rhs, 6, NULL},
    {"endr_root_lsodar", (DL_FUNC) &endr_root_lsodar, 7, NULL},
    {"endr_root_radau", (DL_FUNC) &endr_root_radau, 5, NULL},
    {NULL, NULL, 0, NULL}
};

static const R_CallMethodDef call_methods[] = {
    {"endr_segment", (DL_FUNC) &endr_segment, 4},
    {"endr_bound_segment", (DL_FUNC) &endr_bound_segment, 0},
    {"endr_bind_segment", (DL_FUNC) &endr_bind_segment, 1},
    {"endr_segment_values", (DL_FUNC) &endr_segment_values, 3},
    {"endr_segment_counts", (DL_FUNC) &endr_segment_counts, 1},
    {"endr_prepare", (DL_FUNC) &endr_prepare, 5},
    {"endr_plan_info", (DL_FUNC) &endr_plan_info, 1},
    {"endr_plan_layout", (DL_FUNC) &endr_plan_layout, 1},
    {"endr_plan_bytes", (DL_FUNC) &endr_plan_bytes, 1},
    {"endr_plan_alive", (DL_FUNC) &endr_plan_alive, 1},
    {"endr_rates", (DL_FUNC) &endr_rates, 3},
    {NULL, NULL, 0}
};

void attribute_visible R_init_endr(DllInfo* dll) {
    R_registerRoutines(dll, c_methods, call_methods, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
}
}
