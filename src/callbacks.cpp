#include "rates.h"

namespace {
using namespace endr;

struct Segment {
    const Plan& plan;
    Indices live, active;
    Vec thresholds, start_gap, slopes;
    Workspace work;
    double calls = 0, root_calls = 0;

    Segment(const Plan& p, SEXP mask, SEXP initial, SEXP limits)
        : plan(p), live(Rcpp::as<Indices>(mask)), thresholds(Rcpp::as<Vec>(limits)),
          start_gap(p.species), slopes(p.species + p.pools), work(p.species) {
        Rcpp::NumericVector y(initial);
        if (static_cast<int>(live.size()) != p.species || y.size() != slopes.size() ||
            (thresholds.size() && thresholds.size() != p.species))
            Rcpp::stop("Invalid native segment dimensions.");
        for (int i = 0; i < p.species; ++i) {
            if (live[i] != 0 && live[i] != 1) Rcpp::stop("Invalid live species mask.");
            if (thresholds.size() && live[i]) {
                active.push_back(i);
                start_gap[i] = y[i] - thresholds[i];
                if (!(start_gap[i] > 0) || !std::isfinite(thresholds[i]) || thresholds[i] < 0)
                    Rcpp::stop("A live species must start above its extinction threshold.");
            }
        }
    }

    void roots(const double* state, double* values) {
        evaluate(plan, live, work, state, slopes.data());
        for (std::size_t k = 0; k < active.size(); ++k) {
            int i = active[k];
            double gap = state[i] - thresholds[i], slope = slopes[i];
            double scale = std::max({std::abs(gap), std::min(std::abs(slope), start_gap[i]),
                                     std::numeric_limits<double>::min()});
            values[k] = gap >= 0 && slope >= 0 ? 1.0 : gap / scale;
        }
    }
};

SEXP segment_tag() { return Rf_install("endr_native_segment_v1"); }
Segment& segment(SEXP ptr) {
    if (TYPEOF(ptr) != EXTPTRSXP || R_ExternalPtrTag(ptr) != segment_tag() || !R_ExternalPtrAddr(ptr))
        Rcpp::stop("Invalid or expired native solver segment.");
    return *static_cast<Segment*>(R_ExternalPtrAddr(ptr));
}

// The R caller roots the owner and restores the previous binding on unwind.
thread_local Segment* current = nullptr;
thread_local SEXP owner = nullptr;

void root_callback(int neq, const double* y, int ng, double* output) {
    if (!current || neq != current->slopes.size() || ng != static_cast<int>(current->active.size())) {
        std::fill_n(output, ng, std::numeric_limits<double>::quiet_NaN());
        return;
    }
    ++current->root_calls;
    current->roots(y, output);
}
}

extern "C" {
SEXP endr_segment(SEXP pointer, SEXP live, SEXP initial, SEXP threshold) {
    BEGIN_RCPP
    Rcpp::XPtr<Segment> result(new Segment(endr::checked_plan(pointer), live, initial, threshold),
                               true, segment_tag(), pointer);
    return result;
    END_RCPP
}

SEXP endr_bound_segment() { return owner ? owner : R_NilValue; }

SEXP endr_bind_segment(SEXP ptr) {
    BEGIN_RCPP
    current = Rf_isNull(ptr) ? nullptr : &segment(ptr);
    owner = ptr;
    return R_NilValue;
    END_RCPP
}

SEXP endr_segment_values(SEXP ptr, SEXP state, SEXP roots) {
    BEGIN_RCPP
    auto& s = segment(ptr);
    Rcpp::NumericVector y(state);
    if (y.size() != s.slopes.size()) Rcpp::stop("Invalid native state dimensions.");
    bool want_roots = Rcpp::as<bool>(roots);
    Rcpp::NumericVector result(want_roots ? s.active.size() : y.size());
    if (want_roots) s.roots(y.begin(), result.begin());
    else endr::evaluate(s.plan, s.live, s.work, y.begin(), result.begin());
    return result;
    END_RCPP
}

SEXP endr_segment_counts(SEXP ptr) {
    BEGIN_RCPP
    auto& s = segment(ptr);
    return Rcpp::NumericVector::create(Rcpp::_["rhs"] = s.calls, Rcpp::_["root"] = s.root_calls);
    END_RCPP
}

void endr_rhs(int* neq, double*, double* y, double* dy, double*, int*) {
    if (!current || *neq != current->slopes.size()) {
        std::fill_n(dy, *neq, std::numeric_limits<double>::quiet_NaN());
        return;
    }
    ++current->calls;
    endr::evaluate(current->plan, current->live, current->work, y, dy);
}

void endr_root_lsodar(int* neq, double*, double* y, int* ng, double* g, double*, int*) {
    root_callback(*neq, y, *ng, g);
}

void endr_root_radau(int* neq, double*, double* y, int* ng, double* g) {
    root_callback(*neq, y, *ng, g);
}
}
