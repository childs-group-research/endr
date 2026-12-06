#ifndef ENDR_BACKEND_H
#define ENDR_BACKEND_H

#define EIGEN_DONT_PARALLELIZE
#include <RcppEigen.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <vector>

namespace endr {
using Vec = Eigen::VectorXd;
using Mat = Eigen::MatrixXd;
using Sparse = Eigen::SparseMatrix<double, Eigen::RowMajor>;
using Indices = std::vector<int>;

enum class Feeding { bioenergetic, classic, linear };
enum class Growth { logistic, nutrient, mycorrhizal };
struct MycoPlan;

struct LinearCoefficientOverflow {};

struct Links {
    Indices consumer, resource;
    Vec preference, efficiency, attack, handling, consumption;
};

struct GroupedDiet {
    Indices offsets, prey;
    Vec weight, efficiency, row_weight, prey_efficiency;

    GroupedDiet(int species, const Links& links);
};

struct Plan {
    int species, pools, fungi = 0;
    int states() const { return species + pools + fungi; }
    Feeding feeding;
    Growth growth_law;
    std::shared_ptr<const MycoPlan> myco;
    Indices producers, consumers;
    std::unique_ptr<GroupedDiet> grouped;
    Sparse denominator_weights, gain_weights, loss_weights, signed_matrix;
    Vec intrinsic;
    Mat dense_matrix;
    double density = NA_REAL;
    bool dense_fallback = false;
    Vec growth, metabolism, mortality, capacity, mass, interference;
    Vec maximum, half_power, turnover, supply;
    double hill = 0;
    Mat concentration, nutrient_half;
    Sparse crowding, facilitation, competition, refuge, interference_layer;

    Plan(const Rcpp::List& plan, SEXP crowding, const Rcpp::List& exposure,
         const std::string& kernel, double dense_byte_limit);
    void prepare_dense(bool automatic, double byte_limit);
    void prepare_sparse(const Links& links);
};

inline SEXP plan_tag() { return Rf_install("endr_native_plan_v1"); }

inline Plan& checked_plan(SEXP ptr) {
    if (TYPEOF(ptr) != EXTPTRSXP || R_ExternalPtrTag(ptr) != plan_tag() ||
        R_ExternalPtrAddr(ptr) == nullptr)
        Rcpp::stop("Invalid or expired native model plan.");
    return *static_cast<Plan*>(R_ExternalPtrAddr(ptr));
}
}
#endif
