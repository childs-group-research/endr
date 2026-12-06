#ifndef ENDR_MYCORRHIZA_H
#define ENDR_MYCORRHIZA_H

#include "backend.h"
#include <string>

namespace endr {
using CSC = Eigen::SparseMatrix<double>;
using RowMatrix = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
using AccessRow = std::vector<std::pair<int, double>>;

struct RouteGroup { int nutrient, first, end; };
struct AccessBlock { Indices stocks; Mat dense; CSC sparse; };

struct MycoPlan {
    int plants, fungi, actors, classes, stocks;
    Indices host, stock_class, owner, profile, begin_row, source;
    std::vector<Indices> partners;
    std::vector<RouteGroup> groups;
    std::vector<double> coefficient;
    std::vector<AccessBlock> blocks;
    Vec cap, fungal_growth, yield, loss, strength, threshold;
    bool selective = false, fallback = false;
    double occupancy;
    std::string layout;

    MycoPlan(const Rcpp::List& m, int nplants, int nfungi, int nstocks, double byte_limit,
             const std::string& request);
    void prepare_blocks(const std::vector<AccessRow>& rows);
    void pack(const std::vector<AccessRow>& rows, const Indices& representatives);
    std::size_t access_bytes() const;
    std::size_t plan_bytes() const;
    double scratch_bytes() const;
};

// A solver segment owns the state-dependent quantities. Two segments can reuse one plan.
struct MycoWork {
    RowMatrix available, scale, partner, root_only;
    Vec multiplier, limitation, uptake, demand, score, best, total, profile_values, actor_values, stock_values;

    explicit MycoWork(const MycoPlan& m);
    void evaluate(const Plan& p, const Vec& biomass, const double* stock, double* derivative);
    void forward(const MycoPlan& m, const double* stock);
    void reverse(const MycoPlan& m);
    void transfers(const Plan& p, const Vec& biomass, const double* fungus, double* derivative);
};
}
#endif
