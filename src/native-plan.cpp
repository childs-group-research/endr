#include "backend.h"
#include "mycorrhiza.h"

namespace endr {

static Vec vector_field(const Rcpp::List& data, const char* name, int size) {
    Vec values = Rcpp::as<Vec>(data[name]);
    if (values.size() != size || !values.allFinite())
        Rcpp::stop("Invalid native vector '%s'.", name);
    return values;
}

static Indices indices(SEXP field, int size) {
    Indices result = Rcpp::as<Indices>(field);
    for (int& index : result) {
        if (index < 1 || index > size) Rcpp::stop("Invalid native species index.");
        --index;
    }
    return result;
}

static Mat nutrient_matrix(const Rcpp::List& parameters, const char* name, int rows, int cols) {
    Mat value = Rcpp::as<Mat>(parameters[name]);
    if (value.rows() != rows || value.cols() != cols || !value.allFinite())
        Rcpp::stop("Invalid producer-by-nutrient matrix '%s'.", name);
    return value;
}

static Sparse sparse_matrix(SEXP object, int size) {
    const auto source = Rcpp::as<Eigen::Map<Eigen::SparseMatrix<double>>>(object);
    if (source.rows() != size || source.cols() != size) Rcpp::stop("Invalid native matrix dimensions.");
    return Sparse(source);
}

Plan::Plan(const Rcpp::List& plan, SEXP crowd, const Rcpp::List& exposure,
           const std::string& kernel, double dense_byte_limit) {
    species = Rf_length(plan["labels"]);
    pools = Rf_length(plan["nutrient_labels"]);
    const std::string law = Rcpp::as<std::string>(plan["growth"]);
    if (law == "logistic_growth") growth_law = Growth::logistic;
    else if (law == "nutrient_intake") growth_law = Growth::nutrient;
    else if (law == "mycorrhizal_intake") growth_law = Growth::mycorrhizal;
    else Rcpp::stop("Unknown native growth law.");
    std::string response = Rcpp::as<std::string>(plan["response"]);
    if (response == "bioenergetic_response") feeding = Feeding::bioenergetic;
    else if (response == "classic_response") feeding = Feeding::classic;
    else if (response == "linear_response") feeding = Feeding::linear;
    else Rcpp::stop("Unknown native feeding law.");
    Links links;
    producers = indices(plan["producer"], species);
    links.consumer = indices(plan["consumer"], species);
    links.resource = indices(plan["resource"], species);
    int edges = links.consumer.size();
    if (links.resource.size() != links.consumer.size()) Rcpp::stop("Mismatched feeding indices.");
    consumers = links.consumer;
    std::sort(consumers.begin(), consumers.end());
    consumers.erase(std::unique(consumers.begin(), consumers.end()), consumers.end());
    links.preference = vector_field(plan, "preference", edges);
    links.efficiency = vector_field(plan, "efficiency", edges);

    Rcpp::List p = plan["parameters"];
    growth = vector_field(p, "growth_rate", species);
    mortality = vector_field(p, "mortality", species);
    metabolism = vector_field(p, "metabolism", species);
    if (growth_law != Growth::logistic) {
        int classes = pools;
        if (growth_law == Growth::mycorrhizal) {
            fungi = Rf_length(plan["fungal_labels"]);
            if (static_cast<double>(species) + pools + fungi > std::numeric_limits<int>::max())
                Rcpp::stop("Too many native states.");
            Rcpp::List m = plan["myco"];
            myco = std::make_shared<MycoPlan>(m, producers.size(), fungi, pools, dense_byte_limit,
                                              Rcpp::as<std::string>(plan["access_layout"]));
            classes = myco->classes;
        }
        concentration = nutrient_matrix(p, "nutrient_concentration", producers.size(), classes);
        nutrient_half = nutrient_matrix(p, "nutrient_half_saturation", producers.size(), classes);
        if (myco) {
            Rcpp::List m = plan["myco"];
            Rcpp::LogicalMatrix required = m["required"];
            if (required.nrow() != nutrient_half.rows() || required.ncol() != classes)
                Rcpp::stop("Invalid native requirement dimensions.");
            for (int k = 0; k < classes; ++k)
                for (int i = 0; i < required.nrow(); ++i)
                    if (!required(i,k)) nutrient_half(i,k) = 0;
        }
        turnover = vector_field(p, "nutrient_turnover", pools);
        supply = vector_field(p, "nutrient_supply", pools);
    } else {
        capacity = vector_field(p, "carrying_capacity", species);
        crowding = sparse_matrix(crowd, species);
    }
    if (feeding == Feeding::linear) {
        links.consumption = vector_field(plan, "weighted_consumption_rate", edges);
    } else {
        hill = Rcpp::as<double>(p["hill_exponent"]);
        interference = vector_field(p, "intraspecific_interference", species);
        if (feeding == Feeding::classic) {
            mass = vector_field(p, "body_mass", species);
            links.attack = vector_field(plan, "attack_rate", edges);
            links.handling = vector_field(plan, "handling_time", edges);
        } else {
            maximum = vector_field(p, "maximum_consumption", species);
            half_power = vector_field(p, "half_saturation_density", species).array().pow(hill);
        }
    }
    if (exposure.containsElementNamed("facilitation")) facilitation = sparse_matrix(exposure["facilitation"], species);
    if (exposure.containsElementNamed("competition")) competition = sparse_matrix(exposure["competition"], species);
    if (exposure.containsElementNamed("refuge")) refuge = sparse_matrix(exposure["refuge"], species);
    if (exposure.containsElementNamed("interference")) interference_layer = sparse_matrix(exposure["interference"], species);
    if (kernel == "grouped") {
        if (feeding != Feeding::bioenergetic) Rcpp::stop("Grouped feeding requires bioenergetic parameters.");
        grouped.reset(new GroupedDiet(species, links));
    } else if (kernel == "sparse" || kernel == "auto" || kernel == "dense") {
        prepare_sparse(links);
        if (kernel == "dense" && !signed_matrix.rows())
            Rcpp::stop("Dense storage requires fixed logistic-linear coefficients.");
        if (kernel == "dense" || (kernel == "auto" && species >= 128 && density >= 0.20))
            prepare_dense(kernel == "auto", dense_byte_limit);
    } else {
        Rcpp::stop("Unknown native kernel.");
    }
}

} // namespace endr

extern "C" SEXP endr_prepare(SEXP plan, SEXP crowding, SEXP exposure, SEXP kernel, SEXP byte_limit) {
    BEGIN_RCPP
    try {
        return Rcpp::XPtr<endr::Plan>(new endr::Plan(plan, crowding, exposure,
            Rcpp::as<std::string>(kernel), Rcpp::as<double>(byte_limit)), true, endr::plan_tag());
    } catch (const endr::LinearCoefficientOverflow&) {
        // Only signed coefficient overflow makes a valid fixed linear model R-only.
        return R_NilValue;
    }
    END_RCPP
}

extern "C" SEXP endr_plan_alive(SEXP pointer) {
    return Rf_ScalarLogical(TYPEOF(pointer) == EXTPTRSXP &&
                            R_ExternalPtrTag(pointer) == endr::plan_tag() &&
                            R_ExternalPtrAddr(pointer) != nullptr);
}

extern "C" SEXP endr_plan_info(SEXP pointer) {
    BEGIN_RCPP
    const auto& p = endr::checked_plan(pointer);
    const char* kernel = p.grouped ? "grouped" : p.dense_matrix.size() ? "dense" : "sparse";
    Rcpp::List info = Rcpp::List::create(Rcpp::_["effective"] = kernel, Rcpp::_["density"] = p.density,
                              Rcpp::_["reason"] = p.dense_fallback ? Rcpp::String("Dense allocation infeasible.")
                                                                  : Rcpp::String(NA_STRING));
    if (p.myco) {
        info["access_layout"] = p.myco->layout;
        info["access_occupancy"] = p.myco->occupancy;
        info["access_fallback"] = p.myco->fallback;
        info["feeding_stage"] = p.consumers.empty() ? "empty" : kernel;
    }
    return info;
    END_RCPP
}

// Storage owned by the prepared model. Solver workspaces and allocator overhead
// have separate lifetimes and are excluded from the benchmark's byte count.
extern "C" SEXP endr_plan_bytes(SEXP pointer) {
    BEGIN_RCPP
    const auto& p = endr::checked_plan(pointer);
    std::size_t bytes = sizeof(p) + sizeof(int) * (p.producers.capacity() + p.consumers.capacity());
    for (const auto* v : {&p.intrinsic, &p.growth, &p.metabolism, &p.mortality, &p.capacity,
                          &p.mass, &p.interference, &p.maximum, &p.half_power, &p.turnover, &p.supply})
        bytes += sizeof(double) * v->size();
    for (const auto* m : {&p.dense_matrix, &p.concentration, &p.nutrient_half})
        bytes += sizeof(double) * m->size();
    for (const auto* m : {&p.denominator_weights, &p.gain_weights, &p.loss_weights, &p.signed_matrix,
                          &p.crowding, &p.facilitation, &p.competition, &p.refuge, &p.interference_layer}) {
        using Index = endr::Sparse::StorageIndex;
        bytes += (sizeof(double) + sizeof(Index)) * m->data().allocatedSize();
        if (m->outerIndexPtr()) bytes += sizeof(Index) * (m->outerSize() + 1);
        if (m->innerNonZeroPtr()) bytes += sizeof(Index) * m->outerSize();
    }
    if (p.grouped) {
        const auto& d = *p.grouped;
        bytes += sizeof(d) + sizeof(int) * (d.offsets.capacity() + d.prey.capacity());
        bytes += sizeof(double) * (d.weight.size() + d.efficiency.size() +
                                  d.row_weight.size() + d.prey_efficiency.size());
    }
    if (p.myco) bytes += p.myco->plan_bytes();
    return Rf_ScalarReal(static_cast<double>(bytes));
    END_RCPP
}

extern "C" SEXP endr_plan_layout(SEXP pointer) {
    BEGIN_RCPP
    const auto& plan = endr::checked_plan(pointer);
    if (plan.myco) {
        const auto& m = *plan.myco;
        return Rcpp::List::create(Rcpp::_["access"] = m.layout, Rcpp::_["profile"] = m.profile,
            Rcpp::_["producer"] = plan.producers, Rcpp::_["host"] = m.host, Rcpp::_["stock_class"] = m.stock_class,
            Rcpp::_["access_bytes"] = static_cast<double>(m.access_bytes()),
            Rcpp::_["scratch_bytes"] = m.scratch_bytes(), Rcpp::_["selective"] = m.selective,
            Rcpp::_["signed"] = plan.signed_matrix.rows() > 0);
    }
    if (plan.grouped)
        return Rcpp::List::create(Rcpp::_["offsets"] = plan.grouped->offsets,
                                  Rcpp::_["row_weight"] = plan.grouped->row_weight,
                                  Rcpp::_["prey_efficiency"] = plan.grouped->prey_efficiency);
    return Rcpp::List::create(Rcpp::_["producer"] = plan.producers,
                              Rcpp::_["consumers"] = plan.consumers,
                              Rcpp::_["pools"] = plan.pools,
                              Rcpp::_["denominator"] = Eigen::SparseMatrix<double>(plan.denominator_weights),
                              Rcpp::_["loss"] = Eigen::SparseMatrix<double>(plan.loss_weights),
                              Rcpp::_["signed_matrix"] = Eigen::SparseMatrix<double>(plan.signed_matrix),
                              Rcpp::_["dense_matrix"] = plan.dense_matrix,
                              Rcpp::_["intrinsic"] = plan.intrinsic,
                              Rcpp::_["concentration"] = plan.concentration,
                              Rcpp::_["facilitation"] = Eigen::SparseMatrix<double>(plan.facilitation));
    END_RCPP
}
