#include "rates.h"

namespace endr {
using Entries = std::vector<Eigen::Triplet<double>>;

static Sparse from_entries(int size, const Entries& entries) {
    Sparse result(size, size);
    result.setFromTriplets(entries.begin(), entries.end());
    result.prune(0.0);
    result.makeCompressed();
    return result;
}

// Handle the rare case where r/K overflows or underflows before multiplying by C.
static double scaled_crowding(double growth, double capacity, double competition) {
    int r_exp, k_exp, c_exp;
    double r = std::frexp(growth, &r_exp);
    double k = std::frexp(capacity, &k_exp);
    double c = std::frexp(competition, &c_exp);
    return std::ldexp((r * c) / k, r_exp + c_exp - k_exp);
}

void Plan::prepare_sparse(const Links& links) {
    Entries denominator, gain, loss;
    const bool fixed_linear = feeding == Feeding::linear && growth_law == Growth::logistic;
    for (int edge = 0; edge < links.preference.size(); ++edge) {
        int i = links.consumer[edge], j = links.resource[edge];
        double w = links.preference[edge], e = links.efficiency[edge];
        if (feeding == Feeding::bioenergetic) {
            denominator.emplace_back(i, j, w);
            loss.emplace_back(j, i, w / e);
        } else {
            double k = feeding == Feeding::classic ? w * links.attack[edge] : links.consumption[edge];
            gain.emplace_back(i, j, e * k);
            if (fixed_linear) gain.emplace_back(j, i, -k);
            else loss.emplace_back(j, i, k);
            if (feeding == Feeding::classic)
                denominator.emplace_back(i, j, k * links.handling[edge]);
        }
    }
    if (fixed_linear) {
        intrinsic = growth - metabolism - mortality;
        for (int p : producers) {
            if (growth[p] == 0) continue;
            double rate = growth[p] / capacity[p];
            for (Sparse::InnerIterator edge(crowding, p); edge; ++edge) {
                double coefficient = std::isnormal(rate) ? rate * edge.value()
                    : scaled_crowding(growth[p], capacity[p], edge.value());
                gain.emplace_back(p, edge.col(), -coefficient);
            }
        }
        signed_matrix = from_entries(species, gain);
        Eigen::Map<const Vec> coefficients(signed_matrix.valuePtr(), signed_matrix.nonZeros());
        if (!intrinsic.allFinite() || !coefficients.allFinite()) throw LinearCoefficientOverflow{};
        density = signed_matrix.nonZeros() / (static_cast<double>(species) * species);
        // resize(0, 0) retains Eigen's reserved sparse value/index arrays.
        Sparse().swap(crowding);
    } else {
        denominator_weights = from_entries(species, denominator);
        gain_weights = from_entries(species, gain);
        loss_weights = from_entries(species, loss);
    }
}

void Plan::prepare_dense(bool automatic, double byte_limit) {
    // Keep the signed sparse coefficients until dense allocation succeeds.
    const std::size_t n = species;
    const auto max_elements = std::numeric_limits<std::size_t>::max() / sizeof(double);
    try {
        if (n > static_cast<std::size_t>(std::numeric_limits<Eigen::Index>::max()) / n ||
            n + 12 > max_elements / n || sizeof(double) * n * (n + 12) > byte_limit)
            throw std::bad_alloc();
        Sparse released;
        Mat dense(signed_matrix);
        dense_matrix.swap(dense);
        signed_matrix.swap(released);
    } catch (const std::bad_alloc&) {
        if (!automatic) Rcpp::stop("Dense allocation infeasible for %d species.", species);
        dense_fallback = true;
    }
}

static void growth_flux(const Plan& p, const Indices& live, Workspace& w, const double* nutrient) {
    w.production.setZero();
    if (p.growth_law == Growth::nutrient) {
        for (int row = 0; row < static_cast<int>(p.producers.size()); ++row) {
            int i = p.producers[row];
            if (!live[i]) continue;
            double minimum = std::numeric_limits<double>::infinity();
            for (int j = 0; j < p.pools; ++j) {
                double n = nutrient[j];
                minimum = std::min(minimum, n == 0 ? 0.0 : n / (n + p.nutrient_half(row, j)));
            }
            w.production[i] = p.growth[i] * w.biomass[i] * minimum;
        }
    } else {
        w.denominator.noalias() = p.crowding * w.biomass;
        if (p.facilitation.rows()) w.exposure.noalias() = p.facilitation * w.biomass;
        for (int i : p.producers) {
            if (!live[i] || p.growth[i] == 0) continue;
            double rate = p.growth[i] * (p.facilitation.rows() ? 1 + w.exposure[i] : 1);
            w.production[i] = rate * w.biomass[i] * (1 - w.denominator[i] / p.capacity[i]);
        }
    }
}

static void feeding_flux(const Plan& p, const Indices& live, Workspace& w) {
    if (p.feeding == Feeding::linear) {
        w.gain.noalias() = p.gain_weights * w.biomass;
        w.loss.noalias() = p.loss_weights * w.biomass;
        w.gain.array() *= w.biomass.array();
        w.loss.array() *= w.biomass.array();
        return;
    }
    for (int j = 0; j < p.species; ++j) {
        double b = w.biomass[j];
        w.prey[j] = !live[j] ? 0.0 : p.hill == 2 ? b * b : std::pow(std::abs(b), p.hill);
    }
    if (p.grouped) {
        grouped_feeding(p, live, w);
        return;
    }
    if (p.refuge.nonZeros()) {
        w.exposure.noalias() = p.refuge * w.biomass;
        w.prey.array() /= 1 + w.exposure.array();
    }
    w.denominator.noalias() = p.denominator_weights * w.prey;
    w.factor.setZero();
    if (p.interference_layer.rows()) w.exposure.noalias() = p.interference_layer * w.biomass;
    for (int i : p.consumers) {
        if (!live[i]) continue;
        double interference = 1 + p.interference[i] * w.biomass[i];
        if (p.feeding == Feeding::classic) {
            if (p.interference_layer.rows()) interference += w.exposure[i];
            w.factor[i] = w.biomass[i] / (p.mass[i] * (interference + w.denominator[i]));
        } else {
            w.factor[i] = w.biomass[i] * p.metabolism[i] * p.maximum[i] /
                (p.half_power[i] * interference + w.denominator[i]);
        }
    }
    if (p.feeding == Feeding::classic) w.gain.noalias() = p.gain_weights * w.prey;
    else w.gain = w.denominator;
    w.gain.array() *= w.factor.array();
    w.loss.noalias() = p.loss_weights * w.factor;
    w.loss.array() *= w.prey.array();
}

void evaluate(const Plan& p, const Indices& live, Workspace& w,
              const double* state, double* derivative) {
    for (int i = 0; i < p.species; ++i) w.biomass[i] = live[i] ? state[i] : 0.0;
    if (p.growth_law == Growth::logistic && p.intrinsic.size()) {
        if (p.dense_matrix.size()) w.gain.noalias() = p.dense_matrix * w.biomass;
        else w.gain.noalias() = p.signed_matrix * w.biomass;
        for (int i = 0; i < p.species; ++i)
            derivative[i] = live[i] ? w.biomass[i] * (p.intrinsic[i] + w.gain[i]) : 0.0;
        return;
    }
    const double* nutrient = state + p.species;
    if (p.growth_law == Growth::mycorrhizal) {
        if (!p.consumers.empty()) feeding_flux(p, live, w);
        for (int i = 0; i < p.species; ++i) {
            double feeding = p.consumers.empty() ? 0 : w.gain[i] - w.loss[i];
            derivative[i] = live[i] ? feeding - (p.metabolism[i] + p.mortality[i]) * w.biomass[i] : 0;
        }
        w.myco->evaluate(p, w.biomass, nutrient, derivative);
        return;
    }
    growth_flux(p, live, w, nutrient);
    feeding_flux(p, live, w);
    w.gain += w.production - p.metabolism.cwiseProduct(w.biomass);
    if (p.competition.rows()) {
        w.exposure.noalias() = p.competition * w.biomass;
        for (int i : p.producers) {
            if (live[i] && w.gain[i] >= 0)
                w.gain[i] = std::max(0.0, w.gain[i] * (1 - w.exposure[i]));
        }
    }
    for (int i = 0; i < p.species; ++i)
        derivative[i] = live[i] ? w.gain[i] - w.loss[i] - p.mortality[i] * w.biomass[i] : 0.0;
    for (int j = 0; j < p.pools; ++j) {
        double uptake = 0;
        for (int row = 0; row < static_cast<int>(p.producers.size()); ++row)
            uptake += p.concentration(row, j) * w.production[p.producers[row]];
        derivative[p.species + j] = p.turnover[j] * (p.supply[j] - nutrient[j]) - uptake;
    }
}

} // namespace endr

extern "C" SEXP endr_rates(SEXP ptr, SEXP state, SEXP mask) {
    BEGIN_RCPP
    const auto& p = endr::checked_plan(ptr);
    Rcpp::NumericVector y(state);
    endr::Indices live = Rcpp::as<endr::Indices>(mask);
    if (y.size() != p.states() || static_cast<int>(live.size()) != p.species ||
        !std::all_of(live.begin(), live.end(), [](int b){ return b == 0 || b == 1; }))
        Rcpp::stop("Invalid native state or live mask.");
    endr::Workspace work(p);
    Rcpp::NumericVector output(y.size());
    endr::evaluate(p, live, work, y.begin(), output.begin());
    return output;
    END_RCPP
}
