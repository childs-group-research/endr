#include "mycorrhiza.h"

namespace endr {
MycoWork::MycoWork(const MycoPlan& m)
    : available(m.plants, m.classes), scale(m.plants, m.classes),
      partner(m.selective ? m.fungi : 0, m.classes), root_only(m.selective ? m.plants : 0, m.classes),
      multiplier(m.actors), limitation(m.plants), uptake(m.stocks), demand(m.fungi),
      score(m.selective ? m.fungi : 0), best(m.selective ? m.plants : 0), total(m.plants),
      profile_values(m.layout == "profiles" ? m.groups.size() : 0),
      actor_values(m.blocks.empty() ? 0 : m.actors), stock_values(m.blocks.empty() ? 0 : m.stocks) {
    multiplier.head(m.plants).setOnes();
}

void MycoWork::forward(const MycoPlan& m, const double* stock) {
    available.setZero();
    if (m.selective) { partner.setZero(); root_only.setZero(); }
    auto add = [&](int a, int k, double value) {
        double contribution = multiplier[a] * value;
        available(m.owner[a], k) += contribution;
        if (m.selective) {
            if (a < m.plants) root_only(a, k) = contribution;
            else partner(a - m.plants, k) = contribution;
        }
    };
    if (!m.blocks.empty()) {
        for (int k = 0; k < m.classes; ++k) {
            const auto& b = m.blocks[k];
            auto x = stock_values.head(b.stocks.size());
            for (std::size_t j = 0; j < b.stocks.size(); ++j) x[j] = stock[b.stocks[j]];
            if (m.layout == "dense") actor_values.noalias() = b.dense * x;
            else actor_values.noalias() = b.sparse * x;
            for (int a = 0; a < m.actors; ++a) add(a, k, actor_values[a]);
        }
        return;
    }
    auto dot = [&](const RouteGroup& group) {
        double result = 0;
        for (int e = group.first; e < group.end; ++e) result += m.coefficient[e] * stock[m.source[e]];
        return result;
    };
    bool shared = m.layout == "profiles";
    if (shared)
        for (std::size_t g = 0; g < m.groups.size(); ++g) profile_values[g] = dot(m.groups[g]);
    for (int a = 0; a < m.actors; ++a) {
        int row = m.profile[a];
        for (int g = m.begin_row[row]; g < m.begin_row[row + 1]; ++g) {
            const auto& group = m.groups[g];
            add(a, group.nutrient, shared ? profile_values[g] : dot(group));
        }
    }
}

void MycoWork::reverse(const MycoPlan& m) {
    uptake.setZero();
    if (!m.blocks.empty()) {
        for (int k = 0; k < m.classes; ++k) {
            const auto& b = m.blocks[k];
            for (int a = 0; a < m.actors; ++a) actor_values[a] = multiplier[a] * scale(m.owner[a], k);
            auto debits = stock_values.head(b.stocks.size());
            if (m.layout == "dense") debits.noalias() = b.dense.transpose() * actor_values;
            else debits.noalias() = b.sparse.transpose() * actor_values;
            for (std::size_t j = 0; j < b.stocks.size(); ++j) uptake[b.stocks[j]] = debits[j];
        }
        return;
    }
    auto debit = [&](const RouteGroup& group, double weight) {
        for (int e = group.first; e < group.end; ++e) uptake[m.source[e]] += m.coefficient[e] * weight;
    };
    bool shared = m.layout == "profiles";
    if (shared) profile_values.setZero();
    for (int a = 0; a < m.actors; ++a) {
        int row = m.profile[a];
        for (int g = m.begin_row[row]; g < m.begin_row[row + 1]; ++g) {
            const auto& group = m.groups[g];
            double weight = multiplier[a] * scale(m.owner[a], group.nutrient);
            if (shared) profile_values[g] += weight;
            else debit(group, weight);
        }
    }
    if (shared)
        for (std::size_t g = 0; g < m.groups.size(); ++g) debit(m.groups[g], profile_values[g]);
}

void MycoWork::transfers(const Plan& p, const Vec& biomass, const double* fungus, double* derivative) {
    const auto& m = *p.myco;
    if (m.selective) best = m.threshold;
    for (int f = 0; f < m.fungi; ++f) {
        int h = m.host[f];
        demand[f] = (m.fungal_growth[f] * fungus[f]) / m.yield[f];
        if (!m.selective || m.strength[h] == 0 || demand[f] <= 0) continue;
        double without = limitation[h];
        for (int k = 0; k < m.classes; ++k) {
            double half = p.nutrient_half(h, k);
            if (half == 0 || partner(f,k) == 0) continue;
            double residual = available(h,k) - partner(f,k);
            if (partner(f,k) > 0.5 * available(h,k)) {
                // A dominant partner can hide small root and fungal contributions in the total.
                residual = root_only(h,k);
                for (int other : m.partners[h]) if (f != other) residual += partner(other,k);
            }
            without = std::min(without, residual / (residual + half));
        }
        score[f] = limitation[h] - without;
        best[h] = std::max(best[h], score[f]);
    }
    total.setZero();
    for (int f = 0; f < m.fungi; ++f) {
        int h = m.host[f];
        if (m.selective && m.strength[h] > 0 && demand[f] > 0) {
            double s = m.strength[h];
            demand[f] *= s == 1 ? double(score[f] == best[h]) :
                std::exp((-s / (1 - s)) * (best[h] - score[f]));
        }
        total[h] += demand[f];
    }
    for (int h = 0; h < m.plants; ++h) {
        double cap = m.cap[h] * biomass[p.producers[h]];
        total[h] = total[h] > 0 ? std::min(1.0, cap / total[h]) : 0;
    }
    for (int f = 0; f < m.fungi; ++f) {
        int h = m.host[f];
        double payment = demand[f] * total[h];
        derivative[p.producers[h]] -= payment;
        derivative[p.species + p.pools + f] = m.yield[f] * payment - m.loss[f] * fungus[f];
    }
}

void MycoWork::evaluate(const Plan& p, const Vec& biomass, const double* stock, double* derivative) {
    const auto& m = *p.myco;
    const double* fungus = stock + m.stocks;
    multiplier.tail(m.fungi) = Eigen::Map<const Vec>(fungus, m.fungi);
    forward(m, stock);
    for (int h = 0; h < m.plants; ++h) {
        double minimum = std::numeric_limits<double>::infinity();
        for (int k = 0; k < m.classes; ++k) {
            double e = available(h,k), half = p.nutrient_half(h,k);
            minimum = std::min(minimum, half == 0 ? 1.0 : e / (e + half));
        }
        limitation[h] = minimum;
        int i = p.producers[h];
        double gross = p.growth[i] * biomass[i] * minimum;
        derivative[i] += gross;
        for (int k = 0; k < m.classes; ++k)
            scale(h,k) = available(h,k) > 0 ? p.concentration(h,k) * gross / available(h,k) : 0;
    }
    reverse(m);
    for (int j = 0; j < m.stocks; ++j)
        derivative[p.species + j] = p.turnover[j] * (p.supply[j] - stock[j]) - stock[j] * uptake[j];
    transfers(p, biomass, fungus, derivative);
}
}
