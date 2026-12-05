#include "rates.h"
#include <numeric>

namespace endr {

GroupedDiet::GroupedDiet(int species, const Links& links)
    : offsets(species + 1, 0), prey(links.resource.size()), weight(prey.size()),
      efficiency(prey.size()), row_weight(Vec::Zero(species)), prey_efficiency(Vec::Zero(species)) {
    for (int consumer : links.consumer) ++offsets[consumer + 1];
    std::partial_sum(offsets.begin(), offsets.end(), offsets.begin());
    Indices next = offsets;
    for (std::size_t e = 0; e < prey.size(); ++e) {
        int i = links.consumer[e], j = links.resource[e], slot = next[i]++;
        prey[slot] = j;
        weight[slot] = links.preference[e];
        efficiency[slot] = links.efficiency[e];
        // A negative sentinel selects the full arithmetic for this row or prey.
        if (slot == offsets[i]) row_weight[i] = weight[slot];
        else if (row_weight[i] != weight[slot]) row_weight[i] = -1;
        if (prey_efficiency[j] == 0) prey_efficiency[j] = efficiency[slot];
        else if (prey_efficiency[j] != efficiency[slot]) prey_efficiency[j] = -1;
    }
}

void grouped_feeding(const Plan& p, const Indices& live, Workspace& w) {
    const auto& diet = *p.grouped;
    w.gain.setZero();
    w.loss.setZero();
    for (int i : p.consumers) {
        if (!live[i]) continue;
        int first = diet.offsets[i], end = diet.offsets[i + 1];
        double total = 0;
        if (diet.row_weight[i] >= 0) {
            for (int e = first; e < end; ++e) total += w.prey[diet.prey[e]];
            total *= diet.row_weight[i];
        } else {
            for (int e = first; e < end; ++e) total += diet.weight[e] * w.prey[diet.prey[e]];
        }
        double v = w.biomass[i] * p.metabolism[i] * p.maximum[i] /
            (p.half_power[i] * (1 + p.interference[i] * w.biomass[i]) + total);
        w.gain[i] = v * total;
        for (int e = first; e < end; ++e) {
            int j = diet.prey[e];
            double weighted = v * diet.weight[e];
            w.loss[j] += diet.prey_efficiency[j] < 0 ? weighted / diet.efficiency[e] : weighted;
        }
    }
    for (int j = 0; j < p.species; ++j) {
        if (diet.prey_efficiency[j] > 0) w.loss[j] /= diet.prey_efficiency[j];
        w.loss[j] *= w.prey[j];
    }
}
}
