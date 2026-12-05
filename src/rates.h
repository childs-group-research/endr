#ifndef ENDR_RATES_H
#define ENDR_RATES_H
#include "backend.h"

namespace endr {
struct Workspace {
    Vec biomass, prey, denominator, factor, production, gain, loss, exposure;
    explicit Workspace(int n) : biomass(n), prey(n), denominator(n), factor(n), production(n),
                                gain(n), loss(n), exposure(n) {}
};

void grouped_feeding(const Plan& plan, const Indices& live, Workspace& work);
void evaluate(const Plan& plan, const Indices& live, Workspace& work,
              const double* state, double* derivative);
}
#endif
