#ifndef ENDR_RATES_H
#define ENDR_RATES_H
#include "backend.h"
#include "mycorrhiza.h"

namespace endr {
struct Workspace {
    Vec biomass, prey, denominator, factor, production, gain, loss, exposure;
    std::unique_ptr<MycoWork> myco;
    explicit Workspace(int n) : biomass(n), prey(n), denominator(n), factor(n), production(n),
                                gain(n), loss(n), exposure(n) {}
    explicit Workspace(const Plan& p) : Workspace(p.species) {
        if (p.myco) myco = std::make_unique<MycoWork>(*p.myco);
    }
};

void grouped_feeding(const Plan& plan, const Indices& live, Workspace& work);
void evaluate(const Plan& plan, const Indices& live, Workspace& work,
              const double* state, double* derivative);
}
#endif
