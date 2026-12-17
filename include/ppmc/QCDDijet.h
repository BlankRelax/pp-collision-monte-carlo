#pragma once
// QCD dijet production:  p p -> (parton parton -> parton parton) + X
//
// Every leading-order 2 -> 2 scattering of quarks and gluons is included
// (gg->gg, qg->qg, qq->qq, qqbar->gg, gg->qqbar, ...). At high energy these are by
// far the most common hard collisions at a hadron collider; each outgoing parton
// would become a jet in a real detector.

#include "ppmc/PDF.h"
#include "ppmc/Process.h"

#include <vector>

namespace ppmc {

struct DijetConfig {
    double sqrtS = 13000; // proton-proton centre-of-mass energy (GeV)
    double pTMin = 50;    // minimum transverse momentum of the outgoing partons (GeV)
    double yMax = 4.5;    // maximum |rapidity| of each outgoing parton
    int nfFinal = 5;      // number of (massless) quark flavours that can be produced (at most 6)
};

class QCDDijet : public Process {
public:
    QCDDijet(const ToyPDF& pdf, DijetConfig cfg);

    std::string name() const override { return "QCD dijets  pp -> 2 partons"; }
    double generate(Random& rng, Event& event) override;

    // One-loop running strong coupling alpha_s(Q). It diverges at the Landau pole,
    // Lambda = MZ exp(-1/(2 b0 alpha_s(MZ))) = 0.09 GeV for nf = 5, and is not a small
    // coupling anywhere near it, so the pT cut must not go below MIN_PT_CUT, where
    // alpha_s = 0.20 (the program refuses a lower --ptmin).
    static constexpr double MIN_PT_CUT = 5.0; // GeV
    static double alphaS(double q);

    // Spin- and colour-averaged |M|^2 / g_s^4 for each subprocess, as functions of the
    // Mandelstam variables s, t = (p1 - p3)^2, u = (p1 - p4)^2.
    struct MatrixElements {
        static double qqPrime(double s, double t, double u);        // q q'    -> q q'
        static double qqSame(double s, double t, double u);         // q q     -> q q
        static double qqbarToQpQpbar(double s, double t, double u); // q qbar  -> q' qbar'
        static double qqbarSame(double s, double t, double u);      // q qbar  -> q qbar
        static double qqbarToGG(double s, double t, double u);      // q qbar  -> g g
        static double ggToQQbar(double s, double t, double u);      // g g     -> q qbar
        static double qgToQG(double s, double t, double u);         // q g     -> q g
        static double ggToGG(double s, double t, double u);         // g g     -> g g
    };

private:
    // One subprocess with definite flavours, e.g. u g -> u g, where parton 3 is the one at
    // rapidity y3. Which channels exist depends only on nfFinal, not on the event, so the
    // constructor lists them once and generate() only works out their weights.
    struct Channel {
        int in1, in2, out3, out4; // PDG ids: from beam 1, from beam 2, at y3, at y4
        int pdf1, pdf2;           // where in1 and in2 sit in the list of proton partons
        int me;                   // which of the event's matrix elements applies
        const char* label;
    };
    const ToyPDF& pdf_;
    DijetConfig cfg_;
    double ySample_; // rapidities are drawn from [-ySample_, ySample_]: yMax or the kinematic limit
    std::vector<Channel> channels_;
};

} // namespace ppmc
