#include "ppmc/QCDDijet.h"

#include "ppmc/Constants.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <stdexcept>

namespace ppmc {

using ME = QCDDijet::MatrixElements;

// Leading-order 2->2 QCD matrix elements, e.g. Ellis, Stirling & Webber,
// "QCD and Collider Physics", Table 7.1.
double ME::qqPrime(double s, double t, double u) { return 4.0 / 9.0 * (s * s + u * u) / (t * t); }
double ME::qqSame(double s, double t, double u) {
    return 4.0 / 9.0 * ((s * s + u * u) / (t * t) + (s * s + t * t) / (u * u)) - 8.0 / 27.0 * s * s / (u * t);
}
double ME::qqbarToQpQpbar(double s, double t, double u) { return 4.0 / 9.0 * (t * t + u * u) / (s * s); }
double ME::qqbarSame(double s, double t, double u) {
    return 4.0 / 9.0 * ((s * s + u * u) / (t * t) + (t * t + u * u) / (s * s)) - 8.0 / 27.0 * u * u / (s * t);
}
double ME::qqbarToGG(double s, double t, double u) {
    return 32.0 / 27.0 * (t * t + u * u) / (t * u) - 8.0 / 3.0 * (t * t + u * u) / (s * s);
}
double ME::ggToQQbar(double s, double t, double u) {
    return 1.0 / 6.0 * (t * t + u * u) / (t * u) - 3.0 / 8.0 * (t * t + u * u) / (s * s);
}
double ME::qgToQG(double s, double t, double u) {
    return -4.0 / 9.0 * (s * s + u * u) / (s * u) + (u * u + s * s) / (t * t);
}
double ME::ggToGG(double s, double t, double u) {
    return 9.0 / 2.0 * (3.0 - t * u / (s * s) - s * u / (t * t) - s * t / (u * u));
}

namespace {

// The partons of the toy proton (sbar, ubar, dbar, d, u, s, g), in the order the pairs are
// listed, and the pairs themselves: one parton from each beam.
constexpr int kPartons = 7;
constexpr int kPartonIds[kPartons] = {-3, -2, -1, 1, 2, 3, pdg::gluon};
// The toy proton holds d, u and s, so at least those three flavours can come out (gg -> s sbar
// cannot be closed while s g -> s g is open); the matrix elements treat up to six as massless.
constexpr int kMinNf = 3, kMaxNf = 6;

// The nine distinct matrix elements of an event, shared by every flavour pair.
enum MatrixElementId { GG_GG, GG_QQBAR, QG_QG, GQ_QG, QQ_SAME, QQ_PRIME, QQBAR_SAME, QQBAR_QPQPBAR, QQBAR_GG, N_ME };

// The six kinds of pair, each with the same channels open to it whatever the flavours.
enum PairKind { PAIR_GG, PAIR_QQBAR, PAIR_QG, PAIR_GQ, PAIR_QQ, PAIR_QQPRIME };
constexpr int kKinds = PAIR_QQPRIME + 1;

// The kind of pair made by the partons at places k1 (beam 1) and k2 (beam 2) of kPartonIds.
constexpr PairKind pairKind(int k1, int k2) {
    const int i = kPartonIds[k1], j = kPartonIds[k2];
    if (i == pdg::gluon) return j == pdg::gluon ? PAIR_GG : PAIR_GQ;
    if (j == pdg::gluon) return PAIR_QG;
    return i == j ? PAIR_QQ : i == -j ? PAIR_QQBAR : PAIR_QQPRIME;
}

// The same for all 49 pairs, worked out at compile time: generate() needs the kind of every
// pair of every event, and with the two places as indices it is one load from a constant table.
struct PairKinds {
    PairKind kind[kPartons][kPartons];
};
constexpr PairKinds pairKinds() {
    PairKinds table{};
    for (int k1 = 0; k1 < kPartons; ++k1)
        for (int k2 = 0; k2 < kPartons; ++k2) table.kind[k1][k2] = pairKind(k1, k2);
    return table;
}
constexpr PairKinds kPairKinds = pairKinds();

} // namespace

QCDDijet::QCDDijet(const ToyPDF& pdf, DijetConfig cfg) : pdf_(pdf), cfg_(cfg) {
    if (cfg_.nfFinal < kMinNf || cfg_.nfFinal > kMaxNf)
        throw std::invalid_argument("nfFinal must be between 3 (the proton's own d, u and s) and 6");
    // The command line refuses these naming its options; the class refuses them as well, for
    // any other caller, because generate() would not fail on them but mislead: below
    // MIN_PT_CUT alpha_s(pT) is not small, and below the Landau pole the one-loop formula is
    // negative, which its square in the weight hides; with 2 pTMin at sqrt(s) or beyond the
    // rapidity range below is NaN and every event has weight 0; and a negative yMax would draw
    // the rapidities as if it were positive. The conditions are written so that a NaN fails
    // them too.
    if (!(cfg_.pTMin >= MIN_PT_CUT && 2 * cfg_.pTMin < cfg_.sqrtS && std::isfinite(cfg_.sqrtS)))
        throw std::invalid_argument("pTMin must be at least 5 GeV (MIN_PT_CUT, below which alpha_s(pT) is not small) and less than sqrtS / 2");
    if (!(cfg_.yMax > 0)) throw std::invalid_argument("yMax must be positive");

    // No parton comes out with more energy, pT cosh y, than one beam brings in, sqrt(s)/2
    // (x1 or x2 would exceed 1), so above pTMin none reaches |y| = acosh(sqrt(s) / (2 pTMin)).
    // Drawing rapidities beyond that, when yMax is larger, would only add points of weight 0.
    ySample_ = std::min(cfg_.yMax, std::acosh(cfg_.sqrtS / (2 * cfg_.pTMin)));

    // Every pair of partons from the two beams, with every (initial pair -> final pair)
    // channel open to its kind. generate() weights each pair with the PDFs and the matrix
    // elements of its kind, then picks one of its channels.
    const int nf = cfg_.nfFinal;
    for (int k1 = 0; k1 < kPartons; ++k1) {
        const int i = kPartonIds[k1];
        for (int k2 = 0; k2 < kPartons; ++k2) {
            const int j = kPartonIds[k2];
            Pair pair{static_cast<int>(channels_.size()), 0};
            const auto add = [&](int out3, int out4, int me, const char* label) {
                channels_.push_back({i, j, out3, out4, me, label});
                ++pair.count;
            };
            switch (kPairKinds.kind[k1][k2]) {
            case PAIR_GG:
                add(21, 21, GG_GG, "gg -> gg");
                for (int q = 1; q <= nf; ++q) add(q, -q, GG_QQBAR, "gg -> q qbar");
                break;
            case PAIR_QG: add(i, 21, QG_QG, "qg -> qg"); break;
            case PAIR_GQ: add(j, 21, GQ_QG, "qg -> qg"); break;
            case PAIR_QQ: add(i, j, QQ_SAME, "qq -> qq"); break;
            case PAIR_QQBAR: {
                add(i, j, QQBAR_SAME, "q qbar -> q qbar");
                const int sign = i > 0 ? 1 : -1;
                for (int q = 1; q <= nf; ++q)
                    if (q != std::abs(i)) add(sign * q, -sign * q, QQBAR_QPQPBAR, "q qbar -> q' qbar'");
                add(21, 21, QQBAR_GG, "q qbar -> gg");
                break;
            }
            case PAIR_QQPRIME: add(i, j, QQ_PRIME, "qq' -> qq'"); break;
            }
            pairs_.push_back(pair);
        }
    }
}

double QCDDijet::alphaS(double q) {
    const int nf = 5;
    const double b0 = (33.0 - 2.0 * nf) / (12.0 * PI);
    return ALPHA_S_MZ / (1.0 + ALPHA_S_MZ * b0 * std::log(q * q / (MZ * MZ)));
}

double QCDDijet::generate(Random& rng, Event& ev) {
    ev.clear();
    const double s = cfg_.sqrtS * cfg_.sqrtS;

    // 1) Transverse momentum. The cross section falls roughly like 1/pT^4, so sample
    //    1/pT^2 uniformly: this puts points where the cross section actually is.
    const double pTMax = cfg_.sqrtS / 2;
    const double a = 1.0 / (cfg_.pTMin * cfg_.pTMin), b = 1.0 / (pTMax * pTMax);
    const double invPT2 = a - rng.uniform() * (a - b);
    const double pT2 = 1.0 / invPT2;
    const double pT = std::sqrt(pT2);
    const double jacPT2 = pT2 * pT2 * (a - b); // d(pT^2) = pT^4 (a - b) dr

    // 2) Rapidities of the two outgoing partons, uniform in [-yMax, yMax], or in the
    //    narrower range that partons above pTMin can reach at all (see the constructor).
    const double y3 = rng.uniform(-ySample_, ySample_);
    const double y4 = rng.uniform(-ySample_, ySample_);
    const double jacY = (2 * ySample_) * (2 * ySample_);

    // 3) Momentum conservation fixes the incoming momentum fractions. One exponential
    //    per rapidity serves x1, x2, the Mandelstam variables and the four-momenta.
    const double e3 = std::exp(y3), e4 = std::exp(y4), i3 = 1 / e3, i4 = 1 / e4;
    const double x1 = pT / cfg_.sqrtS * (e3 + e4);
    const double x2 = pT / cfg_.sqrtS * (i3 + i4);
    if (x1 >= 1 || x2 >= 1) return 0; // not enough energy in the protons

    const double sh = x1 * x2 * s;
    const double th = -pT2 * (1 + e4 * i3); // 1 + exp(y4 - y3)
    const double uh = -pT2 * (1 + e3 * i4); // 1 + exp(y3 - y4)

    // d(sigma)/(dy3 dy4 dpT^2) = sum_ij x1 f_i(x1) x2 f_j(x2) * dsigma_hat/dt,
    // with dsigma_hat/dt = pi alpha_s^2 / s^2 * (|M|^2 / g^4).
    const double as = alphaS(pT);
    const double norm = PI * as * as / (sh * sh);

    // 4) The weight of every pair of partons, one from each beam: x1 f_i(x1) x2 f_j(x2), the
    //    parton luminosity, times the matrix elements of every channel open to that kind of
    //    pair, summed once per kind. Parton "3" is the one at rapidity y3. For identical
    //    outgoing partons, summing over all (y3, y4) counts each configuration twice, hence the
    //    factors 1/2. The PDFs are evaluated once per beam, all species together, the matrix
    //    elements once per event, and the sum runs over the 49 pairs, not the 84 channels: a
    //    pair of gluons can make gg or any of nf flavours, a quark and its antiquark can stay,
    //    become any of the nf - 1 other flavours or gg, and each of these flavour channels
    //    weighs the same. Which one an event takes is decided after the pair is chosen, below.
    //    The sum goes parton of beam 1 by parton of beam 1: each parton's x1 f_i(x1) times the
    //    sum over its seven possible partners of x2 f_j(x2) times the matrix elements of the
    //    kind of pair the two make. The seven partner sums do not depend on each other, so the
    //    processor works on them side by side; one running total over the 49 pairs would be a
    //    chain of 49 additions, each waiting for the one before it.
    const ToyPDF::Set pdf1 = pdf_.xfAll(x1), pdf2 = pdf_.xfAll(x2);
    double f1[kPartons], f2[kPartons];
    for (int k = 0; k < kPartons; ++k) {
        f1[k] = pdf1.xf(kPartonIds[k]);
        f2[k] = pdf2.xf(kPartonIds[k]);
    }
    double me[N_ME];
    me[GG_GG] = 0.5 * ME::ggToGG(sh, th, uh);
    me[GG_QQBAR] = ME::ggToQQbar(sh, th, uh); // per produced flavour
    me[QG_QG] = ME::qgToQG(sh, th, uh);
    me[GQ_QG] = ME::qgToQG(sh, uh, th); // g(p1) q(p2) -> q(p3) g(p4) is qg -> qg with p1 <-> p2, i.e. t <-> u
    me[QQ_SAME] = 0.5 * ME::qqSame(sh, th, uh);
    me[QQ_PRIME] = ME::qqPrime(sh, th, uh);
    me[QQBAR_SAME] = ME::qqbarSame(sh, th, uh);
    me[QQBAR_QPQPBAR] = ME::qqbarToQpQpbar(sh, th, uh); // per produced flavour
    me[QQBAR_GG] = 0.5 * ME::qqbarToGG(sh, th, uh);
    const int nf = cfg_.nfFinal;
    double kindME[kKinds]; // dsigma_hat/dt summed over the channels of each kind of pair
    kindME[PAIR_GG] = norm * (me[GG_GG] + nf * me[GG_QQBAR]);
    kindME[PAIR_QQBAR] = norm * (me[QQBAR_SAME] + (nf - 1) * me[QQBAR_QPQPBAR] + me[QQBAR_GG]);
    kindME[PAIR_QG] = norm * me[QG_QG];
    kindME[PAIR_GQ] = norm * me[GQ_QG];
    kindME[PAIR_QQ] = norm * me[QQ_SAME];
    kindME[PAIR_QQPRIME] = norm * me[QQ_PRIME];

    double partners[kPartons]; // for each parton of beam 1, the sum over its partners from beam 2
    for (int k1 = 0; k1 < kPartons; ++k1) {
        double sum = 0;
        for (int k2 = 0; k2 < kPartons; ++k2) sum += f2[k2] * kindME[kPairKinds.kind[k1][k2]];
        partners[k1] = sum;
    }
    double cumulative[kPartons]; // running total of the weights of the beam-1 partons, for the choice below
    double total = 0;
    for (int k1 = 0; k1 < kPartons; ++k1) {
        total += f1[k1] * partners[k1];
        cumulative[k1] = total;
    }
    const double weight = total * jacPT2 * jacY * GEV2_TO_PB;
    if (!(weight > 0)) return 0;

    // 5) Choose the parton from beam 1 for this event, proportional to its weight: the first
    //    whose running total exceeds a uniform r in [0, total), found by binary search. A
    //    parton of weight 0 leaves the running total where it was, so it is never the first to
    //    exceed r; should rounding put r at total itself, the last parton that added to the
    //    total takes the event. Then its partner from beam 2 by the same rule, each pair
    //    weighing its luminosity times the matrix elements of its kind, and then the channel
    //    within the pair, each weighing the luminosity times its own matrix element; the last
    //    partner and the last channel take whatever rounding leaves over.
    const double r = rng.uniform() * total;
    int k1 = static_cast<int>(std::upper_bound(cumulative, cumulative + kPartons, r) - cumulative);
    if (k1 == kPartons)
        for (k1 = kPartons - 1; k1 > 0 && cumulative[k1] == cumulative[k1 - 1]; --k1) {}
    double below = k1 > 0 ? cumulative[k1 - 1] : 0; // the running total just before this parton's pairs
    int k2 = 0;
    for (const int last = kPartons - 1; k2 < last; ++k2) {
        const double next = below + f1[k1] * f2[k2] * kindME[kPairKinds.kind[k1][k2]];
        if (r < next) break;
        below = next;
    }
    const Pair& pair = pairs_[k1 * kPartons + k2];
    const double lumi = f1[k1] * f2[k2];
    int k = pair.first;
    for (const int last = pair.first + pair.count - 1; k < last; ++k) {
        below += lumi * norm * me[channels_[k].me];
        if (r < below) break;
    }
    const Channel& chosen = channels_[k];

    // 6) Four-momenta. The outgoing partons are back-to-back in the transverse plane;
    //    E = pT cosh y and pz = pT sinh y are written out through the exponentials.
    const double phi = rng.uniform(0, 2 * PI);
    const double cx = pT * std::cos(phi), cy = pT * std::sin(phi);
    const double halfSqrtS = cfg_.sqrtS / 2;
    ev.particles.push_back({chosen.in1, -1, Vec4(x1 * halfSqrtS, 0, 0, x1 * halfSqrtS)});
    ev.particles.push_back({chosen.in2, -1, Vec4(x2 * halfSqrtS, 0, 0, -x2 * halfSqrtS)});
    ev.particles.push_back({chosen.out3, 1, Vec4(pT * 0.5 * (e3 + i3), cx, cy, pT * 0.5 * (e3 - i3))});
    ev.particles.push_back({chosen.out4, 1, Vec4(pT * 0.5 * (e4 + i4), -cx, -cy, pT * 0.5 * (e4 - i4))});

    ev.weight = weight;
    ev.channel = chosen.label;
    ev.x1 = x1;
    ev.x2 = x2;
    ev.scale = pT;
    return weight;
}

} // namespace ppmc
