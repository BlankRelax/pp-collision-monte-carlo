// ppmc: a toy Monte Carlo event generator for proton-proton collisions.
//
// Run `ppmc --help` for usage. See README.md for the physics.

#include "ppmc/Constants.h"
#include "ppmc/DrellYan.h"
#include "ppmc/Histogram.h"
#include "ppmc/PDF.h"
#include "ppmc/QCDDijet.h"
#include "ppmc/Random.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <type_traits>
#include <vector>

using namespace ppmc;

namespace {

struct Options {
    std::string process = "dy";
    long long events = 200000; // not long, which is 32 bits on Windows: 2^31 events run in some twenty minutes
    unsigned long long seed = 12345;
    double sqrtS = 13000;
    double massMin = 60, massMax = 120, kT = 2.0;
    double pTMin = 50, yMax = 4.5;
    std::string outDir = "output";
    int show = 3;
    bool checkPdf = false;
    bool quiet = false;
};

void printUsage() {
    std::cout <<
R"(Usage: ppmc [options]

Simulates proton-proton collisions with the Monte Carlo method and prints the
cross section plus histograms of the produced particles.

General options
  --process NAME   dy     Drell-Yan: q qbar -> gamma*/Z -> mu+ mu-   (default)
                   dijet  QCD 2->2 scattering of quarks and gluons
  --events N       number of collisions, e.g. 100000 or 1e5      (default 200000)
  --seed S         random seed; same seed -> same results        (default 12345)
  --sqrts E        proton-proton collision energy in GeV         (default 13000)
  --out DIR        directory for the CSV histogram files         (default output)
  --show N         print the first N events in the phase space   (default 3)
  --quiet          do not draw the text histograms
  --check-pdf      print the parton-distribution sum rules and exit
  --help           show this message

Drell-Yan options
  --mmin M         lowest dimuon mass, GeV; at least 2 m_mu      (default 60)
  --mmax M         highest dimuon mass, GeV; below --sqrts       (default 120)
  --kt K           width of toy kick to the pair, GeV; 0 = off   (default 2)

Dijet options
  --ptmin P        minimum parton pT, GeV; must be at least 5    (default 50)
  --ymax Y         maximum |rapidity| of each parton             (default 4.5)

Examples
  ppmc                                  # 200k Drell-Yan events at 13 TeV
  ppmc --process dijet --ptmin 100      # jets above 100 GeV
  ppmc --sqrts 7000 --events 1000000    # LHC Run 1 energy, more statistics
)";
}

// Parses all of `text` as a T, so "abc" or "10x" are reported as errors instead of being
// truncated or crashing the program. Event counts are often written as 1e6, so a long long
// is read through a double and must come out a whole number that fits.
template <typename T>
T parseNumber(const std::string& option, const std::string& text) {
    std::size_t used = 0;
    T value{};
    bool ok = !text.empty();
    try {
        if constexpr (std::is_same_v<T, double>) {
            value = std::stod(text, &used);
            ok = ok && std::isfinite(value);
        } else if constexpr (std::is_same_v<T, int>) {
            value = std::stoi(text, &used);
        } else if constexpr (std::is_same_v<T, long long>) {
            const double d = std::stod(text, &used);
            const double limit = std::ldexp(1.0, std::numeric_limits<long long>::digits); // 2^63
            ok = ok && std::isfinite(d) && d == std::trunc(d) && d >= -limit && d < limit;
            value = ok ? static_cast<long long>(d) : 0;
        } else {
            static_assert(std::is_same_v<T, unsigned long long>);
            ok = ok && text.find('-') == std::string::npos; // stoull silently wraps "-1"
            value = std::stoull(text, &used);
        }
    } catch (const std::exception&) {
        ok = false; // std::invalid_argument or std::out_of_range
    }
    if (!ok || used != text.size()) throw std::invalid_argument("invalid value '" + text + "' for " + option);
    return value;
}

bool parseArgsOrThrow(int argc, char** argv, Options& o) {
    std::vector<std::string> given; // the options on the command line, to warn about unused ones
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        given.push_back(a);
        auto next = [&]() -> std::string {
            if (i + 1 >= argc) throw std::invalid_argument("missing value for " + a + " (try --help)");
            return argv[++i];
        };
        if (a == "--help" || a == "-h") { printUsage(); std::exit(0); }
        else if (a == "--process") o.process = next();
        else if (a == "--events") o.events = parseNumber<long long>(a, next());
        else if (a == "--seed") o.seed = parseNumber<unsigned long long>(a, next());
        else if (a == "--sqrts") o.sqrtS = parseNumber<double>(a, next());
        else if (a == "--mmin") o.massMin = parseNumber<double>(a, next());
        else if (a == "--mmax") o.massMax = parseNumber<double>(a, next());
        else if (a == "--kt") o.kT = parseNumber<double>(a, next());
        else if (a == "--ptmin") o.pTMin = parseNumber<double>(a, next());
        else if (a == "--ymax") o.yMax = parseNumber<double>(a, next());
        else if (a == "--out") o.outDir = next();
        else if (a == "--show") o.show = parseNumber<int>(a, next());
        else if (a == "--quiet") o.quiet = true;
        else if (a == "--check-pdf") o.checkPdf = true;
        else { std::cerr << "unknown option " << a << " (try --help)\n"; return false; }
    }
    if (o.checkPdf) return true; // uses none of the run options, so there is nothing more to check
    if (o.process != "dy" && o.process != "dijet") {
        std::cerr << "unknown process '" << o.process << "' (use dy or dijet)\n";
        return false;
    }
    // Options of the other process are not used; say so rather than let a forgotten
    // --process run the wrong simulation in silence.
    static const std::map<std::string, std::string> processOf = {
        {"--mmin", "dy"}, {"--mmax", "dy"}, {"--kt", "dy"}, {"--ptmin", "dijet"}, {"--ymax", "dijet"}};
    for (const std::string& g : given) {
        const auto it = processOf.find(g);
        if (it != processOf.end() && it->second != o.process)
            std::cerr << "warning: " << g << " is a " << (it->second == "dy" ? "Drell-Yan" : "dijet")
                      << " option and is ignored for --process " << o.process << "\n";
    }
    if (o.events <= 0) { std::cerr << "--events must be positive\n"; return false; }
    if (o.sqrtS <= 0) { std::cerr << "--sqrts must be positive\n"; return false; }
    if (o.show < 0) { std::cerr << "--show must not be negative\n"; return false; }
    // Only check the options of the process being run: the Drell-Yan defaults must not
    // stop a low-energy dijet run, nor the dijet defaults a low-energy Drell-Yan run.
    if (o.process == "dy" && (o.massMin <= 0 || o.massMax <= o.massMin || o.massMax >= o.sqrtS)) {
        std::cerr << "need 0 < --mmin < --mmax < --sqrts\n";
        return false;
    }
    // The muons are treated as massless, but a real pair of them weighs at least twice the
    // muon mass: a window below that would hold only events that cannot happen.
    if (o.process == "dy" && o.massMin < 2 * MUON_MASS) {
        std::cerr << "--mmin must be at least " << 2 * MUON_MASS << " GeV, twice the muon mass: no lighter pair of muons exists\n";
        return false;
    }
    if (o.process == "dy" && o.kT < 0) { std::cerr << "--kt must not be negative (0 turns the kick off)\n"; return false; }
    if (o.process == "dijet") {
        // Below a few GeV the one-loop alpha_s(pT) is not a small coupling (it diverges at
        // the Landau pole, 0.09 GeV), so such a cut would print nonsense as a result.
        if (o.pTMin < QCDDijet::MIN_PT_CUT) {
            std::cerr << "--ptmin must be at least " << QCDDijet::MIN_PT_CUT
                      << " GeV: below that alpha_s(pT) is no longer small (it diverges at the Landau pole, 0.09 GeV)\n";
            return false;
        }
        if (2 * o.pTMin >= o.sqrtS) { std::cerr << "need 2*--ptmin < --sqrts\n"; return false; }
        if (o.yMax <= 0) { std::cerr << "--ymax must be positive\n"; return false; }
    }
    return true;
}

bool parseArgs(int argc, char** argv, Options& o) {
    try {
        return parseArgsOrThrow(argc, argv, o);
    } catch (const std::invalid_argument& e) {
        std::cerr << e.what() << "\n";
        return false;
    }
}

// Creates the CSV output directory if needed. Called before the run, so that a bad
// --out (an existing file, an empty path, ...) is reported at once instead of after
// all the events have been generated.
bool makeOutputDir(const std::string& dir) {
    std::error_code ec;
    std::filesystem::create_directories(dir, ec);
    if (!ec && !std::filesystem::is_directory(dir, ec)) ec = std::make_error_code(std::errc::not_a_directory);
    if (ec) std::cerr << "cannot create output directory '" << dir << "': " << ec.message() << "\n";
    return !ec;
}

std::string particleName(int id) {
    static const std::map<int, std::string> names = {
        {1, "d"}, {2, "u"}, {3, "s"}, {4, "c"}, {5, "b"}, {-1, "dbar"}, {-2, "ubar"}, {-3, "sbar"},
        {-4, "cbar"}, {-5, "bbar"}, {21, "g"}, {13, "mu-"}, {-13, "mu+"}};
    const auto it = names.find(id);
    return it != names.end() ? it->second : std::to_string(id);
}

void printEvent(const Event& ev, long long index) {
    std::cout << "\n  Event " << index << ":  " << ev.channel << "\n";
    // The momentum fractions to four significant digits whatever their size (0.04578, 0.001066,
    // 3.890e-05): at five decimals the small-x parton of a light or forward pair read 0.00004 or
    // 0.00000.
    std::cout << "    weight = " << std::scientific << std::setprecision(3) << ev.weight << " pb,  x1 = "
              << std::defaultfloat << std::showpoint << std::setprecision(4) << ev.x1 << ",  x2 = " << ev.x2
              << std::noshowpoint << ",  Q = " << std::fixed << std::setprecision(2) << ev.scale << " GeV\n";
    std::cout << "    " << std::left << std::setw(6) << "name" << std::setw(9) << "status" << std::right
              << std::setw(11) << "E" << std::setw(10) << "px" << std::setw(10) << "py" << std::setw(11) << "pz"
              << std::setw(9) << "pT" << std::setw(8) << "y" << "\n";
    for (const auto& p : ev.particles) {
        std::cout << "    " << std::left << std::setw(6) << particleName(p.id) << std::setw(9)
                  << (p.status < 0 ? "in" : "out") << std::right << std::fixed << std::setprecision(2)
                  << std::setw(11) << p.p.e << std::setw(10) << p.p.px << std::setw(10) << p.p.py
                  << std::setw(11) << p.p.pz << std::setw(9) << p.p.pT();
        if (p.status > 0) std::cout << std::setw(8) << p.p.rapidity();
        std::cout << "\n";
    }
    const Vec4 diff = ev.sumMomentum(-1) - ev.sumMomentum(1);
    std::cout << "    momentum balance (in - out): " << std::setprecision(3) << diff << "\n";
    if (std::abs(diff.px) > 1e-6 || std::abs(diff.py) > 1e-6)
        std::cout << "    (non-zero because of the toy kT kick; the rest of the proton, not simulated, recoils)\n";
}

// Monte Carlo estimate of a cross section from the sum and sum of squares of N weights:
// the mean, and its standard error sqrt((<w^2> - <w>^2) / N).
double mcError(double sumW, double sumW2, long long n) {
    const double m = sumW / n;
    return std::sqrt(std::max(0.0, sumW2 / n - m * m) / n);
}

// Running mean and standard error of the event weights = the cross section estimate.
struct WeightStats {
    long long n = 0, nonZero = 0;
    double sumW = 0, sumW2 = 0, maxW = 0;
    void add(double w) {
        ++n;
        if (w > 0) ++nonZero;
        sumW += w;
        sumW2 += w * w;
        if (w > maxW) maxW = w;
    }
    double mean() const { return sumW / n; }
    double error() const { return mcError(sumW, sumW2, n); }
};

// A named histogram plus the quantity it shows, so analyses stay declarative.
struct Plot {
    std::string file, yLabel;
    Histogram hist;
};

// A cross section and its error in the unit that suits the number, from femtobarns to
// millibarns: a 1-5 TeV muon pair is an 8.5 fb process and jets above the lowest cut an 18 mb
// one, which read 0.008548 pb and 1.831e+04 ub while picobarns and microbarns were the two
// ends. The error takes the unit of the value.
std::string formatXsec(double v, double e) {
    struct Unit { double pb; const char* name; };
    static constexpr Unit units[] = {{1e9, " mb (millibarn)"}, {1e6, " ub (microbarn)"}, {1e3, " nb"}, {1, " pb"}};
    Unit unit{1e-3, " fb"}; // below a picobarn, and for a cross section of 0
    for (const Unit& u : units)
        if (v > u.pb) { unit = u; break; }
    std::ostringstream ss;
    ss << std::setprecision(4) << v / unit.pb << " +- " << std::setprecision(2) << e / unit.pb << unit.name;
    return ss.str();
}

} // namespace

int main(int argc, char** argv) {
    Options opt;
    if (!parseArgs(argc, argv, opt)) return 1;

    ToyPDF pdf;
    if (opt.checkPdf) {
        pdf.printSumRules(std::cout);
        return 0;
    }
    if (!makeOutputDir(opt.outDir)) return 1;

    Random rng(opt.seed);
    // parseArgs() has checked the run options, so the generators accept them; should the two
    // ever disagree, the generator's refusal is reported like any other error, not left to
    // end the program with an uncaught exception.
    std::unique_ptr<Process> process;
    try {
        if (opt.process == "dy") process = std::make_unique<DrellYan>(pdf, DrellYanConfig{opt.sqrtS, opt.massMin, opt.massMax, opt.kT});
        else process = std::make_unique<QCDDijet>(pdf, DijetConfig{opt.sqrtS, opt.pTMin, opt.yMax, 5});
    } catch (const std::invalid_argument& e) {
        std::cerr << e.what() << "\n";
        return 1;
    }
    std::vector<Plot> plots;
    std::function<void(const Event&)> analyse;

    // Extra per-process tallies, all in pb (weights summed, divided by N at the end),
    // each with its sum of squared weights for the statistical error.
    double fiducial = 0, fiducial2 = 0, forward = 0, forward2 = 0, backward = 0, backward2 = 0;
    // Forward and backward Drell-Yan events by dimuon mass, for A_FB(M). Coarser bins
    // than the mass plot: an asymmetry needs decent statistics in every bin. Only the
    // Drell-Yan branch creates them: a dijet run ignores the mass window, which is then
    // not checked and need not even be a valid histogram range.
    std::optional<Histogram> forwardByMass, backwardByMass;
    // The cross section of each dijet subprocess, by its label, with its sum of squared weights
    // for the error of its share. An event's label is a view of the generator's own string
    // literal, so looking it up compares a few short strings, and with eight subprocesses a
    // plain list is searched quicker than a map.
    struct ChannelXsec { std::string_view channel; double sumW = 0, sumW2 = 0; };
    std::vector<ChannelXsec> channelXsec;

    if (opt.process == "dy") {
        forwardByMass.emplace("forward", "M(mu+ mu-) [GeV]", 30, opt.massMin, opt.massMax);
        backwardByMass.emplace("backward", "M(mu+ mu-) [GeV]", 30, opt.massMin, opt.massMax);
        // A pair of mass M has |y| < ln(sqrt(s) / M), where x1 or x2 reaches 1, so the lightest
        // pairs spread furthest. The rapidity plot reaches that limit for the lowest mass,
        // rounded up, and the muons' pseudorapidity plot 2 units more for the decay: -6 to 6
        // and -8 to 8 at the default window and anything narrower. (Logarithms taken apart,
        // because sqrt(s) / M can overflow.)
        const double yEdge = std::max(6.0, std::ceil(std::log(opt.sqrtS) - std::log(opt.massMin)));
        plots = {
            // 0.5 GeV bins at the default window, fine enough to show the 2.5 GeV width of the Z.
            {"dy_mass.csv", "dsigma/dM [pb/GeV]", Histogram("Dimuon invariant mass", "M(mu+ mu-) [GeV]", 120, opt.massMin, opt.massMax)},
            {"dy_rapidity.csv", "dsigma/dy [pb]", Histogram("Dimuon rapidity", "y(mu+ mu-)", 24, -yEdge, yEdge)},
            // The kick is Gaussian in kx and ky, so pT is Rayleigh distributed and 5 kT holds essentially all of it.
            {"dy_ptZ.csv", "dsigma/dpT [pb/GeV]", Histogram("Dimuon transverse momentum", "pT(mu+ mu-) [GeV]", 20, 0, 5 * std::max(opt.kT, 1.0))},
            // A muon carries at most M/2 + pT(mu mu) across the beam, so with pT(mu mu) < 5 kT
            // this holds every muon of the window: 0-75 GeV (2.5 GeV bins) by default.
            {"dy_muon_pt.csv", "dsigma/dpT [pb/GeV]", Histogram("Muon transverse momentum (both muons)", "pT(mu) [GeV]", 30, 0, std::max(75.0, opt.massMax / 2 + 5 * opt.kT))},
            {"dy_muon_eta.csv", "dsigma/deta [pb]", Histogram("Muon pseudorapidity (both muons)", "eta(mu)", 32, -yEdge - 2, yEdge + 2)},
            {"dy_costheta.csv", "dsigma/dcos [pb]", Histogram("Decay angle: quark vs mu- in dimuon rest frame", "cos(theta*)", 20, -1, 1)},
        };
        analyse = [&](const Event& ev) {
            const Vec4& muM = ev.particles[2].p;
            const Vec4& muP = ev.particles[3].p;
            const Vec4 z = muM + muP;
            const double w = ev.weight;
            // Each muon's pT and eta serve a plot and the detector cut below; worked out once. The
            // muons are massless here, so their pseudorapidity is their rapidity, one logarithm,
            // where asinh(pz / pT) costs an asinh and a square root more: an eighth of the run.
            const double ptM = muM.pT(), ptP = muP.pT(), etaM = muM.rapidity(), etaP = muP.rapidity();
            plots[0].hist.fill(z.m(), w);
            plots[1].hist.fill(z.rapidity(), w);
            plots[2].hist.fill(z.pT(), w);
            // Both muons go into one plot as the two values of one event, so that where they
            // share a bin (their pT differ only by the kick) its error counts them as one entry.
            plots[3].hist.fillBoth(ptM, ptP, w);
            plots[4].hist.fillBoth(etaM, etaP, w);
            plots[5].hist.fill(ev.cosThetaStar, w);
            if (ev.cosThetaStar > 0) {
                forward += w;
                forward2 += w * w;
                forwardByMass->fill(z.m(), w);
            } else {
                backward += w;
                backward2 += w * w;
                backwardByMass->fill(z.m(), w);
            }
            // A typical LHC detector only sees muons that are central and not too soft.
            const auto seen = [](double pt, double eta) { return pt > 25 && std::abs(eta) < 2.5; };
            if (seen(ptM, etaM) && seen(ptP, etaP)) {
                fiducial += w;
                fiducial2 += w * w;
            }
        };
    } else {
        const double p = opt.pTMin;
        plots = {
            {"dijet_pt.csv", "dsigma/dpT [pb/GeV]", Histogram("Parton transverse momentum", "pT [GeV]", 35, p, 8 * p)},
            // Two partons with pT > pTMin have M >= 2 pTMin, so the plot starts there (25 GeV bins at the default cut).
            {"dijet_mass.csv", "dsigma/dM [pb/GeV]", Histogram("Dijet invariant mass", "M(jj) [GeV]", 36, 2 * p, 20 * p)},
            {"dijet_rapidity.csv", "dsigma/dy [pb]", Histogram("Parton rapidity (both partons)", "y", 36, -opt.yMax, opt.yMax)},
            {"dijet_chi.csv", "dsigma/dchi [pb]", Histogram("Dijet angular variable chi = exp|y1 - y2|", "chi", 29, 1, 30)},
        };
        analyse = [&](const Event& ev) {
            const Vec4& j1 = ev.particles[2].p;
            const Vec4& j2 = ev.particles[3].p;
            const double w = ev.weight;
            plots[0].hist.fill(j1.pT(), w);
            plots[1].hist.fill((j1 + j2).m(), w);
            const double y1 = j1.rapidity(), y2 = j2.rapidity();
            plots[2].hist.fillBoth(y1, y2, w); // both partons, as the two values of one event
            plots[3].hist.fill(std::exp(std::abs(y1 - y2)), w);
            auto it = std::find_if(channelXsec.begin(), channelXsec.end(),
                                   [&](const ChannelXsec& c) { return c.channel == ev.channel; });
            if (it == channelXsec.end()) it = channelXsec.insert(it, {ev.channel, 0, 0});
            it->sumW += w;
            it->sumW2 += w * w;
        };
    }

    std::cout << "==============================================================\n";
    std::cout << " ppmc - toy Monte Carlo for proton-proton collisions\n";
    std::cout << "==============================================================\n";
    std::cout << " Process : " << process->name() << "\n";
    std::cout << " sqrt(s) : " << opt.sqrtS << " GeV\n";
    std::cout << " Events  : " << opt.events << "   (seed " << opt.seed << ")\n";
    if (opt.process == "dy") {
        std::cout << " Cuts    : " << opt.massMin << " < M(mu mu) < " << opt.massMax << " GeV\n";
        // The kick moves every muon, so it shapes the muon pT and eta plots, the pT(mu mu) plot
        // and the fiducial numbers: the header names its width like every other setting that
        // bears on the results.
        if (opt.kT > 0) std::cout << " kT kick : " << opt.kT << " GeV   (toy sideways momentum of the pair, Gaussian in kx and ky)\n";
        else std::cout << " kT kick : off\n";
    } else {
        std::cout << " Cuts    : pT > " << opt.pTMin << " GeV, |y| < " << opt.yMax << "\n";
    }

    // ----------------------------- the event loop -----------------------------
    WeightStats stats;
    Event ev;
    int shown = 0;
    const auto t0 = std::chrono::steady_clock::now();
    for (long long i = 0; i < opt.events; ++i) {
        const double w = process->generate(rng, ev);
        stats.add(w);
        if (w <= 0) continue;
        analyse(ev);
        if (shown < opt.show) {
            if (shown == 0) std::cout << "\n--- First few events (lab frame, GeV) ---";
            printEvent(ev, i);
            ++shown;
        }
    }
    const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();

    // Weights summed per bin / N = cross section per bin.
    const double invN = 1.0 / static_cast<double>(stats.n);
    for (auto& pl : plots) pl.hist.scale(invN);
    // The asymmetry is a ratio, so it needs no such scaling.
    if (opt.process == "dy")
        plots.push_back({"dy_afb_mass.csv", "A_FB",
                         Histogram::asymmetry("Forward-backward asymmetry vs dimuon mass", *forwardByMass, *backwardByMass)});

    // --------------------------------- results ---------------------------------
    const double sigma = stats.mean(), err = stats.error();
    std::cout << "\n--- Results ---\n";
    std::cout << std::defaultfloat << std::setprecision(4);
    std::cout << " Total cross section     : " << formatXsec(sigma, err) << "\n";
    if (opt.process == "dy") {
        // Its own error: rejecting events adds binomial noise, so the relative error of
        // the fiducial cross section is larger than that of the total.
        const double fid = fiducial * invN;
        std::cout << " Seen by a detector      : " << formatXsec(fid, mcError(fiducial, fiducial2, stats.n))
                  << "   (both muons pT > 25 GeV, |eta| < 2.5)\n";
        // The acceptance is seen / (seen + rejected), two independent sums; the integrated
        // A_FB is the same kind of ratio of the forward and backward sums.
        const double rejected = stats.sumW - fiducial, rejected2 = stats.sumW2 - fiducial2;
        std::cout << " Detector acceptance     : " << std::setprecision(3) << 100 * fid / sigma << " +- "
                  << std::setprecision(1) << 100 * 0.5 * asymmetryError(fiducial, fiducial2, rejected, rejected2) << " %\n";
        std::cout << " Forward-backward asym.  : A_FB = " << std::setprecision(3) << (forward - backward) / (forward + backward)
                  << " +- " << std::setprecision(2) << asymmetryError(forward, forward2, backward, backward2) << "\n";
        // Events = cross section x integrated luminosity (140 fb^-1 = 140,000 pb^-1): every pair
        // produced, and the part of them a detector would see.
        std::cout << " Expected in 140 fb^-1 (LHC Run 2): " << std::setprecision(3) << std::scientific
                  << sigma * 140e3 << " muon pairs, " << fid * 140e3 << " of them seen" << std::defaultfloat << "\n";
    } else if (!channelXsec.empty()) {
        // Each share is this subprocess's weight over everything, the same kind of ratio as the
        // acceptance, with the same error: without it a reader cannot tell whether two shares a
        // few tenths of a percent apart differ at all.
        std::cout << " Share of the cross section by subprocess:\n";
        std::vector<ChannelXsec> sorted = channelXsec; // largest share first
        std::sort(sorted.begin(), sorted.end(), [](const ChannelXsec& a, const ChannelXsec& b) {
            return a.sumW != b.sumW ? a.sumW > b.sumW : a.channel < b.channel;
        });
        for (const ChannelXsec& c : sorted) {
            const double rest = stats.sumW - c.sumW, rest2 = stats.sumW2 - c.sumW2;
            std::cout << "     " << std::left << std::setw(20) << c.channel << std::right << std::fixed
                      << std::setprecision(1) << std::setw(6) << 100 * c.sumW / stats.sumW << " +- " << std::defaultfloat
                      << std::setprecision(1) << 100 * 0.5 * asymmetryError(c.sumW, c.sumW2, rest, rest2) << " %\n";
        }
        std::cout << std::defaultfloat;
    }
    std::cout << std::setprecision(4);
    std::cout << " Points inside phase space: " << 100.0 * stats.nonZero / stats.n << " %\n";
    if (stats.nonZero > 0)
        std::cout << " Weight efficiency <w>/max: " << sigma / stats.maxW
                  << "   (fraction kept if you unweighted the events)\n";
    else // every weight is 0 (cuts at the kinematic limit, or very few events), so <w>/max is 0/0
        std::cout << " Weight efficiency <w>/max: none, no event fell inside the phase space"
                  << " (generate more events or move the cuts away from the kinematic limit)\n";
    std::cout << " Run time                 : " << std::setprecision(3) << seconds << " s";
    if (seconds > 0) std::cout << "  (" << std::setprecision(3) << stats.n / seconds / 1e6 << " M events/s)";
    std::cout << "\n";

    if (!opt.quiet)
        for (const auto& pl : plots) pl.hist.printASCII(std::cout, pl.yLabel);

    try {
        for (const auto& pl : plots) pl.hist.writeCSV((std::filesystem::path(opt.outDir) / pl.file).string(), pl.yLabel);
    } catch (const std::exception& e) {
        std::cerr << e.what() << "\n";
        return 1;
    }
    std::cout << "\nHistograms written to " << opt.outDir << "/ as CSV (plot them with scripts/plot.py).\n";
    return 0;
}
