#include "ppmc/Histogram.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <utility>

namespace ppmc {

namespace {

// Checks the binning before any member is computed from it: with it done in the
// constructor body, an empty histogram had already divided by nBins = 0 (undefined
// behaviour for a double too, which the sanitizers report, though every compiler so far
// gave inf) before the body got to reject it.
int checkedBins(const std::string& name, int nBins, double lo, double hi) {
    if (nBins <= 0 || !(hi > lo)) throw std::invalid_argument("histogram '" + name + "' needs nBins > 0 and hi > lo");
    return nBins;
}

} // namespace

Histogram::Histogram(std::string name, std::string xLabel, int nBins, double lo, double hi)
    : name_(std::move(name)), xLabel_(std::move(xLabel)), n_(checkedBins(name_, nBins, lo, hi)), lo_(lo), hi_(hi),
      width_((hi - lo) / nBins), invWidth_(1 / width_), sumW_(nBins, 0.0), sumW2_(nBins, 0.0) {}

void Histogram::scale(double f) {
    for (int k = 0; k < n_; ++k) {
        sumW_[k] *= f;
        sumW2_[k] *= f * f;
    }
    under_ *= f;
    over_ *= f;
}

double Histogram::integral() const {
    double total = 0;
    for (double w : sumW_) total += w;
    return total;
}

double Histogram::value(int k) const { return density_ ? sumW_[k] / width_ : sumW_[k]; }

double Histogram::error(int k) const { return density_ ? std::sqrt(sumW2_[k]) / width_ : std::sqrt(sumW2_[k]); }

double asymmetryError(double a, double a2, double b, double b2) {
    // A side with no entries would make the error 0 whatever the other side holds: it is given
    // one entry of the other side's mean weight, sum w^2 / sum w, in its sum of squares (see the
    // declaration). A side with entries has a sum of squares above 0, since every weight is.
    if (a2 == 0 && b2 > 0) a2 = (b2 / b) * (b2 / b);
    if (b2 == 0 && a2 > 0) b2 = (a2 / a) * (a2 / a);
    const double total = a + b;
    return 2 * std::sqrt(b * b * a2 + a * a * b2) / (total * total);
}

Histogram Histogram::asymmetry(std::string name, const Histogram& forward, const Histogram& backward) {
    if (forward.n_ != backward.n_ || forward.lo_ != backward.lo_ || forward.hi_ != backward.hi_)
        throw std::invalid_argument("asymmetry '" + name + "' needs two histograms with the same binning");
    Histogram h(std::move(name), forward.xLabel_, forward.n_, forward.lo_, forward.hi_);
    h.density_ = false;
    for (int k = 0; k < h.n_; ++k) {
        const double f = forward.sumW_[k], b = backward.sumW_[k];
        if (f + b <= 0) continue; // an empty bin stays 0 +- 0
        h.sumW_[k] = (f - b) / (f + b);
        const double e = asymmetryError(f, forward.sumW2_[k], b, backward.sumW2_[k]);
        h.sumW2_[k] = e * e;
    }
    return h;
}

void Histogram::writeCSV(const std::string& path, const std::string& yLabel) const {
    std::ofstream out(path);
    if (!out) throw std::runtime_error("cannot open " + path);
    out << "# " << name_ << "\n# x: " << xLabel_ << "\n# y: " << yLabel << "\n";
    out << "x_low,x_high,value,error\n";
    out << std::setprecision(8);
    for (int k = 0; k < n_; ++k)
        out << lo_ + k * width_ << "," << lo_ + (k + 1) * width_ << "," << value(k) << "," << error(k) << "\n";
    // Buffered output only reaches the disk here, so this is where e.g. a full disk shows up.
    out.close();
    if (!out) throw std::runtime_error("error writing " + path);
}

void Histogram::printASCII(std::ostream& os, const std::string& yLabel, int width) const {
    // The rows set fixed and scientific notation at precisions of their own and left alignment
    // for the bars, so the chart comes out the same whatever the stream arrives with, and the
    // stream is handed back with its formatting as it came: what the caller prints after the
    // chart must come out as it did before.
    const std::ios_base::fmtflags flags = os.flags();
    const std::streamsize precision = os.precision();
    os << std::right;
    double maxAbs = 0;
    bool anyNegative = false;
    for (int k = 0; k < n_; ++k) {
        maxAbs = std::max(maxAbs, std::abs(value(k)));
        anyNegative |= value(k) < 0;
    }
    os << "\n  " << name_ << "   [y = " << yLabel << "]\n";
    os << "  " << std::string(width + 30, '-') << "\n";
    for (int k = 0; k < n_; ++k) {
        const double val = value(k);
        std::string bar;
        if (!anyNegative) {
            const int len = maxAbs > 0 ? static_cast<int>(std::lround(width * val / maxAbs)) : 0;
            bar = std::string(len, '#');
        } else {
            // A signed quantity: the zero line sits in the middle, positive bars grow to
            // the right of it and negative ones to the left.
            const int half = (width - 1) / 2;
            const int len = maxAbs > 0 ? static_cast<int>(std::lround(half * std::abs(val) / maxAbs)) : 0;
            bar = val < 0 ? std::string(half - len, ' ') + std::string(len, '#') + "|"
                          : std::string(half, ' ') + "|" + std::string(len, '#');
        }
        os << "  " << std::setw(9) << std::fixed << std::setprecision(2) << lo_ + k * width_ << " | "
           << std::left << std::setw(width) << bar << std::right << " "
           << std::scientific << std::setprecision(3) << val << "\n";
    }
    os.flags(flags);
    os.precision(precision);
    os << "  " << std::string(width + 30, '-') << "\n";
    os << "  x = " << xLabel_ << "\n";
}

} // namespace ppmc
