#pragma once
// A weighted 1D histogram that can print itself as text and save itself as CSV.

#include <algorithm>
#include <cmath>
#include <ostream>
#include <string>
#include <vector>

namespace ppmc {

class Histogram {
public:
    // Requires nBins > 0 and hi > lo (throws std::invalid_argument otherwise).
    Histogram(std::string name, std::string xLabel, int nBins, double lo, double hi);

    // Adds weight w to the bin containing x (values outside [lo, hi), and NaN, are
    // counted as underflow/overflow and do not appear in the plot). Defined here so that it
    // inlines into the analysis, which fills nine histograms per Drell-Yan event and five per
    // dijet event: as a function of its own, the call cost about a third as much as the binning.
    void fill(double x, double w) { add(binOf(x), w); }
    // Adds weight w at x1 and at x2, two values of one event (both muons of a pair, both partons
    // of a dijet). Where the two land in the same bin the event enters it once with weight 2w:
    // the two are one entry, not two independent ones, and their contribution to the bin's
    // error (sqrt of the sum of squared weights) is (2w)^2, not 2w^2. Filled one at a time they
    // would count as independent, and the error would come out too small by up to sqrt(2): the
    // two muons of a pair have nearly the same pT, and with the default kick share a bin of the
    // muon pT plot in 44 % of the events, which understated its errors by 20 % (by sqrt(2)
    // exactly with the kick off, when both muons have the same pT).
    void fillBoth(double x1, double x2, double w) {
        const int k1 = binOf(x1), k2 = binOf(x2);
        if (k1 == k2) add(k1, 2 * w);
        else { add(k1, w); add(k2, w); }
    }
    // Multiplies every bin by f (used to divide by the number of generated events).
    void scale(double f);

    // Sum of all in-range bin contents.
    double integral() const;
    // Weight that fell below lo / at or above hi (or was NaN).
    double underflow() const { return under_; }
    double overflow() const { return over_; }
    const std::string& name() const { return name_; }
    int bins() const { return n_; }

    // What bin k shows: its content divided by the bin width, i.e. a differential cross
    // section d(sigma)/dx, with the statistical error sqrt(sum of w^2) treated the same
    // way. (A histogram made by asymmetry() holds plain numbers instead; see there.)
    double value(int k) const;
    double error(int k) const;

    // The forward-backward asymmetry (F - B) / (F + B) of two histograms with the same
    // binning, bin by bin, with the error that follows from the independent errors of
    // F and B (every event lands in one of the two): asymmetryError() below, which gives a
    // bin whose events all fell on one side 2/n rather than 0. A bin with no events at all
    // stays 0 +- 0, which scripts/plot.py leaves out. The result is a histogram of plain
    // numbers, not densities: its value() and error(), and so its text and CSV output,
    // are not divided by the bin width. Throws std::invalid_argument if the binnings
    // differ.
    static Histogram asymmetry(std::string name, const Histogram& forward, const Histogram& backward);

    // Writes columns x_low, x_high, value, error, as value() and error() define them.
    // Throws std::runtime_error if the file cannot be opened or written.
    void writeCSV(const std::string& path, const std::string& yLabel) const;
    // Prints a horizontal bar chart of value(). If any bin is negative, the zero line
    // runs down the middle and the bars grow to either side of it.
    void printASCII(std::ostream& os, const std::string& yLabel, int width = 50) const;

private:
    // The bin x falls in: 0 to n_ - 1 inside [lo, hi), -1 below lo and n_ at or above hi, and
    // n_ for a NaN too, which fails both comparisons: converting one to an int would be
    // undefined behaviour (in practice a wild index), so it counts as overflow. The position
    // in bin widths, (x - lo) / width, is taken as a product with 1 / width, worked out once
    // in the constructor: a division costs several times a multiplication, and the analysis
    // bins nine values per Drell-Yan event. The min() keeps a value just below hi in the last
    // bin where the subtraction or the product rounds its position up to n_.
    int binOf(double x) const {
        if (x < lo_) return -1;
        if (!(x < hi_)) return n_;
        return std::min(n_ - 1, static_cast<int>((x - lo_) * invWidth_));
    }
    // Adds weight w to bin k of binOf(): the underflow for -1, the overflow for n_.
    void add(int k, double w) {
        if (k < 0) under_ += w;
        else if (k >= n_) over_ += w;
        else { sumW_[k] += w; sumW2_[k] += w * w; }
    }

    std::string name_, xLabel_;
    int n_;
    double lo_, hi_, width_, invWidth_; // invWidth_ = 1 / width_, for binOf()
    std::vector<double> sumW_, sumW2_;
    double under_ = 0, over_ = 0;
    bool density_ = true; // divide by the bin width in value() and error()?
};

// Statistical error of the asymmetry (a - b) / (a + b) of two independent sums of
// weights a and b with sums of squared weights a2 and b2, from the derivatives
// 2b/(a + b)^2 and -2a/(a + b)^2. The acceptance a/(a + b) has half this error. A side
// with no entries makes that 0 whatever the other side holds, as if events that all fell
// on one side proved the asymmetry to be +-1: such a side is given one entry of the other
// side's mean weight, sum w^2 / sum w (the mean over its effective entries), in its sum of
// squares, its sum staying 0, which makes the error 2/n, n the effective number of
// entries (sum w)^2 / sum w^2 of the populated side: 2 for a single event, the whole range.
double asymmetryError(double a, double a2, double b, double b2);

} // namespace ppmc
