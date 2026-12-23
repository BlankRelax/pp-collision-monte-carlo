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
    void fill(double x, double w) {
        // A NaN would fail both range checks below, and converting it to an int is
        // undefined behaviour (in practice a wild index), so count it as overflow.
        if (std::isnan(x)) { over_ += w; return; }
        if (x < lo_) { under_ += w; return; }
        if (x >= hi_) { over_ += w; return; }
        const int k = std::min(n_ - 1, static_cast<int>((x - lo_) / width_));
        sumW_[k] += w;
        sumW2_[k] += w * w;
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
    // F and B (every event lands in one of the two). The result is a histogram of plain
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
    std::string name_, xLabel_;
    int n_;
    double lo_, hi_, width_;
    std::vector<double> sumW_, sumW2_;
    double under_ = 0, over_ = 0;
    bool density_ = true; // divide by the bin width in value() and error()?
};

// Statistical error of the asymmetry (a - b) / (a + b) of two independent sums of
// weights a and b with sums of squared weights a2 and b2, from the derivatives
// 2b/(a + b)^2 and -2a/(a + b)^2. The acceptance a/(a + b) has half this error.
double asymmetryError(double a, double a2, double b, double b2);

} // namespace ppmc
