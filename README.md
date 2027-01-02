# ppmc: a Monte Carlo simulation of proton-proton collisions

A small, readable C++17 program that simulates what happens when two protons collide at
the Large Hadron Collider (LHC). It predicts **how often** a given kind of collision
happens (the *cross section*) and **what the debris looks like** (energies and directions
of the outgoing particles), using the same basic method as the professional
simulators physicists use (Pythia, Herwig, Sherpa, MadGraph), cut down to about 1,200
lines of code, excluding comments and blank lines (1,791 with them, plus 933 lines of
tests), that you can read in an afternoon.

<p align="center">
  <img src="docs/images/dy_mass.png" width="48%" alt="Simulated Z boson mass peak">
  <img src="docs/images/dy_muon_pt.png" width="48%" alt="Simulated muon transverse momentum">
</p>

*Left: the Z boson shows up as a sharp peak at 91 GeV in the mass of muon pairs.
Right: each muon usually carries about half the Z mass (≈ 45 GeV) of momentum
sideways. Both come straight out of this simulator.*

The peak is about 2.5 GeV wide at half its height, and that width is physics, not
statistics or detector resolution (there is no detector here). It is the Z's total decay
width Γ_Z = 2.4955 GeV, set in `Constants.h`: by the uncertainty principle a particle that
lives only ħ/Γ_Z ≈ 2.6 × 10⁻²⁵ s does not have a sharply defined mass. The width counts
every way the Z can decay, including the decays to neutrinos that no detector sees, and
comparing the total width measured at LEP with the sum of the visible decays is how we
know there are exactly three light neutrino families (N_ν = 2.9963 ± 0.0074). The low-mass
side of the peak sits higher than the high-mass side because the photon's contribution
grows like 1/M² and the proton is more likely to supply the lower-energy partons that
make a lighter pair.

---

## Contents

1. [Quick start](#1-quick-start)
2. [The physics in plain language](#2-the-physics-in-plain-language)
3. [What "Monte Carlo" means here](#3-what-monte-carlo-means-here)
4. [How the simulation works, step by step](#4-how-the-simulation-works-step-by-step)
5. [Reading the output](#5-reading-the-output)
6. [Command-line options](#6-command-line-options)
7. [Tour of the code](#7-tour-of-the-code)
8. [How we know it works](#8-how-we-know-it-works)
9. [What is simplified or left out](#9-what-is-simplified-or-left-out)
10. [Glossary](#10-glossary)
11. [Further reading](#11-further-reading)

---

## 1. Quick start

**You need:** a C++17 compiler (GCC 9+, Clang 9+, or MSVC 2019+). CMake is optional.
Python is optional (two self-tests use it when it is there, one of them only together with
`matplotlib`), and so is `matplotlib` (used for the PNG plots, and for that one test).

### Build with CMake

```bash
git clone https://github.com/BlankRelax/pp-collision-monte-carlo.git
cd pp-collision-monte-carlo
cmake -S . -B build
cmake --build build --config Release
```

(`--config Release` matters to the Visual Studio and Xcode generators, which build Debug
otherwise and keep each configuration in a folder of its own; the Makefile and Ninja
generators build Release by default and ignore it.)

### …or build with a single compiler command

```bash
g++ -std=c++17 -O2 -Iinclude src/*.cpp -o ppmc
```

(GCC 8 also works, but it keeps `std::filesystem` in a separate library: append
`-lstdc++fs` to this command. The CMake build adds it for you.)

### Run it

```bash
./build/ppmc                          # Z bosons decaying to muons (default)
./build/ppmc --process dijet          # quark and gluon scattering ("jets")
./build/ppmc --help                   # all options
```

(On Windows the program is `build\ppmc.exe`, or `build\Release\ppmc.exe` when built with
Visual Studio.)

### Run the self-tests

```bash
cd build && ctest --output-on-failure -C Release      # or run ./build/test_physics directly
```

(`-C Release` names the configuration for Visual Studio and Xcode, which otherwise report
every test as not run; the other generators ignore it.)

### Make PNG plots (optional)

```bash
pip install matplotlib
python scripts/plot.py output             # writes output/*.png next to the CSV files (--help: options)
```

A run of 200,000 events takes well under a second.

---

## 2. The physics in plain language

### Protons are bags of smaller particles

A proton is not a solid ball. It is made of **quarks** (mostly two "up" quarks and one
"down" quark) held together by **gluons**, the carriers of the strong force. On top of
those, there is a constantly fluctuating "sea" of short-lived quark–antiquark pairs.
Physicists call all of these constituents **partons**.

When two protons collide at the LHC (each with 6,500 GeV of energy in Run 2 and 6,800 GeV
in Run 3, which ran at 13.6 TeV from 2022 to June 2026; about 7,000 times the proton's own
mass), what actually collides is **one parton from each proton**. Each parton
carries only a fraction `x` of its proton's momentum, and that fraction is different
every time. The probability of finding a given parton with a given `x` is described by
**parton distribution functions (PDFs)**.

### What we simulate

The program offers two kinds of collision ("processes"):

| `--process` | What happens | Why it's interesting |
|---|---|---|
| `dy` (default) | A quark from one proton and an antiquark from the other annihilate into a **Z boson** or a virtual photon, which immediately decays into a **muon** and an **antimuon**: <br> `q q̄ → Z/γ* → μ⁻ μ⁺` | This is the **Drell–Yan process**. It's clean (muons are easy to detect), its rate is precisely predicted, and it's how the Z boson is measured at the LHC. |
| `dijet` | Two partons bounce off each other via the strong force: <br> `gg → gg`, `qg → qg`, `qq → qq`, `qq̄ → gg`, … | By far the most common hard collisions at the LHC. Each outgoing parton turns into a spray of particles called a **jet**. |

### What the simulator predicts

1. **The cross section σ.** How likely the process is, expressed as an
   effective "target area". It's measured in **barns** (1 barn = 10⁻²⁸ m²); at the
   LHC the handy units are picobarns (pb) and nanobarns (nb). Multiply σ by the
   amount of collision data (the *integrated luminosity*) and you get the number of
   times it happened. For example, 1,000 pb × 140 fb⁻¹ = 140 million Z bosons.
2. **Distributions.** Histograms of measurable quantities: the muons' momenta and
   angles, the mass of the muon pair, the jets' energies, and so on. These are exactly
   the kinds of plots experimental papers compare to.

---

## 3. What "Monte Carlo" means here

A Monte Carlo method answers a question by **averaging over random samples**.

The classic example: to estimate π, throw random darts at a square with a circle drawn
inside. The fraction landing in the circle approaches π/4. Nobody needs to solve an
integral; they just count.

Collision physics works the same way. The cross section is an integral over everything
that can vary in a collision:

$$
\sigma \;=\; \sum_{\text{partons } i,j} \int dx_1\, dx_2\; f_i(x_1)\, f_j(x_2)\;
\int d\Phi\; \frac{d\hat\sigma_{ij}}{d\Phi}
$$

In words: *(probability of finding parton i with momentum fraction x₁ in proton 1)
× (same for parton j in proton 2) × (probability those two partons produce what we
want, at those particular angles and energies)*, summed over every possibility.

This is a 4-to-6-dimensional integral with sharp peaks. Grids and formulas are
hopeless; random sampling is not. For each simulated "event" the program:

1. **Picks random values** for all the variables (`x₁`, `x₂`, angles, …).
2. **Computes a weight** `w` = (value of the integrand at that point) × (volume of
   the region it was sampled from), divided by how likely that point was to be picked.
3. **Records the event** (the four-momenta of all the particles) together with its weight.

Then:

* the **average weight** over N events → the **cross section** σ,
* the **statistical uncertainty** is (standard deviation of the weights) / √N, so
  4× more events gives 2× better precision,
* the **sum of weights falling into a histogram bin**, divided by N → the
  **cross section in that bin**. That's how the plots are made.

### Importance sampling: picking random numbers cleverly

If you sample uniformly, most points land where nothing happens and the result is
noisy. So the program samples **more often where the integrand is large** and gives
those points proportionally **smaller weights**. The answer is the same, but it
converges much faster. Two examples from the code:

* **Z peak and photon continuum:** four events in five draw their dimuon mass² from a
  Breit–Wigner shape, `M² = M_Z² + M_Z Γ_Z tan(ρ)` with `ρ` uniform, so most points sit
  right on the resonance ([`src/DrellYan.cpp`](src/DrellYan.cpp)). Near the peak this is
  the same shape as the mass plot at the top of the page; away from it the plot also
  carries the photon, the interference and the parton densities, which is what makes its
  two wings differ. Far below the peak a Breit–Wigner is almost flat in M², while the
  photon's rate falls like 1/M⁴, so the fifth event draws `1/M²` uniformly instead. Every
  point is weighted by the density of the two shapes together, whichever one drew it
  (*multi-channel* sampling, as the professional generators do). With the Breit–Wigner
  alone, `--mmin 20 --mmax 200` gave its cross section to 3.4 % from 200,000 events; now
  it is 0.2 %.
* **Jets:** the cross section falls like 1/pT⁴, so `1/pT²` is sampled uniformly
  instead of `pT` ([`src/QCDDijet.cpp`](src/QCDDijet.cpp)).

The output line `Weight efficiency <w>/max` tells you how well this works: 1.0 would
mean every event has the same weight (perfect sampling).

---

## 4. How the simulation works, step by step

Everything uses **natural units**: energies, momenta and masses are in GeV, and
the speed of light c = 1. The beams travel along the z axis; proton 1 moves towards +z.

### Step 1 — Parton distribution functions ([`src/PDF.cpp`](src/PDF.cpp))

The toy proton contains up, down and strange quarks and antiquarks, plus gluons. Each
momentum distribution has the simple shape

$$
x f(x) = N\, x^{a}\,(1-x)^{b}
$$

* `(1-x)^b` makes it unlikely for one parton to carry almost all the proton's momentum;
* `x^a` controls behaviour at small `x`. Sea quarks and gluons (a < 0) become very
  numerous at small x.

The normalisations `N` are not free. They are fixed by facts about the proton:

| Rule | Meaning | Check (`ppmc --check-pdf`) |
|---|---|---|
| ∫ (u − ū) dx = 2 | the proton has 2 net up quarks | 2.0000 |
| ∫ (d − d̄) dx = 1 | …and 1 net down quark | 1.0000 |
| Σ ∫ x f(x) dx = 1 | all partons together carry 100 % of the momentum | 1.0000 |

The result: valence quarks carry ~31 % of the momentum, the sea ~21 % (3.5 % for each of
its six distributions, the sea parts of u and d, ū, d̄, s and s̄; the `u` and `d` rows of the
printout hold valence and sea together) and gluons ~48 %, close to what real PDF fits find
at the energies relevant here.

### Step 2a — Drell–Yan: `q q̄ → γ*/Z → μ⁻ μ⁺` ([`src/DrellYan.cpp`](src/DrellYan.cpp))

**Random variables** (six per event, plus one draw to pick the shape `M²` comes from and
one to decide which quark flavour the event is and which proton the quark came from):

| Variable | Meaning | How it's sampled |
|---|---|---|
| `M²` | mass² of the muon pair = energy² of the colliding partons (ŝ) | Breit–Wigner around the Z (four events in five) or 1/M⁴ for the photon continuum |
| `y` | rapidity (how boosted along the beam) of the muon pair | uniform in the allowed range |
| `cos θ*` | angle of the μ⁻ in the pair's rest frame | uniform in [−1, 1] |
| `φ` | azimuthal angle around the beam | uniform in [0, 2π] |
| `kx, ky` | toy sideways kick to the Z (see §9) | two Gaussians of width `--kt`; they move the muons but do not enter the weight |

The momentum fractions follow from `M` and `y`:  `x₁ = (M/√s) e^{+y}`,  `x₂ = (M/√s) e^{−y}`.

**The weight** combines the PDFs with the partonic cross section, summed over u, d, s
quarks, with the quark coming from either proton:

$$
\frac{d\hat\sigma}{d\cos\theta} \;=\; \frac{\pi\alpha^2}{8\,\hat s\, N_c}
\Big[\, \big(|A_{LL}|^2 + |A_{RR}|^2\big)(1+\cos\theta)^2
\;+\; \big(|A_{LR}|^2 + |A_{RL}|^2\big)(1-\cos\theta)^2 \,\Big]
$$

with one amplitude per combination of quark and muon *helicity* (left/right-handed):

$$
A_{ij} = Q_q Q_\mu \;+\; \frac{g_i^q\, g_j^\mu}{\sin^2\theta_W \cos^2\theta_W}\;
\frac{\hat s}{\hat s - M_Z^2 + i M_Z \Gamma_Z}
$$

The first term is photon exchange and the second is Z exchange. The Z couples
differently to left- and right-handed fermions (g_L ≠ g_R), which makes the μ⁻ slightly
prefer the direction of the incoming quark: the *forward–backward asymmetry*, visible
below. Because the program adds the two terms *before* squaring, it also reproduces their
**interference**, which makes the asymmetry swing with mass, from large and negative
below the Z peak to large and positive above it. `N_c = 3` is the number of quark
colours: a quark and antiquark only annihilate if their colours match, which happens
1/3 of the time.

**Building the event:** the two muons are put back-to-back in the pair's rest frame,
each with energy M/2, at angles (θ*, φ). Then a Lorentz boost carries them to the lab
frame, where the pair moves along the beam with rapidity `y`.

<p align="center"><img src="docs/images/dy_costheta.png" width="60%" alt="Forward-backward asymmetry"></p>

*The (1 + cos²θ) shape comes from spin conservation. The tilt to the right comes from
the Z's different couplings to left- and right-handed fermions, the effect LEP and the
LHC use to measure sin²θ_W. Over this 60–120 GeV window the γ/Z interference, negative
below the peak and positive above it, reduces the tilt: Z exchange alone would give
A_FB ≈ 0.09 instead of 0.07.*

<p align="center"><img src="docs/images/dy_afb_mass.png" width="60%" alt="Forward-backward asymmetry versus dimuon mass"></p>

*The same asymmetry, A_FB = (σ_F − σ_B)/(σ_F + σ_B) with F the events where the μ⁻ comes
out on the quark's side and B the rest, in 2 GeV bins of mass (`output/dy_afb_mass.csv`).
Below the Z the interference is destructive for forward muons and the asymmetry is large
and negative; it crosses zero a few GeV below M_Z and climbs to about +0.5 above it. The
slope through the peak depends on sin²θ_W, which is how the LHC experiments measure it.
One caveat: the program knows which proton the quark came from, so it measures the angle
from the true quark direction. A real pp detector cannot tell (the two protons look
identical) and takes the direction the muon pair is boosted along as the quark's, because
the quark usually carries more momentum than the antiquark; that guess is wrong part of
the time, which dilutes the measured asymmetry.*

### Step 2b — Dijets: parton + parton → parton + parton ([`src/QCDDijet.cpp`](src/QCDDijet.cpp))

**Random variables:** the transverse momentum `pT` of the outgoing partons, their two
rapidities `y₃` and `y₄`, and an azimuthal angle `φ`. Momentum conservation then fixes
everything else:

$$
x_1 = \tfrac{p_T}{\sqrt s}\left(e^{y_3} + e^{y_4}\right), \qquad
x_2 = \tfrac{p_T}{\sqrt s}\left(e^{-y_3} + e^{-y_4}\right)
$$

If either `x` exceeds 1, the protons don't have enough energy and the weight is 0. For the
same reason no parton comes out with more energy, `pT cosh y`, than one beam brings in,
`√s/2`, so above `--ptmin` no parton gets beyond |y| = acosh(√s / (2 pT_min)). When that is
less than `--ymax` (at 13 TeV for a `--ptmin` above 144 GeV; at the Tevatron's 1960 GeV it
is 3.67), the rapidities are drawn only up to there, and fewer points are wasted on a
weight of 0.

**The weight** is

$$
\frac{d\sigma}{dy_3\,dy_4\,dp_T^2} = \sum_{i,j} x_1 f_i(x_1)\; x_2 f_j(x_2)\;
\frac{\pi\,\alpha_s^2(p_T)}{\hat s^2}\;\overline{|\mathcal M_{ij}|^2}(\hat s,\hat t,\hat u)
$$

summed over **every** leading-order QCD subprocess (gg→gg, qg→qg, qq→qq, qq′→qq′,
qq̄→qq̄, qq̄→q′q̄′, qq̄→gg, gg→qq̄). The squared matrix elements are the standard textbook
formulas (Ellis–Stirling–Webber, Table 7.1). The strong coupling α_s **runs**: it gets
weaker at higher energy (asymptotic freedom), evaluated at the scale pT. Run the other
way it grows without limit: the one-loop formula used here blows up at the *Landau pole*,
Λ ≈ 0.09 GeV, and is no longer a small expansion parameter anywhere near it (α_s is 0.118
at the Z mass but already 0.20 at 5 GeV), so `--ptmin` must be at least 5 GeV. One
subprocess is then chosen at random in proportion to its share, which decides the
flavours of the outgoing partons. At the lowest cut the rate is already 18 mb, a quarter of
everything that happens when two protons collide (the inelastic pp cross section at 13 TeV is
about 80 mb), and a few GeV lower the formula would give more than that: it would be counting
several parton scatterings per collision, the *multiple parton interactions* that real
generators model as part of the underlying event (section 9).

<p align="center"><img src="docs/images/dijet_pt.png" width="48%" alt="Jet pT spectrum">
<img src="docs/images/dijet_chi.png" width="48%" alt="Dijet chi distribution"></p>

*Left: the jet rate falls by four orders of magnitude between 50 and 400 GeV. Right:
χ = exp|y₁ − y₂| is the variable experiments use to look for new physics. At a fixed
dijet mass, QCD's Rutherford-like scattering gives a nearly flat dσ/dχ, and new physics
would show up as an excess at small χ (wide angles). This plot sums over all masses: a
pair with p_T > 50 GeV at large χ must be heavy, since M = p_T(√χ + 1/√χ), and heavy
pairs are rarer, so the curve falls.*

### Step 3 — Analysis ([`src/main.cpp`](src/main.cpp))

Every event is passed to a small "analysis" that computes observables (the dimuon
mass, muon momenta, jet rapidities, …) and fills weighted histograms
([`src/Histogram.cpp`](src/Histogram.cpp)). For Drell–Yan it also applies the cuts of a
typical LHC detector (both muons with pT > 25 GeV and |η| < 2.5) to show how many
events would actually be *seen*, and counts forward and backward events in bins of mass
for the asymmetry plot above.

---

## 5. Reading the output

A default run prints something like this (abridged):

```
 Process : Drell-Yan  pp -> gamma*/Z -> mu+ mu-
 sqrt(s) : 13000 GeV
 Events  : 200000   (seed 12345)
 Cuts    : 60 < M(mu mu) < 120 GeV
 kT kick : 2 GeV   (toy sideways momentum of the pair, Gaussian in kx and ky)

--- First few events (lab frame, GeV) ---
  Event 0:  d dbar -> gamma*/Z -> mu mu
    weight = 1.289e+03 pb,  x1 = 0.04578,  x2 = 0.001066,  Q = 90.80 GeV
    name  status             E        px        py         pz       pT       y
    d     in            297.60      0.00      0.00     297.60     0.00
    dbar  in              6.93      0.00      0.00      -6.93     0.00
    mu-   out           169.81    -40.33    -20.57     163.66    45.27    2.00
    mu+   out           134.72     40.15     20.12     127.01    44.91    1.76
    momentum balance (in - out): (-0.004, 0.181, 0.447, -0.004)
    (non-zero because of the toy kT kick; the rest of the proton, not simulated, recoils)

--- Results ---
 Total cross section     : 1.067 +- 0.0015 nb
 Seen by a detector      : 430 +- 1.5 pb   (both muons pT > 25 GeV, |eta| < 2.5)
 Detector acceptance     : 40.3 +- 0.1 %
 Forward-backward asym.  : A_FB = 0.0709 +- 0.0026
 Expected in 140 fb^-1 (LHC Run 2): 1.493e+08 muon pairs, 6.020e+07 of them seen
```

The header names every setting that bears on the results: the collision energy, the number
of events and the seed, the mass window, and the width of the toy sideways kick of section 4
(`off` with `--kt 0`), which moves the muons and so shapes the muon plots and the fiducial cross
section. A dijet run's header names its pT and rapidity cuts instead.

How to read the event record:

* `in` rows are the two colliding partons. Here a down quark carrying 4.6 % of proton 1's
  momentum hit an anti-down quark carrying 0.11 % of proton 2's. The fractions are printed
  to four significant digits whatever their size (`x2 = 3.890e-05` for a parton of a light
  or very forward pair), the weight to four and the scale Q to two decimals.
* `out` rows are the final particles. `E, px, py, pz` is the four-momentum in GeV;
  `pT` is the momentum sideways to the beam (what detectors measure best); `y` is the
  rapidity (0 = perpendicular to the beam, large = close to the beam pipe).
* Because x₁ > x₂, the system is boosted towards +z, so both muons have positive rapidity.

Each cross section, the acceptance and A_FB carry their statistical uncertainty (one
standard error), so a change between two seeds, energies or mass windows can be judged
against it: A_FB moving by 0.002 means nothing here, by 0.02 something. The last line turns
the two cross sections into numbers of events, σ × ∫L dt (section 2), for the 140 fb⁻¹ of
LHC Run 2: every muon pair produced in the mass window, and the part a detector would see.

A dijet run (`ppmc --process dijet`) ends instead with

```
--- Results ---
 Total cross section     : 11.09 +- 0.021 ub (microbarn)
 Share of the cross section by subprocess:
     gg -> gg              54.1 +- 0.1 %
     qg -> qg              38.0 +- 0.1 %
     qq' -> qq'             3.9 +- 0.05 %
     gg -> q qbar           1.6 +- 0.04 %
     qq -> qq               1.1 +- 0.03 %
     q qbar -> q qbar       1.0 +- 0.03 %
     q qbar -> gg           0.1 +- 0.01 %
     q qbar -> q' qbar'     0.1 +- 0.008 %
 Points inside phase space: 96.83 %
 Weight efficiency <w>/max: 0.2904   (fraction kept if you unweighted the events)
```

Jets above 50 GeV are ten thousand times as common as Z bosons, so the cross section comes
out in microbarns (the program picks the unit to suit the number, from femtobarns for the
8.5 fb of a 1–5 TeV muon pair, `--mmin 1000 --mmax 5000`, to millibarns for the 18 mb of jets
above the lowest cut, `--ptmin 5`). Under it, the share of the cross section each subprocess
takes, largest first, each with the error of that ratio, so that two shares a few tenths of a
percent apart can be told apart or not. The last two lines say how well the sampling of
section 3 works: the points that landed inside the phase space (here 3 % of them asked the
protons for more momentum than they have, an x above 1 in section 4, and were given weight
0), and the average weight over the largest one, which would be 1 if every event had the
same weight. A Drell–Yan run prints the same two lines: every point lands inside the mass
window, and the efficiency is 0.40.

After the summary, text-mode histograms are drawn in the terminal and saved as CSV files
in `output/`: `dy_mass`, `dy_rapidity`, `dy_ptZ`, `dy_muon_pt`, `dy_muon_eta`, `dy_costheta`
and `dy_afb_mass` for Drell–Yan, `dijet_pt`, `dijet_mass`, `dijet_rapidity` and `dijet_chi`
for dijets. Each file starts with three comment lines (`# title`, `# x: axis label`,
`# y: axis label`), then the header `x_low,x_high,value,error` and one row per bin. `value`
is a differential cross section such as dσ/dM in pb/GeV (for `dy_afb_mass.csv` the
asymmetry itself) and `error` its Monte Carlo statistical uncertainty, √(Σw²)/(N × bin
width) for a cross section, where w is the weight an event puts into the bin: the two muons
of a pair, or the two partons of a dijet, that land in the same bin of their shared plot
count as one entry of weight 2w, not as two independent entries of w, since they are the
same event. (Counted as two, the errors of the muon pT plot came out 20 % too small with
the default kick, which leaves both muons in one bin in 44 % of the events, and √2 too
small with the kick off, when the two muons have exactly the same pT.) The asymmetry file's
error follows from those of the forward and backward sums of each bin; a bin whose events
all fell on one side reads ±1 with the error 2/n, n its effective number of entries
(Σw)²/Σw², so 2 for a single event, where the usual formula gives 0, a claim of certainty
from events that say nothing about how far from ±1 the asymmetry is (in a 2,000-event run
of the 20–200 GeV window section 6 suggests, 9 of the 30 bins are such), and a bin with no
events at all reads 0 ± 0. Readers that do not skip `#` lines need telling:
`pandas.read_csv(path, comment="#")`, or
`numpy.loadtxt(path, delimiter=",", comments="#", skiprows=4)` (`skiprows` counts the
comment lines too). Use `scripts/plot.py` to turn them into PNGs; it skips any other CSV
in the directory, leaves the empty bins of the asymmetry file out rather than drawing them
as a measured 0, and keeps that plot's axis within ±1.1 however far the error bars of its
thin bins reach.

---

## 6. Command-line options

| Option | Default | Meaning |
|---|---|---|
| `--process dy\|dijet` | `dy` | Which collision to simulate |
| `--events N` | 200000 | Number of events, as an integer or in exponent form (`1e6`). Error shrinks like 1/√N |
| `--seed S` | 12345 | Random seed. Same seed → the same sequence of random numbers on every compiler and platform, so results agree to floating-point rounding (bit for bit only with the same compiler, build flags and maths library) |
| `--sqrts E` | 13000 | Proton–proton collision energy in GeV (LHC: 7000 and 8000 in Run 1, 13000 in Run 2, 13600 in Run 3) |
| `--out DIR` | `output` | Where to write the CSV histograms |
| `--show N` | 3 | Print the first N events that fell inside the phase space in full, each numbered by its place in the run (a point outside it has weight 0 and no particles to show, so a dijet record can read `Event 3`) |
| `--quiet` | off | Don't draw text histograms |
| `--check-pdf` | off | Print the PDF sum rules and exit |
| `--help` | | Print the options and exit |
| `--mmin`, `--mmax` | 60, 120 | Drell–Yan: muon-pair mass window in GeV, at or above twice the muon mass (2m_μ ≈ 0.2113 GeV: no lighter pair of muons exists); the muon pT histogram spans 0 to M_max/2 + 5K, where K is `--kt` (at least 0–75 GeV), and the pair's rapidity histogram reaches its kinematic limit ±ln(√s/M_min), rounded up (at least ±6; the muon η histogram 2 more) |
| `--kt K` | 2 | Drell–Yan: width of the toy sideways kick in GeV (0 = off); the pT(μμ) histogram spans 0–5K (at least 0–5 GeV) |
| `--ptmin P` | 50 | Dijets: minimum parton pT in GeV; at least 5, below which α_s(pT) is no longer small; the parton pT histogram spans P to 8P and the dijet mass histogram 2P (the lightest pair two partons above the cut can make) to 20P |
| `--ymax Y` | 4.5 | Dijets: maximum \|rapidity\| of each parton; the parton rapidity histogram spans ±Y (the χ histogram always 1–30) |

An option that belongs to the other process is ignored with a warning (so a forgotten
`--process dijet` does not go unnoticed), a missing or malformed value is an error, and
`--check-pdf` needs none of the run options.

Things to try:

```bash
ppmc --sqrts 7000                      # how does the Z rate change at the 2011 LHC energy?
ppmc --sqrts 13600                     # Run 3 energy (2022-2026): the Z rate rises another 4 %, to 1.109 nb
ppmc --mmin 66 --mmax 116              # the ATLAS mass window, for a like-for-like comparison (section 8)
ppmc --mmin 20 --mmax 200              # see the photon take over at low mass
ppmc --process dijet --ptmin 500       # high-energy jets: qg -> qg (46.6 %) overtakes gg -> gg (40.6 %)
ppmc --process dijet --sqrts 1960      # the Tevatron (it collided p and anti-p, so only roughly)
```

---

## 7. Tour of the code

```
include/ppmc/
  Vec4.h        Four-vectors: invariant mass, pT, rapidity, Lorentz boosts
  Random.h      Seeded random-number generator (64-bit Mersenne Twister, portable sampling)
  Constants.h   Physical constants (Z mass, couplings, ...) and particle ID codes
  PDF.h         Toy parton distribution functions
  Event.h       The event record: list of particles + weight
  Process.h     Interface every physics process implements: generate(rng, event) -> weight
  DrellYan.h    q qbar -> gamma*/Z -> mu mu
  QCDDijet.h    All 2 -> 2 QCD scatterings
  Histogram.h   Weighted histograms with CSV and text output
src/
  PDF.cpp, DrellYan.cpp, QCDDijet.cpp, Histogram.cpp   implementations
  main.cpp      Command line, the event loop, the analysis, and the printout
tests/
  test_physics.cpp   Physics self-tests (see below)
  check_help.cmake   Runs ppmc --help for ctest: the usage must come out, every option in it, with exit code 0
  check_exit_codes.cmake   Runs ppmc for ctest with a refused option, an --out that cannot be a directory, a
                     CSV file that cannot be written and an option of the other process: the exit status
                     must be 1 for the first three and 0 for the last, every message on the error stream
  check_readme_record.cmake   Runs the default run of each process for ctest: the headers, and the first
                     event of the Drell-Yan one, must come out as section 5 shows them, digit for digit
  check_reproducible.cmake   Runs each process for ctest with one seed twice and another once: the same
                     seed must give the same printout and CSV files byte for byte, another seed different
                     ones, and the files must be exactly the ones section 5 names
  check_histogram_ranges.cmake   Runs Drell-Yan for ctest with two option sets, and dijets with one, and reads
                     the ranges of the plots back from the CSV files: they must be the ones section 6 promises
  check_normalisation.py   Runs each process for ctest (when Python is there) and reads the CSV files
                     against the printout: each histogram must integrate to the cross section it
                     reports, the errors must add up to its statistical error, and the asymmetry
                     file must average to its A_FB
  check_plot.cmake   Runs each process for ctest (when Python and matplotlib are there) and scripts/plot.py
                     on their CSV files with a stray CSV beside them: the eleven PNGs must come out,
                     named after the histograms, the stray file be passed over with a word about it, and
                     the asymmetry file's one-sided and empty bins be drawn and left out without a warning
scripts/
  plot.py       CSV -> PNG plots
.github/workflows/
  ci.yml        GitHub Actions: build, self-tests and a plot smoke run on Linux, macOS and Windows,
                and the build and self-tests again under the sanitizers and libstdc++'s checks on Linux
```

The heart of the program is the event loop in `main.cpp`. Everything else exists to
make each line of it meaningful:

```cpp
for (long long i = 0; i < opt.events; ++i) {
    const double w = process->generate(rng, ev);   // random collision + its weight
    stats.add(w);                                   // running average = cross section
    if (w > 0) analyse(ev);                         // fill histograms with weight w
}
```

**Adding a new process** means writing a class that derives from `Process`, picks
random kinematics, computes the weight in pb, and fills an `Event`. `DrellYan.cpp` is
the best template.

Particles are identified by the standard [PDG Monte Carlo numbering scheme](https://pdg.lbl.gov/2026/reviews/rpp2026-rev-monte-carlo-numbering.pdf):
1 = d, 2 = u, 3 = s, 21 = gluon, 13 = μ⁻, and a minus sign for antiparticles.

---

## 8. How we know it works

The self-tests (`ctest` or `./build/test_physics`) check the code against things
known independently of it:

| Test | What it checks |
|---|---|
| Random numbers | Same seed gives the same stream, built only from the standard-defined Mersenne Twister output (so it is identical across compilers); uniforms in [0, 1); Gaussians with mean 0, variance 1, the two of each Box–Muller pair uncorrelated |
| Histograms | Values land in the right bin, underflow or overflow; NaN is counted as overflow instead of corrupting memory; a value just below the upper edge lands in the last bin even where the arithmetic rounds its position in bin widths up to the number of bins (an index past the last bin otherwise: over two bins from −1 to 1, 0.9999999999999999 − (−1) is already exactly 2, whether the position is then divided by the bin width or, as the histogram does, multiplied by its inverse); a bin shows its weights summed and divided by the number of events and the bin width, with the error √(Σw²) treated the same way, as the CSV files promise (values or errors off by the bin width, or errors scaled like the weights instead of their squares, would otherwise reach every plot unnoticed), and the underflow and overflow are scaled with the bins; the two values of one event (both muons, both partons) filled together enter a bin they share as one entry of twice the weight, with its square in the error, and go to the underflow and overflow as before (filled one at a time, the bin's error would come out too small by √2); the bin-by-bin asymmetry of two histograms and its error match a hand calculation, and a bin whose events all fell on one side has the error of one entry of its mean weight on the other, 2/n for n effective entries and 2 for a single event, where the formula alone gives 0 whatever the side holds; the CSV file written for each has the layout section 5 describes, three `#` lines, the header and one row per bin with those values and errors, an asymmetry's as plain numbers, and a file that cannot be opened is reported; the bar chart drawn in the terminal has one row per bin with its lower edge, a bar of `#` in proportion to the largest value and the value itself, and with a negative bin a zero line down the middle of the bar field with the bars growing to either side of it, and a histogram with nothing in its range is drawn as rows without bars rather than dividing 0 by 0; the chart comes out the same whatever notation, precision and alignment the stream arrives with, and hands the stream back with them unchanged, as does the printout of the PDF sum rules (both left their own behind, so a number printed after them came out with three or four digits) |
| Lorentz kinematics | Boosts preserve mass, are reversible, and shift rapidity additively; the boost by a system's four-momentum and mass, with which the generators carry decay products to the lab, is the boost by its velocity and carries the system's own rest vector (m, 0, 0, 0) to its momentum; pT, η, rapidity and mass match a hand calculation for a momentum (3, 4, 12) with energy 13 (massless: η = y = ln 5) and 15 (η = ln 5, y = ln 3), and so do the azimuth, atan2(4, 3), the Minkowski product of the two, 13 × 15 − 169 = 26 (a vector's with itself is its mass squared), and twice a vector, which has twice the pT and the same η, y and azimuth. The detector cut and four of the plots depend on pT and η, and nothing else checks them: a pT made of px and pz, or an η taken from \|p\| instead of pT, roughly doubles the fiducial cross section (the analysis takes the massless muons' η as their rapidity, one logarithm where asinh(pz/pT) costs an asinh and a square root more, an eighth of the run; the two agree to rounding, and the CSV files are byte for byte the same) |
| PDF sum rules | 2 net up quarks, 1 net down quark, no net strangeness and 100 % of the momentum, each to 10⁻⁶. The valence differences u − ū and d − d̄ are integrated as differences: on their own the sea and gluon number densities grow like x^(a−1) with a < 0 and have no finite integral. The form the Drell–Yan generator uses, from x and ln x, agrees with the plain one to 10⁻¹⁴ |
| Z peak | At √ŝ = M_Z the partonic cross section matches the textbook Breit–Wigner formula σ = 12π Γ(Z→qq̄, one colour) Γ(Z→μμ) / (N_c M_Z² Γ_Z²) to 1 %, for an up-type and a down-type quark (the only place the d-quark Z couplings are checked). With the colour-summed width Γ(Z→qq̄) = N_c Γ(one colour) the denominator would carry N_c² |
| QED limit | Far below the Z it reduces to the pure-photon result 4πα²Q_q²/(3N_c ŝ) |
| Asymmetry | Above the Z peak the μ⁻ prefers the quark direction, and the whole angular distribution dσ̂/d cos θ for uū and dd̄ → μ⁺μ⁻ matches the PDG's γ + Z + interference formula, which is written with vector and axial couplings instead of helicity amplitudes (*Review of Particle Physics* 2026, Electroweak Model review, eqs. 10.47–10.49, at tree level), to 10⁻¹² at seven masses from 40 to 200 GeV. This pins the size of the asymmetry and its swing through the Z peak, which the peak and QED checks cannot see |
| Conservation | Four-momentum is conserved in every generated event; seen from the muon pair's rest frame, the record's μ⁻ makes the generated angle θ* with the incoming quark; the subprocess label of a Drell–Yan event names the flavour of the pair in its record, and a dijet event's x₁, x₂ and hard scale Q, which the printout shows, are the incoming momentum fractions and the partons' pT; every dijet event conserves quark flavour, and so electric charge, its incoming partons are the toy proton's (d, u, s, their antiquarks and the gluon) and its outgoing partons are the ones its subprocess label names: two gluons for gg → gg and q q̄ → gg, a quark and its antiquark of one of the five flavours for gg → q q̄ and of another flavour than came in for q q̄ → q' q̄', the incoming quark and a gluon for qg → qg, and the incoming quarks themselves for qq → qq, qq' → qq' and q q̄ → q q̄, with the parton that the t-channel pole of the matrix element follows (the quark in qg → qg, parton 1 in qq' → qq' and q q̄ → q q̄) in slot 3 of the record, whose rapidity is y₃ in the matrix element; the labels were pinned only by their cross sections before, which a swapped quark and gluon or a pair of the wrong flavour would leave unchanged; a reused event record is fully reset |
| Toy kT kick | The checks above run without it; with the default `--kt 2` the muon pair still has the generated mass and rapidity in every event, and its px and py average 0 with variance kT² each and no correlation. A kick along a fixed diagonal (kx = ky), one of the wrong width, or a boost that tilts the pair's rapidity would otherwise go unnoticed |
| Cross sections | The average event weight matches a direct grid integration of the same formulas, done in different variables (Drell–Yan from 60 to 120 GeV, and from 20 to 200 GeV, where the masses below 60 GeV, mostly photon exchange, make 40 % of the rate and the error must also be below 1 %, which a Breit–Wigner alone does not manage; dijets, each of the eight subprocesses on its own, with its sum over flavours written out in the test rather than taken from the generator), and so does the forward-backward asymmetry of the generated Drell–Yan events. This checks every Jacobian and phase-space factor, the identical-parton factors of ½ in gg → gg, qq → qq and q q̄ → gg, the five flavours gg → q q̄ can make, and the sign of cos θ* when the quark comes from beam 2, which A_FB depends on but the cross section does not. The dijet generator sums the flavour channels of a pair of partons as a multiple of one matrix element, which is only right for 3 to 6 produced flavours, so it refuses 2 and 7 and runs with 3 and 6 |
| Generator configuration | Built directly, as the tests build them, the generators refuse what the command line refuses before any event is generated: a Drell–Yan generator a mass window that is upside down, empty, starting at 0 or reaching √s, and a negative kick width; a dijet generator a pT cut below 5 GeV or of half √s or more, and a rapidity cut of 0 or less; a kick width of 0 and a pT cut of exactly 5 GeV are accepted. None of the refused settings would fail on its own: each would run and mislead, with every event of weight 0 (an upside-down window, a cut at half √s), every event misweighted (a window from 0, whose continuum sampling variable 1/M² is unbounded, gives 42 nb; a pT cut of 1 GeV gives 3 b with α_s = 0.34, and one below the Landau pole 6 × 10²¹ pb with a negative α_s that the weight squares), or a negative rapidity cut applied as if it were positive |
| Dijet rapidity range | At 1960 GeV no parton above 50 GeV gets beyond \|y\| = 3.67, inside the cut \|y\| < 4.5, so the rapidities are drawn only up to there: the gg → gg cross section still matches the grid over all of \|y\| < 4.5, partons still come out beyond \|y\| = 3.6, and two thirds of the points land inside the phase space (47 % when the whole cut range was drawn) |
| Running α_s | α_s(M_Z) = 0.118 and decreases with energy; at the lowest pT cut, 5 GeV, it is 0.203, the "already 0.20" of section 4, and the one-loop formula passes through infinity at the Landau pole Λ = M_Z exp(−1/(2 b₀ α_s(M_Z))) = 0.088 GeV, section 4's "about 0.09": huge just above it, negative just below (a change of α_s(M_Z), of the number of flavours or of the formula would move both numbers and leave section 4 stale) |
| Matrix elements | All eight 2 → 2 formulas give the exact fractions worked out by hand from Ellis–Stirling–Webber Table 7.1 at two (ŝ, t̂, û) points (e.g. gg → gg = 243/8 at 90°), so a wrong coefficient, colour factor or sign anywhere fails |
| Symmetry | gg→gg and qq→qq are symmetric under t̂ ↔ û (identical particles) |
| Beam assignment | In qg → qg the outgoing quark comes out on the side of the beam it came from (t-channel gluon exchange). This is the only visible effect of the t̂ ↔ û swap for a gluon from beam 1, which leaves the cross section unchanged |
| Command line | A `--ptmin` below 5 GeV, a `--mmin` below twice the muon mass, a negative `--show`, a missing option value or an unusable `--out` are refused before any event is generated; `--events 1e3` is accepted; `--check-pdf` runs without the run options and prints the sum rules and momentum fractions of section 4 to the digits shown there (2.0000, 1.0000, 0.0000 and 1.0000; 25.7 % and 12.6 % for u and d, 3.5 % for each of the four sea rows, 47.7 % for the gluon); an option of the other process draws a warning and is otherwise ignored (a dijet run with an upside-down mass window still runs); a `--seed` with a minus sign (which the library's parser would otherwise wrap to 2⁶⁴ − 1 in silence), an `--events` that is not a whole number, one beyond 2⁶³ or one of 0, a misspelt option and an unknown process are refused as well, and so are a `--sqrts` of 0, a Drell–Yan mass window that is upside down or reaches `--sqrts`, a negative `--kt`, a `--ptmin` of half `--sqrts` and a `--ymax` of 0; `--help` prints the usage, naming every option, and exits with 0, and the exit status, which is all a script running the program has to go by, tells a failed run from a finished one: a refused option, an `--out` that cannot be a directory and a run whose CSV files cannot be written (a directory where the first would go; the results are printed first, so they are not lost) exit with 1 and a run that only drew a warning with 0, each message on the error stream rather than in the printout (the other checks here ignore the status and read the two streams as one); `--show` prints the first event of each process as section 5 shows it, line by line, with the remark about the toy kT kick for Drell–Yan and none for dijets, whose momentum balances exactly, and asked for 10 of 20 dijet events above a 6 TeV cut, of which only events 0 and 3 land inside the phase space, prints exactly those two records, numbered by their place in the run (nothing checked `--show` for more than one event, nor what becomes of the points outside); a dijet run just above threshold, where no event lands inside the phase space, says so instead of printing the weight efficiency as nan; the dimuon rapidity plot of a 4–12 GeV window reaches its kinematic limit, \|y\| = 8.1, instead of stopping at ±6, and the ranges of all the Drell–Yan plots, read back from the CSV files, are the ones section 6 promises: for a 20–200 GeV window with `--kt 4` the muon pT plot reaches 120 GeV (M_max/2 + 5K), the pT(μμ) plot 20 GeV (5K), the rapidity plot ±7 (ln(√s/M_min) = 6.5, rounded up) and the muon η plot ±9, and with the default window and `--kt 0` each sits at its floor, 75 GeV, 5 GeV, ±6 and ±8, and the dijet plots follow the cuts, for `--ptmin 100 --ymax 3` the parton pT plot 100–800 GeV, the mass plot 200–2,000 GeV, the rapidity plot ±3 and the χ plot 1–30; a second run of either process with the same seed prints the same events and results and writes byte-identical CSV files, and another seed changes every one of them (the promise of the `--seed` row of section 6, which nothing else checked end to end, nor that `--seed` is read at all), and the files are exactly the seven and the four that section 5 names (the other tests read only the printout, and the plot step of the CI workflow counts the PNGs without naming them); the default run prints the results section 5 shows, digit for digit, with the 2 GeV kick named in its header (`off` with `--kt 0`: the one setting that bore on the results and went unnamed), and the 66–116 GeV runs at 13 and 7 TeV and the default dijet run give the toy columns of the table below (the two leading dijet shares with their errors, 54.1 ± 0.1 % and 38.0 ± 0.1 %), the default dijet run prints the rest of the results section 5 shows for it as well, 11.09 ± 0.021 µb, every one of its eight shares with its error, largest first, 96.83 % of the points inside the phase space and a weight efficiency of 0.2904, and the default Drell–Yan run its 100 % and 0.4023 (the two sampling lines were checked nowhere before), and the two things to try of section 6 that promise a result give it, 1.109 ± 0.0015 nb at 13.6 TeV, 4 % above the default run, and above a 500 GeV cut the list of shares opening with qg → qg at 46.6 ± 0.2 % and then gg → gg at 40.6 ± 0.2 %, so the numbers this README quotes are the program's and not a stale copy, and in all six `--quiet` and `--show 0` keep the text histograms and the event records out of the printout, which nothing else checked; and the two ends of the unit ladder, which those runs do not reach: jets above the lowest cut, `--ptmin 5`, print their 18.31 ± 0.021 mb in millibarns and a 1–5 TeV window its 8.548 ± 0.02 fb in femtobarns (they read `1.831e+04 ub` and `0.008548 pb` while the ladder stopped at microbarns and picobarns); and the headers of both default runs and the first event of the Drell–Yan one come out as section 5 shows them, line by line and digit for digit (the record's layout was pinned, its numbers, the first thing a reader compares with a terminal of their own, and the two headers nowhere) |
| CSV files | For 2,000 events of each process, every plot whose range holds all the events integrates (Σ value × bin width) to the total cross section the printout reports, to the four digits printed: the Drell–Yan mass, rapidity, pT(μμ) and cos θ* plots, twice it for the muon pT plot, which takes both muons, and twice it for the dijet rapidity plot, which takes both partons. The errors of those plots must add up to the printout's as well: Σ (error × bin width)² is Σw²/N² over the events, and the printed error is √(Σw²/N² − σ²/N), so the two must agree to the digits printed for the four one-entry plots, the two-entry plots must lie between 2 and 4 times Σw²/N² (one entry of weight 2w where the two values share a bin, two of w where they do not), and with `--kt 0`, when both muons have the same pT and always share a bin, the muon pT plot must sit at exactly 4 times it (counted as two independent entries, the way the plot was filled before, it sits at 2). Every bin of the asymmetry file lies within ±1, and the file's bins, averaged with the cross section of each read from the mass plot, must give the A_FB the printout reports, to the digits printed (a file with F and B swapped gives its negative). The histogram tests check a bin's value and error against Σw/(N × width) and √(Σw²)/(N × width) on their own; nothing read the files a run writes against the numbers it prints, so a histogram scaled by N twice or not at all, filled once instead of once per muon, an error column scaled like the weights or an asymmetry with the wrong sign would have reached every plot unnoticed. This test needs Python and is left out of `ctest` without it |
| Smoke runs | Each process generates 2,000 events end to end and writes its CSV files into `build/smoke_out/` |
| Plots | `scripts/plot.py`, given the CSV files of a 2,000-event run of each process with a CSV file of another kind beside them, writes the eleven PNGs section 5 names, each after its histogram, into the second directory it is given, and passes over the stray file with a word about it, as section 5 promises; the Drell–Yan run takes a 20–200 GeV window, whose asymmetry file then has bins with events on one side only and bins with none (9 and 4 of its 30, which the test makes sure of), which the script must draw with their error bars and leave out without a warning on the error stream (the CI workflow counted the PNGs of the smoke runs, and nothing else ran the script, nor put a file of another kind or an empty bin in its way). This test needs Python and matplotlib and is left out of `ctest` without them |

Every push and pull request also runs all of this on GitHub Actions
(`.github/workflows/ci.yml`) on Linux, macOS and Windows: a CMake build with compiler
warnings treated as errors (GCC, Clang and MSVC alike), `ctest` with `matplotlib` installed
beforehand, so that the plot test is among the tests, and then `scripts/plot.py` on the smoke
runs' CSV files, which must produce all eleven PNGs. On Linux it then builds and
runs `ctest` once more under AddressSanitizer and UBSan, which stop the run at the first
out-of-bounds access, use after free or undefined operation, whether or not the numbers came
out right, with libstdc++'s own checks switched on as well (`_GLIBCXX_ASSERTIONS`): every
index into a vector or string is compared with its size, and an empty `std::optional` refuses
to be dereferenced. AddressSanitizer watches only the memory a container owns, so an index
past the last channel of the dijet table, which grows by `push_back` and owns room beyond its
size, or a forward-by-mass histogram read in a dijet run, where none exists, would get past it.

**Comparison with real LHC measurements.** The Drell–Yan rows use the experiments' own
definitions. A *total* cross section counts every muon pair in the mass window, whichever
way the muons go: the experiments measure inside their detector acceptance and extrapolate
with a theory calculation, while the program has no acceptance to undo. A *fiducial* cross
section counts only the pairs with both muons at pT > 25 GeV and |η| < 2.5, which is
ATLAS's fiducial region at 13 TeV and exactly the program's "seen by a detector" line. (The
experiments combine electron and muon pairs; the rate per lepton flavour is the same.)
`ppmc --mmin 66 --mmax 116` reproduces the toy columns, with `--sqrts 7000` for the 7 TeV
row.

| Quantity | This toy | Real world | Comment |
|---|---|---|---|
| Total σ(pp → Z/γ* → μ⁺μ⁻), 66 < M < 116 GeV, 13 TeV | 1.05 nb | 1.981 ± 0.057 nb, ATLAS [1] | The full theory includes higher-order QCD corrections (about +20 %: the next-to-leading-order "K-factor" for inclusive Z production at the LHC is about 1.2, and the order after that adds only 2 % more [4]) and real PDFs. Getting within a factor 2 with toy PDFs and lowest-order physics is the expected level. |
| Fiducial σ, both muons pT > 25 GeV and \|η\| < 2.5, 66 < M < 116 GeV, 13 TeV | 0.426 nb | 0.779 ± 0.017 nb, ATLAS [1] | Low by the same factor as the total (1.83 against 1.88): the toy gets the muons' angles and momenta about right; it is the overall rate that is short |
| Total σ, 60 < M < 120 GeV, 13 TeV | 1.07 nb | 1.91 ± 0.10 nb, CMS (preliminary) [2] | The wider window changes little: the Z peak dominates both numbers |
| Total σ, 66 < M < 116 GeV, 7 TeV | 0.60 nb | 0.990 ± 0.024 nb, ATLAS [3] | Half the 13 TeV rate: at 7 TeV the colliding partons need twice the momentum fraction (x ≈ 0.013 instead of 0.007 for a Z at y = 0), and there are fewer of them |
| Ratio 13 TeV / 7 TeV, 66 < M < 116 GeV | 1.75 | 2.00 | Most of the missing higher-order correction cancels in the ratio, so what is left measures the toy PDFs: between x ≈ 0.013 and 0.007 the real parton densities rise faster than the toy's x^−0.3 |
| Fraction of momentum in gluons | 48 % | ≈ 45–50 % at Q ~ 100 GeV | Built into the toy PDFs |
| Low-pT jets dominated by | gg → gg (54 %), qg → qg (38 %) | gluon-initiated | Qualitatively right |

The measured uncertainties are the statistical, systematic and luminosity errors added in
quadrature; the references [1]–[4] are in section 11.

Use this program to **learn how event generators work**, not to make precision predictions.

---

## 9. What is simplified or left out

Real event generators do much more. In rough order of importance, this toy leaves out:

* **Real PDFs and their evolution.** Real parton distributions are fitted to data and
  change with the energy scale Q (DGLAP evolution). These toy PDFs have a fixed shape,
  tuned to look roughly like real ones at Q ~ 100 GeV. Libraries like
  [LHAPDF](https://lhapdf.hepforge.org/) provide the real thing.
* **Higher-order corrections.** Only the lowest order in the couplings is computed.
  Next-to-leading-order QCD corrections raise the Drell–Yan rate by about 20 % (the
  "K-factor" of section 8); the order after that adds only 2 % more.
* **Parton showers.** In reality the colliding and outgoing partons radiate many extra
  gluons. This is what gives the Z its sideways momentum. Here a Gaussian kick of width
  `--kt` is a stand-in that leaves the pair's mass and rapidity as generated, so the event
  record shows a momentum imbalance of (m_T − M) cosh y in energy and (m_T − M) sinh y along
  the beam, with m_T = √(M² + k_T²), which physically would be absorbed by the unsimulated
  rest of the protons. For a Z it is small (4 MeV in the record of section 5), but it grows
  with the boost and shrinks with the mass: in a 20–24 GeV window the typical event is short
  by a GeV, and a pair thrown to |y| = 6.3 by a 6 GeV kick by 290 GeV.
* **Hadronisation.** Quarks and gluons are never seen alone; they turn into jets of
  pions, kaons, protons, … The dijet events here stop at the parton level.
* **The underlying event.** The rest of each proton also produces soft particles,
  several further parton scatterings of a few GeV among them (section 4), and at the LHC
  dozens of proton pairs collide at once ("pile-up").
* **Heavy quarks and other processes.** No charm or bottom in the proton, no W bosons,
  top quarks, Higgs bosons, …
* **Detector effects.** The "seen by a detector" number is just a geometric cut, with no
  efficiencies or resolution smearing.

Each of these is a good extension project.

---

## 10. Glossary

| Term | Meaning |
|---|---|
| **GeV** | Giga-electron-volt, the unit of energy, momentum and mass (c = 1). A proton's mass ≈ 0.938 GeV. |
| **√s** | Total collision energy of the two protons (13,000 GeV = 13 TeV at the LHC in Run 2, 13.6 TeV in Run 3). |
| **ŝ** ("s-hat") | Energy² of the two colliding *partons*: ŝ = x₁ x₂ s. |
| **t̂, û** | The other two Mandelstam variables, measuring momentum transfer, i.e. how sharply the partons scatter. |
| **Parton** | A constituent of the proton: quark, antiquark or gluon. |
| **x** | Fraction of the proton's momentum carried by a parton. |
| **PDF** | Parton distribution function: f(x) is the density of partons with momentum fraction x. |
| **Cross section σ** | Effective target area for a process; proportional to its probability. 1 pb = 10⁻⁴⁰ m². |
| **Integrated luminosity ∫L dt** | How much collision data was collected, in inverse cross-section units (e.g. 140 fb⁻¹). Events = σ × ∫L dt. The *instantaneous* luminosity L is the collision rate per unit cross section, in cm⁻² s⁻¹. |
| **pT** | Transverse momentum: momentum perpendicular to the beam. |
| **Rapidity y** | ½ ln((E+pz)/(E−pz)); how far a particle points along the beam. Differences in y are unchanged by boosts along the beam. |
| **Pseudorapidity η** | −ln tan(θ/2), the purely geometric version of y (equal to y for massless particles). |
| **Four-vector** | (E, px, py, pz). Its "length" √(E² − p²) is the particle's mass, the same in every frame. |
| **Lorentz boost** | Change of reference frame to one moving at constant velocity (special relativity). |
| **Matrix element \|M\|²** | The quantum-mechanical probability of a specific partonic reaction, from Feynman diagrams. |
| **α_s, α** | Strengths of the strong and electromagnetic forces. |
| **Breit–Wigner** | The resonance shape of an unstable particle like the Z; its width Γ is inversely proportional to its lifetime. |
| **Event weight** | How much one simulated event contributes to the cross section, in pb. |
| **Jet** | Collimated spray of hadrons from an energetic quark or gluon. |

---

## 11. Further reading

* R.K. Ellis, W.J. Stirling, B.R. Webber, *QCD and Collider Physics* (Cambridge, 1996). The Drell–Yan and 2→2 formulas used here.
* A. Buckley et al., "General-purpose event generators for LHC physics", *Physics Reports* 504 (2011) 145, [arXiv:1101.2599](https://arxiv.org/abs/1101.2599). How the real generators work.
* T. Sjöstrand, "Monte Carlo Event Generation for LHC", [CERN lecture notes](https://arxiv.org/abs/hep-ph/0611247).
* M.D. Schwartz, *Quantum Field Theory and the Standard Model* (Cambridge, 2014). Chapter on e⁺e⁻ → μ⁺μ⁻ and the Z.
* [Particle Data Group](https://pdg.lbl.gov/): reference values for every constant in `Constants.h`. The Z mass and width used here, M_Z = 91.1879 GeV and Γ_Z = 2.4955 GeV, are those of the 2026 *Review of Particle Physics*.
* The measurements and the calculation that section 8 compares with:
  1. ATLAS Collaboration, "Measurement of W± and Z-boson production cross sections in pp collisions at √s = 13 TeV with the ATLAS detector", *Phys. Lett. B* 759 (2016) 601, [arXiv:1603.09222](https://arxiv.org/abs/1603.09222). 81 pb⁻¹; the total and fiducial Z cross sections for 66 < M < 116 GeV are in its Table 3.
  2. CMS Collaboration, "Measurement of inclusive W and Z boson production cross sections in pp collisions at √s = 13 TeV", [CMS-PAS-SMP-15-004](https://cms-results.web.cern.ch/cms-results/public-results/preliminary-results/SMP-15-004/index.html) (2015). A preliminary result from 43 pb⁻¹, for 60 < M < 120 GeV.
  3. ATLAS Collaboration, "Precision measurement and interpretation of inclusive W⁺, W⁻ and Z/γ* production cross sections with the ATLAS detector", *Eur. Phys. J. C* 77 (2017) 367, [arXiv:1612.03016](https://arxiv.org/abs/1612.03016). 4.6 fb⁻¹ at 7 TeV; the total Z/γ* cross section for 66 < M < 116 GeV is in its Table 9.
  4. T. Carli, K. Rabbertz, S. Schumann, "Studies of Quantum Chromodynamics at the LHC", in *The Large Hadron Collider: Harvest of Run 1* (Springer, 2015) 139, [arXiv:1506.03239](https://arxiv.org/abs/1506.03239). The size of the NLO and NNLO corrections to inclusive Z production, and a tour of QCD at the LHC.

## License

MIT. See [LICENSE](LICENSE).
