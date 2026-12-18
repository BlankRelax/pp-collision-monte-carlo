#pragma once
// Physical constants and particle codes. Energies in GeV.

namespace ppmc {

constexpr double PI = 3.14159265358979323846;

// Conversion from natural units (GeV^-2) to picobarns: (hbar c)^2 = 0.3894 mb GeV^2.
constexpr double GEV2_TO_PB = 0.3893794e9;

// Electroweak parameters (tree-level). The mixing angle and alpha are rounded PDG-like
// values; the Z mass and width are those of the 2026 Review of Particle Physics
// (F. Takahashi et al., Particle Data Group, Int. J. Mod. Phys. A 41, 2630011 (2026)).
constexpr double MZ = 91.1879;          // Z boson mass, GeV        (PDG 2026: 91.1879 +- 0.0020)
constexpr double GAMMA_Z = 2.4955;      // Z boson total width, GeV (PDG 2026: 2.4955 +- 0.0023)
constexpr double SIN2_THETA_W = 0.2312; // weak mixing angle, sin^2(theta_W)
constexpr double ALPHA_EM = 1.0 / 128.0; // QED coupling evaluated near the Z mass

// Muon mass, GeV (PDG: 105.6583755 +- 0.0000023 MeV). The program treats the muons as
// massless, which is a fine approximation well above it, but no pair of muons is lighter
// than twice this.
constexpr double MUON_MASS = 0.1056583755;

// Strong coupling at the Z mass, run to other scales at one loop.
constexpr double ALPHA_S_MZ = 0.118;

constexpr int N_COLORS = 3;

// PDG Monte Carlo particle numbering scheme. Antiparticles carry a minus sign.
namespace pdg {
constexpr int d = 1, u = 2, s = 3, c = 4, b = 5;
constexpr int electron = 11, muon = 13;
constexpr int gluon = 21;
constexpr int proton = 2212;
} // namespace pdg

} // namespace ppmc
