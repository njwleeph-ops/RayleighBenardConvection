#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <cmath>
#include <cstdlib>
#include <ctime>
#include <iomanip>
#include <chrono>
#include <algorithm>
#include <sys/stat.h>

#ifdef _OPENMP
#include <omp.h>
#endif

/**
 * Simulation Parameters - FIXED for Turbulent (Ra = 10^12)
 */

// Grid Dimensions
constexpr int NX = 2048;
constexpr int NY = 1024;

// Physics parameters
constexpr double RA = 1.0e12;
constexpr double PR = 1.0;
constexpr double T_HOT = 1.0;
constexpr double T_COLD = 0.0;
constexpr double DELTA_T = T_HOT - T_COLD;

// LBM parameters
constexpr double CS2 = 1.0 / 3.0;
constexpr double CS = 0.577350269;

// Relaxation parameters
// Use moderate base viscosity and rely on Smaogrinsky for stability
constexpr double TAU_F_BASE = 0.505;
constexpr double NU_BASE = (TAU_F_BASE - 0.5) * CS2;
constexpr double ALPHA_BASE = NU_BASE /PR;
constexpr double TAU_G_BASE = ALPHA_BASE / CS2 + 0.5;

// Smagorinsky LES parameters
constexpr double CS_SMAG = 0.1;
constexpr double DELTA_SMAG = 1.0;

// Compute buoyancy parameter to achieve target Ra
constexpr double H = static_cast<double>(NY);
constexpr double BETA_G = RA * NU_BASE * ALPHA_BASE / (DELTA_T * H * H * H);

// Time stepping
constexpr int MAX_ITERATIONS = 500000;
constexpr int OUTPUT_INTERVAL = 1000;
constexpr int PRINT_INTERVAL = 100;

// Initial perturbation strength
constexpr double PERTURBATION_AMPLITUDE = 0.1;

/**
 * D2Q9 Lattice Velocities and Weights
 */

// Lattice directions
constexpr int Q = 9;

// Discrete velocities
constexpr int EX[Q] = {0, 1, 0, -1, 0, 1, -1, -1, 1};
constexpr int EY[Q] = {0, 0, 1, 0, -1, 1, 1, -1, -1};

// Lattice weights
constexpr double W[Q] = {
  4.0/9.0,
  1.0/9.0, 1.0/9.0, 1.0/9.0, 1.0/9.0,
  1.0/36.0, 1.0/36.0, 1.0/36.0, 1.0/36.0
};

// Opposite direction indices
constexpr int OPP[Q] = {0, 3, 4, 1, 2, 7, 8, 5, 6};

/**
 * MRT Transformation Matrix and Relaxation Rates
 */

// MRT Transformation matrix
const double M_MAT[Q][Q] = {
  { 1,  1,  1,  1,  1,  1,  1,  1,  1},  // rho (conserved)
  {-4, -1, -1, -1, -1,  2,  2,  2,  2},  // e (energy)
  { 4, -2, -2, -2, -2,  1,  1,  1,  1},  // eps (energy square)
  { 0,  1,  0, -1,  0,  1, -1, -1,  1},  // jx (conserved)
  { 0, -2,  0,  2,  0,  1, -1, -1,  1},  // qx (energy flux x)
  { 0,  0,  1,  0, -1,  1,  1, -1, -1},  // jy (conserved)
  { 0,  0, -2,  0,  2,  1,  1, -1, -1},  // qy (energy flux y)
  { 0,  1, -1,  1, -1,  0,  0,  0,  0},  // pxx (stress)
  { 0,  0,  0,  0,  0,  1, -1,  1, -1}   // pxy (stress)
};

// Inverse MRT matrix (precomputed)
const double M_INV[Q][Q] = {
  { 1.0/9,  -1.0/9,   1.0/9,   0,       0,       0,       0,       0,       0     },
  { 1.0/9,  -1.0/36, -1.0/18,  1.0/6,  -1.0/6,   0,       0,       1.0/4,   0     },
  { 1.0/9,  -1.0/36, -1.0/18,  0,       0,       1.0/6,  -1.0/6,  -1.0/4,   0     },
  { 1.0/9,  -1.0/36, -1.0/18, -1.0/6,   1.0/6,   0,       0,       1.0/4,   0     },
  { 1.0/9,  -1.0/36, -1.0/18,  0,       0,      -1.0/6,   1.0/6,  -1.0/4,   0     },
  { 1.0/9,   1.0/18,  1.0/36,  1.0/6,   1.0/12,  1.0/6,   1.0/12,  0,       1.0/4 },
  { 1.0/9,   1.0/18,  1.0/36, -1.0/6,  -1.0/12,  1.0/6,   1.0/12,  0,      -1.0/4 },
  { 1.0/9,   1.0/18,  1.0/36, -1.0/6,  -1.0/12, -1.0/6,  -1.0/12,  0,       1.0/4 },
  { 1.0/9,   1.0/18,  1.0/36,  1.0/6,   1.0/12, -1.0/6,  -1.0/12,  0,      -1.0/4 }
};

/**
 * Global Arrays
 */

// Distribution functions
std::vector<double> f(NX * NY * Q);
std::vector<double> f_temp(NX * NY * Q);
std::vector<double> g(NX * NY * Q);
std::vector<double> g_temp(NX * NY * Q);

// Macroscopic fields
std::vector<double> rho(NX * NY);
std::vector<double> ux(NX * NY);
std::vector<double> uy(NX * NY);
std::vector<double> T(NX * NY);

// Auxiliary fields
std::vector<double> nu_eff(NX * NY);
std::vector<double> tau_f_local(NX * NY);

/**
 * Utility Functions
 */
inline int idx(int x, int y) {
  return y * NX + x;
}

inline int fidx(int x, int y, int q) {
  return (y * NX + x) * Q + q;
}

// Periodic boundary in x
inline int periodic_x(int x) {
  if (x < 0) return x + NX;
  if (x >= NX) return x - NX;
  return x;
}

// Random number in range [a, b]

inline double rand_range(double a, double b) {
  return a + (b - a) * (static_cast<double>(rand()) / RAND_MAX);
}

/**
 * Equilibrium Distribution Functions
 */

inline double f_eq(int q, double rho_local, double ux_local, double uy_local) {
  double eu = EX[q] * ux_local + EY[q] * uy_local;
  double usq = ux_local * ux_local + uy_local * uy_local;
  return W[q] * rho_local * (1.0 + eu / CS2 + eu * eu / (2.0 * CS2 * CS2) - usq / (2.0 * CS2));
}

inline double g_eq(int q, double T_local, double ux_local, double uy_local) {
  double eu = EX[q] * ux_local + EY[q] * uy_local;
  double usq = ux_local * ux_local + uy_local * uy_local;
  return W[q] * T_local * (1.0 + eu / CS2 + eu * eu / (2.0 * CS2 * CS2) - usq / (2.0 * CS2));
}

/**
 * Initialization
 */

void initialize() {
  std::cout << "Initializing simulation..." << std::endl;
  std::cout << "  Grid: " << NX << "x" << NY << std::endl;
  std::cout << "  Ra = " << std::scientific << RA << std::endl;
  std::cout << "  Pr = " << PR << std::endl;
  std::cout << "  Base nu = " << NU_BASE << std::endl;
  std::cout << "  Base tau_f = " << TAU_F_BASE << std::endl;
  std::cout << "  beta * g = " << BETA_G << std::endl;

  srand(static_cast<unsigned>(time(nullptr)));

  #pragma omp parallel for collapse(2)
  for (int y = 0; y < NY; ++y) {
    for (int x = 0; x < NX; ++x) {
      int i = idx(x, y);

      // Initial density
      rho[i] = 1.0;

      // Initial veocity (zero with small perturbations)
      ux[i] = 0.0;
      uy[i] = 0.0;

      // Initial temperature: linear profile + random perturbation
      double y_norm = static_cast<double>(y) / (NY - 1);
      T[i] = T_HOT - (T_HOT - T_COLD) * y_norm;

      // Add stronger perturbation in middle region to trigger instabilities
      if (y > NY / 4 && y < 3 * NY / 4) {
        double perturb = PERTURBATION_AMPLITUDE * (rand_range(-1.0, 1.0));
        // Add some sinusoidal modes to seed roll structures
        perturb += 0.05 * std::sin(2.0 * M_PI * x / NX * 4.0) * std::sin(M_PI * y_norm);
        perturb += 0.03 * std::sin(2.0 * M_PI * x / NX * 8.0) * std::sin(M_PI * y_norm);
        perturb += 0.02 * std::sin(2.0 * M_PI * x / NX * 16.0) * std::sin(M_PI * y_norm);
        T[i] += perturb * DELTA_T;
      }

      // Clamp temperatures
      T[i] = std::max(T_COLD, std::min(T_HOT, T[i]));

      // Initialize distribution functions to equilibrium
      for (int q = 0; q < Q; ++q) {
        f[fidx(x, y, q)] = f_eq(q, rho[i], ux[i], uy[i]);
        g[fidx(x, y, q)] = g_eq(q, T[i], ux[i], uy[i]);
      }

      // Initialize effective viscosity
      nu_eff[i] = NU_BASE;
      tau_f_local[i] = TAU_F_BASE;
    }
  }

  std::cout << "Initialization complete." << std::endl;
}

/**
 * Compute Maco Quantities
 */

void compute_macroscopic() {
  #pragma omp parallel for collapse(2)
  for (int y = 0; y < NY; ++y) {
    for (int x = 0; x < NX; ++x) {
      int i = idx(x, y);

      double rho_sum = 0.0;
      double ux_sum = 0.0;
      double uy_sum = 0.0;
      double T_sum = 0.0;

      for (int q = 0; q < Q; ++q) {
        double fval = f[fidx(x, y, q)];
        double gval = g[fidx(x, y, q)];

        rho_sum += fval;
        ux_sum += EX[q] * fval;
        uy_sum += EY[q] * fval;
        T_sum += gval;
      }
      
      rho[i] = rho_sum;
      ux[i] = ux_sum / rho_sum;
      uy[i] = uy_sum / rho_sum;
      T[i] = T_sum;
    }
  }
}

/**
 * Smagorisnky LES Model
 */
 
void compute_smagorinsky() {
  #pragma omp parallel for collapse(2)
  for (int y = 1; y < NY - 1; ++y) {
    for (int x = 0; x < NX; ++x) {
      int i = idx(x, y);

      // Compute velocity gradients using central differences
      int xp = periodic_x(x + 1);
      int xm = periodic_x(x - 1);
      int yp = y + 1;
      int ym = y - 1;

      double dudx = (ux[idx(xp, y)] - ux[idx(xm, y)]) / 2.0;
      double dudy = (ux[idx(x, yp)] - ux[idx(x, ym)]) / 2.0;
      double dvdx = (uy[idx(xp, y)] - uy[idx(xm, y)]) / 2.0;
      double dvdy = (uy[idx(x, yp)] - uy[idx(x, ym)]) / 2.0;

      // Strain rate tensor components
      double S11 = dudx;
      double S22 = dvdy;
      double S12 = 0.5 * (dudy + dvdx);

      // Strain rate magnitude |S| = sqrt(2 * S_ij * S_ij)
      double S_mag = std::sqrt(2.0 * (S11 * S11 + S22 * S22 + 2.0 * S12 * S12));

      // Turbulent viscosity: nu_t = (Cs * Delta)^2 * |S|
      double nu_t = CS_SMAG * CS_SMAG * DELTA_SMAG * DELTA_SMAG * S_mag;

      // Total effective viscosity
      nu_eff[i] = NU_BASE + nu_t;

      // Update local relaxation time
      tau_f_local[i] = nu_eff[i] / CS2 + 0.5;

      // Ensure stability (tau > 0.5)
      tau_f_local[i] = std::max(0.501, tau_f_local[i]);
    }
  }

  // Handle boundary rows
  for (int x = 0; x < NX; ++x) {
    nu_eff[idx(x, 0)] = NU_BASE;
    nu_eff[idx(x, NY - 1)] = NU_BASE;
    tau_f_local[idx(x, 0)] = TAU_F_BASE;
    tau_f_local[idx(x, NY - 1)] = TAU_F_BASE;
  }
}

/**
 * MRT Collision Operator
 */

void collision_mrt() {
  #pragma omp parallel for collapse(2)
  for (int y = 0; y < NY; ++y) {
    for (int x = 0; x < NX; ++x) {
      int i = idx(x, y);
    
      double rho_local = rho[i];
      double ux_local = ux[i];
      double uy_local = uy[i];
      double T_local = T[i];
      double tau_local = tau_f_local[i];

      /**
       * Fluid (Momentum) - MRT Collision
       */

      // Get local distributions
      std::array<double, Q> f_local;
      for (int q = 0; q < Q; ++q) f_local[q] = f[fidx(x, y, q)];
    
      // Transform to moment space: m = M * f
      std::array<double, Q> m;
      for (int k = 0; k < Q; ++k) {
        m[k] = 0.0;
        for (int q = 0; q < Q; ++q) m[k] += M_MAT[k][q] * f_local[q];
      }

      // Compute equilibrium moments
      double usq = ux_local * ux_local + uy_local * uy_local;
      std::array<double, Q> m_eq;
      m_eq[0] = rho_local;                                                  // rho
      m_eq[1] = rho_local * (-2.0 + 3.0 * usq);                             // e
      m_eq[2] = rho_local * (1.0 - 3.0 * usq);                              // eps
      m_eq[3] = rho_local * ux_local;                                       // jx
      m_eq[4] = -rho_local * ux_local;                                      // qx
      m_eq[5] = rho_local * uy_local;                                       // jy
      m_eq[6] = -rho_local * uy_local;                                      // qy
      m_eq[7] = rho_local * (ux_local * ux_local - uy_local * uy_local);    // pxx
      m_eq[8] = rho_local * ux_local * uy_local;                            // pxy
    
      // Relaxation times for each moment
      double omega_nu = 1.0 / tau_local;    // Related to viscosity
      
      std::array<double, Q> s;
      s[0] = 0.0;
      s[1] = 1.1;
      s[2] = 1.1;
      s[3] = 0.0;
      s[4] = 1.2;
      s[5] = 0.0;
      s[6] = 1.2;
      s[7] = omega_nu;
      s[8] = omega_nu;

      // Relax moments toward equilibrium
      for (int k = 0; k < Q; ++k) m[k] = m[k] - s[k] * (m[k] - m_eq[k]);

      // Add buoyancy force using exact difference method
      double T_ref = 0.5 * (T_HOT + T_COLD);
      double F_y = rho_local * BETA_G * (T_local - T_ref);

      // Force contribution to momentum (moment space)
      // For MRT, we add force in distribution space after transformation back

      // Transform back to distribution space: f = M^(-1) * m
      std::array<double, Q> f_new;
      for (int q = 0; q < Q; ++q) {
        f_new[q] = 0.0;
        for (int k = 0; k < Q; ++k) f_new[q] += M_INV[q][k] * m[k];
      }

      // Add forcing term using Guo's forcing scheme
      for (int q = 0; q < Q; ++q) {
        double eu = EX[q] * ux_local + EY[q] * uy_local;
        double force_term = (1.0 - 0.5 * omega_nu) * W[q] * (
          (EY[q] - uy_local) / CS2 + eu * EY[q] / (CS2 * CS2)
        ) * F_y;
        f_new[q] += force_term;
      }

      // Store result
      for (int q = 0; q < Q; ++q) {
        f[fidx(x, y, q)] = f_new[q];
      }

      /**
       * Temperature - BGK Collision 
       */

      double tau_g = ALPHA_BASE / CS2 + 0.5;
      double omega_g = 1.0 / tau_g;

      for (int q = 0; q < Q; ++q) {
        double g_eq_val = g_eq(q, T_local, ux_local, uy_local);
        g[fidx(x, y, q)] = g[fidx(x, y, q)] - omega_g * (g[fidx(x, y, q)] - g_eq_val);
      }
    }
  }
}

/**
 * Streaming Step
 */

void streaming() {
  // Stream fluid distribtuions
  #pragma omp parallel for collapse(2)
  for (int y = 0; y < NY; ++y) {
    for (int x = 0; x < NX; ++x) {
      for (int q = 0; q < Q; ++q) {
        // Source position
        int xs = periodic_x(x - EX[q]);
        int ys = y - EY[q];

        // Handle y-boundaries
        ys = std::max(0, ys);
        ys = std::min(ys, NY - 1);

        f_temp[fidx(x, y, q)] = f[fidx(xs, ys, q)];
        g_temp[fidx(x, y, q)] = g[fidx(xs, ys, q)];
      } 
    }
  }

  // Swap buffers
  std::swap(f, f_temp);
  std::swap(g, g_temp);
}

/**
 * Boundary Conditions
 */

void apply_boundary_conditions() {
  // Bottom Wall: no slip and T = T_HOT
  #pragma omp parallel for 
  for (int x = 0; x < NX; ++x) {
    int i = idx(x, 0);

    double rho_wall = (f[fidx(x, 0, 0)] + f[fidx(x, 0, 1)] + f[fidx(x, 0, 3)] +
                       2.0 * (f[fidx(x, 0, 4)] + f[fidx(x, 0, 7)] + f[fidx(x, 0, 8)]));
    
    f[fidx(x, 0, 2)] = f[fidx(x, 0, 4)];
    f[fidx(x, 0, 5)] = f[fidx(x, 0, 7)] - 0.5 * (f[fidx(x, 0, 1)] - f[fidx(x, 0, 3)]);
    f[fidx(x, 0, 6)] = f[fidx(x, 0, 8)] + 0.5 * (f[fidx(x, 0, 1)] - f[fidx(x, 0, 3)]);

    rho[i] = rho_wall;
    ux[i] = 0.0;
    uy[i] = 0.0;

    // Temperature 
    T[i] = T_HOT;
    for (int q = 0; q < Q; ++q) g[fidx(x, 0, q)] = g_eq(q, T_HOT, 0.0, 0.0);
  }

  // Top Wall: no slip and T = T_COLD
  #pragma omp parallel for
  for (int x = 0; x < NX; ++x) {
    int i = idx(x, NY - 1);

    double rho_wall = (f[fidx(x, NY - 1, 0)] + f[fidx(x, NY - 1, 1)] + f[fidx(x, NY - 1, 3)] + 
                       2.0 * (f[fidx(x, NY - 1, 2)] + f[fidx(x, NY - 1, 5)] + f[fidx(x, NY - 1, 6)]));

    f[fidx(x, NY - 1, 4)] = f[fidx(x, NY - 1, 2)];
    f[fidx(x, NY - 1, 7)] = f[fidx(x, NY - 1, 5)] + 0.5 * (f[fidx(x, NY - 1, 1)] - f[fidx(x, NY - 1, 3)]);
    f[fidx(x, NY - 1, 8)] = f[fidx(x, NY - 1, 6)] - 0.5 * (f[fidx(x, NY - 1, 1)] - f[fidx(x, NY - 1, 3)]);

    rho[i] = rho_wall;
    ux[i] = 0.0;
    uy[i] = 0.0;

    // Temperature: anti-bounce back for Dirichlet BC
    T[i] = T_COLD;
    for (int q = 0; q < Q; ++q) g[fidx(x, NY - 1, q)] = g_eq(q, T_COLD, 0.0, 0.0);
  }
}

/**
 * Diagnostics
 */

struct Diagnostics {
  double Nu;
  double Re;
  double T_mean;
  double ux_max;
  double uy_max;
  double KE;
};

Diagnostics compute_diagnostics() {
  Diagnostics diag;
  
  double sum_T = 0.0;
  double sum_KE = 0.0;
  double max_ux = 0.0;
  double max_uy = 0.0;
  double sum_dTdy_bottom = 0.0;

  #pragma omp parallel for reduction(+:sum_T, sum_KE, sum_dTdy_bottom) reduction(max:max_ux, max_uy)
  for (int x = 0; x < NX; ++x) {
    for (int y = 0; y < NY; ++y) {
      int i = idx(x, y);

      sum_T += T[i];
      sum_KE += 0.5 * rho[i] * (ux[i] * ux[i] + uy[i] * uy[i]);

      double abs_ux = std::abs(ux[i]);
      double abs_uy = std::abs(uy[i]);
      max_ux = std::max(abs_ux, max_ux);
      max_uy = std::max(abs_uy, max_uy);
    }

    // Temperature gradient at bottom wall
    double dTdy = (T[idx(x, 1)] - T[idx(x, 0)]) / 1.0;
    sum_dTdy_bottom += dTdy;
  }

  diag.T_mean = sum_T / (NX * NY);
  diag.KE = sum_KE;
  diag.ux_max = max_ux;
  diag.uy_max = max_uy;
  
  // Nusselt number
  double mean_dTdy = sum_dTdy_bottom / NX;
  diag.Nu = -H * mean_dTdy / DELTA_T;

  // Reynolds nuber
  double u_max = std::sqrt(max_ux * max_ux + max_uy * max_uy);
  diag.Re = std::sqrt(RA / PR);

  return diag;
}

/**
 * Output to CSV
 */

void save_to_csv(int iteration) {
  std::ostringstream filename;
  filename << "turbulent_outputs/state_" << std::setw(6) << std::setfill('0') << iteration << ".csv";

  std::ofstream file(filename.str());
  if (!file.is_open()) {
    std::cerr << "Error could not open " << filename.str() << " for writing." << std::endl;
    return;
  }

  // Header
  file << "x,y,T,ux,uy,rho,vorticity,nu_eff\n";

  // Data
  file << std::setprecision(8);
  for (int y = 0; y < NY; ++y) {
    for (int x = 0; x < NX; ++x) {
      int i = idx(x, y);

      // Compute vorticity
      int xp = periodic_x(x + 1);
      int xm = periodic_x(x - 1);
      int yp = std::min(y + 1, NY - 1);
      int ym = std::max(y - 1, 0);

      double dvdx = (uy[idx(xp, y)] - uy[idx(xm, y)]) / 2.0;
      double dudy = (ux[idx(x, yp)] - ux[idx(x, ym)]) / 2.0;
      double vorticity = dvdx - dudy;

      file << x << "," << y << ","
           << T[i] << "," << ux[i] << "," << uy[i] << ","
           << rho[i] << "," << vorticity << "," << nu_eff[i] << "\n";
    }
  }

  file.close();
}

void save_metadata(int iteration, const Diagnostics& diag) {
  std::ofstream file("turbulent_outputs/metadata.csv", std::ios::app);

  // Write header if file is empty
  static bool header_written = false;
  if (!header_written) {
    file << "iteration,Nu,Re,T_mean,ux_max,uy_max,KE\n";
    header_written = true;
  }

  file << iteration << ","
       << diag.Nu << "," << diag.Re << ","
       << diag.T_mean << "," << diag.ux_max << "," << diag.uy_max << ","
       << diag.KE << "\n";

  file.close();
}

/**
 * Stability Check
 */

bool check_stability() {
  bool stable = true;

  #pragma omp parallel for collapse(2) reduction(&&:stable)
  for (int y = 0; y < NY; ++y) {
    for (int x = 0; x < NX; ++x) {
      int i = idx(x, y);

      // Check for NaN for Inf
      if (std::isnan(T[i]) || std::isinf(T[i])) stable = false;
      if (std::isnan(ux[i]) || std::isinf(ux[i])) stable = false;
      if (std::isnan(uy[i]) || std::isinf(uy[i])) stable = false;
      if (std::isnan(rho[i]) || std::isinf(rho[i])) stable = false;

      // Check for unreasonable values
      if (rho[i] < 0.1 || rho[i] > 10.0) stable = false;
      if (T[i] < -1.0 || T[i] > 2.0) stable = false;

      // Check velocity 
      double u_mag = std::sqrt(ux[i] * ux[i] + uy[i] * uy[i]);
      if (u_mag > 0.3) stable = false;
    }
  }

  return stable;
}

/**
 * Main Sim Loop
 */

int main() {
  std::cout << "============================================================" << std::endl;
  std::cout << "  TURBULENT RAYLEIGH-BÉNARD CONVECTION SOLVER" << std::endl;
  std::cout << "  MRT-LBM with Smagorinsky LES" << std::endl;
  std::cout << "============================================================" << std::endl;
  std::cout << std::endl;

  // Print OpenMP info
  #ifdef _OPENMP
  std::cout << "OpenMP enabled with " << omp_get_max_threads() << " threads" << std::endl;
  #else
  std::cout << "OpenMP not enabled (single-threaded)" << std::endl;
  #endif
  std::cout << std::endl;

  // Clear metadata file
  std::ofstream clear_meta("turbulent_outputs/metadata.csv", std::ios::trunc);
  clear_meta.close();

  // Initialize
  initialize();

  // Initial output
  compute_macroscopic();
  Diagnostics diag = compute_diagnostics();
  save_to_csv(0);
  save_metadata(0, diag);

  std::cout << std::endl;
  std::cout << "Starting simulation..." << std::endl;
  std::cout << "Max iterations: " << MAX_ITERATIONS << std::endl;
  std::cout << "Output interval: " << OUTPUT_INTERVAL << std::endl;
  std::cout << std::endl;

  auto start_time = std::chrono::high_resolution_clock::now();
  auto last_print_time = start_time;
  int last_print_iter = 0;

  // Main time-stepping loop
  for (int iter = 1; iter <= MAX_ITERATIONS; ++iter) {
    compute_macroscopic();

    compute_smagorinsky();

    collision_mrt();

    streaming();

    apply_boundary_conditions();

    // Print status
    if (iter % PRINT_INTERVAL == 0) {
      auto now = std::chrono::high_resolution_clock::now();
      double elapsed = std::chrono::duration<double>(now - last_print_time).count();
      double iters_per_sec = (iter - last_print_iter) / elapsed;

      diag = compute_diagnostics();
      double u_max_mag = std::sqrt(diag.ux_max * diag.ux_max + diag.uy_max * diag.uy_max);

      std::cout << "Iter " << std::setw(6) << iter << "/" << MAX_ITERATIONS
                << " | Nu = " << std::fixed << std::setprecision(2) << std::setw(8) << diag.Nu
                << " | Re = " << std::scientific << std::setprecision(2) << diag.Re
                << " | u_max = " << std::fixed << std::setprecision(4) << u_max_mag
                << " | " << std::fixed << std::setprecision(1) << iters_per_sec << " iters/s"
                << std::endl;
        
      last_print_time = now;
      last_print_iter = iter;
    }

    // Save output
    if (iter % OUTPUT_INTERVAL == 0) {
      diag = compute_diagnostics();
      save_to_csv(iter);
      save_metadata(iter, diag);
    }

    // Stability check
    if (iter % 1000 == 0) {
      if (!check_stability()) {
        std::cerr << "\n*** Simulation umstable at iteration " << iter << " ***" << std::endl;
        std::cerr << "Saving final state and exiting..." << std::endl;
        save_to_csv(iter);
        return 1;
      }
    }
  }

  // Final output
  auto end_time = std::chrono::high_resolution_clock::now();
  double total_time = std::chrono::duration<double>(end_time - start_time).count();

  std::cout << std::endl;
  std::cout << "==============================================================" << std::endl;
  std::cout << "  Simulation Completed" << std::endl;
  std::cout << "==============================================================" << std::endl;
  std::cout << "Total iterations: " << MAX_ITERATIONS << std::endl;
  std::cout << "Total time: " << std::fixed << std::setprecision(1) << total_time << " seconds" << std::endl;
  std::cout << "Average speed: " << std::setprecision(2) << MAX_ITERATIONS / total_time << " iterations/s" << std::endl;
  std::cout << std::endl;
  diag = compute_diagnostics();
  std::cout << "  Nu = " << diag.Nu << std::endl;
  std::cout << "  Re = " << diag.Re << std::endl;
  std::cout << "  <T> = " << std::fixed << diag.T_mean << std::endl;
  std::cout << std::endl;
  std::cout << "Output saved to: turbulent_outputs/" << std::endl;

  return 0; 
}


