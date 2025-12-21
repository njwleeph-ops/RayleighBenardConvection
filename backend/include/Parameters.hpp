#ifndef PARAMETERS_HPP
#define PARAMETERS_HPP

#include <cmath>
#include <cstdio>

/**
 * PHysical and numerical parameters for Rayleigh Benard Simulation
 */

struct Parameters {
  // Grid Dimensions
  int Nx;
  int Ny;

  // Physical parameters (dimensionless)
  double Ra;      // Rayleigh number
  double Pr;     // Prandtly number
  double max_velocity; // max velocity for limiter

  // Temperature boundary conditions for top and bottom (cold and hot respectively)
  double T_hot;
  double T_cold;

  // LBM Parameters
  double tau_f;           // Relaxation time for fluid (momentum)
  double tau_g;           // Relaxation time for temperature 
  double cs2;             // Speed of sound squared

  // Physical properties
  double nu;              // kinematic viscosity
  double alpha;           // Thermal diffusivity
  double beta_g;          // Bouyancy coefficient (Beta * g)

  // LES parameters
  double Cs;              // Smagorinsky constant
  double Delta;           // Filter width

  // Time stepping
  double dt;              // Time step
  int max_iterations;     // Number of steps
  int out_interval;       // Output interval

  /**
  * Constructor with default values for testing
  */
  Parameters() {
    // Grid size
    Nx = 512;
    Ny = 256;

    // Target Re = 10^6 corresponding to Ra ~ 10^12. For testing use smaller
    Ra = 1e9;
    Pr = 0.71;

    max_velocity = (Ra < 1e10) ? 0.2 : 0.5;

    // Temperature
    T_hot = 1.0;
    T_cold = 0.0;

    // LBM Lattice parameters
    cs2 = 1.0 / 3.0;
    // Ra < 1e10 use:
    //dt = 1.0;
    // For turbulent solutions use:
    dt = 0.5;

    // Calculate viscosities
    double H = (double)Ny;    // Height in lattice Units

    // From Ra equation and Pr equation
    // Choose v and alpha to satisfy
    alpha = 0.01;         // Thermal diffusivity (Ra < 1e11)
    //alpha = 0.028;         // Thermal diffusivity (Ra >= 1e11)
    nu = Pr * alpha;      // Kinematic viscosity

    // Calculate buoyancy coefficient
    double Delta_T = T_hot - T_cold;
    beta_g = (Ra * nu * alpha) / (Delta_T * H * H * H * dt * dt);

    // Realxation times from viscosity
    tau_f = nu / (cs2 * dt) + 0.5;      
    tau_g = alpha / (cs2 * dt) + 0.5;

    // Stability margin
    if (tau_f < 0.6) tau_f = 0.6;
    if (tau_g < 0.6) tau_g = 0.6;

    // LES parameters
    Cs = 0.17;            // Smagorinsky constant (Ra < 1e12)
    //Cs = 0.12;               // Adjusted Smagorinsky constant (Ra >= 1e12)
    Delta = 1.0;          // Filter width = grid spacing

    // Time stepping
    max_iterations = 50000;
    out_interval = 100;
  }

  /**
   * Set parameters per Reynolds number
   */
  void setReynoldsNumber(double Re_target) {
    // Re = sqrt(Ra / Pr)
    Ra = Re_target * Re_target * Pr;
    double H = double(Ny);
    double Delta_T = T_hot - T_cold;
    beta_g = (Ra * nu * alpha) / (Delta_T * H * H * H);
  }

  /**
   * Print simulation parameters
   */
  void print() const {
    double Re_estimate = std::sqrt(Ra / Pr);
    printf("=== Simulation Parameters ===\n");
    printf("Grid: %d x %d\n", Nx, Ny);
    printf("Rayleigh Number (Ra): %.2e\n", Ra);
    printf("Prandtl Number (Pr): %.2f\n", Pr);
    printf("Estimated Reynolds number (Re): %.2e\n", Re_estimate);
    printf("Kinematic viscosity (v): %.2e\n", nu);
    printf("Theraml diffusivity (alpha): %.2e\n", alpha);
    printf("Buoyancy coefficient (Beta * g): %.2e\n", beta_g);
    printf("Smagorinsky Constant (Cs): %.2f\n", Cs);
    printf("Relaxation time (fluid): %.3f\n", tau_f);
    printf("Realxation time (thermal): %.3f\n", tau_g);
    printf("=============================\n");
  }
};

#endif // PARAMETERS_HPP
