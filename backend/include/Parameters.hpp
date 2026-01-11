/**
 * Physical and numerical parameters for Rayleigh-Benard simulation.
 */

#ifndef PARAMETERS_HPP
#define PARAMETERS_HPP

#include <cmath>
#include <cstdio>

struct Parameters {
    // -------------------------------------------------------------------------
    // Grid Dimensions
    // -------------------------------------------------------------------------

    int Nx;
    int Ny;

    // -------------------------------------------------------------------------
    // Physical Parameters (dimensionless)
    // -------------------------------------------------------------------------

    double Ra;           // Rayleigh number
    double Pr;           // Prandtl number
    double max_velocity; // Max velocity for limiter

    // Temperature boundary conditions (bottom = hot, top = cold)
    double T_hot;
    double T_cold;

    // -------------------------------------------------------------------------
    // LBM Parameters
    // -------------------------------------------------------------------------

    double tau_f; // Relaxation time for momentum
    double tau_g; // Relaxation time for temperature
    double cs2;   // Speed of sound squared

    // -------------------------------------------------------------------------
    // Physical Properties
    // -------------------------------------------------------------------------

    double nu;     // Kinematic viscosity
    double alpha;  // Thermal diffusivity
    double beta_g; // Buoyancy coefficient (beta * g)

    // -------------------------------------------------------------------------
    // LES Parameters
    // -------------------------------------------------------------------------

    double Cs;    // Smagorinsky constant
    double Delta; // Filter width

    // -------------------------------------------------------------------------
    // Time Stepping
    // -------------------------------------------------------------------------

    double dt;          // Time step
    int max_iterations; // Number of steps
    int out_interval;   // Output interval

    // -------------------------------------------------------------------------
    // Constructor
    // -------------------------------------------------------------------------

    /// Initialize with default values for testing.
    Parameters()
    {
        // Grid size
        Nx = 512;
        Ny = 256;

        // Target Re = 10^6 corresponding to Ra ~ 10^12
        // For testing use smaller values
        Ra = 1e9;
        Pr = 0.71;

        max_velocity = (Ra < 1e10) ? 0.2 : 0.5;

        // Temperature
        T_hot = 1.0;
        T_cold = 0.0;

        // LBM lattice parameters
        cs2 = 1.0 / 3.0;
        dt = 0.5; // Use 1.0 for Ra < 1e10

        // Calculate viscosities
        double H = static_cast<double>(Ny);

        // From Ra and Pr equations
        alpha = 0.01;    // Thermal diffusivity (use 0.028 for Ra >= 1e11)
        nu = Pr * alpha; // Kinematic viscosity

        // Calculate buoyancy coefficient
        double Delta_T = T_hot - T_cold;
        beta_g = (Ra * nu * alpha) / (Delta_T * H * H * H * dt * dt);

        // Relaxation times from viscosity
        tau_f = nu / (cs2 * dt) + 0.5;
        tau_g = alpha / (cs2 * dt) + 0.5;

        // Stability margin
        if (tau_f < 0.6)
            tau_f = 0.6;
        if (tau_g < 0.6)
            tau_g = 0.6;

        // LES parameters
        Cs = 0.17;   // Smagorinsky constant (use 0.12 for Ra >= 1e12)
        Delta = 1.0; // Filter width = grid spacing

        // Time stepping
        max_iterations = 50000;
        out_interval = 100;
    }

    // -------------------------------------------------------------------------
    // Methods
    // -------------------------------------------------------------------------

    /// Set parameters for target Reynolds number.
    void set_reynolds_number(double re_target)
    {
        // Re = sqrt(Ra / Pr)
        Ra = re_target * re_target * Pr;
        double H = static_cast<double>(Ny);
        double Delta_T = T_hot - T_cold;
        beta_g = (Ra * nu * alpha) / (Delta_T * H * H * H);
    }

    /// Print simulation parameters to console.
    void print() const
    {
        double re_estimate = std::sqrt(Ra / Pr);
        printf("=== Simulation Parameters ===\n");
        printf("Grid: %d x %d\n", Nx, Ny);
        printf("Rayleigh number (Ra): %.2e\n", Ra);
        printf("Prandtl number (Pr): %.2f\n", Pr);
        printf("Estimated Reynolds number (Re): %.2e\n", re_estimate);
        printf("Kinematic viscosity (nu): %.2e\n", nu);
        printf("Thermal diffusivity (alpha): %.2e\n", alpha);
        printf("Buoyancy coefficient (beta * g): %.2e\n", beta_g);
        printf("Smagorinsky constant (Cs): %.2f\n", Cs);
        printf("Relaxation time (fluid): %.3f\n", tau_f);
        printf("Relaxation time (thermal): %.3f\n", tau_g);
        printf("=============================\n");
    }
};

#endif // PARAMETERS_HPP