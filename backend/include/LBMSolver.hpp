/**
 * D2Q9 Lattice Boltzmann solver for Rayleigh-Benard convection with LES.
 *
 * Double distribution function:
 * - f_i: momentum/density distribution
 * - g_i: temperature distribution
 *
 * Includes Smagorinsky LES model for turbulence at high Reynolds numbers
 * modeling molecular viscosity.
 */

#ifndef LBMSOLVER_HPP
#define LBMSOLVER_HPP

#include <algorithm>
#include <cmath>
#include <deque>
#include <vector>

#include "Parameters.hpp"

class LBMSolver {
public:
    // -------------------------------------------------------------------------
    // Constructor
    // -------------------------------------------------------------------------

    LBMSolver(const Parameters &params);

    // -------------------------------------------------------------------------
    // Simulation Control
    // -------------------------------------------------------------------------

    /// Initialize fields and distributions.
    void initialize();

    /// Advance simulation by one timestep.
    void step();

    // -------------------------------------------------------------------------
    // Diagnostics
    // -------------------------------------------------------------------------

    /// Compute instantaneous Nusselt number for validation.
    double compute_instant_nusselt() const;

    /// Get time-averaged Nusselt number.
    double get_time_averaged_nusselt() const;

    /// Compute energy spectrum for turbulence analysis.
    std::vector<double> compute_energy_spectrum();

    // -------------------------------------------------------------------------
    // Getters
    // -------------------------------------------------------------------------

    const std::vector<double> &get_temperature() const { return T_; }

    const std::vector<double> &get_velocity_x() const { return ux_; }

    const std::vector<double> &get_velocity_y() const { return uy_; }

    const std::vector<double> &get_vorticity() const { return vorticity_; }

    int get_current_step() const { return current_step_; }

private:
    // -------------------------------------------------------------------------
    // Constants
    // -------------------------------------------------------------------------

    static constexpr int Q = 9;
    static constexpr int NU_WINDOW = 100; // Average over last 100 steps

    // -------------------------------------------------------------------------
    // Member Variables
    // -------------------------------------------------------------------------

    Parameters params_;
    int current_step_;

    // D2Q9 lattice vectors
    int ex_[Q];   // x-components of lattice
    int ey_[Q];   // y-components of lattice
    double w_[Q]; // Lattice weights

    // Distribution functions (flattened 2D)
    std::vector<double> f_;     // Momentum distribution
    std::vector<double> f_new_; // Updated momentum distribution
    std::vector<double> g_;     // Thermal distribution
    std::vector<double> g_new_; // Updated thermal distribution

    // Macroscopic fields
    std::vector<double> rho_;       // Density field
    std::vector<double> ux_;        // Velocity field x-component
    std::vector<double> uy_;        // Velocity field y-component
    std::vector<double> T_;         // Temperature field
    std::vector<double> vorticity_; // Derived field for circulation

    // LES fields
    std::vector<double> nu_t_;    // Eddy viscosity
    std::vector<double> tau_eff_; // Effective relaxation time

    // Time-averaged Nusselt tracking
    std::deque<double> nu_history_;

    // -------------------------------------------------------------------------
    // Helpers
    // -------------------------------------------------------------------------

    inline int idx(int x, int y) const
    {
        return x * params_.Ny + y;
    }

    inline int fidx(int i, int x, int y) const
    {
        return i * params_.Nx * params_.Ny + x * params_.Ny + y;
    }

    /// Compute equilibrium distribution for momentum.
    double compute_feq(int i, double rho_local, double ux_local, double uy_local) const;

    /// Compute equilibrium distribution for temperature.
    double compute_geq(int i, double T_local, double ux_local, double uy_local) const;

    /// Compute macroscopic quantities from distributions.
    void compute_macroscopic();

    /// Compute Smagorinsky eddy viscosity.
    void compute_smagorinsky_model();

    /// LES collision step.
    void collide();

    /// Streaming step.
    void stream();

    /// Apply boundary conditions.
    void apply_boundary_conditions();

    /// Compute vorticity field.
    void compute_vorticity();
};

#endif // LBMSOLVER_HPP