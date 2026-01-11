/**
 * D2Q9 Lattice Boltzmann solver implementation.
 */

#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <iostream>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "LBMSolver.hpp"

// -----------------------------------------------------------------------------
// Constructor
// -----------------------------------------------------------------------------

LBMSolver::LBMSolver(const Parameters &params)
    : params_(params), current_step_(0)
{
    // D2Q9 lattice velocities
    ex_[0] = 0;
    ey_[0] = 0;
    ex_[1] = 1;
    ey_[1] = 0;
    ex_[2] = -1;
    ey_[2] = 0;
    ex_[3] = 0;
    ey_[3] = 1;
    ex_[4] = 0;
    ey_[4] = -1;
    ex_[5] = 1;
    ey_[5] = 1;
    ex_[6] = -1;
    ey_[6] = 1;
    ex_[7] = -1;
    ey_[7] = -1;
    ex_[8] = 1;
    ey_[8] = -1;

    // Lattice weights
    w_[0] = 4.0 / 9.0;
    w_[1] = w_[2] = w_[3] = w_[4] = 1.0 / 9.0;
    w_[5] = w_[6] = w_[7] = w_[8] = 1.0 / 36.0;

    // Allocate arrays
    int total_size = params_.Nx * params_.Ny;
    int dist_size = Q * total_size;

    f_.resize(dist_size, 0.0);
    f_new_.resize(dist_size, 0.0);
    g_.resize(dist_size, 0.0);
    g_new_.resize(dist_size, 0.0);

    rho_.resize(total_size, 0.0);
    ux_.resize(total_size, 0.0);
    uy_.resize(total_size, 0.0);
    T_.resize(total_size, 0.0);
    vorticity_.resize(total_size, 0.0);

    nu_t_.resize(total_size, 0.0);
    tau_eff_.resize(total_size, params_.tau_f);

    std::cout << "LBM Solver initialized: Grid = "
              << params_.Nx << "x" << params_.Ny << std::endl;
}


// -----------------------------------------------------------------------------
// Simulation Control
// -----------------------------------------------------------------------------

void LBMSolver::initialize() {
    std::srand(static_cast<unsigned>(std::time(nullptr)));

    for (int x = 0; x < params_.Nx; ++x) {
        for (int y = 0; y < params_.Ny; ++y){
            int index = idx(x, y);

            // Linear temperature profile with perturbation
            double y_frac = static_cast<double>(y) / static_cast<double>(params_.Ny - 1);
            T_[index] = params_.T_hot + (params_.T_cold - params_.T_hot) * y_frac;

            double perturbation = 0.01 * (params_.T_hot - params_.T_cold) *
                                  (static_cast<double>(std::rand()) / RAND_MAX - 0.5);
            T_[index] += perturbation;

            ux_[index] = 0.0;
            uy_[index] = 0.0;
            rho_[index] = 1.0;

            for (int i = 0; i < Q; ++i) {
                f_[fidx(i, x, y)] = compute_feq(i, rho_[index], ux_[index], uy_[index]);
                g_[fidx(i, x, y)] = compute_geq(i, T_[index], ux_[index], uy_[index]);
            }
        }
    }

    std::cout << "Simulation initialized" << std::endl;
}


void LBMSolver::step() {
    compute_macroscopic();
    compute_smagorinsky_model();
    collide();
    stream();
    apply_boundary_conditions();
    compute_vorticity();

    nu_history_.push_back(compute_instant_nusselt());
    
    if (nu_history_.size() > NU_WINDOW) {
        nu_history_.pop_front();
    }

    current_step_++;
}


// -----------------------------------------------------------------------------
// Equilibrium Distributions
// -----------------------------------------------------------------------------

double LBMSolver::compute_feq(int i, double rho_local, double ux_local, double uy_local) const {
    double eu = ex_[i] * ux_local + ey_[i] * uy_local;
    double u2 = ux_local * ux_local + uy_local * uy_local;
    double cs2 = params_.cs2;
    double cs4 = cs2 * cs2;

    return w_[i] * rho_local * (1.0 + eu / cs2 + (eu * eu) / (2.0 * cs4) - u2 / (2.0 * cs2));
}
 

double LBMSolver::compute_geq(int i, double T_local, double ux_local, double uy_local) const {
    double eu = ex_[i] * ux_local + ey_[i] * uy_local;
    double cs2 = params_.cs2;

    return w_[i] * T_local * (1.0 + eu / cs2);
}


// -----------------------------------------------------------------------------
// Macroscopic Quantities
// -----------------------------------------------------------------------------

void LBMSolver::compute_macroscopic() {
#pragma omp parallel for collapse(2)
    for (int x = 0; x < params_.Nx; ++x) {
        for (int y = 0; y < params_.Ny; ++y) {
            int index = idx(x, y);

            double rho_sum = 0.0;
            double ux_sum = 0.0;
            double uy_sum = 0.0;
            double T_sum = 0.0;

            for (int i = 0; i < Q; ++i) {
                double fi = f_[fidx(i, x, y)];
                double gi = g_[fidx(i, x, y)];

                rho_sum += fi;
                ux_sum += ex_[i] * fi;
                uy_sum += ey_[i] * fi;
                T_sum += gi;
            }

            rho_[index] = rho_sum;

            if (std::abs(rho_sum) > 1e-10) {
                ux_[index] = ux_sum / rho_sum;
                uy_[index] = uy_sum / rho_sum;
            } else {
                rho_[index] = 1.0;
                ux_[index] = 0.0;
                uy_[index] = 0.0;
            }

            // Velocity limiter
            double vel_mag = std::sqrt(ux_[index] * ux_[index] + uy_[index] * uy_[index]);
            if (vel_mag > params_.max_velocity) {
                ux_[index] *= params_.max_velocity / vel_mag;
                uy_[index] *= params_.max_velocity / vel_mag;
            }

            // Temperature bounds
            T_[index] = T_sum;

            if (T_[index] < 0.0) {
                T_[index] = 0.0;
            }

            if (T_[index] > 1.0) {
                T_[index] = 1.0;
            }
        }
    }
}


// -----------------------------------------------------------------------------
// LES Model
// -----------------------------------------------------------------------------

void LBMSolver::compute_smagorinsky_model() {
#pragma omp parallel for collapse(2)
    for (int x = 1; x < params_.Nx - 1; ++x) {
        for (int y = 1; y < params_.Ny - 1; ++y) {
            int index = idx(x, y);

            double S_xx = 0.0;
            double S_xy = 0.0;
            double S_yy = 0.0;

            for (int i = 0; i < Q; ++i) {
                double fi = f_[fidx(i, x, y)];
                double fi_eq = compute_feq(i, rho_[index], ux_[index], uy_[index]);
                double fi_neq = fi - fi_eq;

                double factor = -1.0 / (2.0 * rho_[index] * params_.cs2 * params_.tau_f);
                S_xx += factor * ex_[i] * ex_[i] * fi_neq;
                S_xy += factor * ex_[i] * ey_[i] * fi_neq;
                S_yy += factor * ey_[i] * ey_[i] * fi_neq;
            }

            double S_mag = std::sqrt(2.0 * (S_xx * S_xx + 2.0 * S_xy * S_xy + S_yy * S_yy));
            nu_t_[index] = params_.Cs * params_.Delta * params_.Cs * params_.Delta * S_mag;

            double nu_total = params_.nu + nu_t_[index];
            tau_eff_[index] = nu_total / params_.cs2 + 0.5;

            if (tau_eff_[index] < 0.5001) {
                tau_eff_[index] = 0.5001;
            }
        }
    }

    // Boundary extrapolation
    for (int y = 0; y < params_.Ny; ++y) {
        tau_eff_[idx(0, y)] = tau_eff_[idx(1, y)];
        tau_eff_[idx(params_.Nx - 1, y)] = tau_eff_[idx(params_.Nx - 2, y)];
    }

    for (int x = 0; x < params_.Nx; ++x) {
        tau_eff_[idx(x, 0)] = tau_eff_[idx(x, 1)];
        tau_eff_[idx(x, params_.Ny - 1)] = tau_eff_[idx(x, params_.Ny - 2)];
    }
}

// -----------------------------------------------------------------------------
// Collision and Streaming
// -----------------------------------------------------------------------------

void LBMSolver::collide() {
#pragma omp parallel for collapse(2)
    for (int x = 0; x < params_.Nx; ++x) {
        for (int y = 0; y < params_.Ny; ++y) {
            int index = idx(x, y);
            double tau_local = tau_eff_[index];

            // Buoyancy force
            double T_ref = 0.5 * (params_.T_hot + params_.T_cold);
            double Fy = params_.beta_g * (T_[index] - T_ref);

            // Momentum collision with forcing
            for (int i = 0; i < Q; ++i) {
                double fi = f_[fidx(i, x, y)];
                double fi_eq = compute_feq(i, rho_[index], ux_[index], uy_[index]);

                double ci_u = ey_[i] * uy_[index];
                double Fi = (1.0 - 1.0 / (2.0 * tau_local)) * w_[i] *
                            (ey_[i] - uy_[index] / params_.cs2 +
                             ci_u / (params_.cs2 * params_.cs2)) *
                            Fy / params_.cs2;

                double f_new_val = fi - (1.0 / tau_local) * (fi - fi_eq) + Fi;

                if (f_new_val < 0.0) {
                    f_new_val = 0.0;
                }

                if (f_new_val > 3.0) {
                    f_new_val = 3.0;
                }

                f_new_[fidx(i, x, y)] = f_new_val;
            }

            // Temperature collision
            double T_original = T_[index];

            for (int i = 0; i < Q; ++i) {
                double gi = g_[fidx(i, x, y)];
                double gi_eq = compute_geq(i, T_[index], ux_[index], uy_[index]);
                double g_new_val = gi - (1.0 / params_.tau_g) * (gi - gi_eq);
                g_new_[fidx(i, x, y)] = g_new_val;
            }

            // Ensure non-negative temperature distribution
            double g_min = 1e10;
            for (int i = 0; i < Q; ++i) {
                double g_val = g_new_[fidx(i, x, y)];

                if (g_val < g_min) {
                    g_min = g_val;
                }
            }

            if (g_min < 0.0) {
                double shift = -g_min + 1e-10;

                for (int i = 0; i < Q; ++i) {
                    g_new_[fidx(i, x, y)] += shift;
                }

                double new_sum = 0.0;

                for (int i = 0; i < Q; ++i) {
                    new_sum += g_new_[fidx(i, x, y)];
                }

                if (new_sum > 1e-10) {
                    double scale = T_original / new_sum;

                    for (int i = 0; i < Q; ++i) {
                        g_new_[fidx(i, x, y)] *= scale;
                    }
                }
            }

            // Final bounds check
            for (int i = 0; i < Q; ++i) {
                if (g_new_[fidx(i, x, y)] < 0.0) {
                    g_new_[fidx(i, x, y)] = 0.0;
                }

                if (g_new_[fidx(i, x, y)] > 5.0) {
                    g_new_[fidx(i, x, y)] = 5.0;
                }
            }
        }
    }
}


void LBMSolver::stream() {
#pragma omp parallel for collapse(2) schedule(static)
    for (int x = 0; x < params_.Nx; ++x) {
        for (int y = 0; y < params_.Ny; ++y) {
            for (int i = 0; i < Q; ++i) {
                int x_src = (x - ex_[i] + params_.Nx) % params_.Nx;
                int y_src = y - ey_[i];

                if (y_src >= 0 && y_src < params_.Ny) {
                    f_[fidx(i, x, y)] = f_new_[fidx(i, x_src, y_src)];
                    g_[fidx(i, x, y)] = g_new_[fidx(i, x_src, y_src)];
                }
            }
        }
    }
}


// -----------------------------------------------------------------------------
// Boundary Conditions
// -----------------------------------------------------------------------------

void LBMSolver::apply_boundary_conditions() {
    for (int x = 0; x < params_.Nx; ++x) {
        // Bottom wall (hot)
        int y_bottom = 0;
        int idx_bottom = idx(x, y_bottom);

        T_[idx_bottom] = params_.T_hot;
        ux_[idx_bottom] = 0.0;
        uy_[idx_bottom] = 0.0;

        f_[fidx(3, x, y_bottom)] = f_new_[fidx(4, x, y_bottom)];
        f_[fidx(6, x, y_bottom)] = f_new_[fidx(7, x, y_bottom)];
        f_[fidx(5, x, y_bottom)] = f_new_[fidx(8, x, y_bottom)];

        for (int i = 0; i < Q; ++i) {
            g_[fidx(i, x, y_bottom)] = compute_geq(i, params_.T_hot, 0.0, 0.0);
            g_new_[fidx(i, x, y_bottom)] = compute_geq(i, params_.T_hot, 0.0, 0.0);
        }

        // Top wall (cold)
        int y_top = params_.Ny - 1;
        int idx_top = idx(x, y_top);

        T_[idx_top] = params_.T_cold;
        ux_[idx_top] = 0.0;
        uy_[idx_top] = 0.0;

        f_[fidx(4, x, y_top)] = f_new_[fidx(3, x, y_top)];
        f_[fidx(8, x, y_top)] = f_new_[fidx(5, x, y_top)];
        f_[fidx(7, x, y_top)] = f_new_[fidx(6, x, y_top)];

        for (int i = 0; i < Q; ++i) {
            g_[fidx(i, x, y_top)] = compute_geq(i, params_.T_cold, 0.0, 0.0);
            g_new_[fidx(i, x, y_top)] = compute_geq(i, params_.T_cold, 0.0, 0.0);
        }
    }
}


// -----------------------------------------------------------------------------
// Diagnostics
// -----------------------------------------------------------------------------

void LBMSolver::compute_vorticity() {
#pragma omp parallel for collapse(2)
    for (int x = 1; x < params_.Nx - 1; ++x) {
        for (int y = 1; y < params_.Ny - 1; ++y) {
            int index = idx(x, y);
            double duy_dx = (uy_[idx(x + 1, y)] - uy_[idx(x - 1, y)]) / 2.0;
            double dux_dy = (ux_[idx(x, y + 1)] - ux_[idx(x, y - 1)]) / 2.0;
            vorticity_[index] = duy_dx - dux_dy;
        }
    }

    // Zero vorticity at boundaries
    for (int x = 0; x < params_.Nx; ++x) {
        vorticity_[idx(x, 0)] = 0.0;
        vorticity_[idx(x, params_.Ny - 1)] = 0.0;
    }

    for (int y = 0; y < params_.Ny; ++y) {
        vorticity_[idx(0, y)] = 0.0;
        vorticity_[idx(params_.Nx - 1, y)] = 0.0;
    }
}


double LBMSolver::compute_instant_nusselt() const {
    double alpha = params_.alpha;
    double dT_dy_sum = 0.0;

    for (int x = 0; x < params_.Nx; ++x) {
        dT_dy_sum += (T_[idx(x, 1)] - T_[idx(x, 0)]);
    }

    double dT_dy_avg = dT_dy_sum / params_.Nx;
    double q_actual = -alpha * dT_dy_avg;
    double delta_T = params_.T_hot - params_.T_cold;
    double q_ref = alpha * delta_T / params_.Ny;

    return q_actual / q_ref;
}


double LBMSolver::get_time_averaged_nusselt() const {
    if (nu_history_.empty()) {
        return 0.0;
    }

    double sum = 0.0;

    for (double nu : nu_history_) {
        sum += nu;
    }

    return sum / nu_history_.size();
}