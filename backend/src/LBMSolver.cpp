#include "LBMSolver.hpp"
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <iostream>
#include <complex>
#include <cmath>

#ifdef _OPENMP
#include <omp.h>
#endif

LBMSolver::LBMSolver(const Parameters& p)
  : params(p), current_step(0) {

    ex[0] = 0; ey[0] = 0;
    ex[1] = 1; ey[1] = 0;
    ex[2] = -1; ey[2] = 0;
    ex[3] = 0; ey[3] = 1;
    ex[4] = 0; ey[4] = -1;
    ex[5] = 1; ey[5] = 1;
    ex[6] = -1; ey[6] = 1;
    ex[7] = -1; ey[7] = -1;
    ex[8] = 1; ey[8] = -1;

    w[0] = 4.0 / 9.0;
    w[1] = w[2] = w[3] = w[4] = 1.0 / 9.0;
    w[5] = w[6] = w[7] = w[8] = 1.0 / 36.0;

    int total_size = params.Nx * params.Ny;
    int dist_size = Q * total_size;

    f.resize(dist_size, 0.0);
    f_new.resize(dist_size, 0.0);
    g.resize(dist_size, 0.0);
    g_new.resize(dist_size, 0.0);

    rho.resize(total_size, 0.0);
    ux.resize(total_size, 0.0);
    uy.resize(total_size, 0.0);
    T.resize(total_size, 0.0);
    vorticity.resize(total_size, 0.0);

    nu_t.resize(total_size, 0.0);
    tau_eff.resize(total_size, params.tau_f);

    std::cout << "LBM Solver initialized: Grid = " << params.Nx << "x" << params.Ny << std::endl;
}

void LBMSolver::initialize() {
  std::srand(static_cast<unsigned>(std::time(nullptr)));
  
  for (int x = 0; x < params.Nx ; x++) {
    for (int y = 0; y < params.Ny; y++) {
      int index = idx(x,y);

      double y_frac = (double)y / (double)(params.Ny - 1);
      T[index] = params.T_hot + (params.T_cold - params.T_hot) * y_frac;

      double perturbation = 0.01 * (params.T_hot - params.T_cold) * 
                           ((double)std::rand() / RAND_MAX - 0.5);
      T[index] += perturbation;

      ux[index] = 0.0;
      uy[index] = 0.0;
      rho[index] = 1.0;

      for (int i = 0; i < Q; i++) {
        f[fidx(i, x, y)] = computeFeq(i, rho[index], ux[index], uy[index]);
        g[fidx(i, x, y)] = computeGeq(i, T[index], ux[index], uy[index]);
      }
    }
  }
  std::cout << "Simulation initialized" << std::endl;
}

double LBMSolver::computeFeq(int i, double rho_local, double ux_local, double uy_local) const {
  double eu = ex[i] * ux_local + ey[i] * uy_local;
  double u2 = ux_local * ux_local + uy_local * uy_local;
  double cs2 = params.cs2;
  double cs4 = cs2 * cs2;

  return w[i] * rho_local * (1 + (eu / cs2) + (eu * eu) / (2 * cs4) - (u2) / (2 * cs2));
}

double LBMSolver::computeGeq(int i, double T_local, double ux_local, double uy_local) const {
  double eu = ex[i] * ux_local + ey[i] * uy_local;
  double cs2 = params.cs2;

  return w[i] * T_local * (1 + (eu) / (cs2));
}

void LBMSolver::computeMacroscopic() {
  #pragma omp parallel for collapse(2)
  for (int x = 0; x < params.Nx; x++) {
    for (int y = 0; y < params.Ny; y++) {
      int index = idx(x, y);

      double rho_sum = 0.0;
      double ux_sum = 0.0;
      double uy_sum = 0.0;
      double T_sum = 0.0;

      for (int i = 0; i < Q; i++) {
        double fi = f[fidx(i, x, y)];
        double gi = g[fidx(i, x, y)];

        rho_sum += fi;
        ux_sum += ex[i] * fi;
        uy_sum += ey[i] * fi;
        T_sum += gi;
      }

      rho[index] = rho_sum;
      if (std::abs(rho_sum) > 1e-10) {
        ux[index] = ux_sum / rho_sum;
        uy[index] = uy_sum / rho_sum;
      } else {
        rho[index] = 1.0;
        ux[index] = 0.0;
        uy[index] = 0.0;
      }

      double vel_mag = std::sqrt(ux[index] * ux[index] + uy[index] * uy[index]);
      if (vel_mag > params.max_velocity) {
        ux[index] *= params.max_velocity / vel_mag;
        uy[index] *= params.max_velocity / vel_mag;
      }

      T[index] = T_sum;

      if (T[index] < 0.0) T[index] = 0.0;
      if (T[index] > 1.0) T[index] = 1.0;
    }
  }
}

void LBMSolver::computeSmagorinskyModel() {
  #pragma omp parallel for collapse(2)
  for (int x = 1; x < params.Nx - 1; x++) {
    for (int y = 1; y < params.Ny - 1; y++) {
      int index = idx(x, y);

      double S_xx = 0.0;
      double S_xy = 0.0;
      double S_yy = 0.0;

      for (int i = 0; i < Q; i++) {
        double fi = f[fidx(i, x, y)];
        double fi_eq = computeFeq(i, rho[index], ux[index], uy[index]);
        double fi_neq = fi - fi_eq;

        double factor = -1.0 / (2.0 * rho[index] * params.cs2 * params.tau_f);
        S_xx += factor * ex[i] * ex[i] * fi_neq;
        S_xy += factor * ex[i] * ey[i] * fi_neq;
        S_yy += factor * ey[i] * ey[i] * fi_neq;
      }

      double S_mag = std::sqrt(2.0 * (S_xx*S_xx + 2.0 * S_xy*S_xy + S_yy*S_yy));
      nu_t[index] = params.Cs * params.Delta * params.Cs * params.Delta * S_mag;

      double nu_total = params.nu + nu_t[index];
      tau_eff[index] = nu_total / params.cs2 + 0.5;

      if (tau_eff[index] < 0.5001) {
        tau_eff[index] = 0.5001;
      }
    }
  }

  for (int y = 0; y < params.Ny; y++) {
    tau_eff[idx(0, y)] = tau_eff[idx(1, y)];
    tau_eff[idx(params.Nx - 1, y)] = tau_eff[idx(params.Nx - 2, y)];
  }
  for (int x = 0; x < params.Nx; x++) {
    tau_eff[idx(x, 0)] = tau_eff[idx(x, 1)];
    tau_eff[idx(x, params.Ny - 1)] = tau_eff[idx(x, params.Ny - 2)];
  }
}

void LBMSolver::collide() {
  #pragma omp parallel for collapse(2) 
  for (int x = 0; x < params.Nx; x++) {
    for (int y = 0; y < params.Ny; y++) {
      int index = idx(x, y);
      double tau_local = tau_eff[index];

      double T_ref = 0.5 * (params.T_hot + params.T_cold);
      double Fy = params.beta_g * (T[index] - T_ref); 

      for (int i = 0; i < Q; i++) {
        double fi = f[fidx(i, x, y)];
        double fi_eq = computeFeq(i, rho[index], ux[index], uy[index]);
        
        double ci_u = ey[i] * uy[index];
        double Fi = (1.0 - 1.0/(2.0 * tau_local)) * w[i] *
                    (ey[i] - uy[index]/params.cs2 + ci_u/(params.cs2 * params.cs2)) *
                    Fy / params.cs2;

        double f_new_val = fi - (1.0 / tau_local) * (fi - fi_eq) + Fi;

        if (f_new_val < 0.0) f_new_val = 0.0;
        if (f_new_val > 3.0) f_new_val = 3.0;

        f_new[fidx(i, x, y)] = f_new_val;
      }

      double T_original = T[index];

      for (int i = 0; i < Q; i++) {
        double gi = g[fidx(i, x, y)];
        double gi_eq = computeGeq(i, T[index], ux[index], uy[index]);
        double g_new_val = gi - (1.0 / params.tau_g) * (gi - gi_eq);
        g_new[fidx(i, x, y)] = g_new_val;
      }
      
      double g_min = 1e10;
      for (int i = 0; i < Q; i++) {
        double g_val = g_new[fidx(i, x, y)];
        if (g_val < g_min) g_min = g_val;
      }

      if (g_min < 0.0) {
        double shift = -g_min + 1e-10;
        
        for (int i = 0; i < Q; i++) {
          g_new[fidx(i, x, y)] += shift;
        }
        
        double new_sum = 0.0;
        for (int i = 0; i < Q; i++) {
          new_sum += g_new[fidx(i, x, y)];
        }
        
        if (new_sum > 1e-10) {
          double scale = T_original / new_sum;
          for (int i = 0; i < Q; i++) {
            g_new[fidx(i, x, y)] *= scale;
          }
        }
      }

      for (int i = 0; i < Q; i++) {
        if (g_new[fidx(i, x, y)] < 0.0) g_new[fidx(i, x, y)] = 0.0;
        if (g_new[fidx(i, x, y)] > 5.0) g_new[fidx(i, x, y)] = 5.0;
      }
    }
  }
}

void LBMSolver::stream() {
  #pragma omp parallel for collapse(2) schedule(static)
  for (int x = 0; x < params.Nx; x++) {
    for (int y = 0; y < params.Ny; y++) {
      for (int i = 0; i < Q; i++) {
        int x_src = (x - ex[i] + params.Nx) % params.Nx;
        int y_src = y - ey[i];

        if (y_src >= 0 && y_src < params.Ny) {
          f[fidx(i, x, y)] = f_new[fidx(i, x_src, y_src)];
          g[fidx(i, x, y)] = g_new[fidx(i, x_src, y_src)];
        }
      }
    }
  }
}

void LBMSolver::applyBoundaryConditions() {
  for (int x = 0; x < params.Nx; x++) {
    int y_bottom = 0;
    int idx_bottom = idx(x, y_bottom);

    T[idx_bottom] = params.T_hot;
    ux[idx_bottom] = 0.0;
    uy[idx_bottom] = 0.0;

    f[fidx(3, x, y_bottom)] = f_new[fidx(4, x, y_bottom)];
    f[fidx(6, x, y_bottom)] = f_new[fidx(7, x, y_bottom)];
    f[fidx(5, x, y_bottom)] = f_new[fidx(8, x, y_bottom)];

    for (int i = 0; i < Q; i++) {
      g[fidx(i, x, y_bottom)] = computeGeq(i, params.T_hot, 0.0, 0.0);
      g_new[fidx(i, x, y_bottom)] = computeGeq(i, params.T_hot, 0.0, 0.0);
    }

    int y_top = params.Ny - 1;
    int idx_top = idx(x, y_top);
    T[idx_top] = params.T_cold;
    ux[idx_top] = 0.0;
    uy[idx_top] = 0.0;

    f[fidx(4, x, y_top)] = f_new[fidx(3, x, y_top)];
    f[fidx(8, x, y_top)] = f_new[fidx(5, x, y_top)];
    f[fidx(7, x, y_top)] = f_new[fidx(6, x, y_top)];

    for (int i = 0; i < Q; i++) {
      g[fidx(i, x, y_top)] = computeGeq(i, params.T_cold, 0.0, 0.0);
      g_new[fidx(i, x, y_top)] = computeGeq(i, params.T_cold, 0.0, 0.0);
    }
  }
}

void LBMSolver::computeVorticity() {
  #pragma omp parallel for collapse(2)
  for (int x = 1; x < params.Nx - 1; x++) {
    for (int y = 1; y < params.Ny - 1; y++) {
      int index = idx(x, y);
      double duy_dx = (uy[idx(x + 1, y)] - uy[idx(x - 1, y)]) / 2.0;
      double dux_dy = (ux[idx(x, y + 1)] - ux[idx(x, y - 1)]) / 2.0;
      vorticity[index] = duy_dx - dux_dy;
    }
  }

  for (int x = 0; x < params.Nx; x++) {
    vorticity[idx(x, 0)] = 0.0;
    vorticity[idx(x, params.Ny - 1)] = 0.0;
  }
  for (int y = 0; y < params.Ny; y++) {
    vorticity[idx(0, y)] = 0.0;
    vorticity[idx(params.Nx - 1, y)] = 0.0;
  }
}

void LBMSolver::step() {
  computeMacroscopic();
  computeSmagorinskyModel();
  collide();
  stream();
  applyBoundaryConditions();
  computeVorticity();

  Nu_history.push_back(computeInstantNusselt());
  if (Nu_history.size() > Nu_window) {
    Nu_history.pop_front();
  }

  current_step++;
}

double LBMSolver::computeInstantNusselt() const {
  double alpha = params.alpha;
  double dT_dy_sum = 0.0;
  for (int x = 0; x < params.Nx; x++) {
    dT_dy_sum += (T[idx(x, 1)] - T[idx(x, 0)]);
  }
  double dT_dy_avg = dT_dy_sum / params.Nx;
  double q_actual = -alpha * dT_dy_avg;
  double deltaT = params.T_hot - params.T_cold;
  double q_ref = alpha * deltaT / params.Ny;
  return q_actual / q_ref;
}

double LBMSolver::getTimeAveragedNusselt() const {
  if (Nu_history.empty()) return 0.0;
  double sum = 0.0;
  for (double nu : Nu_history) sum += nu;
  return sum / Nu_history.size();
}