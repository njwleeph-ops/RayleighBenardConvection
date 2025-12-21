#ifndef LBMSOLVER_HPP
#define LBMSOLVER_HPP

#include "Parameters.hpp"
#include <vector>
#include <cmath>
#include <cmath>
#include <algorithm>
#include <deque>

/**
 * D2Q9 Lattice Boltzmann solver for Rayleigh Benard convection with LES
 * 
 * Double distribution function:
 * - f_i: momentum/density distribution
 * - g_i: temperature distribution
 * 
 * 
 * Invludes Smagornski LES model for turbulence at high Reynolds numbers 
 * modling molecular viscosity.
 */

class LBMSolver {
public:
  /**
   * Constructor
   */
  LBMSolver(const Parameters& params);

  /**
   * Deconstructor
   */
  //~LBMSolver();

  /**
   * Initialize
   */
  void initialize();

  /**
   * Step
   */
  void step();

  /**
   * Compute Nusselt's number for validation
   */
  double computeInstantNusselt() const;
  double getTimeAveragedNusselt() const;

  /** 
   * Getters
   */
  const std::vector<double>& getTemperature() const { return T; }
  const std::vector<double>& getVelocityX() const { return ux; }
  const std::vector<double>& getVelocityY() const { return uy; }
  const std::vector<double>& getVorticity() const { return vorticity; }
  

  /** 
   * Get current time
   */
  int getCurrentStep() const { return current_step; }

  std::vector<double> computeEnergySpectrum();

private:
  // Parameters
  Parameters params;
  int current_step;

  // D2Q9 Lattice vectors
  static constexpr int Q = 9;
  int ex[Q];    // x-components of lattice
  int ey[Q];    // y-components of lattice
  double w[Q];   // lattice weights

  // Distribution functions (flattend to 2D)
  std::vector<double> f;        // momentum dist.
  std::vector<double> f_new;    // updated momentum dist.
  std::vector<double> g;        // thermal dist.
  std::vector<double> g_new;    // updated thermal dist.

  // Macro fields
  std::vector<double> rho;      // density field
  std::vector<double> ux;       // velocity field x-component
  std::vector<double> uy;       // velocity field y-component
  std::vector<double> T;        // Temp field

  std::vector<double> vorticity;    // derived field shows circulations

  // LES fields
  std::vector<double> nu_t;     // eddy viscosity
  std::vector<double> tau_eff;  // effective relaxation time

  /**
   * Helpers
   */

   inline int idx(int x, int y) const {
    return x * params.Ny + y;
   }

   inline int fidx(int i, int x, int y) const {
    return i * params.Nx * params.Ny + x * params.Ny + y;
   }

   /**
    * Compute equil distribution for momentum
    */
   double computeFeq(int i, double rho_local, double ux_local, double uy_local) const;
   double computeGeq(int i, double T_local, double ux_local, double uy_local) const;

   void computeMacroscopic();         // macro quantities
   void computeSmagorinskyModel();    // S_ij and eddy viscosity
   void collide();                      // LES collision steps
   void stream();                       // stream step
   void applyBoundaryConditions();
   void computeVorticity();

   // Time-averaged Nu tracking
  std::deque<double> Nu_history;
  static constexpr int Nu_window = 100; // Average over last 100 steps
};

#endif // LBMSOLVER_HPP