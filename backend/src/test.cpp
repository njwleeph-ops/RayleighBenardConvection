#include "LBMSolver.hpp"
#include <iostream>
#include <fstream>
#include <cmath>
#include <iomanip>

void saveField(const std::string& filename,
               const std::vector<double>& data,
               int Nx, int Ny) {
  std::ofstream file(filename, std::ios::binary);
  if (!file) {
    std::cerr << "Error: Could not open file" << filename << std::endl;
    return;
  }

  // Write dimensions
  file.write(reinterpret_cast<const char*>(&Nx), sizeof(int));
  file.write(reinterpret_cast<const char*>(&Ny), sizeof(int));

  // Write data
  file.write(reinterpret_cast<const char*>(data.data()),
             data.size() * sizeof(double));
  file.close();
}

void saveFieldCSV(const std::string& filename,
                  const std::vector<double>& data,
                  int Nx, int Ny) {
  std::ofstream file(filename);
  if (!file) {
    std::cerr << "Error: Could not open file " << filename << std::endl;
    return;
  }

  for (int y = Ny - 1; y >= 0; y--) {
    for (int x = 0; x < Nx; x++) {
      int index = x * Ny + y;
      file << data[index];
      if (x < Nx - 1) file << ",";
    }
    file << "\n";
  }

  file.close();
}

void printStats(const LBMSolver& solver, const Parameters*) {
  const auto& T = solver.getTemperature();
  const auto& ux = solver.getVelocityX();
  const auto& uy = solver.getVelocityY();

  // Compute stats
  double T_min = *std::min_element(T.begin(), T.end());
  double T_max = *std::max_element(T.begin(), T.end());
  double T_avg = 0.0;
  double u_max = 0.0;

  for (size_t i = 0; i < T.size(); i++) {
    T_avg += T[i];
    double u_mag = std::sqrt(ux[i] * ux[i] + uy[i] * uy[i]);
    u_max = std::max(u_max, u_mag);
  }
  T_avg /= T.size();

  std::cout << std:: fixed << std::setprecision(6);
  std::cout << "Step " << solver.getCurrentStep() << ": "
            << "T = [" << T_min << ", " << T_avg << ", " << T_max << "], "
            << "U_max = " << u_max << std::endl;
}

int main(int argc, char* argv[]) {
  std::cout << "=== Rayleigh-Bénard Convection Simulator ===" << std::endl;
  std::cout << "LBM with Smagorinsky LES Model" << std::endl << std::endl;

  Parameters params;

  if (argc > 1) {
    params.Ra = std::atoi(argv[2]);
    std::cout << "Setting Ra = " << params.Ra << "from command line" << std::endl;
  } 
  if (argc > 2) {
    params.Nx = std::atoi(argv[2]);
    params.Ny = params.Nx / 2;
    std::cout << "Setting grid = " << params.Nx << "x" << params.Ny << std::endl;
  }

  params.print();
  
  LBMSolver solver(params);

  solver.initialize();

  if (system("mkdir -p output") != 0) {
    std::cerr << "Warning: could not create output directory" << std::endl;
  }

  auto start_time = std::chrono::high_resolution_clock::now();

  std::cout << "\nStarting Simulation..." << std::endl;
  for (int step = 0; step < params.max_iterations; step++) {
    solver.step();
    if (step % params.out_interval == 0) {
      //printStats(solver, params);
      if (step % 1000 == 0) {
        std::string step_str = std::to_string(step);
        saveField("output/T_" + step_str + ".bin",
                 solver.getTemperature(), params.Nx, params.Ny);
        saveField("output/vort_" + step_str + ".bin",
                 solver.getTemperature(), params.Nx, params.Ny);
        if (step == 0 || step == 10000) {
          saveFieldCSV("output/T_" + step_str + ".csv",
                      solver.getTemperature(), params.Nx, params.Ny);
        }
      }
    }

    if (step > 0 && step % 1000 == 0) {
      auto current_time = std::chrono::high_resolution_clock::now();
      auto elapsed = std::chrono::duration_cast<std::chrono::milliseconds>(
        current_time - start_time).count();
      double steps_per_sec = step * 1000.0 / elapsed;

      std::cout << "Performance: " << steps_per_sec << "steps/sec, "
                << "Time per step: " << 1000.0 / steps_per_sec << " ms"
                << std::endl;
    }
  }

  auto end_time = std::chrono::high_resolution_clock::now();
  auto total_time = std::chrono::duration_cast<std::chrono::milliseconds>(
    end_time - start_time
  ).count();

  std::cout << "\nSimulation complete" << std::endl;
  std::cout << "Total time: " << total_time / 1000.0 << " seconds" << std::endl;
  std::cout << "Average: " << params.max_iterations * 1000.0 / total_time 
            << " steps/second" << std::endl;
  
  std::cout << "\nSaving final state..." << std::endl;
  saveField("output/T_final.bin", solver.getTemperature(), params.Nx, params.Ny);
  saveField("output/ux_final.bin", solver.getVelocityX(), params.Nx, params.Ny);
  saveField("output/uy_final.bin", solver.getVelocityY(), params.Nx, params.Ny);
  saveField("output/vort_final.bin", solver.getVorticity(), params.Nx, params.Ny);

  saveFieldCSV("output/T_final.csv", solver.getTemperature(), params.Nx, params.Ny);

  return 0;
}