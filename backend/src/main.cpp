#include "LBMSolver.hpp"
#include "Parameters.hpp"
#include <iostream>
#include <fstream>
#include <sstream>
#include <thread>
#include <atomic>
#include <mutex>
#include <memory>
#include "httplib.h"
#include <chrono>
#include <iomanip>
#include <filesystem>
#if defined(_OPENMP)
#include <omp.h>
#endif

namespace fs = std::filesystem;

std::mutex sim_mutex;
std::atomic<bool> simulation_running{false};
std::atomic<bool> should_stop{false};
std::unique_ptr<LBMSolver> solver_ptr;
std::unique_ptr<Parameters> params_ptr;

std::atomic<int> snapshot_counter{0};
int snapshot_interval = 50;
bool save_snapshots = true;
std::string snapshot_dir = "snapshots";

std::string fieldToJson(const std::vector<double>& field, int Nx, int Ny) {
  std::ostringstream oss;
  oss << "[";
  for (int i = 0; i < Nx * Ny; ++i) {
    if (i > 0) oss << ",";
    oss << field[i];
  }
  oss << "]";
  return oss.str();
}

std::string generateStateJson(const LBMSolver& solver, const Parameters& params) {
  try {
    std::ostringstream json;
    json << "{";
    json << "\"iteration\":" << solver.getCurrentStep() << ",";
    json << "\"Nx\":" << params.Nx << ",";
    json << "\"Ny\":" << params.Ny << ",";
    json << "\"Ra\":" << params.Ra << ",";
    json << "\"Pr\":" << params.Pr << ",";

    double Nu = solver.getTimeAveragedNusselt();
    double Re = std::sqrt(params.Ra / params.Pr);
    json << "\"Nu\":" << Nu << ",";
    json << "\"Re\":" << Re << ",";

    json << "\"temperature\":" << fieldToJson(solver.getTemperature(), params.Nx, params.Ny) << ",";
    json << "\"velocityX\":" << fieldToJson(solver.getVelocityX(), params.Nx, params.Ny) << ",";
    json << "\"velocityY\":" << fieldToJson(solver.getVelocityY(), params.Nx, params.Ny) << ",";
    json << "\"vorticity\":" << fieldToJson(solver.getVorticity(), params.Nx, params.Ny);
    json << "}";

    return json.str();
  } catch (const std::exception& e) {
    std::cerr << "Error in generateStateJson: " << e.what() << std::endl;
    return "{\"error\":\"Internal error\"}";
  }
}

void saveSnapshot(int iteration) {
  if (!save_snapshots) return;
  
  std::lock_guard<std::mutex> lock(sim_mutex);
  
  fs::create_directories(snapshot_dir);
  
  std::ostringstream filename;
  filename << snapshot_dir << "/snapshot_" << std::setfill('0') << std::setw(8) << iteration << ".dat";
  
  std::ofstream file(filename.str(), std::ios::binary);
  
  int nx = params_ptr->Nx;
  int ny = params_ptr->Ny;
  file.write(reinterpret_cast<char*>(&nx), sizeof(int));
  file.write(reinterpret_cast<char*>(&ny), sizeof(int));
  file.write(reinterpret_cast<char*>(&iteration), sizeof(int));
  
  auto T_field = solver_ptr->getTemperature();
  file.write(reinterpret_cast<const char*>(T_field.data()), T_field.size() * sizeof(double));
  
  file.close();
  
  snapshot_counter++;
  if (snapshot_counter % 10 == 0) {
    std::cout << "  → Saved " << snapshot_counter << " snapshots..." << std::endl;
  }
}

void runSimulation() {
  std::cout << "Starting simulation thread..." << std::endl;
  
  auto start_time = std::chrono::steady_clock::now();
  snapshot_counter = 0;

  while (!should_stop && solver_ptr && solver_ptr->getCurrentStep() < params_ptr->max_iterations) {
    solver_ptr->step();
    
    int current = solver_ptr->getCurrentStep();
    
    if (current % snapshot_interval == 0) {
      saveSnapshot(current);
    }

    if (current % params_ptr->out_interval == 0) {
      auto now = std::chrono::steady_clock::now();
      auto elapsed = std::chrono::duration_cast<std::chrono::seconds>(now - start_time).count();
      
      double iter_per_sec = (double)current / (double)(elapsed + 1);
      int remaining = params_ptr->max_iterations - current;
      int eta_seconds = (iter_per_sec > 0) ? remaining / iter_per_sec : 0;
      
      std::cout << "Iteration: " << current << " / " << params_ptr->max_iterations
                << " | Speed: " << std::fixed << std::setprecision(1) << iter_per_sec << " iter/s"
                << " | ETA: " << (eta_seconds / 3600) << "h " << ((eta_seconds % 3600) / 60) << "m"
                << std::endl;
    }

    std::this_thread::yield();
    if (should_stop) break;
  }

  saveSnapshot(solver_ptr->getCurrentStep());

  auto end_time = std::chrono::steady_clock::now();
  auto total_time = std::chrono::duration_cast<std::chrono::seconds>(end_time - start_time).count();
  
  std::cout << "\n=== Simulation Complete ===" << std::endl;
  std::cout << "Total iterations: " << solver_ptr->getCurrentStep() << std::endl;
  std::cout << "Total snapshots saved: " << snapshot_counter << std::endl;
  std::cout << "Total time: " << (total_time / 3600) << "h " 
            << ((total_time % 3600) / 60) << "m" << std::endl;
  std::cout << "Average speed: " << std::fixed << std::setprecision(1) 
            << (double)solver_ptr->getCurrentStep() / (double)(total_time + 1) << " iter/s" << std::endl;
  
  simulation_running = false;
  std::cout << "Simulation thread finished." << std::endl;
}

int main(int argc, char* argv[]) {
  #ifdef _OPENMP
  int num_threads = omp_get_max_threads();
  omp_set_num_threads(num_threads);
  std::cout << "OpenMP enabled with " << num_threads << " threads" << std::endl;
  #else
  std::cout << "OpenMP not available, running in serial mode" << std::endl;
  #endif

  int port = 8080;
  if (argc > 1) {
    port = std::atoi(argv[1]);
  }

  params_ptr = std::make_unique<Parameters>();
  params_ptr->print();

  solver_ptr = std::make_unique<LBMSolver>(*params_ptr);
  solver_ptr->initialize();

  httplib::Server svr;

  svr.set_default_headers({
    {"Access-Control-Allow-Origin", "*"},
    {"Access-Control-Allow-Methods", "GET, POST, OPTIONS"},
    {"Access-Control-Allow-Headers", "Content-Type"}
  });

  svr.Options(".*", [](const httplib::Request&, httplib::Response& res) {
    res.set_header("Access-Control-Allow-Origin", "*");
    res.set_header("Access-Control-Allow-Methods", "GET, POST, OPTIONS");
    res.set_header("Access-Control-Allow-Headers", "Content-Type");
    res.status = 204;
  });

  svr.Get("/", [](const httplib::Request&, httplib::Response& res) {
    res.set_content(R"({
      "message": "Rayleigh-Benard LBM Solver API",
      "endpoints": {
        "/api/state": "Get current simulation state",
        "/api/start": "Start simulation",
        "/api/stop": "Stop simulation",
        "/api/status": "Get simulation status",
        "/api/reset": "Reset simulation",
        "/api/enable_snapshots": "Enable/disable snapshot saving"
      }
    })", "application/json");
  });

  svr.Get("/api/state", [](const httplib::Request&, httplib::Response& res) {
    if (!solver_ptr || !params_ptr) {
      res.status = 500;
      res.set_content("{\"error\": \"Solver not initialized\"}", "application/json");
      return;
    }

    try {
      std::lock_guard<std::mutex> lock(sim_mutex);

      if (!solver_ptr) {
        res.status = 500;
        res.set_content("{\"error\": \"Solver not initialized\"}", "application/json");
        return;
      }
      std::string json = generateStateJson(*solver_ptr, *params_ptr);
      res.set_content(json, "application/json");
    } catch (const std::exception& e) {
      res.status = 500;
      res.set_content("{\"error\": \"" + std::string(e.what()) + "\"}", "application/json");
    }
  });

  svr.Post("/api/set_params", [](const httplib::Request& req, httplib::Response& res) {
    auto ra_str = req.get_param_value("ra");
    auto nx_str = req.get_param_value("nx");
    auto ny_str = req.get_param_value("ny");

    if (!ra_str.empty() || !nx_str.empty() || !ny_str.empty()) {
      should_stop = true;
      simulation_running = false;
      std::this_thread::sleep_for(std::chrono::milliseconds(200));
      {
        std::lock_guard<std::mutex> lock(sim_mutex);

        if (!ra_str.empty()) {
          params_ptr->Ra = std::stod(ra_str);

          double H = params_ptr->Ny;
          double Delta_T = params_ptr->T_hot - params_ptr->T_cold;
          params_ptr->beta_g = (params_ptr->Ra * params_ptr->nu * params_ptr->alpha) /
                               (Delta_T * H * H * H);
          params_ptr->max_velocity = (params_ptr->Ra < 1e10) ? 0.15 : 0.3;
        }

        if (!nx_str.empty()) params_ptr->Nx = std::stoi(nx_str);
        if (!ny_str.empty()) params_ptr->Ny = std::stoi(ny_str);

        solver_ptr = std::make_unique<LBMSolver>(*params_ptr);
        solver_ptr->initialize();

        std::ostringstream json_res;
        json_res << "{\"message\":\"Parameters updated\",";
        json_res << "\"Ra\":" << params_ptr->Ra << ",";
        json_res << "\"Nx\":" << params_ptr->Nx << ",";
        json_res << "\"Ny\":" << params_ptr->Ny << "}";

        res.set_content(json_res.str(), "application/json");
      }
    } else {
      res.status = 400;
      res.set_content("{\"error\":\"No parameters provided\"}", "application/json");
    }
  });

  svr.Post("/api/enable_snapshots", [](const httplib::Request& req, httplib::Response& res) {
    auto enabled = req.get_param_value("enabled");
    auto interval = req.get_param_value("interval");
    
    if (!enabled.empty()) {
      save_snapshots = (enabled == "true");
      std::cout << "Snapshot saving " << (save_snapshots ? "ENABLED" : "DISABLED") << std::endl;
    }
    
    if (!interval.empty()) {
      snapshot_interval = std::stoi(interval);
      std::cout << "Snapshot interval set to: " << snapshot_interval << std::endl;
    }
    
    std::ostringstream json;
    json << "{";
    json << "\"save_snapshots\":" << (save_snapshots ? "true" : "false") << ",";
    json << "\"snapshot_interval\":" << snapshot_interval << ",";
    json << "\"snapshot_count\":" << snapshot_counter;
    json << "}";
    
    res.set_content(json.str(), "application/json");
  });

  svr.Post("/api/start", [](const httplib::Request&, httplib::Response& res) {
    if (simulation_running) {
      res.set_content("{\"message\": \"Simulation already running\"}", "application/json");
      return;
    }

    simulation_running = true;
    should_stop = false;

    std::thread sim_thread(runSimulation);
    sim_thread.detach();

    res.set_content("{\"message\": \"Simulation started\"}", "application/json");
  });

  svr.Post("/api/stop", [](const httplib::Request&, httplib::Response& res) {
    should_stop = true;

    std::this_thread::sleep_for(std::chrono::milliseconds(100));
    std::cout << "Simulation Stopped" << std::endl;
    simulation_running = false;
    res.set_content("{\"message\": \"Simulation stopped\"}", "application/json");
  });

  svr.Get("/api/status", [](const httplib::Request&, httplib::Response& res) {
    std::ostringstream json;
    json << "{\n";
    json << " \"running\" : " << (simulation_running ? "true" : "false") << ",\n";
    json << " \"iteration\" : " << (solver_ptr ? solver_ptr->getCurrentStep() : 0) << ",\n";
    json << " \"max_iterations\" : " << (params_ptr ? params_ptr->max_iterations : 0) << ",\n";
    json << " \"save_snapshots\" : " << (save_snapshots ? "true" : "false") << ",\n";
    json << " \"snapshot_count\" : " << snapshot_counter << "\n";
    json << "}";
    res.set_content(json.str(), "application/json");
  });

  svr.Post("/api/reset", [](const httplib::Request&, httplib::Response& res) {
    should_stop = true;
    simulation_running = false;

    std::this_thread::sleep_for(std::chrono::milliseconds(100));

    {
      std::lock_guard<std::mutex> lock(sim_mutex);
      solver_ptr = std::make_unique<LBMSolver>(*params_ptr);
      solver_ptr->initialize();
      snapshot_counter = 0;
    }

    res.set_content("{\"message\": \"Simulation reset\"}", "application/json");
  });

  std::cout << "\n==================================" << std::endl;
  std::cout << "Server starting on port " << port << std::endl;
  std::cout << "API endpoints:" << std::endl;
  std::cout << "  GET  http://localhost:" << port << "/api/state" << std::endl;
  std::cout << "  POST http://localhost:" << port << "/api/start" << std::endl;
  std::cout << "  POST http://localhost:" << port << "/api/stop" << std::endl;
  std::cout << "  GET  http://localhost:" << port << "/api/status" << std::endl;
  std::cout << "  POST http://localhost:" << port << "/api/reset" << std::endl;
  std::cout << "  POST http://localhost:" << port << "/api/enable_snapshots" << std::endl;
  std::cout << "==================================" << std::endl;
  
  svr.listen("0.0.0.0", port);

  return 0;
}