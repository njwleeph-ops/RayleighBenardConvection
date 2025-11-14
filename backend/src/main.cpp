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

std::mutex sim_mutex;
std::atomic<bool> simulation_running{false};
std::atomic<bool> should_stop{false};
std::unique_ptr<LBMSolver> solver_ptr;
std::unique_ptr<Parameters> params_ptr;

/**
 * Convert field data to JSON array
 */
std::string fieldToJson(const std::vector<double>& field, int Nx, int Ny) {
  std::ostringstream oss;
  oss << "[";
  for (int i = 0; i < Nx * Ny; ++i) {
    if (i > 0) oss << ",";
    oss << field [i];
  }
  oss << "]";
  return oss.str();
}

/** 
 * Generate full state JSON
 */
std::string generateStateJson(const LBMSolver& solver, const Parameters& params) {
  std::lock_guard<std::mutex> lock(sim_mutex);

  std::ostringstream json;
  json << "{";
    json << "\"iteration\":" << solver.getCurrentStep() << ",";
    json << "\"Nx\":" << params.Nx << ",";
    json << "\"Ny\":" << params.Ny << ",";
    json << "\"Ra\":" << params.Ra << ",";
    json << "\"Pr\":" << params.Pr << ",";
    // ADD params.Nx, params.Ny to each call:
    json << "\"temperature\":" << fieldToJson(solver.getTemperature(), params.Nx, params.Ny) << ",";
    json << "\"velocityX\":" << fieldToJson(solver.getVelocityX(), params.Nx, params.Ny) << ",";
    json << "\"velocityY\":" << fieldToJson(solver.getVelocityY(), params.Nx, params.Ny) << ",";
    json << "\"vorticity\":" << fieldToJson(solver.getVorticity(), params.Nx, params.Ny);
    json << "}";

  return json.str();
}

/**
 * Simulation thread function
 */
void runSimulation() {
  std::cout << "Starting simulation thread..." << std::endl;

  while (!should_stop && solver_ptr && solver_ptr->getCurrentStep() < params_ptr->max_iterations) {
    {
      std::lock_guard<std::mutex> lock(sim_mutex);
      solver_ptr->step();
    }

    // Output progress
    if (solver_ptr->getCurrentStep() % params_ptr->out_interval == 0) {
      std::cout << "Iteration: " << solver_ptr->getCurrentStep()
                << " / " << params_ptr->max_iterations << std::endl;
    }

    simulation_running = false;
    std::cout << "Simulation thread finished." << std::endl;
  }
}
  int main(int argc, char* argv[]) {
    // Parse command line arguments
    int port = 8080;
    if (argc > 1) {
      port = std::atoi(argv[1]);
    }

    // Initialize parameters
    params_ptr = std::make_unique<Parameters>();

    // Override defaults for testing (smaller grid for faster testing)
    // Uncomment these for testing:
    // params_ptr->Nx = 128;
    // params_ptr->Ny = 64;
    // params_ptr->Ra = 1e6;
    // params_ptr->max_iterations = 10000;

    params_ptr->print();

    // Initialize solver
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
          "/api/rest": "Reset simulation"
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
        std::string json = generateStateJson(*solver_ptr, *params_ptr);
        res.set_content(json, "application/json");
      } catch (const std::exception& e) {
        res.status = 500;
        res.set_content("{\"error\": \"" + std::string(e.what()) + "\"}", "applicaton/json");
      }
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
      simulation_running = false;
      res.set_content("{\"message\": \"Simulation stopped\"}", "application/json");
    });

    svr.Get("/api/status", [](const httplib::Request&, httplib::Response& res) {
      std::ostringstream json;
      json << "{\n";
      json << " \"running\" : " << (simulation_running ? "true" : "false") << ",\n";
      json << " \"iteration\" : " << (solver_ptr ? solver_ptr->getCurrentStep() : 0) << ",\n";
      json << " \"max_iterations\" : " << (params_ptr ? params_ptr->max_iterations : 0) << "\n";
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
    std::cout << "==================================" << std::endl;
    
    svr.listen("0.0.0.0", port);

    return 0;
}