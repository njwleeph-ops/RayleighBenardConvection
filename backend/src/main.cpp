/**
 * REST API server for Rayleigh-Benard LBM simulation.
 */

#include <atomic>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <mutex>
#include <sstream>
#include <thread>

#include "httplib.h"
#ifdef _OPENMP
#include <omp.h>
#endif

#include "LBMSolver.hpp"
#include "Parameters.hpp"

namespace fs = std::filesystem;

// -----------------------------------------------------------------------------
// Global State
// -----------------------------------------------------------------------------

std::mutex g_sim_mutex;
std::atomic<bool> g_simulation_running{false};
std::atomic<bool> g_should_stop{false};
std::unique_ptr<LBMSolver> g_solver;
std::unique_ptr<Parameters> g_params;

std::atomic<int> g_snapshot_counter{0};
int g_snapshot_interval = 50;
bool g_save_snapshots = true;
std::string g_snapshot_dir = "snapshots";

// -----------------------------------------------------------------------------
// Helpers
// -----------------------------------------------------------------------------

std::string field_to_json(const std::vector<double> &field, int nx, int ny) {
    std::ostringstream oss;
    oss << "[";

    for (int i = 0; i < nx * ny; ++i)
    {
        if (i > 0)
            oss << ",";
        oss << field[i];
    }

    oss << "]";
    return oss.str();
}


std::string generate_state_json(const LBMSolver &solver, const Parameters &params) {
    try {
        std::ostringstream json;
        json << "{";
        json << "\"iteration\":" << solver.get_current_step() << ",";
        json << "\"Nx\":" << params.Nx << ",";
        json << "\"Ny\":" << params.Ny << ",";
        json << "\"Ra\":" << params.Ra << ",";
        json << "\"Pr\":" << params.Pr << ",";

        double nu = solver.get_time_averaged_nusselt();
        double re = std::sqrt(params.Ra / params.Pr);
        json << "\"Nu\":" << nu << ",";
        json << "\"Re\":" << re << ",";

        json << "\"temperature\":" << field_to_json(solver.get_temperature(), params.Nx, params.Ny) << ",";
        json << "\"velocityX\":" << field_to_json(solver.get_velocity_x(), params.Nx, params.Ny) << ",";
        json << "\"velocityY\":" << field_to_json(solver.get_velocity_y(), params.Nx, params.Ny) << ",";
        json << "\"vorticity\":" << field_to_json(solver.get_vorticity(), params.Nx, params.Ny);
        json << "}";

        return json.str();
    } catch (const std::exception &e) {
        std::cerr << "Error in generate_state_json: " << e.what() << std::endl;
        return "{\"error\":\"Internal error\"}";
    }
}


// -----------------------------------------------------------------------------
// Simulation Thread
// -----------------------------------------------------------------------------

void run_simulation() {
    std::cout << "Starting simulation thread..." << std::endl;

    auto start_time = std::chrono::steady_clock::now();
    g_snapshot_counter = 0;

    while (!g_should_stop && g_solver && g_solver->get_current_step() < g_params->max_iterations) {
        g_solver->step();

        int current = g_solver->get_current_step();

        if (current % g_params->out_interval == 0) {
            auto now = std::chrono::steady_clock::now();
            auto elapsed = std::chrono::duration_cast<std::chrono::seconds>(
                               now - start_time)
                               .count();

            double iter_per_sec = static_cast<double>(current) /
                                  static_cast<double>(elapsed + 1);
            int remaining = g_params->max_iterations - current;
            int eta_seconds = (iter_per_sec > 0) ? remaining / iter_per_sec : 0;

            std::cout << "Iteration: " << current << " / " << g_params->max_iterations
                      << " | Speed: " << std::fixed << std::setprecision(1)
                      << iter_per_sec << " iter/s"
                      << " | ETA: " << (eta_seconds / 3600) << "h "
                      << ((eta_seconds % 3600) / 60) << "m"
                      << std::endl;
        }

        std::this_thread::yield(); {
        if (g_should_stop)
            break;
        }
    }

    auto end_time = std::chrono::steady_clock::now();
    auto total_time = std::chrono::duration_cast<std::chrono::seconds>(
                          end_time - start_time)
                          .count();

    std::cout << "\n=== Simulation Complete ===" << std::endl;
    std::cout << "Total iterations: " << g_solver->get_current_step() << std::endl;
    std::cout << "Total time: " << (total_time / 3600) << "h "
              << ((total_time % 3600) / 60) << "m" << std::endl;
    std::cout << "Average speed: " << std::fixed << std::setprecision(1)
              << static_cast<double>(g_solver->get_current_step()) /
                     static_cast<double>(total_time + 1)
              << " iter/s" << std::endl;

    g_simulation_running = false;
    std::cout << "Simulation thread finished." << std::endl;
}


// -----------------------------------------------------------------------------
// Main
// -----------------------------------------------------------------------------

int main(int argc, char *argv[]) {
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

    g_params = std::make_unique<Parameters>();
    g_params->print();

    g_solver = std::make_unique<LBMSolver>(*g_params);
    g_solver->initialize();

    httplib::Server svr;

    // CORS headers
    svr.set_default_headers({{"Access-Control-Allow-Origin", "*"},
                             {"Access-Control-Allow-Methods", "GET, POST, OPTIONS"},
                             {"Access-Control-Allow-Headers", "Content-Type"}});

    svr.Options(".*", [](const httplib::Request &, httplib::Response &res)
                {
        res.set_header("Access-Control-Allow-Origin", "*");
        res.set_header("Access-Control-Allow-Methods", "GET, POST, OPTIONS");
        res.set_header("Access-Control-Allow-Headers", "Content-Type");
        res.status = 204; });

    // -------------------------------------------------------------------------
    // API Endpoints
    // -------------------------------------------------------------------------

    svr.Get("/", [](const httplib::Request &, httplib::Response &res){ 
        res.set_content(R"({
            "message": "Rayleigh-Benard LBM Solver API",
            "endpoints": {
                "/api/state": "Get current simulation state",
                "/api/start": "Start simulation",
                "/api/stop": "Stop simulation",
                "/api/status": "Get simulation status",
                "/api/reset": "Reset simulation",
            }
        })",
                              "application/json"); });

    svr.Get("/api/state", [](const httplib::Request &, httplib::Response &res) {
        if (!g_solver || !g_params) {
            res.status = 500;
            res.set_content("{\"error\": \"Solver not initialized\"}", "application/json");
            return;
        }

        try {
            std::lock_guard<std::mutex> lock(g_sim_mutex);

            if (!g_solver) {
                res.status = 500;
                res.set_content("{\"error\": \"Solver not initialized\"}", "application/json");
                return;
            }

            std::string json = generate_state_json(*g_solver, *g_params);
            res.set_content(json, "application/json");
        } catch (const std::exception& e) {
            res.status = 500;
            res.set_content("{\"error\": \"" + std::string(e.what()) + "\"}", "application/json");
        } 
    });

    svr.Post("/api/set_params", [](const httplib::Request &req, httplib::Response &res) {
        auto ra_str = req.get_param_value("ra");
        auto nx_str = req.get_param_value("nx");
        auto ny_str = req.get_param_value("ny");

        if (!ra_str.empty() || !nx_str.empty() || !ny_str.empty()) {
            g_should_stop = true;
            g_simulation_running = false;
            std::this_thread::sleep_for(std::chrono::milliseconds(200));

            {
                std::lock_guard<std::mutex> lock(g_sim_mutex);

                if (!ra_str.empty()) {
                    g_params->Ra = std::stod(ra_str);

                    double H = g_params->Ny;
                    double delta_T = g_params->T_hot - g_params->T_cold;
                    g_params->beta_g = (g_params->Ra * g_params->nu * g_params->alpha) /
                                       (delta_T * H * H * H);
                    g_params->max_velocity = (g_params->Ra < 1e10) ? 0.15 : 0.3;
                }

                if (!nx_str.empty()) {
                    g_params->Nx = std::stoi(nx_str);
                }

                if (!ny_str.empty()) {
                    g_params->Ny = std::stoi(ny_str);
                }

                g_solver = std::make_unique<LBMSolver>(*g_params);
                g_solver->initialize();

                std::ostringstream json_res;
                json_res << "{\"message\":\"Parameters updated\",";
                json_res << "\"Ra\":" << g_params->Ra << ",";
                json_res << "\"Nx\":" << g_params->Nx << ",";
                json_res << "\"Ny\":" << g_params->Ny << "}";

                res.set_content(json_res.str(), "application/json");
            }
        } else {
            res.status = 400;
            res.set_content("{\"error\":\"No parameters provided\"}", "application/json");
        } 
    });

    svr.Post("/api/start", [](const httplib::Request &, httplib::Response &res) {
        if (g_simulation_running) {
            res.set_content("{\"message\": \"Simulation already running\"}", "application/json");
            return;
        }

        g_simulation_running = true;
        g_should_stop = false;

        std::thread sim_thread(run_simulation);
        sim_thread.detach();

        res.set_content("{\"message\": \"Simulation started\"}", "application/json"); 
    });

    svr.Post("/api/stop", [](const httplib::Request &, httplib::Response &res) {
        g_should_stop = true;
        std::this_thread::sleep_for(std::chrono::milliseconds(100));

        std::cout << "Simulation stopped" << std::endl;
        g_simulation_running = false;

        res.set_content("{\"message\": \"Simulation stopped\"}", "application/json"); 
    });

    svr.Get("/api/status", [](const httplib::Request &, httplib::Response &res) {
        std::ostringstream json;
        json << "{";
        json << "\"running\":" << (g_simulation_running ? "true" : "false") << ",";
        json << "\"iteration\":" << (g_solver ? g_solver->get_current_step() : 0) << ",";
        json << "\"max_iterations\":" << (g_params ? g_params->max_iterations : 0) << ",";
        json << "\"save_snapshots\":" << (g_save_snapshots ? "true" : "false") << ",";
        json << "\"snapshot_count\":" << g_snapshot_counter;
        json << "}";

        res.set_content(json.str(), "application/json"); 
    });

    svr.Post("/api/reset", [](const httplib::Request &, httplib::Response &res) {
        g_should_stop = true;
        g_simulation_running = false;
        std::this_thread::sleep_for(std::chrono::milliseconds(100));

        {
            std::lock_guard<std::mutex> lock(g_sim_mutex);
            g_solver = std::make_unique<LBMSolver>(*g_params);
            g_solver->initialize();
            g_snapshot_counter = 0;
        }

        res.set_content("{\"message\": \"Simulation reset\"}", "application/json"); 
    });

    // -------------------------------------------------------------------------
    // Start Server
    // -------------------------------------------------------------------------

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