# Rayleigh-Bénard Convection Simulator

Lattice Boltzmann solver for turbulent thermal convection with Smagorinsky LES subgrid modeling. Simulates buoyancy-driven flow between heated and cooled horizontal plates at Rayleigh numbers up to 10^9.

## Overview

This project numerically solves the incompressible Navier-Stokes equations coupled with thermal advection-diffusion using the Lattice Boltzmann Method (LBM). The D2Q9 lattice handles momentum transport while a separate distribution function evolves the temperature field. Turbulence at high Rayleigh numbers is captured through the Smagorinsky large eddy simulation (LES) model, which provides a dynamic eddy viscosity based on local strain rate.

All quantities are expressed in lattice units (Δx = Δt = 1).

## Physics

**Governing Parameters**

```
Ra = (g β ΔT H³) / (ν α)    Rayleigh number
Pr = ν / α                   Prandtl number
Re = √(Ra / Pr)              Reynolds number (derived)
```

The simulation targets Pr = 1, giving Re = √Ra. At Ra = 10^9, this corresponds to Re ≈ 3×10^4.

**Lattice Boltzmann Formulation**

D2Q9 velocity set with BGK collision operator:

```
f_i(x + c_i, t+1) = f_i(x,t) - (f_i - f_i^eq) / τ_f + F_i
g_i(x + c_i, t+1) = g_i(x,t) - (g_i - g_i^eq) / τ_g
```

where f handles momentum, g handles temperature, and F_i is the buoyancy forcing term:

```
F_i = w_i ρ β g (T - T_ref) [(c_iy - u_y)/c_s² + (c_i · u) c_iy / c_s⁴]
```

**Smagorinsky LES**

Subgrid eddy viscosity:

```
ν_t = (C_s Δ)² |S|
|S| = √(2 S_ij S_ij)
```

with C_s = 0.1 and filter width Δ = 1 lattice unit. The effective relaxation time becomes:

```
τ_eff = 3(ν + ν_t) + 0.5
```

**Boundary Conditions**

- Top wall: T = T_cold = 0, no-slip (bounce-back)
- Bottom wall: T = T_hot = 1, no-slip (bounce-back)
- Lateral: Periodic

**Diagnostics**

Nusselt number (heat transfer enhancement):
```
Nu = 1 + (H / (α ΔT)) <u_y T>
```

Reynolds number (flow intensity):
```
Re = U_rms H / ν
```

## Features

**LBM Solver**
- D2Q9 lattice with BGK collision
- Smagorinsky LES for turbulence modeling
- Boussinesq approximation for buoyancy
- OpenMP parallelization

**Real-Time Visualization**
- Temperature, vorticity, and velocity magnitude fields
- Live Nusselt and Reynolds number display
- Adjustable grid resolution and Rayleigh number
- ~30 fps refresh rate

**Analysis Tools**
- Time-averaged statistics

## Project Structure

```
├── backend/
│   ├── src/
│   │   ├── main.cpp           # HTTP server and API endpoints
│   │   ├── LBMSolver.cpp      # Lattice Boltzmann implementation
│   │   └── LBMSolver.hpp
│   ├── include/
│   │   └── Parameters.hpp     # Simulation parameters
│   ├── CMakeLists.txt
│   └── build/
├── frontend/
│   ├── src/
│   │   └── App.jsx            # React visualization
│   └── package.json
└── README.md
```

## Building

### Backend

Requires C++17 compiler with OpenMP support.

```bash
cd backend
mkdir build && cd build
cmake ..
cmake --build .
./rayleigh_benard
```

Server runs on `http://localhost:8080`

### Frontend

```bash
cd frontend
npm install
npm run dev
```

App runs on `http://localhost:5173`

## API Endpoints

| Endpoint | Method | Description |
|----------|--------|-------------|
| `/api/start` | POST | Start simulation |
| `/api/stop` | POST | Pause simulation |
| `/api/reset` | POST | Reset to initial conditions |
| `/api/state` | GET | Get current field data |
| `/api/status` | GET | Get simulation status |
| `/api/set_params` | POST | Update Ra, Nx, Ny |

### Example Request

```bash
curl -X POST "http://localhost:8080/api/set_params?ra=1e8&nx=256&ny=128"
curl -X POST http://localhost:8080/api/start
curl http://localhost:8080/api/state | jq '.Nu, .Re'
```

## Parameters

| Symbol | Name | Stable Range |
|--------|------|--------------|
| Ra | Rayleigh number | 10^6 - 10^9 |
| Nx | Grid width | 128 - 512 |
| Ny | Grid height | 64 - 256 |
| Pr | Prandtl number | 1.0 (fixed) |

### Grid Resolution Guidelines

| Ra | Minimum Grid | Notes |
|----|--------------|-------|
| 10^6 | 128 × 64 | Laminar rolls |
| 10^7 | 128 × 64 | Onset of unsteady flow |
| 10^8 | 256 × 128 | Developed convection |
| 10^9 | 512 × 256 | Turbulent, well-resolved |

## Validation

**Nusselt number scaling:** At Ra = 10^8, measured Nu ≈ 30, consistent with the empirical correlation Nu ~ 0.1 Ra^0.3 for 2D convection.

**Mass conservation:** Velocity divergence remains below 10^-6 throughout simulation.

## Tech Stack

**Backend:**
- C++17
- OpenMP (parallelization)
- cpp-httplib (HTTP server)
- nlohmann/json (JSON serialization)

**Frontend:**
- React 18
- HTML5 Canvas (visualization)
- Vite (build tool)

## References

1. Succi, S. "The Lattice Boltzmann Equation for Fluid Dynamics and Beyond" (2001)
2. Mohamad, A.A. "Lattice Boltzmann Method: Fundamentals and Engineering Applications" (2011)
3. Smagorinsky, J. "General Circulation Experiments with the Primitive Equations" (1963)

## License

MIT