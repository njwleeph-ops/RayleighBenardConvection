#!/usr/bin/env python3
"""
Quick validation script for Rayleigh-Benard LBM solver
Fetches data from the API and creates basic visualizations
"""

import requests
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation
import time
import json

API_URL = "http://localhost:8080"

def fetch_state():
    """Fetch current simulation state"""
    try:
        response = requests.get(f"{API_URL}/api/state", timeout=10)
        response.raise_for_status()
        
        # Debug: print raw response
        raw_text = response.text
        
        # Check if response is valid JSON
        try:
            data = json.loads(raw_text)
            return data
        except json.JSONDecodeError as e:
            print(f"JSON Parse Error: {e}")
            print(f"Raw response (first 500 chars): {raw_text[:500]}")
            print(f"Response status: {response.status_code}")
            print(f"Response headers: {response.headers}")
            return None
            
    except requests.exceptions.RequestException as e:
        print(f"Error fetching state: {e}")
        return None

def fetch_status():
    """Fetch simulation status"""
    try:
        response = requests.get(f"{API_URL}/api/status", timeout=10)
        response.raise_for_status()
        return response.json()
    except requests.exceptions.RequestException as e:
        print(f"Error fetching status: {e}")
        return None

def start_simulation():
    """Start the simulation"""
    try:
        response = requests.post(f"{API_URL}/api/start", timeout=10)
        response.raise_for_status()
        print("Simulation started")
    except requests.exceptions.RequestException as e:
        print(f"Error starting simulation: {e}")

def reshape_field(field, Nx, Ny):
    """Reshape 1D field array to 2D grid"""
    try:
        arr = np.array(field)
        if len(arr) != Nx * Ny:
            print(f"Warning: Expected {Nx * Ny} elements, got {len(arr)}")
        return arr.reshape(Nx, Ny).T  # Transpose for correct orientation
    except Exception as e:
        print(f"Error reshaping field: {e}")
        return np.zeros((Ny, Nx))

def plot_single_snapshot():
    """Create a single snapshot visualization"""
    print("Fetching data...")
    data = fetch_state()
    if not data:
        print("Failed to fetch data. Is the backend running on port 8080?")
        return
    
    try:
        Nx, Ny = data['Nx'], data['Ny']
        
        # Reshape fields
        T = reshape_field(data['temperature'], Nx, Ny)
        ux = reshape_field(data['velocityX'], Nx, Ny)
        uy = reshape_field(data['velocityY'], Nx, Ny)
        vort = reshape_field(data['vorticity'], Nx, Ny)
        
        # Compute velocity magnitude
        vel_mag = np.sqrt(ux**2 + uy**2)
        
        # Create figure with subplots
        fig, axes = plt.subplots(2, 2, figsize=(14, 10))
        fig.suptitle(f"Rayleigh-Bénard Convection - Iteration {data['iteration']}\n" +
                     f"Ra = {data['Ra']:.2e}, Pr = {data['Pr']:.2f}", fontsize=14)
        
        # Temperature field
        im1 = axes[0, 0].imshow(T, cmap='hot', aspect='auto', origin='lower')
        axes[0, 0].set_title('Temperature Field')
        axes[0, 0].set_xlabel('x')
        axes[0, 0].set_ylabel('y')
        plt.colorbar(im1, ax=axes[0, 0])
        
        # Vorticity field
        vort_max = np.abs(vort).max() if np.abs(vort).max() > 0 else 1.0
        im2 = axes[0, 1].imshow(vort, cmap='RdBu_r', aspect='auto', origin='lower',
                                vmin=-vort_max, vmax=vort_max)
        axes[0, 1].set_title('Vorticity Field')
        axes[0, 1].set_xlabel('x')
        axes[0, 1].set_ylabel('y')
        plt.colorbar(im2, ax=axes[0, 1])
        
        # Velocity magnitude
        im3 = axes[1, 0].imshow(vel_mag, cmap='viridis', aspect='auto', origin='lower')
        axes[1, 0].set_title('Velocity Magnitude')
        axes[1, 0].set_xlabel('x')
        axes[1, 0].set_ylabel('y')
        plt.colorbar(im3, ax=axes[1, 0])
        
        # Velocity vectors (downsampled for clarity)
        skip = max(Nx // 30, 1)
        x = np.arange(0, Nx, skip)
        y = np.arange(0, Ny, skip)
        X, Y = np.meshgrid(x, y)
        ux_down = ux[::skip, ::skip]
        uy_down = uy[::skip, ::skip]
        
        axes[1, 1].quiver(X, Y, ux_down.T, uy_down.T, vel_mag[::skip, ::skip].T,
                         cmap='viridis', scale=None)
        axes[1, 1].set_title('Velocity Field')
        axes[1, 1].set_xlabel('x')
        axes[1, 1].set_ylabel('y')
        axes[1, 1].set_aspect('equal')
        
        plt.tight_layout()
        plt.savefig('rayleigh_benard_snapshot.png', dpi=150, bbox_inches='tight')
        print("✓ Saved snapshot to 'rayleigh_benard_snapshot.png'")
        plt.show()
        
    except Exception as e:
        print(f"Error creating plot: {e}")
        import traceback
        traceback.print_exc()

def check_physics():
    """Check basic physics properties"""
    print("\nFetching data for physics check...")
    data = fetch_state()
    if not data:
        print("✗ Could not fetch data")
        return
    
    try:
        Nx, Ny = data['Nx'], data['Ny']
        T = np.array(data['temperature']).reshape(Nx, Ny)
        ux = np.array(data['velocityX']).reshape(Nx, Ny)
        uy = np.array(data['velocityY']).reshape(Nx, Ny)
        
        print("\n" + "="*50)
        print("PHYSICS VALIDATION")
        print("="*50)
        
        # Temperature bounds
        print(f"\nTemperature:")
        print(f"  Min: {T.min():.6f}")
        print(f"  Max: {T.max():.6f}")
        print(f"  Mean: {T.mean():.6f}")
        
        # Check boundary conditions
        print(f"\nBoundary Conditions:")
        print(f"  Bottom (hot) T: {T[:, 0].mean():.6f} (expected: ~1.0)")
        print(f"  Top (cold) T: {T[:, -1].mean():.6f} (expected: ~0.0)")
        
        # Velocity statistics
        vel_mag = np.sqrt(ux**2 + uy**2)
        print(f"\nVelocity:")
        print(f"  Max velocity: {vel_mag.max():.6f}")
        print(f"  Mean velocity: {vel_mag.mean():.6f}")
        print(f"  Max ux: {np.abs(ux).max():.6f}")
        print(f"  Max uy: {np.abs(uy).max():.6f}")
        
        # Check for convection rolls (look for circulation)
        vort = np.array(data['vorticity']).reshape(Nx, Ny)
        print(f"\nVorticity (indicator of convection rolls):")
        print(f"  Max |vorticity|: {np.abs(vort).max():.6f}")
        print(f"  Mean |vorticity|: {np.abs(vort).mean():.6f}")
        
        # Energy analysis
        kinetic_energy = 0.5 * (ux**2 + uy**2).sum() / (Nx * Ny)
        print(f"\nEnergy:")
        print(f"  Mean kinetic energy: {kinetic_energy:.6e}")
        
        print("\n" + "="*50)
        
        # Check if convection has started
        if vel_mag.max() > 0.01:
            print("✓ Convection detected!")
        else:
            print("⚠ No significant convection yet (may need more iterations)")
        
        if np.abs(vort).max() > 0.01:
            print("✓ Vorticity detected (convection rolls forming)")
        else:
            print("⚠ No significant vorticity yet")
        
        print("="*50 + "\n")
        
    except Exception as e:
        print(f"Error during physics check: {e}")
        import traceback
        traceback.print_exc()

def live_monitor(duration=60, interval=2):
    """Monitor simulation in real-time for a given duration"""
    print(f"Monitoring simulation for {duration} seconds...")
    
    fig, axes = plt.subplots(2, 2, figsize=(12, 8))
    
    # Storage for time series
    iterations = []
    max_velocities = []
    mean_temps = []
    max_vorts = []
    
    def update(frame):
        data = fetch_state()
        if not data:
            return
        
        try:
            Nx, Ny = data['Nx'], data['Ny']
            iteration = data['iteration']
            
            # Reshape fields
            T = reshape_field(data['temperature'], Nx, Ny)
            ux = reshape_field(data['velocityX'], Nx, Ny)
            uy = reshape_field(data['velocityY'], Nx, Ny)
            vort = reshape_field(data['vorticity'], Nx, Ny)
            
            vel_mag = np.sqrt(ux**2 + uy**2)
            
            # Update time series
            iterations.append(iteration)
            max_velocities.append(vel_mag.max())
            mean_temps.append(T.mean())
            max_vorts.append(np.abs(vort).max())
            
            # Clear and replot
            for ax in axes.flat:
                ax.clear()
            
            # Temperature
            im1 = axes[0, 0].imshow(T, cmap='hot', aspect='auto', origin='lower')
            axes[0, 0].set_title(f'Temperature (iter={iteration})')
            
            # Vorticity
            vort_max = np.abs(vort).max() or 1
            axes[0, 1].imshow(vort, cmap='RdBu_r', aspect='auto', origin='lower',
                             vmin=-vort_max, vmax=vort_max)
            axes[0, 1].set_title('Vorticity')
            
            # Time series plots
            if len(iterations) > 1:
                axes[1, 0].plot(iterations, max_velocities, 'b-')
                axes[1, 0].set_xlabel('Iteration')
                axes[1, 0].set_ylabel('Max Velocity')
                axes[1, 0].grid(True)
                
                axes[1, 1].plot(iterations, max_vorts, 'r-')
                axes[1, 1].set_xlabel('Iteration')
                axes[1, 1].set_ylabel('Max |Vorticity|')
                axes[1, 1].grid(True)
            
            plt.tight_layout()
        except Exception as e:
            print(f"Error in update: {e}")
    
    # Fixed typo: interval not inteval
    ani = FuncAnimation(fig, update, interval=interval*1000, cache_frame_data=False)
    plt.show()

def test_connection():
    """Test if backend is accessible"""
    print("Testing connection to backend...")
    try:
        response = requests.get(f"{API_URL}/", timeout=5)
        if response.status_code == 200:
            print(f"✓ Backend is accessible at {API_URL}")
            return True
        else:
            print(f"⚠ Backend responded with status {response.status_code}")
            return False
    except requests.exceptions.ConnectionError:
        print(f"✗ Cannot connect to {API_URL}")
        print("  Make sure the backend is running:")
        print("  cd build && ./rayleigh_benard")
        return False
    except Exception as e:
        print(f"✗ Connection error: {e}")
        return False

def main():
    """Main function"""
    print("Rayleigh-Bénard LBM Solver - Physics Test Script")
    print("="*50)
    
    # Test connection first
    if not test_connection():
        return
    
    # Check if server is running
    try:
        status = fetch_status()
        if status:
            print(f"✓ Connected to server")
            print(f"  Running: {status['running']}")
            print(f"  Iteration: {status['iteration']} / {status['max_iterations']}")
        else:
            print("✗ Could not get status from server")
            return
    except Exception as e:
        print(f"✗ Server error: {e}")
        return
    
    print("\nOptions:")
    print("  1. Plot single snapshot")
    print("  2. Check physics validation")
    print("  3. Live monitoring (60s)")
    print("  4. Start simulation")
    print("  5. All of the above")
    
    choice = input("\nEnter choice (1-5): ").strip()
    
    if choice == '1':
        plot_single_snapshot()
    elif choice == '2':
        check_physics()
    elif choice == '3':
        live_monitor()
    elif choice == '4':
        start_simulation()
        time.sleep(2)
        check_physics()
    elif choice == '5':
        start_simulation()
        print("Waiting 5 seconds for simulation to progress...")
        time.sleep(5)
        check_physics()
        plot_single_snapshot()
        # Uncomment for live monitoring:
        # live_monitor(duration=60)
    else:
        print("Invalid choice")

if __name__ == "__main__":
    main()