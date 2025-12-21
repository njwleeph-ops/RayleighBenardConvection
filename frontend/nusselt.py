import numpy as np
import requests
import matplotlib.pyplot as plt
import time

API_URL = "http://localhost:8080"

def compute_nusselt(data):
  Nx, Ny = data['Nx'], data['Ny']
  T = np.array(data['temperature']).reshape(Nx, Ny).T
  alpha = 0.02

  dT_dy = T[:, 1] - T[:, 0]

  q_actual = -alpha * np.mean(dT_dy)

  delta_T = 1.0
  H = Ny
  q_ref = alpha * delta_T / H

  Nu = q_actual / q_ref

  return Nu

def collect_time_averaged_nusselt(num_samples=50, sample_interval=5):
  print(f"Collecting {num_samples} samples (interval={sample_interval}s)...")

  Nu_values = []
  iterations = []

  for i in range(num_samples):
    try:
      r = requests.get(f"{API_URL}/api/state", timeout=60)
      data = r.json()

      Nu = compute_nusselt(data)
      Nu_values.append(Nu)
      iterations.append(data['iteration'])

      print(f" Sample {i + 1}/{num_samples}: Nu = {Nu:.2f}, Iter = {data['iteration']}")

      if i < num_samples - 1:
        time.sleep(sample_interval)
    except Exception as e:
      print(f"Error: {e}")
      continue
  
  return np.array(Nu_values), np.array(iterations)
  

def validation():
  r = requests.get(f"{API_URL}/api/state")
  data = r.json()

  Ra = data['Ra']
  Pr = data['Pr']
  Nx, Ny = data['Nx'], data['Ny']

  print(f"\n{'='*60}")
  print(f"VALIDATION - Rayleigh-Bénard Convection")
  print(f"{'='*60}")
  print(f"Grid: {Nx} × {Ny}")
  print(f"Rayleigh Number: {Ra:.2e}")
  print(f"Prandtl Number: {Pr:.2f}")
  print(f"Reynolds Number (estimated): {np.sqrt(Ra/Pr):.2e}")
  print(f"{'='*60}\n")
  
  Nu_values, iterations = collect_time_averaged_nusselt(num_samples=50, sample_interval=3)

  Nu_mean = np.mean(Nu_values)
  Nu_std = np.std(Nu_values)
  Nu_theory_cheng = 0.075 * (Ra ** 0.332)
  Nu_theory_ahlers = 0.1044 * (Ra ** 0.312)

  

  print(f"\n{'='*60}")
  print(f"NUSSELT NUMBER RESULTS")
  print(f"{'='*60}")
  print(f"Computed (time-averaged): {Nu_mean:.2f} ± {Nu_std:.2f}")
  print(f"\nTheoretical Predictions:")
  print(f"  Cheng (2015):   {Nu_theory_cheng:.2f}")
  print(f"  Ahlers (2012):  {Nu_theory_ahlers:.2f}")
  print(f"\nErrors:")
  print(f"  vs Cheng:   {abs(Nu_mean - Nu_theory_cheng)/Nu_theory_cheng * 100:.1f}%")
  print(f"  vs Ahlers:  {abs(Nu_mean - Nu_theory_ahlers)/Nu_theory_ahlers * 100:.1f}%")
  print(f"{'='*60}\n")

  r = requests.get(f"{API_URL}/api/state")
  data = r.json()
  T = np.array(data['temperature']).reshape(Nx, Ny).T
  vort = np.array(data['vorticity']).reshape(Nx, Ny).T

  T_profile = np.mean(T, axis=0)

  fig = plt.figure(figsize=(15, 10))

  ax1 = plt.subplot(2, 3, 1)
  ax1.plot(iterations, Nu_values, 'b-', linewidth=1.5, alpha=0.7)
  ax1.axhline(Nu_mean, color='r', linestyle='--', linewidth=2, label=f'Mean: {Nu_mean:.2f}')
  ax1.axhline(Nu_theory_2d, color='g', linestyle='--', linewidth=2, label=f'Theory: {Nu_theory_2d:.2f}')
  ax1.fill_between(iterations, Nu_mean - Nu_std, Nu_mean + Nu_std, alpha=0.2, color='r')
  ax1.set_xlabel('Iteration', fontweight='bold')
  ax1.set_ylabel('Nusselt Number', fontweight='bold')
  ax1.set_title('Nusselt Number vs Time')
  ax1.legend()
  ax1.grid(True, alpha=0.3)

  ax2 = plt.subplot(2, 3, 2)
  y = np.linspace(0, 1, Ny)
  ax2.plot(T_profile, y, 'b-', linewidth=2)
  ax2.set_xlabel('Temperature T*', fontweight='bold')
  ax2.set_ylabel('Height y*', fontweight='bold')
  ax2.set_title('Mean Tempearture Profile')
  ax2.grid(True, alpha=0.3)
  ax2.set_xlim([0, 1])
  ax2.set_ylim([0, 1])

  ax3 = plt.subplot(2, 3, 3)
  im1 = ax3.imshow(T, cmap='hot', origin='lower', aspect='auto', vmin=0, vmax=1)
  ax3.set_title('Temperature Field')
  ax3.set_xlabel('x*')
  ax3.set_ylabel('y*')
  plt.colorbar(im1, ax=ax3, label='T*')

  ax4 = plt.subplot(2, 3, 4)
  vmax = np.abs(vort).max()
  im2 = ax4.imshow(vort, cmap='RdBu_r', origin='lower', aspect='auto', vmin=-vmax, vmax=vmax)
  ax4.set_title('Vorticity Field')
  ax4.set_xlabel('x*')
  ax4.set_ylabel('y*')
  plt.colorbar(im2, ax=ax4, label='omega*')

  ax5 = plt.subplot(2, 3, 5)
  ax5.hist(Nu_values, bins=20, alpha=0.7, edgecolor='black')
  ax5.axvline(Nu_mean, color='r', linestyle='--', linewidth=2, label=f'Mean: {Nu_mean:.2f}')
  ax5.axvline(Nu_theory_2d, color='g', linestyle='--', linewidth=2, label=f'Theory: {Nu_theory_2d:.2f}')
  ax5.set_xlabel('Nusselt Number', fontweight='bold')
  ax5.set_ylabel('Frequency', fontweight='bold')
  ax5.set_title('Nusselt Distribution')
  ax5.legend()
  ax5.grid(True, alpha=0.3)

  ax6 = plt.subplot(2, 3, 6)
  ax6.axis('off')
  summary_text = f"""
  SIMULATION SUMMARY
  {'-'*30}

  Grid:     {Nx} x {Ny}
  Ra:       {Ra:.2e}
  Pr:       {Pr:.1f}
  Re:       {np.sqrt(Ra/Pr):.2e}

  VALIDATION
  {'-'*30}

  Nu (computed):        {Nu_mean:.2f} ± {Nu_std:.2f}
  Nu (theory):          {Nu_theory_2d:.2f}

  Error:                {abs(Nu_mean - Nu_theory_2d) / Nu_theory_2d * 100:.1f}%

  Samples:              {len(Nu_values)}
  Iterations:           {iterations[-1]}
  """

  ax6.text(0.1, 0.5, summary_text, fontsize=11, family='monospace',
           verticalalignment='center')
  
  plt.tight_layout()
  plt.savefig('validation_complete.png', dpi=150, bbox_inches='tight')
  print(f"Saved validation_complete.png\n")
  plt.show()
  

if __name__ == "__main__":
  validation()
  
