import requests
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation

API_URL = "http://localhost:8080"

print("Starting simulation...")
requests.post(f"{API_URL}/api/start")

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))

im1 = ax1.imshow(np.zeros((10, 10)), cmap='hot', origin='lower')
im2 = ax2.imshow(np.zeros((10, 10)), cmap='RdBu_r', origin='lower')
cbar1 = plt.colorbar(im1, ax=ax1)
cbar2 = plt.colorbar(im2, ax=ax2)

def update(freame):
  try:
    r = requests.get(f"{API_URL}/api/state", timeout=5)
    data = r.json()

    Nx, Ny = data['Nx'], data['Ny']
    T = np.array(data['temperature']).reshape(Nx, Ny).T
    vort = np.array(data['vorticity']).reshape(Nx, Ny).T
    mean_T = T.mean()
    ux = np.array(data['velocityX']) 
    uy = np.array(data['velocityY'])

    im1.set_data(T)
    im1.set_clim(T.min(), T.max())
    ax1.set_title(f"Temperature - Iter {data['iteration']} | Mean Temperature {mean_T:.4f}")

    vmax = np.abs(vort).max() or 1
    if vmax < 0.01:
      vmax = 0.01
    velocity_mag = np.sqrt(ux * ux + uy * uy)
    max_velocity = np.abs(velocity_mag).max()
    im2.set_data(vort)
    im2.set_clim(-vmax, vmax)
    ax2.set_title(f"Vorticity - Max Vorticity {vmax:.4f} | Max velocity {max_velocity:.4f}")

    fig.suptitle(f"Ra={data['Ra']:.1e}, Pr={data['Pr']:.1f}")
  except:
    pass

ani = FuncAnimation(fig, update, interval=500, cache_frame_data=False)
plt.tight_layout()
plt.show()