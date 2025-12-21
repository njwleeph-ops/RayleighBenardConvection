import numpy as np
import matplotlib.pyplot as plt
import matplotlib.animation as animation
from matplotlib.colors import LinearSegmentedColormap
import struct
import glob
import os
from pathlib import Path

SNAPSHOT_DIR = "build/snapshots"
OUTPUT_VIDEO = "rb_simulation.mp4"
FPS = 30
DPI = 150

colors_hot = ['black', 'darkred', 'red', 'orange', 'yellow', 'white']
n_bins = 256
cmap_hot = LinearSegmentedColormap.from_list('hot', colors_hot, N=n_bins)

def read_snapshot(filename):
  """Read binary snapshot file"""
  with open(filename, 'rb') as f:
    nx = struct.unpack('i', f.read(4))[0]
    ny = struct.unpack('i', f.read(4))[0]
    iteration = struct.unpack('i', f.read(4))[0]

    T = np.fromfile(f, dtype=np.float64, count=nx*ny)
    T = T.reshape((nx, ny))
  return T, nx, ny , iteration

def create_video():
  """Create video from snapshots"""
  snapshot_files = sorted(glob.glob(f"{SNAPSHOT_DIR}/snapshot_*.dat"))
  if not snapshot_files:
    print(f"Error: No snapshot files in {SNAPSHOT_DIR}/")
    return
  
  print(f"Found {len(snapshot_files)} snapshots")

  T_first, nx, ny, _ = read_snapshot(snapshot_files[0])

  print(f"Grid size: {nx} x {ny}")
  print(f"Creating video at {FPS} FPS...")

  fig, ax = plt.subplots(figsize=(12, 6), dpi=DPI)
  im = ax.imshow(T_first.T, origin='lower', cmap=cmap_hot,
                 vmin=0.0, vmax=1.0, aspect='auto', interpolation='bilinear')
  ax.set_xlabel('x* (dx = 1)', fontsize=12, fontweight='bold')
  ax.set_ylabel('y* (dy = 1)', fontsize=12, fontweight='bold')
  ax.set_title('Rayleigh-Bénard Convection: Temperature Field',
               fontsize=14, fontweight='bold')
  
  cbar = plt.colorbar(im, ax=ax, label='T*')
  cbar.set_label('T*', fontsize=12, fontweight='bold')

  iter_text = ax.text(0.02, 0.98, '', transform=ax.transAxes,
                      fontsize=12, verticalalignment='top',
                      bbox=dict(boxstyle='round', facecolor='white', alpha=0.8))
  
  plt.tight_layout()

  def update_frame(frame_num):
    """Update function for animation"""
    if frame_num >= len(snapshot_files):
      return im, iter_text
    
    T, _, _,  iteration = read_snapshot(snapshot_files[frame_num])

    im.set_array(T.T)

    iter_text.set_text(f'Iteration: {iteration:,}')

    if frame_num % 10 == 0:
      print(f"Processing frame {frame_num}/{len(snapshot_files)}...")
    
    return im, iter_text
  
  anim = animation.FuncAnimation(fig, update_frame,
                                 frames=len(snapshot_files),
                                 interval=1000/FPS, blit=True)
  
  print(f"Saving video to {OUTPUT_VIDEO}...")
  Writer = animation.writers['ffmpeg']
  writer = Writer(fps=FPS, bitrate=5000, codec='libx264')

  anim.save(OUTPUT_VIDEO, writer=writer)

  plt.close()

  print(f"\nVideo created successfully")
  print(f" Output: {OUTPUT_VIDEO}")
  print(f" Frames: {len(snapshot_files)}")
  print(f" Duration: {len(snapshot_files)/FPS:.1f} seconds")

  size_mb = os.path.getsize(OUTPUT_VIDEO) / (1024 * 1024)
  print(f" Size: {size_mb:.1f} MB")

if __name__ == "__main__":
  print("="*60)
  print("Rayleigh-Bénard SImulation Video Generator")
  print("="*60)
  create_video()
