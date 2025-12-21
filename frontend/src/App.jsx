import React, { useState, useEffect, useRef } from 'react';

const RayleighBenardViewer = () => {
  const [data, setData] = useState(null);
  const [status, setStatus] = useState({ running: false, iteration: 0, max_iterations: 0 });
  const [viewMode, setViewMode] = useState('temperature');
  const [autoRefresh, setAutoRefresh] = useState(false);
  const [initialized, setInitialized] = useState(false);
  
  const canvasRef = useRef(null);
  const colorbarRef = useRef(null);
  const API_URL = 'http://localhost:8080';

  const fetchState = async () => {
    try {
      const response = await fetch(`${API_URL}/api/state`);
      const jsonData = await response.json();
      setData(jsonData);
    } catch (error) {
      console.error('Error fetching state:', error);
    }
  };

  const fetchStatus = async () => {
    try {
      const response = await fetch(`${API_URL}/api/status`);
      const statusData = await response.json();
      setStatus(statusData);
    } catch (error) {
      console.error('Error fetching status:', error);
    }
  };

  const initializeSimulation = async () => {
    try {
      await fetch(`${API_URL}/api/reset`, { method: 'POST' });
      setInitialized(true);
      await fetchState();
      await fetchStatus();
    } catch (error) {
      console.error('Error initializing:', error);
    }
  };

  const startSimulation = async () => {
    try {
      await fetch(`${API_URL}/api/start`, { method: 'POST' });
      fetchStatus();
    } catch (error) {
      console.error('Error starting simulation:', error);
    }
  };

  const stopSimulation = async () => {
    try {
      const response = await fetch(`${API_URL}/api/stop`, { method: 'POST' });
      if (response.ok) {
        setTimeout(() => {
          fetchStatus();
        }, 200);
      }
    } catch (error) {
      console.error('Error stopping simulation:', error);
    }
  };

  const updateParams = async(params) => {
    try {
      const queryParams = new URLSearchParams();
      if (params.ra) queryParams.append('ra', params.ra);
      if (params.nx) queryParams.append('nx', params.nx);
      if (params.ny) queryParams.append('ny', params.ny);

      const response = await fetch(`${API_URL}/api/set_params?${queryParams}`,{ method: 'POST' });

      if (response.ok) {
        await fetchState();
        await fetchStatus();
      } else {
        alert('Error updating parameters');
      }
    } catch (error) {
      console.error('Error updating parameters:', error);
      alert('Error updating parameters');
    }
  };

  useEffect(() => {
    if (autoRefresh) {
      const interval = setInterval(() => {
        fetchState();
        fetchStatus();
      }, 33);
      return () => clearInterval(interval);
    }
  }, [autoRefresh]);

  useEffect(() => {
    fetchStatus();
  }, []);

  // Enhanced temperature colormap matching reference image
  const getTemperatureColor = (value) => {
    // Clamp value between 0 and 1
    const v = Math.max(0, Math.min(1, value));
    
    let r, g, b;
    
    if (v < 0.2) {
      // Dark blue to blue (cold)
      const t = v / 0.2;
      r = Math.floor(70 + t * 30);    // 70 -> 100
      g = Math.floor(20 + t * 80);    // 20 -> 100
      b = Math.floor(130 + t * 125);  // 130 -> 255
    } else if (v < 0.4) {
      // Blue to cyan
      const t = (v - 0.2) / 0.2;
      r = Math.floor(100 + t * 50);   // 100 -> 150
      g = Math.floor(100 + t * 120);  // 100 -> 220
      b = Math.floor(255 - t * 25);   // 255 -> 230
    } else if (v < 0.5) {
      // Cyan to pale yellow (dominant middle color)
      const t = (v - 0.4) / 0.1;
      r = Math.floor(150 + t * 100);  // 150 -> 250
      g = Math.floor(220 + t * 30);   // 220 -> 250
      b = Math.floor(230 - t * 100);  // 230 -> 130
    } else if (v < 0.6) {
      // Pale yellow to yellow
      const t = (v - 0.5) / 0.1;
      r = Math.floor(250 + t * 5);    // 250 -> 255
      g = Math.floor(250 - t * 30);   // 250 -> 220
      b = Math.floor(130 - t * 60);   // 130 -> 70
    } else if (v < 0.75) {
      // Yellow to orange
      const t = (v - 0.6) / 0.15;
      r = 255;
      g = Math.floor(220 - t * 70);   // 220 -> 150
      b = Math.floor(70 - t * 50);    // 70 -> 20
    } else if (v < 0.9) {
      // Orange to red
      const t = (v - 0.75) / 0.15;
      r = 255;
      g = Math.floor(150 - t * 100);  // 150 -> 50
      b = Math.floor(20 - t * 20);    // 20 -> 0
    } else {
      // Red to dark red (very hot)
      const t = (v - 0.9) / 0.1;
      r = Math.floor(255 - t * 55);   // 255 -> 200
      g = Math.floor(50 - t * 30);    // 50 -> 20
      b = 0;
    }
    
    return [r, g, b];
  };

  const diagnostics = React.useMemo(() => {
    if (!data) return null;

    const ux = data.velocityX;
    const uy = data.velocityY;
    const T = data.temperature;
    const vort = data.vorticity;
    const Nx = data.Nx;
    const Ny = data.Ny;

    let maxVelocity = 0;
    let sumVelocity = 0;
    for (let i = 0; i < ux.length; i++) {
      const velMag = Math.sqrt(ux[i] * ux[i] + uy[i] * uy[i]);
      if (velMag > maxVelocity) maxVelocity = velMag;
      sumVelocity += velMag;
    }
    const meanVelocity = sumVelocity / ux.length;

    let maxVorticity = 0;
    for (let i = 0; i < vort.length; i++) {
      const absVort = Math.abs(vort[i]);
      if (absVort > maxVorticity) maxVorticity = absVort;
    }

    let sumTemp = 0;
    for (let i = 0; i < T.length; i++) {
      sumTemp += T[i];
    }
    const meanTemperature = sumTemp / T.length;

    const Nu = data.Nu || 0;
    const Re = data.Re || 0;

    let maxDiv = 0;
    for (let x = 1; x < Nx - 1; x++) {
      for (let y = 1; y < Ny - 1; y++) {
        const idx = x * Ny + y;
        const dudx = (ux[(x + 1) * Ny + y] - ux[(x - 1) * Ny + y]) / 2.0;
        const dvdy = (uy[x * Ny + (y + 1)] - uy[x * Ny + (y - 1)]) / 2.0;
        const div = Math.abs(dudx + dvdy);
        if (div > maxDiv) maxDiv = div;
      }
    }

    const cfl = maxVelocity;

    return {
      maxVelocity: maxVelocity.toFixed(6),
      meanVelocity: meanVelocity.toFixed(6),
      maxVorticity: maxVorticity.toFixed(6),
      meanTemperature: meanTemperature.toFixed(6),
      cfl: cfl.toFixed(4),
      divergence: maxDiv.toExponential(2),
      nusselt: Nu.toFixed(2),
      reynolds: Re.toExponential(2)
    };
  }, [data]);

  const drawColorbar = (colormap, min, max, label) => {
    const canvas = colorbarRef.current;
    if (!canvas) return;
    
    const ctx = canvas.getContext('2d');
    canvas.width = 120;
    canvas.height = 300;
    
    // Draw gradient bar
    if (colormap === 'temperature') {
      // Draw using the same temperature colormap
      for (let i = 0; i < 260; i++) {
        const value = 1.0 - (i / 260);
        const [r, g, b] = getTemperatureColor(value);
        ctx.fillStyle = `rgb(${r}, ${g}, ${b})`;
        ctx.fillRect(40, 20 + i, 30, 1);
      }
    } else if (colormap === 'coolwarm') {
      const gradient = ctx.createLinearGradient(0, 20, 0, 280);
      gradient.addColorStop(0, 'rgb(255, 0, 0)');
      gradient.addColorStop(0.5, 'rgb(255, 255, 255)');
      gradient.addColorStop(1, 'rgb(0, 0, 255)');
      ctx.fillStyle = gradient;
      ctx.fillRect(40, 20, 30, 260);
    } else {
      const gradient = ctx.createLinearGradient(0, 20, 0, 280);
      gradient.addColorStop(0, 'rgb(253, 231, 37)');
      gradient.addColorStop(0.5, 'rgb(68, 1, 84)');
      gradient.addColorStop(1, 'rgb(68, 1, 84)');
      ctx.fillStyle = gradient;
      ctx.fillRect(40, 20, 30, 260);
    }

    // Border
    ctx.strokeStyle = '#333';
    ctx.lineWidth = 1;
    ctx.strokeRect(40, 20, 30, 260);

    // Labels
    ctx.fillStyle = '#000';
    ctx.font = '12px Arial';
    ctx.textAlign = 'left';

    // Max value at top
    ctx.fillText(max.toFixed(4), 75, 25);
    ctx.beginPath();
    ctx.moveTo(70, 20);
    ctx.lineTo(75, 20);
    ctx.stroke();

    // Min value at bottom
    ctx.fillText(min.toFixed(4), 75, 280);
    ctx.beginPath();
    ctx.moveTo(70, 280);
    ctx.lineTo(75, 280);
    ctx.stroke();

    // Axis label
    ctx.save();
    ctx.translate(15, 150);
    ctx.rotate(-Math.PI/2);
    ctx.textAlign = 'center';
    ctx.font = 'bold 13px Arial';
    ctx.fillText(label, 0, 0);
    ctx.restore();
  };

  useEffect(() => {
    if (!data || !canvasRef.current) return;

    const canvas = canvasRef.current;
    const ctx = canvas.getContext('2d');
    const { Nx, Ny } = data;

    canvas.width = 1200;
    canvas.height = 600;

    let fieldData;
    let colormap;
    
    if (viewMode === 'temperature') {
      if (!data.temperature) return;
      fieldData = data.temperature;
      colormap = 'temperature';
    } else if (viewMode === 'vorticity') {
      if (!data.vorticity) return;
      fieldData = data.vorticity;
      colormap = 'coolwarm';
    } else if (viewMode === 'velocity') {
      if (!data.velocityX || !data.velocityY) return;
      fieldData = data.velocityX.map((ux, i) => 
        Math.sqrt(ux * ux + data.velocityY[i] * data.velocityY[i])
      );
      colormap = 'viridis';
    }

    if (!fieldData || fieldData.length === 0) return;

    let min = fieldData[0];
    let max = fieldData[0];
    for (let i = 1; i < fieldData.length; i++) {
      if (fieldData[i] < min) min = fieldData[i];
      if (fieldData[i] > max) max = fieldData[i];
    }
    
    const range = max - min || 1;

    const imageData = ctx.createImageData(Nx, Ny);
    
    for (let x = 0; x < Nx; x++) {
      for (let y = 0; y < Ny; y++) {
        const idx = x * Ny + y;
        const value = (fieldData[idx] - min) / range;
        
        let r, g, b;
        
        if (colormap === 'temperature') {
          [r, g, b] = getTemperatureColor(value);
        } else if (colormap === 'coolwarm') {
          if (value < 0.5) {
            const t = value * 2;
            r = 255;
            g = Math.floor(255 * t);
            b = Math.floor(255 * t);
          } else {
            const t = (value - 0.5) * 2;
            r = Math.floor(255 * (1 - t));
            g = Math.floor(255 * (1 - t));
            b = 255;
          }
        } else {
          // Viridis
          const t = value;
          r = 255 * (0.267 + 0.005 * Math.sin(2 * Math.PI * t));
          g = 255 * (0.005 + 0.498 * t);
          b = 255 * (0.329 + 0.424 * t);
        }

        const pixelIdx = ((Ny - 1 - y) * Nx + x) * 4;
        imageData.data[pixelIdx] = Math.floor(r);
        imageData.data[pixelIdx + 1] = Math.floor(g);
        imageData.data[pixelIdx + 2] = Math.floor(b);
        imageData.data[pixelIdx + 3] = 255;
      }
    }

    const tempCanvas = document.createElement('canvas');
    tempCanvas.width = Nx;
    tempCanvas.height = Ny;
    const tempCtx = tempCanvas.getContext('2d');
    tempCtx.putImageData(imageData, 0, 0);
    
    ctx.imageSmoothingEnabled = true;
    ctx.imageSmoothingQuality = 'high';
    ctx.drawImage(tempCanvas, 0, 0, Nx, Ny, 0, 0, canvas.width, canvas.height);

    // Set label
    let colorbarLabel = '';
    if (viewMode === 'temperature') {
      colorbarLabel = 'T*';
    } else if (viewMode === 'vorticity') {
      colorbarLabel = 'ω* (s⁻¹)';
    } else {
      colorbarLabel = '|u*|';
    }
    
    drawColorbar(colormap, min, max, colorbarLabel);

  }, [data, viewMode]);

  const styles = {
    container: {
      display: 'flex',
      height: '100vh',
      fontFamily: 'Arial, sans-serif',
      backgroundColor: '#f5f5f5'
    },
    mainContent: {
      flex: 1,
      padding: '30px',
      overflowY: 'auto'
    },
    sidebar: {
      width: '300px',
      backgroundColor: '#ffffff',
      borderLeft: '1px solid #ddd',
      padding: '20px',
      boxShadow: '-2px 0 5px rgba(0,0,0,0.1)'
    },
    header: {
      marginBottom: '20px',
      paddingBottom: '15px',
      borderBottom: '2px solid #333'
    },
    title: {
      fontSize: '24px',
      fontWeight: 'bold',
      margin: '0 0 10px 0',
      color: '#333'
    },
    statusBar: {
      backgroundColor: '#ffffff',
      padding: '15px',
      borderRadius: '5px',
      marginBottom: '20px',
      boxShadow: '0 2px 4px rgba(0,0,0,0.1)'
    },
    controlPanel: {
      backgroundColor: '#ffffff',
      padding: '20px',
      borderRadius: '5px',
      marginBottom: '20px',
      boxShadow: '0 2px 4px rgba(0,0,0,0.1)'
    },
    button: {
      padding: '10px 20px',
      marginRight: '10px',
      marginBottom: '10px',
      border: 'none',
      borderRadius: '4px',
      cursor: 'pointer',
      fontSize: '14px',
      fontWeight: '500',
      transition: 'background-color 0.2s'
    },
    buttonPrimary: {
      backgroundColor: '#4CAF50',
      color: 'white'
    },
    buttonDanger: {
      backgroundColor: '#f44336',
      color: 'white'
    },
    buttonSecondary: {
      backgroundColor: '#2196F3',
      color: 'white'
    },
    buttonDisabled: {
      backgroundColor: '#ccc',
      cursor: 'not-allowed'
    },
    visualizationContainer: {
      backgroundColor: '#ffffff',
      padding: '20px',
      borderRadius: '5px',
      boxShadow: '0 2px 4px rgba(0,0,0,0.1)'
    },
    canvasContainer: {
      display: 'flex',
      alignItems: 'center',
      justifyContent: 'center',
      gap: '20px'
    },
    canvasWrapper: {
      border: '2px solid #333',
      backgroundColor: '#000'
    },
    colorbarContainer: {
      display: 'flex',
      flexDirection: 'column',
      alignItems: 'center'
    },
    sidebarSection: {
      marginBottom: '25px',
      paddingBottom: '20px',
      borderBottom: '1px solid #eee'
    },
    sectionTitle: {
      fontSize: '16px',
      fontWeight: 'bold',
      marginBottom: '12px',
      color: '#555'
    },
    valueRow: {
      display: 'flex',
      justifyContent: 'space-between',
      padding: '8px 0',
      fontSize: '14px'
    },
    valueLabel: {
      color: '#666',
      fontWeight: '500'
    },
    valueData: {
      color: '#333',
      fontFamily: 'monospace'
    }
  };

  return (
    <div style={styles.container}>
      <div style={styles.mainContent}>
        <div style={styles.header}>
          <h1 style={styles.title}>Rayleigh-Bénard Convection Simulation</h1>
        </div>

        <div style={styles.statusBar}>
          <div style={{ display: 'flex', justifyContent: 'space-between' }}>
            <div>
              <strong>Status:</strong> {status.running ? 'Running' : 'Stopped'}
            </div>
            <div>
              <strong>Iteration:</strong> {data?.iteration || 0} / {status.max_iterations}
            </div>
            <div>
              <strong>Ra:</strong> {data?.Ra?.toExponential(1)} | <strong>Pr:</strong> {data?.Pr}
            </div>
          </div>
        </div>

        <div style={styles.controlPanel}>
          <h3 style={{ marginTop: 0, marginBottom: '15px' }}>Controls</h3>

          <div style={{ marginBottom: '15px' }}>
            <label style={{ display: 'block', marginBottom: '5px', fontWeight: 'bold' }}>
              Grid Size:
            </label>
            <select
              onChange={(e) => {
                const [nx, ny] = e.target.value.split(',').map(Number);
                updateParams({ nx, ny });
              }}
              style={{ padding: '8px', fontSize: '14px', borderRadius: '4px', border: '1px solid #ccc' }}
            >
              <option value="128,64">128 x 64</option>
              <option value="256,128">256 x 128</option>
              <option value="384,192">384 x 192</option>
              <option value="512,256" selected>512 x 256</option>
            </select>
          </div>

          <div style={{ marginBottom: '15px' }}>
            <label style={{ display: 'block', marginBottom: '5px', fontWeight: 'bold' }}>
              Rayleigh Number:
            </label>
            <select
              onChange={(e) => updateParams({ ra: Number(e.target.value) })}
              style={{ padding: '8px', fontSize: '14px', borderRadius: '4px', border: '1px solid #ccc' }}
            >
              <option value="1e6">10^6</option>
              <option value="1e7">10^7</option>
              <option value="1e8">10^8</option>
              <option value="1e9" selected>10^9</option>
              <option value="1e10">10^10</option>
              <option value="1e12">10^12</option>
            </select>
          </div>
          
          <button
            onClick={() => {
              setInitialized(false);
              fetchStatus();
            }}
            style={{
              ...styles.button,
              backgroundColor: '#9C27B0',
              color: 'white'
            }}
          >
            Apply Parameters
          </button>

          <button 
            onClick={initializeSimulation}
            style={{
              ...styles.button,
              ...styles.buttonSecondary
            }}
          >
            Initialize
          </button>

          <label style={{ marginLeft: '20px', marginRight: '20px' }}>
            <input 
              type="checkbox" 
              checked={autoRefresh} 
              onChange={(e) => setAutoRefresh(e.target.checked)}
            />
            {' '}Auto-refresh
          </label>

          <div style={{ marginTop: '15px' }}>
            <button 
              onClick={startSimulation}
              disabled={!initialized || status.running}
              style={{
                ...styles.button,
                ...(initialized && !status.running ? styles.buttonPrimary : styles.buttonDisabled)
              }}
            >
              Start
            </button>
            
            <button 
              onClick={stopSimulation}
              disabled={!status.running}
              style={{
                ...styles.button,
                ...(status.running ? styles.buttonDanger : styles.buttonDisabled)
              }}
            >
              Stop
            </button>

            <button
              onClick={async () => {
                await fetch(`${API_URL}/api/reset`, { method: 'POST' });
                setInitialized(false);
                fetchStatus();
              }}
              style={{
                ...styles.button,
                backgroundColor: '#FF9800',
                color: 'white'
              }}
            >
              Reset
            </button>
          </div>
        </div>

        <div style={styles.controlPanel}>
          <h3 style={{ marginTop: 0, marginBottom: '15px' }}>View Mode</h3>
          <button 
            onClick={() => setViewMode('temperature')}
            style={{
              ...styles.button,
              backgroundColor: viewMode === 'temperature' ? '#2196F3' : '#e0e0e0',
              color: viewMode === 'temperature' ? 'white' : 'black'
            }}
          >
            Temperature
          </button>
          <button 
            onClick={() => setViewMode('vorticity')}
            style={{
              ...styles.button,
              backgroundColor: viewMode === 'vorticity' ? '#2196F3' : '#e0e0e0',
              color: viewMode === 'vorticity' ? 'white' : 'black'
            }}
          >
            Vorticity
          </button>
          <button 
            onClick={() => setViewMode('velocity')}
            style={{
              ...styles.button,
              backgroundColor: viewMode === 'velocity' ? '#2196F3' : '#e0e0e0',
              color: viewMode === 'velocity' ? 'white' : 'black'
            }}
          >
            Velocity Magnitude
          </button>
        </div>

        <div style={styles.visualizationContainer}>
          <h3 style={{ marginTop: 0, marginBottom: '15px', textTransform: 'capitalize' }}>
            {viewMode} Field
          </h3>
          <div style={styles.canvasContainer}>
            <div style={{ display: 'flex', alignItems: 'center' }}>
              <div style={{
                writingMode: 'vertical-rl',
                transform: 'rotate(180deg)',
                marginRight: '15px',
                fontWeight: 'bold',
                fontSize: '14px'
              }}>
                y* (dy = 1)
              </div>

              <div>
                <div style={styles.canvasWrapper}>
                  <canvas ref={canvasRef} />
                </div>
                <div style={{ textAlign: 'center', marginTop: '10px', fontWeight: 'bold', fontSize: '14px' }}>
                  x* (dx = 1)
                </div>
              </div>
            </div>
            <div style={styles.colorbarContainer}>
              <canvas ref={colorbarRef} style={{ border: '1px solid #333' }} />
              <div style={{ marginTop: '10px', fontSize: '12px', textAlign: 'center' }}>
                <strong>Scale</strong>
              </div>
            </div>
          </div>
        </div>
      </div>

      <div style={styles.sidebar}>
        <h2 style={{ marginTop: 0, marginBottom: '20px', fontSize: '18px' }}>Diagnostics</h2>
        
        <div style={styles.sidebarSection}>
          <div style={styles.sectionTitle}>Flow Properties</div>
          <div style={styles.valueRow}>
            <span style={styles.valueLabel}>Max Velocity:</span>
            <span style={styles.valueData}>{diagnostics?.maxVelocity || '—'}</span>
          </div>
          <div style={styles.valueRow}>
            <span style={styles.valueLabel}>Mean Velocity:</span>
            <span style={styles.valueData}>{diagnostics?.meanVelocity || '—'}</span>
          </div>
          <div style={styles.valueRow}>
            <span style={styles.valueLabel}>Max Vorticity:</span>
            <span style={styles.valueData}>{diagnostics?.maxVorticity || '—'}</span>
          </div>
        </div>

        <div style={styles.sidebarSection}>
          <div style={styles.sectionTitle}>Thermal Properties</div>
          <div style={styles.valueRow}>
            <span style={styles.valueLabel}>Mean Temperature:</span>
            <span style={styles.valueData}>{diagnostics?.meanTemperature || '—'}</span>
          </div>
          <div style={styles.valueRow}>
            <span style={styles.valueLabel}>Nusselt Number:</span>
            <span style={styles.valueData}>{diagnostics?.nusselt || '—'}</span>
          </div>
          <div style={styles.valueRow}>
            <span style={styles.valueLabel}>Reynolds Number:</span>
            <span style={styles.valueData}>{diagnostics?.reynolds || '—'}</span>
          </div>
        </div>

        <div style={styles.sidebarSection}>
          <div style={styles.sectionTitle}>Numerical Stability</div>
          <div style={styles.valueRow}>
            <span style={styles.valueLabel}>CFL Number:</span>
            <span style={styles.valueData}>{diagnostics?.cfl || '—'}</span>
          </div>
          <div style={styles.valueRow}>
            <span style={styles.valueLabel}>Divergence:</span>
            <span style={styles.valueData}>{diagnostics?.divergence || '—'}</span>
          </div>
        </div>

        <div style={styles.sidebarSection}>
          <div style={styles.sectionTitle}>Grid Information</div>
          <div style={styles.valueRow}>
            <span style={styles.valueLabel}>Grid Size:</span>
            <span style={styles.valueData}>{data ? `${data.Nx} × ${data.Ny}` : '—'}</span>
          </div>
          <div style={styles.valueRow}>
            <span style={styles.valueLabel}>Total Cells:</span>
            <span style={styles.valueData}>{data ? (data.Nx * data.Ny).toLocaleString() : '—'}</span>
          </div>
        </div>
      </div>
    </div>
  );
};

export default RayleighBenardViewer;