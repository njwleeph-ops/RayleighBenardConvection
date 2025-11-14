import React, { useState, useEffect, useRef } from 'react';

const RayleighBenardViewer = () => {
  const [data, setData] = useState(null);
  const [status, setStatus] = useState({ running: false, iteration: 0, max_iterations: 0 });
  const [viewMode, setViewMode] = useState('temperature');
  const [autoRefresh, setAutoRefresh] = useState(false);
  const [loading, setLoading] = useState(false);
  
  const canvasRef = useRef(null);
  const API_URL = 'http://localhost:8080';

  const fetchState = async () => {
    try {
      setLoading(true);
      const response = await fetch(`${API_URL}/api/state`);
      const jsonData = await response.json();
      setData(jsonData);
      setLoading(false);
    } catch (error) {
      console.error('Error fetching state:', error);
      setLoading(false);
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
      await fetch(`${API_URL}/api/stop`, { method: 'POST' });
      fetchStatus();
    } catch (error) {
      console.error('Error stopping simulation:', error);
    }
  };

  const resetSimulation = async () => {
    try {
      await fetch(`${API_URL}/api/reset`, { method: 'POST' });
      fetchStatus();
      fetchState();
    } catch (error) {
      console.error('Error resetting simulation:', error);
    }
  };

  useEffect(() => {
    if (autoRefresh) {
      const interval = setInterval(() => {
        fetchState();
        fetchStatus();
      }, 1000);
      return () => clearInterval(interval);
    }
  }, [autoRefresh]);

  useEffect(() => {
    fetchState();
    fetchStatus();
  }, []);

  useEffect(() => {
    if (!data || !canvasRef.current) return;

    const canvas = canvasRef.current;
    const ctx = canvas.getContext('2d');
    const { Nx, Ny } = data;

    const scale = Math.min(800 / Nx, 600 / Ny);
    canvas.width = Nx * scale;
    canvas.height = Ny * scale;

    let fieldData;
    let colormap;
    
    if (viewMode === 'temperature') {
      if (!data.temperature) return;
      fieldData = data.temperature;
      colormap = 'hot';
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

    // Safe min/max for large arrays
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
        if (colormap === 'hot') {
          if (value < 0.33) {
            r = 255 * (value / 0.33);
            g = 0;
            b = 0;
          } else if (value < 0.66) {
            r = 255;
            g = 255 * ((value - 0.33) / 0.33);
            b = 0;
          } else {
            r = 255;
            g = 255;
            b = 255 * ((value - 0.66) / 0.34);
          }
        } else if (colormap === 'coolwarm') {
          if (value < 0.5) {
            const t = value * 2;
            r = 255 * t;
            g = 255 * t;
            b = 255;
          } else {
            const t = (value - 0.5) * 2;
            r = 255;
            g = 255 * (1 - t);
            b = 255 * (1 - t);
          }
        } else {
          const t = value;
          r = 255 * (0.267 + 0.005 * Math.sin(2 * Math.PI * t));
          g = 255 * (0.005 + 0.498 * t);
          b = 255 * (0.329 + 0.424 * t);
        }

        const pixelIdx = (y * Nx + x) * 4;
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
    
    ctx.imageSmoothingEnabled = false;
    ctx.drawImage(tempCanvas, 0, 0, Nx, Ny, 0, 0, canvas.width, canvas.height);

  }, [data, viewMode]);

  return (
    <div style={{ padding: '20px', fontFamily: 'Arial, sans-serif' }}>
      <h1>Rayleigh-Bénard Convection Viewer</h1>
      
      <div style={{ 
        backgroundColor: '#f0f0f0', 
        padding: '15px', 
        borderRadius: '5px', 
        marginBottom: '20px' 
      }}>
        <div style={{ display: 'flex', justifyContent: 'space-between', alignItems: 'center' }}>
          <div>
            <strong>Status:</strong> {status.running ? '🟢 Running' : '🔴 Stopped'} | 
            <strong> Iteration:</strong> {data?.iteration || 0} / {status.max_iterations} |
            <strong> Ra:</strong> {data?.Ra?.toExponential(2)} |
            <strong> Pr:</strong> {data?.Pr}
          </div>
          {loading && <div>⏳ Loading...</div>}
        </div>
      </div>

      <div style={{ marginBottom: '20px' }}>
        <button 
          onClick={startSimulation}
          disabled={status.running}
          style={{
            padding: '10px 20px',
            marginRight: '10px',
            backgroundColor: status.running ? '#ccc' : '#4CAF50',
            color: 'white',
            border: 'none',
            borderRadius: '5px',
            cursor: status.running ? 'not-allowed' : 'pointer',
            fontSize: '16px'
          }}
        >
          ▶️ Start
        </button>
        
        <button 
          onClick={stopSimulation}
          disabled={!status.running}
          style={{
            padding: '10px 20px',
            marginRight: '10px',
            backgroundColor: !status.running ? '#ccc' : '#f44336',
            color: 'white',
            border: 'none',
            borderRadius: '5px',
            cursor: !status.running ? 'not-allowed' : 'pointer',
            fontSize: '16px'
          }}
        >
          ⏸️ Stop
        </button>
        
        <button 
          onClick={resetSimulation}
          style={{
            padding: '10px 20px',
            marginRight: '10px',
            backgroundColor: '#FF9800',
            color: 'white',
            border: 'none',
            borderRadius: '5px',
            cursor: 'pointer',
            fontSize: '16px'
          }}
        >
          🔄 Reset
        </button>
        
        <button 
          onClick={fetchState}
          disabled={loading}
          style={{
            padding: '10px 20px',
            marginRight: '10px',
            backgroundColor: '#2196F3',
            color: 'white',
            border: 'none',
            borderRadius: '5px',
            cursor: loading ? 'not-allowed' : 'pointer',
            fontSize: '16px'
          }}
        >
          🔃 Refresh
        </button>

        <label style={{ marginLeft: '20px', fontSize: '16px' }}>
          <input 
            type="checkbox" 
            checked={autoRefresh} 
            onChange={(e) => setAutoRefresh(e.target.checked)}
          />
          {' '}Auto-refresh (1s)
        </label>
      </div>

      <div style={{ marginBottom: '20px' }}>
        <strong>View Mode: </strong>
        <button 
          onClick={() => setViewMode('temperature')}
          style={{
            padding: '8px 16px',
            marginRight: '10px',
            backgroundColor: viewMode === 'temperature' ? '#2196F3' : '#e0e0e0',
            color: viewMode === 'temperature' ? 'white' : 'black',
            border: 'none',
            borderRadius: '5px',
            cursor: 'pointer',
            fontSize: '14px'
          }}
        >
          Temperature
        </button>
        <button 
          onClick={() => setViewMode('vorticity')}
          style={{
            padding: '8px 16px',
            marginRight: '10px',
            backgroundColor: viewMode === 'vorticity' ? '#2196F3' : '#e0e0e0',
            color: viewMode === 'vorticity' ? 'white' : 'black',
            border: 'none',
            borderRadius: '5px',
            cursor: 'pointer',
            fontSize: '14px'
          }}
        >
          Vorticity
        </button>
        <button 
          onClick={() => setViewMode('velocity')}
          style={{
            padding: '8px 16px',
            backgroundColor: viewMode === 'velocity' ? '#2196F3' : '#e0e0e0',
            color: viewMode === 'velocity' ? 'white' : 'black',
            border: 'none',
            borderRadius: '5px',
            cursor: 'pointer',
            fontSize: '14px'
          }}
        >
          Velocity Magnitude
        </button>
      </div>

      <div style={{ 
        border: '2px solid #333', 
        display: 'inline-block',
        backgroundColor: 'black'
      }}>
        <canvas ref={canvasRef} />
      </div>

      {data && (
        <div style={{ marginTop: '20px', color: '#666' }}>
          <p>Grid: {data.Nx} × {data.Ny} cells</p>
        </div>
      )}
    </div>
  );
};

export default RayleighBenardViewer;