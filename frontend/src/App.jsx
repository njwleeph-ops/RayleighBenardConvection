import React, { useState, useEffect, useRef, useMemo } from 'react';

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
                setTimeout(() => fetchStatus(), 200);
            }
        } catch (error) {
            console.error('Error stopping simulation:', error);
        }
    };

    const resetSimulation = async () => {
        await fetch(`${API_URL}/api/reset`, { method: 'POST' });
        setInitialized(false);
        fetchStatus();
    };

    const updateParams = async (params) => {
        try {
            const queryParams = new URLSearchParams();
            if (params.ra) queryParams.append('ra', params.ra);
            if (params.nx) queryParams.append('nx', params.nx);
            if (params.ny) queryParams.append('ny', params.ny);

            const response = await fetch(`${API_URL}/api/set_params?${queryParams}`, { method: 'POST' });

            if (response.ok) {
                await fetchState();
                await fetchStatus();
            }
        } catch (error) {
            console.error('Error updating parameters:', error);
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

    // Temperature colormap (hot plumes style)
    const getTemperatureColor = (value) => {
        const v = Math.max(0, Math.min(1, value));
        let r, g, b;

        if (v < 0.2) {
            const t = v / 0.2;
            r = Math.floor(70 + t * 30);
            g = Math.floor(20 + t * 80);
            b = Math.floor(130 + t * 125);
        } else if (v < 0.4) {
            const t = (v - 0.2) / 0.2;
            r = Math.floor(100 + t * 50);
            g = Math.floor(100 + t * 120);
            b = Math.floor(255 - t * 25);
        } else if (v < 0.5) {
            const t = (v - 0.4) / 0.1;
            r = Math.floor(150 + t * 100);
            g = Math.floor(220 + t * 30);
            b = Math.floor(230 - t * 100);
        } else if (v < 0.6) {
            const t = (v - 0.5) / 0.1;
            r = Math.floor(250 + t * 5);
            g = Math.floor(250 - t * 30);
            b = Math.floor(130 - t * 60);
        } else if (v < 0.75) {
            const t = (v - 0.6) / 0.15;
            r = 255;
            g = Math.floor(220 - t * 70);
            b = Math.floor(70 - t * 50);
        } else if (v < 0.9) {
            const t = (v - 0.75) / 0.15;
            r = 255;
            g = Math.floor(150 - t * 100);
            b = Math.floor(20 - t * 20);
        } else {
            const t = (v - 0.9) / 0.1;
            r = Math.floor(255 - t * 55);
            g = Math.floor(50 - t * 30);
            b = 0;
        }

        return [r, g, b];
    };

    const diagnostics = useMemo(() => {
        if (!data) return null;

        const { velocityX: ux, velocityY: uy, temperature: T, vorticity: vort, Nx, Ny } = data;

        let maxVelocity = 0, sumVelocity = 0;
        for (let i = 0; i < ux.length; i++) {
            const velMag = Math.sqrt(ux[i] * ux[i] + uy[i] * uy[i]);
            maxVelocity = Math.max(maxVelocity, velMag);
            sumVelocity += velMag;
        }

        let maxVorticity = 0;
        for (let i = 0; i < vort.length; i++) {
            maxVorticity = Math.max(maxVorticity, Math.abs(vort[i]));
        }

        let sumTemp = 0;
        for (let i = 0; i < T.length; i++) sumTemp += T[i];

        let maxDiv = 0;
        for (let x = 1; x < Nx - 1; x++) {
            for (let y = 1; y < Ny - 1; y++) {
                const dudx = (ux[(x + 1) * Ny + y] - ux[(x - 1) * Ny + y]) / 2.0;
                const dvdy = (uy[x * Ny + (y + 1)] - uy[x * Ny + (y - 1)]) / 2.0;
                maxDiv = Math.max(maxDiv, Math.abs(dudx + dvdy));
            }
        }

        return {
            maxVelocity: maxVelocity.toFixed(6),
            meanVelocity: (sumVelocity / ux.length).toFixed(6),
            maxVorticity: maxVorticity.toFixed(6),
            meanTemperature: (sumTemp / T.length).toFixed(6),
            cfl: maxVelocity.toFixed(4),
            divergence: maxDiv.toExponential(2),
            nusselt: (data.Nu || 0).toFixed(2),
            reynolds: (data.Re || 0).toExponential(2)
        };
    }, [data]);

    const drawColorbar = (colormap, min, max, label) => {
        const canvas = colorbarRef.current;
        if (!canvas) return;

        const ctx = canvas.getContext('2d');
        canvas.width = 100;
        canvas.height = 280;

        ctx.fillStyle = '#12121a';
        ctx.fillRect(0, 0, canvas.width, canvas.height);

        // Draw gradient bar
        for (let i = 0; i < 240; i++) {
            const value = 1.0 - (i / 240);
            let r, g, b;

            if (colormap === 'temperature') {
                [r, g, b] = getTemperatureColor(value);
            } else if (colormap === 'coolwarm') {
                if (value > 0.5) {
                    const t = (value - 0.5) * 2;
                    r = Math.floor(255 * t);
                    g = Math.floor(100 * (1 - t));
                    b = Math.floor(100 * (1 - t));
                } else {
                    const t = value * 2;
                    r = Math.floor(100 * (1 - t));
                    g = Math.floor(100 * (1 - t));
                    b = Math.floor(255 * (1 - t));
                }
            } else {
                const t = value;
                r = Math.floor(68 + 185 * t);
                g = Math.floor(1 + 230 * t);
                b = Math.floor(84 - 47 * t);
            }

            ctx.fillStyle = `rgb(${r}, ${g}, ${b})`;
            ctx.fillRect(30, 20 + i, 24, 1);
        }

        ctx.strokeStyle = '#3a3a4a';
        ctx.lineWidth = 1;
        ctx.strokeRect(30, 20, 24, 240);

        ctx.fillStyle = '#8888a0';
        ctx.font = '11px JetBrains Mono, monospace';
        ctx.textAlign = 'left';
        ctx.fillText(max.toFixed(3), 58, 26);
        ctx.fillText(min.toFixed(3), 58, 262);

        ctx.save();
        ctx.translate(14, 140);
        ctx.rotate(-Math.PI / 2);
        ctx.textAlign = 'center';
        ctx.font = 'bold 12px Space Grotesk, sans-serif';
        ctx.fillStyle = '#e8e8f0';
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

        let fieldData, colormap;

        if (viewMode === 'temperature') {
            fieldData = data.temperature;
            colormap = 'temperature';
        } else if (viewMode === 'vorticity') {
            fieldData = data.vorticity;
            colormap = 'coolwarm';
        } else {
            fieldData = data.velocityX.map((ux, i) =>
                Math.sqrt(ux * ux + data.velocityY[i] * data.velocityY[i])
            );
            colormap = 'viridis';
        }

        if (!fieldData?.length) return;

        let min = fieldData[0], max = fieldData[0];
        for (let i = 1; i < fieldData.length; i++) {
            min = Math.min(min, fieldData[i]);
            max = Math.max(max, fieldData[i]);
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
                    if (value > 0.5) {
                        const t = (value - 0.5) * 2;
                        r = 255; g = Math.floor(255 * (1 - t)); b = Math.floor(255 * (1 - t));
                    } else {
                        const t = value * 2;
                        r = Math.floor(255 * t); g = Math.floor(255 * t); b = 255;
                    }
                } else {
                    r = Math.floor(68 + 185 * value);
                    g = Math.floor(1 + 230 * value);
                    b = Math.floor(84 - 47 * value);
                }

                const pixelIdx = ((Ny - 1 - y) * Nx + x) * 4;
                imageData.data[pixelIdx] = r;
                imageData.data[pixelIdx + 1] = g;
                imageData.data[pixelIdx + 2] = b;
                imageData.data[pixelIdx + 3] = 255;
            }
        }

        const tempCanvas = document.createElement('canvas');
        tempCanvas.width = Nx;
        tempCanvas.height = Ny;
        tempCanvas.getContext('2d').putImageData(imageData, 0, 0);

        ctx.imageSmoothingEnabled = true;
        ctx.imageSmoothingQuality = 'high';
        ctx.drawImage(tempCanvas, 0, 0, Nx, Ny, 0, 0, canvas.width, canvas.height);

        const labels = { temperature: 'T*', vorticity: 'ω* (s⁻¹)', velocity: '|u*|' };
        drawColorbar(colormap, min, max, labels[viewMode]);
    }, [data, viewMode]);

    return (
        <div style={styles.container}>
            <div style={styles.mainContent}>
                {/* Header */}
                <div style={styles.header}>
                    <h1 style={styles.title}>Rayleigh-Bénard Convection</h1>
                    <p style={styles.subtitle}>Lattice Boltzmann Method with Smagorinsky LES</p>
                </div>

                {/* Status Bar */}
                <div style={styles.statusBar}>
                    <div style={styles.statusItem}>
                        <span style={styles.statusLabel}>Status</span>
                        <span style={{ ...styles.statusValue, color: status.running ? '#00ff88' : '#ff4466' }}>
                            {status.running ? '● Running' : '○ Stopped'}
                        </span>
                    </div>
                    <div style={styles.statusItem}>
                        <span style={styles.statusLabel}>Iteration</span>
                        <span style={styles.statusValue}>{data?.iteration || 0} / {status.max_iterations}</span>
                    </div>
                    <div style={styles.statusItem}>
                        <span style={styles.statusLabel}>Ra</span>
                        <span style={styles.statusValue}>{data?.Ra?.toExponential(1)}</span>
                    </div>
                    <div style={styles.statusItem}>
                        <span style={styles.statusLabel}>Pr</span>
                        <span style={styles.statusValue}>{data?.Pr}</span>
                    </div>
                </div>

                {/* Controls */}
                <div style={styles.controlPanel}>
                    <div style={styles.controlsGrid}>
                        <div style={styles.controlGroup}>
                            <label style={styles.label}>Grid Size</label>
                            <select
                                onChange={(e) => {
                                    const [nx, ny] = e.target.value.split(',').map(Number);
                                    updateParams({ nx, ny });
                                }}
                                style={styles.select}
                                defaultValue="512,256"
                            >
                                <option value="128,64">128 × 64</option>
                                <option value="256,128">256 × 128</option>
                                <option value="384,192">384 × 192</option>
                                <option value="512,256">512 × 256</option>
                            </select>
                        </div>

                        <div style={styles.controlGroup}>
                            <label style={styles.label}>Rayleigh Number</label>
                            <select
                                onChange={(e) => updateParams({ ra: Number(e.target.value) })}
                                style={styles.select}
                                defaultValue="1e9"
                            >
                                <option value="1e6">10⁶</option>
                                <option value="1e7">10⁷</option>
                                <option value="1e8">10⁸</option>
                                <option value="1e9">10⁹</option>
                            </select>
                        </div>

                        <div style={styles.controlGroup}>
                            <label style={styles.checkboxLabel}>
                                <input
                                    type="checkbox"
                                    checked={autoRefresh}
                                    onChange={(e) => setAutoRefresh(e.target.checked)}
                                    style={styles.checkbox}
                                />
                                Auto-refresh (~30 fps)
                            </label>
                        </div>
                    </div>

                    <div style={styles.buttonRow}>
                        <button onClick={initializeSimulation} style={styles.buttonSecondary}>
                            Initialize
                        </button>
                        <button
                            onClick={startSimulation}
                            disabled={!initialized || status.running}
                            style={initialized && !status.running ? styles.buttonPrimary : styles.buttonDisabled}
                        >
                            Start
                        </button>
                        <button
                            onClick={stopSimulation}
                            disabled={!status.running}
                            style={status.running ? styles.buttonDanger : styles.buttonDisabled}
                        >
                            Stop
                        </button>
                        <button onClick={resetSimulation} style={styles.buttonWarning}>
                            Reset
                        </button>
                    </div>
                </div>

                {/* View Mode */}
                <div style={styles.viewModePanel}>
                    {['temperature', 'vorticity', 'velocity'].map(mode => (
                        <button
                            key={mode}
                            onClick={() => setViewMode(mode)}
                            style={viewMode === mode ? styles.viewButtonActive : styles.viewButton}
                        >
                            {mode.charAt(0).toUpperCase() + mode.slice(1)}
                        </button>
                    ))}
                </div>

                {/* Visualization */}
                <div style={styles.visualizationContainer}>
                    <div style={styles.canvasArea}>
                        <div style={styles.yAxisLabel}>y* (dy = 1)</div>
                        <div>
                            <div style={styles.canvasWrapper}>
                                <canvas ref={canvasRef} />
                            </div>
                            <div style={styles.xAxisLabel}>x* (dx = 1)</div>
                        </div>
                        <canvas ref={colorbarRef} style={styles.colorbar} />
                    </div>
                </div>
            </div>

            {/* Sidebar */}
            <div style={styles.sidebar}>
                <h2 style={styles.sidebarTitle}>Diagnostics</h2>

                <div style={styles.section}>
                    <div style={styles.sectionTitle}>Flow Properties</div>
                    <DiagnosticRow label="Max Velocity" value={diagnostics?.maxVelocity} />
                    <DiagnosticRow label="Mean Velocity" value={diagnostics?.meanVelocity} />
                    <DiagnosticRow label="Max Vorticity" value={diagnostics?.maxVorticity} />
                </div>

                <div style={styles.section}>
                    <div style={styles.sectionTitle}>Thermal Properties</div>
                    <DiagnosticRow label="Mean Temp" value={diagnostics?.meanTemperature} />
                    <DiagnosticRow label="Nusselt (Nu)" value={diagnostics?.nusselt} highlight />
                    <DiagnosticRow label="Reynolds (Re)" value={diagnostics?.reynolds} highlight />
                </div>

                <div style={styles.section}>
                    <div style={styles.sectionTitle}>Numerical Stability</div>
                    <DiagnosticRow label="CFL Number" value={diagnostics?.cfl} />
                    <DiagnosticRow label="Divergence" value={diagnostics?.divergence} />
                </div>

                <div style={styles.section}>
                    <div style={styles.sectionTitle}>Grid Info</div>
                    <DiagnosticRow label="Size" value={data ? `${data.Nx} × ${data.Ny}` : '—'} />
                    <DiagnosticRow label="Total Cells" value={data ? (data.Nx * data.Ny).toLocaleString() : '—'} />
                </div>
            </div>
        </div>
    );
};

const DiagnosticRow = ({ label, value, highlight }) => (
    <div style={styles.diagRow}>
        <span style={styles.diagLabel}>{label}</span>
        <span style={{ ...styles.diagValue, color: highlight ? '#00d4ff' : '#e8e8f0' }}>
            {value || '—'}
        </span>
    </div>
);

const styles = {
    container: {
        display: 'flex',
        minHeight: '100vh',
        fontFamily: "'Space Grotesk', sans-serif",
        background: 'linear-gradient(135deg, #0a0a0f 0%, #12121a 100%)',
        color: '#e8e8f0'
    },
    mainContent: {
        flex: 1,
        padding: '24px 32px',
        overflowY: 'auto'
    },
    header: {
        marginBottom: '20px',
        paddingBottom: '16px',
        borderBottom: '1px solid #2a2a3a'
    },
    title: {
        fontSize: 'clamp(1.5rem, 3vw, 2rem)',
        fontWeight: 700,
        background: 'linear-gradient(135deg, #00d4ff, #ff00aa)',
        WebkitBackgroundClip: 'text',
        WebkitTextFillColor: 'transparent',
        margin: 0
    },
    subtitle: {
        color: '#8888a0',
        fontSize: '0.9rem',
        marginTop: '4px'
    },
    statusBar: {
        display: 'flex',
        gap: '24px',
        padding: '14px 20px',
        background: '#161620',
        borderRadius: '8px',
        marginBottom: '16px',
        border: '1px solid #2a2a3a'
    },
    statusItem: {
        display: 'flex',
        flexDirection: 'column',
        gap: '4px'
    },
    statusLabel: {
        fontSize: '0.75rem',
        color: '#55556a',
        textTransform: 'uppercase',
        letterSpacing: '0.5px'
    },
    statusValue: {
        fontSize: '0.95rem',
        fontFamily: "'JetBrains Mono', monospace",
        color: '#e8e8f0'
    },
    controlPanel: {
        background: '#161620',
        padding: '20px',
        borderRadius: '8px',
        marginBottom: '16px',
        border: '1px solid #2a2a3a'
    },
    controlsGrid: {
        display: 'grid',
        gridTemplateColumns: 'repeat(auto-fit, minmax(180px, 1fr))',
        gap: '16px',
        marginBottom: '16px'
    },
    controlGroup: {
        display: 'flex',
        flexDirection: 'column',
        gap: '8px'
    },
    label: {
        fontSize: '0.85rem',
        color: '#8888a0',
        fontWeight: 500
    },
    select: {
        padding: '10px 12px',
        background: '#1a1a24',
        border: '1px solid #3a3a4a',
        borderRadius: '6px',
        color: '#e8e8f0',
        fontSize: '0.9rem',
        cursor: 'pointer',
        outline: 'none'
    },
    checkboxLabel: {
        display: 'flex',
        alignItems: 'center',
        gap: '8px',
        color: '#8888a0',
        fontSize: '0.9rem',
        cursor: 'pointer',
        marginTop: '24px'
    },
    checkbox: {
        width: '16px',
        height: '16px',
        accentColor: '#00d4ff'
    },
    buttonRow: {
        display: 'flex',
        gap: '10px',
        flexWrap: 'wrap'
    },
    buttonPrimary: {
        padding: '10px 20px',
        background: '#00d4ff',
        color: '#000',
        border: 'none',
        borderRadius: '6px',
        fontSize: '0.9rem',
        fontWeight: 600,
        cursor: 'pointer',
        transition: 'all 0.2s'
    },
    buttonSecondary: {
        padding: '10px 20px',
        background: '#2a2a3a',
        color: '#e8e8f0',
        border: '1px solid #3a3a4a',
        borderRadius: '6px',
        fontSize: '0.9rem',
        fontWeight: 500,
        cursor: 'pointer'
    },
    buttonDanger: {
        padding: '10px 20px',
        background: '#ff4466',
        color: '#fff',
        border: 'none',
        borderRadius: '6px',
        fontSize: '0.9rem',
        fontWeight: 600,
        cursor: 'pointer'
    },
    buttonWarning: {
        padding: '10px 20px',
        background: '#ff8844',
        color: '#000',
        border: 'none',
        borderRadius: '6px',
        fontSize: '0.9rem',
        fontWeight: 600,
        cursor: 'pointer'
    },
    buttonDisabled: {
        padding: '10px 20px',
        background: '#2a2a3a',
        color: '#55556a',
        border: 'none',
        borderRadius: '6px',
        fontSize: '0.9rem',
        cursor: 'not-allowed'
    },
    viewModePanel: {
        display: 'flex',
        gap: '8px',
        marginBottom: '16px'
    },
    viewButton: {
        padding: '10px 20px',
        background: '#1a1a24',
        color: '#8888a0',
        border: '1px solid #2a2a3a',
        borderRadius: '6px',
        fontSize: '0.9rem',
        cursor: 'pointer',
        transition: 'all 0.2s'
    },
    viewButtonActive: {
        padding: '10px 20px',
        background: '#161620',
        color: '#00d4ff',
        border: '1px solid #00d4ff',
        borderRadius: '6px',
        fontSize: '0.9rem',
        fontWeight: 600,
        cursor: 'pointer'
    },
    visualizationContainer: {
        background: '#0a0a0f',
        padding: '20px',
        borderRadius: '8px',
        border: '1px solid #2a2a3a'
    },
    canvasArea: {
        display: 'flex',
        alignItems: 'center',
        justifyContent: 'center',
        gap: '16px'
    },
    yAxisLabel: {
        writingMode: 'vertical-rl',
        transform: 'rotate(180deg)',
        fontSize: '0.85rem',
        color: '#8888a0',
        fontWeight: 500
    },
    canvasWrapper: {
        border: '2px solid #2a2a3a',
        borderRadius: '4px',
        overflow: 'hidden'
    },
    xAxisLabel: {
        textAlign: 'center',
        marginTop: '10px',
        fontSize: '0.85rem',
        color: '#8888a0',
        fontWeight: 500
    },
    colorbar: {
        borderRadius: '4px'
    },
    sidebar: {
        width: '280px',
        background: '#12121a',
        borderLeft: '1px solid #2a2a3a',
        padding: '24px 20px'
    },
    sidebarTitle: {
        fontSize: '1.1rem',
        fontWeight: 600,
        marginBottom: '20px',
        color: '#e8e8f0'
    },
    section: {
        marginBottom: '24px',
        paddingBottom: '20px',
        borderBottom: '1px solid #2a2a3a'
    },
    sectionTitle: {
        fontSize: '0.8rem',
        color: '#55556a',
        textTransform: 'uppercase',
        letterSpacing: '0.5px',
        marginBottom: '12px'
    },
    diagRow: {
        display: 'flex',
        justifyContent: 'space-between',
        padding: '6px 0',
        fontSize: '0.85rem'
    },
    diagLabel: {
        color: '#8888a0'
    },
    diagValue: {
        fontFamily: "'JetBrains Mono', monospace",
        color: '#e8e8f0'
    }
};

export default RayleighBenardViewer;