function EmptyState() {
  return (
    <div style={{ textAlign:"center", padding:"48px 0", color:"#aaa" }}>
      <div style={{ fontSize:40, marginBottom:12 }}>🌡️</div>
      <div style={{ fontSize:14 }}>MD simulation runs on energy-minimized coordinates.</div>
    </div>
  );
}

function TraceChart({ data, color, label, unit }) {
  if (!data || data.length < 2) return null;
  const W=360, H=90, padX=36, padY=10;
  const iW=W-2*padX, iH=H-2*padY;
  const minV=Math.min(...data), maxV=Math.max(...data);
  const range=maxV-minV||1;
  const pts=data.map((v,i)=>{
    const x=padX+(i/(data.length-1))*iW;
    const y=padY+((maxV-v)/range)*iH;
    return `${x},${y}`;
  }).join(" ");
  return (
    <div style={{ marginBottom:16 }}>
      <div style={{ fontSize:11, fontWeight:600, color:"#555", marginBottom:4 }}>{label}</div>
      <svg width={W} height={H} style={{ maxWidth:"100%", display:"block" }}>
        <line x1={padX} y1={padY} x2={padX} y2={H-padY} stroke="#eee"/>
        <line x1={padX} y1={H-padY} x2={W-padX} y2={H-padY} stroke="#eee"/>
        <polygon points={`${padX},${H-padY} ${pts} ${W-padX},${H-padY}`} fill={color+"18"}/>
        <polyline points={pts} fill="none" stroke={color} strokeWidth={1.6}/>
        <text x={padX-2} y={padY+4} fontSize={8} fill="#bbb" textAnchor="end">{maxV.toFixed(1)}</text>
        <text x={padX-2} y={H-padY} fontSize={8} fill="#bbb" textAnchor="end">{minV.toFixed(1)}</text>
        <text x={W-padX} y={H-padY+10} fontSize={8} fill="#bbb" textAnchor="end">{unit}</text>
      </svg>
    </div>
  );
}

export default function MDViewer({ result, loading }) {
  if (loading) return (
    <div style={{ textAlign:"center", padding:"48px 0", color:"#aaa" }}>
      <div style={{ fontSize:32, marginBottom:12 }}>⏳</div>
      <div style={{ fontSize:14 }}>Running NVT molecular dynamics simulation…</div>
    </div>
  );
  if (!result) return <EmptyState />;

  const { sequence, n_steps, temperature, trajectory, final_rmsd, mean_temp, used_minimized_coords } = result;
  const traj = trajectory || {};

  return (
    <div>
      {/* Pipeline badge */}
      <div style={{ display:"flex", gap:8, marginBottom:16, alignItems:"center", flexWrap:"wrap" }}>
        <span style={{ fontSize:12, color:"#888" }}>Starting structure:</span>
        <span style={{ fontSize:11, fontWeight:600, padding:"2px 10px", borderRadius:10,
          background: used_minimized_coords ? "#FAEEDA" : "#f5f5f5",
          color: used_minimized_coords ? "#854F0B" : "#888",
          border: `0.5px solid ${used_minimized_coords ? "#EF9F27" : "#ddd"}` }}>
          {used_minimized_coords ? "✓ Energy-minimized coordinates" : "Random coil (minimization unavailable)"}
        </span>
        <span style={{ fontSize:11, padding:"2px 10px", borderRadius:10,
          background:"#E6F1FB", color:"#185FA5", border:"0.5px solid #85B7EB" }}>
          NVT · Velocity Verlet · Berendsen thermostat
        </span>
      </div>

      {/* Stat cards */}
      <div style={{ display:"flex", gap:12, marginBottom:20, flexWrap:"wrap" }}>
        {[
          { label:"Target temp.",  value:`${temperature} K`,          color:"#E74C3C" },
          { label:"Mean temp.",    value:`${mean_temp?.toFixed(1)} K`, color:"#E67E22" },
          { label:"Steps",         value:n_steps?.toLocaleString(),   color:"#3498DB" },
          { label:"Final RMSD",    value:`${final_rmsd?.toFixed(2)} Å`,color:"#9B59B6" },
          { label:"Residues",      value:sequence?.length,            color:"#1D9E75" },
        ].map(s => (
          <div key={s.label} style={{ flex:"1 1 90px", background:"#fafafa", border:"1px solid #eee",
            borderRadius:10, padding:"12px 14px", textAlign:"center" }}>
            <div style={{ fontSize:18, fontWeight:700, color:s.color }}>{s.value}</div>
            <div style={{ fontSize:10, color:"#777", marginTop:2 }}>{s.label}</div>
          </div>
        ))}
      </div>

      {/* Trajectory charts */}
      <div style={{ background:"#fafafa", border:"1px solid #eee", borderRadius:10, padding:"16px 18px", marginBottom:20 }}>
        <div style={{ fontSize:13, fontWeight:600, color:"#333", marginBottom:14 }}>Trajectory</div>
        <div style={{ display:"grid", gridTemplateColumns:"1fr 1fr", gap:16 }}>
          <TraceChart data={traj.temperatures}    color="#E74C3C" label="Temperature (K)"     unit="steps" />
          <TraceChart data={traj.energies_total}  color="#1D9E75" label="Total energy (kcal/mol)" unit="steps" />
          <TraceChart data={traj.rmsds}           color="#9B59B6" label="RMSD from start (Å)" unit="steps" />
          <TraceChart data={traj.energies_ke}     color="#3498DB" label="Kinetic energy (kcal/mol)" unit="steps" />
        </div>
      </div>

      {/* Snapshot table */}
      {traj.steps && traj.steps.length > 0 && (
        <div style={{ background:"#fafafa", border:"1px solid #eee", borderRadius:10, padding:"16px 18px" }}>
          <div style={{ fontSize:13, fontWeight:600, color:"#333", marginBottom:10 }}>Simulation log</div>
          <div style={{ overflowY:"auto", maxHeight:220 }}>
            <table style={{ width:"100%", borderCollapse:"collapse", fontSize:12 }}>
              <thead>
                <tr style={{ color:"#888", borderBottom:"1px solid #eee" }}>
                  {["Step","Time (ps)","Temp (K)","E_total","E_KE","E_PE","RMSD (Å)"].map(h => (
                    <th key={h} style={{ padding:"4px 8px", textAlign:"right", fontWeight:500,
                      textAlign: h==="Step"?"left":"right" }}>{h}</th>
                  ))}
                </tr>
              </thead>
              <tbody>
                {traj.steps.map((step, i) => (
                  <tr key={i} style={{ borderBottom:"0.5px solid #f5f5f5" }}>
                    <td style={{ padding:"3px 8px", color:"#aaa" }}>{step}</td>
                    <td style={{ padding:"3px 8px", textAlign:"right", color:"#555" }}>{traj.times?.[i]?.toFixed(3)}</td>
                    <td style={{ padding:"3px 8px", textAlign:"right", color:"#E74C3C" }}>{traj.temperatures?.[i]?.toFixed(1)}</td>
                    <td style={{ padding:"3px 8px", textAlign:"right", color:"#1D9E75", fontWeight:600 }}>{traj.energies_total?.[i]?.toFixed(1)}</td>
                    <td style={{ padding:"3px 8px", textAlign:"right", color:"#3498DB" }}>{traj.energies_ke?.[i]?.toFixed(1)}</td>
                    <td style={{ padding:"3px 8px", textAlign:"right", color:"#888" }}>{traj.energies_pe?.[i]?.toFixed(1)}</td>
                    <td style={{ padding:"3px 8px", textAlign:"right", color:"#9B59B6" }}>{traj.rmsds?.[i]?.toFixed(3)}</td>
                  </tr>
                ))}
              </tbody>
            </table>
          </div>
          <div style={{ fontSize:11, color:"#aaa", marginTop:8 }}>
            {traj.steps.length} recorded frames · {traj.n_snapshots || 0} coord snapshots saved
          </div>
        </div>
      )}
    </div>
  );
}
