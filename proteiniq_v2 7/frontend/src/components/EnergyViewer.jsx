function EmptyState() {
  return (
    <div style={{ textAlign: "center", padding: "48px 0", color: "#aaa" }}>
      <div style={{ fontSize: 40, marginBottom: 12 }}>⚡</div>
      <div style={{ fontSize: 14 }}>Enter a sequence and click Analyze to see energy minimization results.</div>
    </div>
  );
}

const TERM_COLORS = { bond:"#E74C3C", angle:"#E67E22", dihedral:"#F1C40F", vdw:"#2ECC71", electrostatic:"#3498DB", total:"#1D9E75" };
const TERM_LABELS = { bond:"Bond", angle:"Angle", dihedral:"Dihedral", vdw:"van der Waals", electrostatic:"Electrostatic", total:"Total" };

function EnergyBar({ term, before, after }) {
  const color  = TERM_COLORS[term] || "#999";
  const label  = TERM_LABELS[term] || term;
  const maxAbs = Math.max(Math.abs(before), Math.abs(after), 1);
  const bPct   = Math.abs(before) / maxAbs * 100;
  const aPct   = Math.abs(after)  / maxAbs * 100;
  const delta  = after - before;
  const sign   = delta < 0 ? "▼" : delta > 0 ? "▲" : "—";
  const dColor = delta < 0 ? "#27AE60" : delta > 0 ? "#E74C3C" : "#aaa";
  return (
    <div style={{ marginBottom: 14 }}>
      <div style={{ display: "flex", justifyContent: "space-between", fontSize: 12, marginBottom: 4 }}>
        <span style={{ fontWeight: 500, color: "#444" }}>{label}</span>
        <span style={{ color: dColor, fontSize: 11, fontWeight: 600 }}>{sign} {Math.abs(delta).toFixed(2)} kcal/mol</span>
      </div>
      <div style={{ display: "flex", flexDirection: "column", gap: 3 }}>
        {[["Before", bPct, "88"], ["After", aPct, ""]].map(([lbl, pct, op]) => (
          <div key={lbl} style={{ display: "flex", alignItems: "center", gap: 8 }}>
            <span style={{ fontSize: 10, color: "#bbb", width: 36, textAlign: "right" }}>{lbl}</span>
            <div style={{ flex: 1, height: 7, background: "#f0f0f0", borderRadius: 4, overflow: "hidden" }}>
              <div style={{ width: `${pct}%`, height: "100%", background: color + op, borderRadius: 4 }} />
            </div>
          </div>
        ))}
      </div>
    </div>
  );
}

function TraceChart({ trace }) {
  if (!trace || trace.length < 2) return null;
  const W = 400, H = 110, padX = 52, padY = 14;
  const innerW = W - 2*padX, innerH = H - 2*padY - 14;
  const minV = Math.min(...trace), maxV = Math.max(...trace);
  const range = maxV - minV || 1;
  const pts = trace.map((v, i) => {
    const x = padX + (i / (trace.length - 1)) * innerW;
    const y = padY + ((maxV - v) / range) * innerH;
    return `${x},${y}`;
  }).join(" ");
  const baseY = padY + innerH;
  const fmt = v => Math.abs(v) >= 1000 ? `${(v/1000).toFixed(1)}k` : v.toFixed(1);
  return (
    <svg width={W} height={H} style={{ maxWidth: "100%", display: "block" }}>
      {/* Axes */}
      <line x1={padX} y1={padY} x2={padX} y2={baseY} stroke="#ddd" />
      <line x1={padX} y1={baseY} x2={W-padX} y2={baseY} stroke="#ddd" />
      {/* Fill + line */}
      <polygon points={`${padX},${baseY} ${pts} ${W-padX},${baseY}`} fill="#1D9E7520" />
      <polyline points={pts} fill="none" stroke="#1D9E75" strokeWidth={1.8} />
      {/* Y axis labels */}
      <text x={padX-4} y={padY+4} fontSize={9} fill="#aaa" textAnchor="end">{fmt(maxV)}</text>
      <text x={padX-4} y={baseY} fontSize={9} fill="#aaa" textAnchor="end">{fmt(minV)}</text>
      <text x={padX-4} y={padY + innerH/2 + 4} fontSize={9} fill="#ccc" textAnchor="end">{fmt((maxV+minV)/2)}</text>
      {/* X axis labels: step 0 and last step */}
      <text x={padX} y={baseY+10} fontSize={9} fill="#aaa" textAnchor="middle">0</text>
      <text x={W-padX} y={baseY+10} fontSize={9} fill="#aaa" textAnchor="middle">{trace.length * 10}</text>
      <text x={padX + innerW/2} y={H-1} fontSize={9} fill="#bbb" textAnchor="middle">step</text>
    </svg>
  );
}

export default function EnergyViewer({ result, loading, hpResult }) {
  if (loading) return (
    <div style={{ textAlign: "center", padding: "48px 0", color: "#aaa" }}>
      <div style={{ fontSize: 32, marginBottom: 12 }}>⏳</div>
      <div style={{ fontSize: 14 }}>Minimizing energy from HP lattice coordinates…</div>
    </div>
  );
  if (!result) return <EmptyState />;

  const { sequence, converged, n_steps, energy_before, energy_after, energy_trace, reduction_pct } = result;
  const usedHP = hpResult && !hpResult.error;
  const terms = ["bond","angle","dihedral","vdw","electrostatic","total"].filter(t => energy_before?.[t] !== undefined);

  return (
    <div>
      {/* Pipeline badge */}
      <div style={{ display: "flex", gap: 8, marginBottom: 16, flexWrap: "wrap", alignItems: "center" }}>
        <span style={{ fontSize: 12, color: "#888" }}>Starting structure:</span>
        <span style={{
          fontSize: 11, fontWeight: 600, padding: "2px 10px", borderRadius: 10,
          background: usedHP ? "#EEEDFE" : "#f5f5f5",
          color: usedHP ? "#534AB7" : "#888",
          border: `0.5px solid ${usedHP ? "#AFA9EC" : "#ddd"}`,
        }}>
          {usedHP ? `✓ HP lattice coords (${hpResult.sequence?.length || "?"} res)` : "Random coil (HP not available)"}
        </span>
      </div>

      <div style={{ display: "flex", gap: 12, marginBottom: 20, flexWrap: "wrap" }}>
        {[
          { label: "Energy Reduction", value: `${reduction_pct}%`, color: "#27AE60" },
          { label: "Steps",            value: n_steps,             color: "#3498DB" },
          { label: "Converged",        value: converged ? "Yes" : "No", color: converged ? "#27AE60" : "#E74C3C" },
          { label: "Residues",         value: sequence?.length,    color: "#9B59B6" },
        ].map(s => (
          <div key={s.label} style={{ flex: "1 1 110px", background: "#fafafa", border: "1px solid #eee", borderRadius: 10, padding: "12px 14px", textAlign: "center" }}>
            <div style={{ fontSize: 20, fontWeight: 700, color: s.color }}>{s.value}</div>
            <div style={{ fontSize: 11, color: "#777", marginTop: 2 }}>{s.label}</div>
          </div>
        ))}
      </div>

      <div style={{ background: "#fafafa", border: "1px solid #eee", borderRadius: 10, padding: "16px 18px", marginBottom: 20 }}>
        <div style={{ fontSize: 13, fontWeight: 600, color: "#333", marginBottom: 10 }}>Total Energy vs Minimisation Steps</div>
        <TraceChart trace={energy_trace} />
        <div style={{ fontSize: 11, color: "#aaa", marginTop: 6 }}>Gradient descent — total energy minimized over {n_steps} steps</div>
      </div>

      <div style={{ background: "#fafafa", border: "1px solid #eee", borderRadius: 10, padding: "16px 18px", marginBottom: 20 }}>
        <div style={{ fontSize: 13, fontWeight: 600, color: "#333", marginBottom: 14 }}>Energy Breakdown (before → after)</div>
        {terms.map(t => <EnergyBar key={t} term={t} before={energy_before[t]} after={energy_after[t]} />)}
      </div>

      <div style={{ background: "#fafafa", border: "1px solid #eee", borderRadius: 10, padding: "16px 18px" }}>
        <div style={{ fontSize: 13, fontWeight: 600, color: "#333", marginBottom: 10 }}>Summary (kcal/mol)</div>
        <table style={{ width: "100%", borderCollapse: "collapse", fontSize: 12 }}>
          <thead>
            <tr style={{ color: "#888", borderBottom: "1px solid #eee" }}>
              {["Term","Before","After","Δ","% change"].map(h => (
                <th key={h} style={{ padding: "4px 10px", textAlign: h==="Term"?"left":"right", fontWeight: 500 }}>{h}</th>
              ))}
            </tr>
          </thead>
          <tbody>
            {terms.map(t => {
              const b = energy_before[t], a = energy_after[t], d = a - b;
              const pct    = b !== 0 ? (d / Math.abs(b) * 100).toFixed(1) : "—";
              const dColor = d < 0 ? "#27AE60" : d > 0 ? "#E74C3C" : "#aaa";
              return (
                <tr key={t} style={{ borderBottom: "0.5px solid #f0f0f0", fontWeight: t==="total"?600:400 }}>
                  <td style={{ padding: "5px 10px", color: TERM_COLORS[t]||"#333" }}>{TERM_LABELS[t]||t}</td>
                  <td style={{ padding: "5px 10px", textAlign: "right", color: "#555" }}>{b.toFixed(2)}</td>
                  <td style={{ padding: "5px 10px", textAlign: "right", color: "#555" }}>{a.toFixed(2)}</td>
                  <td style={{ padding: "5px 10px", textAlign: "right", color: dColor }}>{d > 0 ? "+" : ""}{d.toFixed(2)}</td>
                  <td style={{ padding: "5px 10px", textAlign: "right", color: dColor }}>{pct}{pct!=="—"?"%":""}</td>
                </tr>
              );
            })}
          </tbody>
        </table>
      </div>
    </div>
  );
}
