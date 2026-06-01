const H_COLOR = "#E74C3C";
const P_COLOR = "#3498DB";
const CELL = 22;

function EmptyState() {
  return (
    <div style={{ textAlign: "center", padding: "48px 0", color: "#aaa" }}>
      <div style={{ fontSize: 40, marginBottom: 12 }}>🔗</div>
      <div style={{ fontSize: 14 }}>Enter a sequence and click Analyze to see the HP lattice fold.</div>
    </div>
  );
}

function LatticeGrid({ conformation, hp_string }) {
  if (!conformation || !conformation.positions) return null;

  const positions = conformation.positions;
  const xs = positions.map(p => p[0]);
  const ys = positions.map(p => p[1]);
  const minX = Math.min(...xs), maxX = Math.max(...xs);
  const minY = Math.min(...ys), maxY = Math.max(...ys);
  const W = (maxX - minX + 3) * CELL;
  const H = (maxY - minY + 3) * CELL;
  const ox = CELL - minX * CELL;
  const oy = CELL - minY * CELL;

  const pts = positions.map(([x, y]) => [x * CELL + ox, y * CELL + oy]);

  // HH contacts (non-bonded)
  const contacts = [];
  for (let i = 0; i < positions.length - 2; i++) {
    for (let j = i + 2; j < positions.length; j++) {
      if (hp_string[i] !== "H" || hp_string[j] !== "H") continue;
      const dx = positions[i][0] - positions[j][0];
      const dy = positions[i][1] - positions[j][1];
      if (Math.abs(dx) + Math.abs(dy) === 1) {
        contacts.push([pts[i], pts[j]]);
      }
    }
  }

  return (
    <svg width={W} height={H} style={{ maxWidth: "100%", display: "block", margin: "0 auto" }}>
      {/* Backbone */}
      {pts.slice(0, -1).map((pt, i) => (
        <line key={i} x1={pt[0]} y1={pt[1]} x2={pts[i + 1][0]} y2={pts[i + 1][1]}
          stroke="#ccc" strokeWidth={2} />
      ))}
      {/* HH contacts */}
      {contacts.map(([a, b], i) => (
        <line key={i} x1={a[0]} y1={a[1]} x2={b[0]} y2={b[1]}
          stroke={H_COLOR} strokeWidth={1.5} strokeDasharray="3 2" opacity={0.6} />
      ))}
      {/* Residue circles */}
      {pts.map(([cx, cy], i) => (
        <g key={i}>
          <circle cx={cx} cy={cy} r={8}
            fill={hp_string[i] === "H" ? H_COLOR : P_COLOR}
            stroke="#fff" strokeWidth={1.5} />
          <text x={cx} y={cy + 4} textAnchor="middle"
            fontSize={7} fontWeight="700" fill="#fff">
            {hp_string[i]}
          </text>
        </g>
      ))}
    </svg>
  );
}

function MiniChart({ trace }) {
  if (!trace || trace.length < 2) return null;
  // trace is [[step, energy], ...] — extract just the energy values
  const values = trace.map(pt => Array.isArray(pt) ? pt[1] : pt);
  const steps  = trace.map((pt, i) => Array.isArray(pt) ? pt[0] : i);
  if (values.some(v => !isFinite(v))) return null;

  const W = 300, H = 80, pad = 10;
  const minV = Math.min(...values), maxV = Math.max(...values);
  const range = maxV - minV || 1;
  const pts = values.map((v, i) => {
    const x = pad + (i / (values.length - 1)) * (W - 2 * pad);
    const y = pad + ((maxV - v) / range) * (H - 2 * pad);
    return `${x},${y}`;
  }).join(" ");

  return (
    <svg width={W} height={H} style={{ maxWidth: "100%" }}>
      <polyline points={pts} fill="none" stroke="#1D9E75" strokeWidth={1.5} />
      <text x={pad} y={H - 2} fontSize={9} fill="#aaa">{minV.toFixed(1)}</text>
      <text x={W - pad} y={H - 2} fontSize={9} fill="#aaa" textAnchor="end">{maxV.toFixed(1)}</text>
    </svg>
  );
}

export default function HPViewer({ result, loading }) {
  if (loading) return (
    <div style={{ textAlign: "center", padding: "48px 0", color: "#aaa" }}>
      <div style={{ fontSize: 32, marginBottom: 12 }}>⏳</div>
      <div style={{ fontSize: 14 }}>Analyzing...</div>
    </div>
  );
  if (!result) return <EmptyState />;

  const { sequence, hp_string, conformation, final_energy, n_hh_contacts, energy_trace, steps_run } = result;

  const nH = (hp_string.match(/H/g) || []).length;
  const nP = hp_string.length - nH;

  return (
    <div>
      {/* Stats row */}
      <div style={{ display: "flex", gap: 12, marginBottom: 20, flexWrap: "wrap" }}>
        {[
          { label: "Final Energy", value: final_energy?.toFixed(2), unit: "kcal/mol", color: "#E74C3C" },
          { label: "HH Contacts", value: n_hh_contacts, unit: "contacts", color: "#9B59B6" },
          { label: "H residues", value: nH, unit: `of ${hp_string.length}`, color: H_COLOR },
          { label: "Steps run", value: steps_run?.toLocaleString(), unit: "MC steps", color: "#1ABC9C" },
        ].map(s => (
          <div key={s.label} style={{
            flex: "1 1 110px", background: "#fafafa", border: "1px solid #eee",
            borderRadius: 10, padding: "12px 14px", textAlign: "center"
          }}>
            <div style={{ fontSize: 20, fontWeight: 700, color: s.color }}>{s.value}</div>
            <div style={{ fontSize: 11, color: "#777", marginTop: 2 }}>{s.label}</div>
            <div style={{ fontSize: 10, color: "#bbb" }}>{s.unit}</div>
          </div>
        ))}
      </div>

      {/* HP string */}
      <div style={{ background: "#fafafa", border: "1px solid #eee", borderRadius: 10, padding: "14px 18px", marginBottom: 20 }}>
        <div style={{ fontSize: 13, fontWeight: 600, color: "#333", marginBottom: 8 }}>HP Encoding</div>
        <div style={{ display: "flex", flexWrap: "wrap", gap: 2 }}>
          {hp_string.split("").map((c, i) => (
            <span key={i} title={`${sequence[i]}${i + 1}`} style={{
              display: "inline-block", width: 20, height: 20,
              lineHeight: "20px", textAlign: "center",
              fontSize: 10, fontWeight: 700,
              borderRadius: 3,
              background: c === "H" ? H_COLOR + "22" : P_COLOR + "22",
              color: c === "H" ? H_COLOR : P_COLOR,
              border: `1px solid ${c === "H" ? H_COLOR : P_COLOR}44`,
            }}>{c}</span>
          ))}
        </div>
        <div style={{ display: "flex", gap: 16, marginTop: 8 }}>
          <span style={{ fontSize: 11, color: "#777" }}>
            <span style={{ color: H_COLOR, fontWeight: 600 }}>H</span> = Hydrophobic ({nH})
          </span>
          <span style={{ fontSize: 11, color: "#777" }}>
            <span style={{ color: P_COLOR, fontWeight: 600 }}>P</span> = Polar ({nP})
          </span>
        </div>
      </div>

      {/* Lattice visualization */}
      <div style={{ background: "#fafafa", border: "1px solid #eee", borderRadius: 10, padding: "16px 18px", marginBottom: 20 }}>
        <div style={{ fontSize: 13, fontWeight: 600, color: "#333", marginBottom: 12 }}>
          2D Lattice Conformation
        </div>
        <LatticeGrid conformation={conformation} hp_string={hp_string} />
        <div style={{ fontSize: 11, color: "#aaa", marginTop: 8, textAlign: "center" }}>
          Dashed red lines = HH contacts · Solid grey = backbone
        </div>
      </div>

      {/* Energy trace */}
      <div style={{ background: "#fafafa", border: "1px solid #eee", borderRadius: 10, padding: "14px 18px" }}>
        <div style={{ fontSize: 13, fontWeight: 600, color: "#333", marginBottom: 10 }}>Energy trace (MC steps)</div>
        <MiniChart trace={energy_trace} />
        <div style={{ fontSize: 11, color: "#aaa", marginTop: 4 }}>Simulated annealing — energy decreases as folding proceeds</div>
      </div>
    </div>
  );
}