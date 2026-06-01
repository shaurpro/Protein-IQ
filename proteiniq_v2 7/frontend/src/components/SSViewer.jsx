const SS_COLOR = { H: "#E74C3C", E: "#3498DB", C: "#95A5A6" };
const SS_LABEL = { H: "Helix", E: "Strand", C: "Coil" };
const SS_ICON  = { H: "α", E: "β", C: "—" };

function EmptyState() {
  return (
    <div style={{ textAlign: "center", padding: "48px 0", color: "#aaa" }}>
      <div style={{ fontSize: 40, marginBottom: 12 }}>🔬</div>
      <div style={{ fontSize: 14 }}>Enter a sequence and click Analyze to see secondary structure prediction.</div>
    </div>
  );
}

function Bar({ label, value, total, color }) {
  const pct = total ? Math.round((value / total) * 100) : 0;
  return (
    <div style={{ marginBottom: 10 }}>
      <div style={{ display: "flex", justifyContent: "space-between", fontSize: 12, marginBottom: 3 }}>
        <span style={{ color: "#555", fontWeight: 500 }}>{label}</span>
        <span style={{ color: "#777" }}>{value} residues ({pct}%)</span>
      </div>
      <div style={{ height: 8, background: "#f0f0f0", borderRadius: 4, overflow: "hidden" }}>
        <div style={{ height: "100%", width: `${pct}%`, background: color, borderRadius: 4, transition: "width 0.5s ease" }} />
      </div>
    </div>
  );
}

export default function SSViewer({ result }) {
  if (!result) return <EmptyState />;
  const { sequence, prediction, per_residue, counts, method } = result;
  const total = sequence.length;

  return (
    <div>
      <div style={{ display: "flex", gap: 12, marginBottom: 20, flexWrap: "wrap" }}>
        {["H", "E", "C"].map(ss => (
          <div key={ss} style={{ flex: "1 1 120px", background: "#fafafa", border: "1px solid #eee", borderRadius: 10, padding: "14px 16px", textAlign: "center" }}>
            <div style={{ fontSize: 24, fontWeight: 700, color: SS_COLOR[ss] }}>{SS_ICON[ss]}</div>
            <div style={{ fontSize: 20, fontWeight: 600, color: "#222", margin: "4px 0" }}>{Math.round(((counts[ss] || 0) / total) * 100)}%</div>
            <div style={{ fontSize: 12, color: "#777" }}>{SS_LABEL[ss]} · {counts[ss] || 0} res</div>
          </div>
        ))}
      </div>

      <div style={{ background: "#fafafa", border: "1px solid #eee", borderRadius: 10, padding: "16px 18px", marginBottom: 20 }}>
        <div style={{ fontSize: 13, fontWeight: 600, color: "#333", marginBottom: 12 }}>Composition</div>
        <Bar label="α-Helix (H)" value={counts.H || 0} total={total} color={SS_COLOR.H} />
        <Bar label="β-Strand (E)" value={counts.E || 0} total={total} color={SS_COLOR.E} />
        <Bar label="Coil (C)"    value={counts.C || 0} total={total} color={SS_COLOR.C} />
      </div>

      <div style={{ background: "#fafafa", border: "1px solid #eee", borderRadius: 10, padding: "16px 18px", marginBottom: 20 }}>
        <div style={{ fontSize: 13, fontWeight: 600, color: "#333", marginBottom: 10 }}>Per-residue prediction</div>
        <div style={{ overflowX: "auto" }}>
          <div style={{ display: "flex", gap: 2, minWidth: "max-content", flexWrap: "wrap" }}>
            {per_residue.map((r, i) => (
              <div key={i} title={`${r.aa}${r.index + 1}: ${SS_LABEL[r.ss]} (conf ${(r.confidence * 100).toFixed(0)}%)`}
                style={{ width: 22, height: 36, borderRadius: 4, background: SS_COLOR[r.ss] + "33", border: `1.5px solid ${SS_COLOR[r.ss]}`, display: "flex", flexDirection: "column", alignItems: "center", justifyContent: "center", cursor: "default" }}>
                <span style={{ fontSize: 9, fontWeight: 700, color: SS_COLOR[r.ss] }}>{r.ss}</span>
                <span style={{ fontSize: 8, color: "#555" }}>{r.aa}</span>
              </div>
            ))}
          </div>
          <div style={{ display: "flex", gap: 16, marginTop: 10 }}>
            {["H", "E", "C"].map(ss => (
              <div key={ss} style={{ display: "flex", alignItems: "center", gap: 4, fontSize: 11, color: "#666" }}>
                <span style={{ width: 10, height: 10, borderRadius: 2, background: SS_COLOR[ss], display: "inline-block" }} />
                {SS_LABEL[ss]}
              </div>
            ))}
          </div>
        </div>
      </div>

      <div style={{ background: "#fafafa", border: "1px solid #eee", borderRadius: 10, padding: "16px 18px" }}>
        <div style={{ fontSize: 13, fontWeight: 600, color: "#333", marginBottom: 10 }}>
          Confidence scores <span style={{ fontWeight: 400, color: "#aaa" }}>(first 20 residues)</span>
        </div>
        <table style={{ width: "100%", borderCollapse: "collapse", fontSize: 12 }}>
          <thead>
            <tr style={{ color: "#888", borderBottom: "1px solid #eee" }}>
              {["#", "AA", "SS", "P(H)", "P(E)", "P(C)", "Conf"].map(h => (
                <th key={h} style={{ padding: "4px 8px", textAlign: "left", fontWeight: 500 }}>{h}</th>
              ))}
            </tr>
          </thead>
          <tbody>
            {per_residue.slice(0, 20).map((r, i) => (
              <tr key={i} style={{ borderBottom: "0.5px solid #f0f0f0" }}>
                <td style={{ padding: "4px 8px", color: "#aaa" }}>{r.index + 1}</td>
                <td style={{ padding: "4px 8px", fontFamily: "monospace", fontWeight: 600 }}>{r.aa}</td>
                <td style={{ padding: "4px 8px" }}><span style={{ color: SS_COLOR[r.ss], fontWeight: 700 }}>{r.ss}</span></td>
                <td style={{ padding: "4px 8px", color: "#555" }}>{(r.p_helix * 100).toFixed(0)}%</td>
                <td style={{ padding: "4px 8px", color: "#555" }}>{(r.p_strand * 100).toFixed(0)}%</td>
                <td style={{ padding: "4px 8px", color: "#555" }}>{(r.p_coil * 100).toFixed(0)}%</td>
                <td style={{ padding: "4px 8px" }}>
                  <div style={{ display: "flex", alignItems: "center", gap: 6 }}>
                    <div style={{ width: 40, height: 6, background: "#eee", borderRadius: 3 }}>
                      <div style={{ width: `${r.confidence * 100}%`, height: "100%", background: SS_COLOR[r.ss], borderRadius: 3 }} />
                    </div>
                    <span style={{ color: "#777" }}>{(r.confidence * 100).toFixed(0)}%</span>
                  </div>
                </td>
              </tr>
            ))}
          </tbody>
        </table>
        <div style={{ marginTop: 10, fontSize: 11, color: "#aaa" }}>Method: {method}</div>
      </div>
    </div>
  );
}