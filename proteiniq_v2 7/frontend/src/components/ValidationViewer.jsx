const REGION_COLOR = { core:"#27AE60", allowed:"#2ECC71", generous:"#F39C12", outlier:"#E74C3C", terminal:"#aaa" };
const GRADE_COLOR  = { A:"#27AE60", B:"#2ECC71", C:"#F39C12", D:"#E67E22", F:"#E74C3C" };

function EmptyState() {
  return (
    <div style={{ textAlign:"center", padding:"48px 0", color:"#aaa" }}>
      <div style={{ fontSize:40, marginBottom:12 }}>✅</div>
      <div style={{ fontSize:14 }}>Validation runs on energy-minimized coordinates.</div>
    </div>
  );
}

function RamaPlot({ per_residue }) {
  if (!per_residue || per_residue.length === 0) return null;
  const W=260, H=260, pad=30, inner=W-2*pad;
  const toX = phi => pad + ((phi + 180) / 360) * inner;
  const toY = psi => pad + ((180 - psi) / 360) * inner;
  return (
    <svg width={W} height={H}>
      <rect x={pad} y={pad} width={inner} height={inner} fill="#f9f9f9" stroke="#ddd" />
      {[-90,0,90].map(v => (
        <g key={v}>
          <line x1={toX(v)} y1={pad} x2={toX(v)} y2={H-pad} stroke="#eee" />
          <line x1={pad} y1={toY(v)} x2={W-pad} y2={toY(v)} stroke="#eee" />
        </g>
      ))}
      <line x1={toX(0)} y1={pad} x2={toX(0)} y2={H-pad} stroke="#ccc" strokeWidth={1}/>
      <line x1={pad} y1={toY(0)} x2={W-pad} y2={toY(0)} stroke="#ccc" strokeWidth={1}/>
      {per_residue.map((r, i) => {
        if (r.phi == null || r.psi == null) return null;
        return <circle key={i} cx={toX(r.phi)} cy={toY(r.psi)} r={3.5}
          fill={REGION_COLOR[r.region]||"#aaa"} fillOpacity={0.75}
          stroke={REGION_COLOR[r.region]||"#aaa"} strokeWidth={0.5} />;
      })}
      <text x={W/2} y={H-4} textAnchor="middle" fontSize={10} fill="#888">φ (phi)</text>
      <text x={8} y={H/2} textAnchor="middle" fontSize={10} fill="#888"
        transform={`rotate(-90,8,${H/2})`}>ψ (psi)</text>
      {[-180,-90,0,90,180].map(v => (
        <g key={v}>
          <text x={toX(v)} y={H-pad+12} textAnchor="middle" fontSize={8} fill="#bbb">{v}</text>
          <text x={pad-4} y={toY(v)+3} textAnchor="end" fontSize={8} fill="#bbb">{v}</text>
        </g>
      ))}
    </svg>
  );
}

export default function ValidationViewer({ result, loading }) {
  if (loading) return (
    <div style={{ textAlign:"center", padding:"48px 0", color:"#aaa" }}>
      <div style={{ fontSize:32, marginBottom:12 }}>⏳</div>
      <div style={{ fontSize:14 }}>Validating energy-minimized structure…</div>
    </div>
  );
  if (!result) return <EmptyState />;

  const { sequence, grade, pct_core, pct_allowed, pct_outliers,
          z_score, z_interpretation, counts, per_residue } = result;
  const gradeColor = GRADE_COLOR[grade] || "#aaa";

  return (
    <div>
      {/* Pipeline badge */}
      <div style={{ display:"flex", gap:8, marginBottom:16, alignItems:"center", flexWrap:"wrap" }}>
        <span style={{ fontSize:12, color:"#888" }}>Coords source:</span>
        <span style={{ fontSize:11, fontWeight:600, padding:"2px 10px", borderRadius:10,
          background:"#FAEEDA", color:"#854F0B", border:"0.5px solid #EF9F27" }}>
          ✓ Energy-minimized coordinates
        </span>
      </div>

      <div style={{ display:"flex", gap:12, marginBottom:20, flexWrap:"wrap" }}>
        <div style={{ flex:"0 0 auto", background:gradeColor+"18", border:`2px solid ${gradeColor}`,
          borderRadius:12, padding:"16px 28px", textAlign:"center", minWidth:90 }}>
          <div style={{ fontSize:40, fontWeight:800, color:gradeColor, lineHeight:1 }}>{grade}</div>
          <div style={{ fontSize:11, color:"#777", marginTop:4 }}>Structure grade</div>
        </div>
        <div style={{ flex:1, display:"flex", flexDirection:"column", gap:8 }}>
          <div style={{ background:"#fafafa", border:"1px solid #eee", borderRadius:10, padding:"10px 14px" }}>
            <span style={{ fontSize:12, color:"#888" }}>Z-score: </span>
            <span style={{ fontSize:14, fontWeight:600, color:"#333" }}>{z_score?.toFixed(2)}</span>
            <span style={{ fontSize:11, color:"#aaa", marginLeft:8 }}>{z_interpretation}</span>
          </div>
          <div style={{ display:"flex", gap:8, flex:1 }}>
            {[
              { label:"Core",     value:pct_core,     color:REGION_COLOR.core,    n:counts?.core },
              { label:"Allowed",  value:pct_allowed,  color:REGION_COLOR.allowed, n:counts?.allowed },
              { label:"Outliers", value:pct_outliers, color:REGION_COLOR.outlier, n:counts?.outliers },
            ].map(s => (
              <div key={s.label} style={{ flex:1, background:"#fafafa", border:"1px solid #eee",
                borderRadius:8, padding:"8px 10px", textAlign:"center" }}>
                <div style={{ fontSize:16, fontWeight:700, color:s.color }}>{s.value?.toFixed(1)}%</div>
                <div style={{ fontSize:10, color:"#777" }}>{s.label} ({s.n})</div>
              </div>
            ))}
          </div>
        </div>
      </div>

      <div style={{ background:"#fafafa", border:"1px solid #eee", borderRadius:10, padding:"14px 18px", marginBottom:20 }}>
        <div style={{ fontSize:13, fontWeight:600, color:"#333", marginBottom:10 }}>Ramachandran regions</div>
        {[
          { key:"core",     label:"Core favoured",        n:counts?.core,     color:REGION_COLOR.core },
          { key:"allowed",  label:"Additionally allowed", n:counts?.allowed,  color:REGION_COLOR.allowed },
          { key:"generous", label:"Generously allowed",   n:counts?.generous, color:REGION_COLOR.generous },
          { key:"outliers", label:"Outliers",             n:counts?.outliers, color:REGION_COLOR.outlier },
        ].map(r => {
          const total = (counts?.core||0)+(counts?.allowed||0)+(counts?.generous||0)+(counts?.outliers||0);
          const pct = total ? (r.n / total * 100) : 0;
          return (
            <div key={r.key} style={{ marginBottom:8 }}>
              <div style={{ display:"flex", justifyContent:"space-between", fontSize:12, marginBottom:2 }}>
                <span style={{ color:"#555" }}>{r.label}</span>
                <span style={{ color:"#777" }}>{r.n} ({pct.toFixed(1)}%)</span>
              </div>
              <div style={{ height:7, background:"#f0f0f0", borderRadius:4, overflow:"hidden" }}>
                <div style={{ width:`${pct}%`, height:"100%", background:r.color, borderRadius:4 }} />
              </div>
            </div>
          );
        })}
      </div>

      <div style={{ display:"flex", gap:16, flexWrap:"wrap", marginBottom:20 }}>
        <div style={{ background:"#fafafa", border:"1px solid #eee", borderRadius:10, padding:"14px 18px", flex:"0 0 auto" }}>
          <div style={{ fontSize:13, fontWeight:600, color:"#333", marginBottom:10 }}>Ramachandran Plot</div>
          <RamaPlot per_residue={per_residue} />
          <div style={{ display:"flex", gap:10, marginTop:8, flexWrap:"wrap" }}>
            {Object.entries(REGION_COLOR).filter(([r]) => r!=="terminal").map(([r,c]) => (
              <span key={r} style={{ fontSize:10, color:"#666", display:"flex", alignItems:"center", gap:3 }}>
                <span style={{ width:8, height:8, borderRadius:"50%", background:c, display:"inline-block" }} />
                {r.charAt(0).toUpperCase()+r.slice(1)}
              </span>
            ))}
          </div>
        </div>

        <div style={{ flex:1, minWidth:200, background:"#fafafa", border:"1px solid #eee", borderRadius:10,
          padding:"14px 18px", overflowY:"auto", maxHeight:330 }}>
          <div style={{ fontSize:13, fontWeight:600, color:"#333", marginBottom:8 }}>Per-residue angles</div>
          <table style={{ width:"100%", borderCollapse:"collapse", fontSize:11 }}>
            <thead>
              <tr style={{ color:"#aaa", borderBottom:"1px solid #eee" }}>
                {["#","AA","φ","ψ","Region"].map(h => (
                  <th key={h} style={{ padding:"3px 6px", textAlign:"left", fontWeight:500 }}>{h}</th>
                ))}
              </tr>
            </thead>
            <tbody>
              {(per_residue||[]).map((r,i) => (
                <tr key={i} style={{ borderBottom:"0.5px solid #f5f5f5" }}>
                  <td style={{ padding:"3px 6px", color:"#bbb" }}>{(r.index??r.residue)+1}</td>
                  <td style={{ padding:"3px 6px", fontFamily:"monospace", fontWeight:600 }}>{r.aa}</td>
                  <td style={{ padding:"3px 6px", color:"#666" }}>{r.phi?.toFixed(1)??"—"}</td>
                  <td style={{ padding:"3px 6px", color:"#666" }}>{r.psi?.toFixed(1)??"—"}</td>
                  <td style={{ padding:"3px 6px" }}>
                    <span style={{ fontSize:10, padding:"1px 5px", borderRadius:4,
                      background:(REGION_COLOR[r.region]||"#ccc")+"22",
                      color:REGION_COLOR[r.region]||"#aaa", fontWeight:600 }}>
                      {r.region||"—"}
                    </span>
                  </td>
                </tr>
              ))}
            </tbody>
          </table>
        </div>
      </div>
    </div>
  );
}
