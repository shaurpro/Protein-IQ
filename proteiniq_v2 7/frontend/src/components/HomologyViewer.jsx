function EmptyState() {
  return (
    <div style={{ textAlign:"center", padding:"48px 0", color:"#aaa" }}>
      <div style={{ fontSize:40, marginBottom:12 }}>🔍</div>
      <div style={{ fontSize:14 }}>Enter a sequence to search for homologous templates.</div>
    </div>
  );
}

const QUALITY_COLOR = { good:"#27AE60", moderate:"#F39C12", low:"#E74C3C" };
const QUALITY_BG    = { good:"#EAF3DE", moderate:"#FAEEDA", low:"#FCEBEB" };

function AlignmentDisplay({ aligned_query, aligned_template, chunk=50 }) {
  if (!aligned_query || !aligned_template) return null;
  const chunks = [];
  for (let i = 0; i < aligned_query.length; i += chunk) {
    chunks.push({
      q: aligned_query.slice(i, i+chunk),
      t: aligned_template.slice(i, i+chunk),
      m: aligned_query.slice(i, i+chunk).split("").map((c,j) => {
        const tc = (aligned_template.slice(i,i+chunk))[j];
        return c===tc&&c!=="-" ? "|" : c!=="-"&&tc!=="-" ? "." : " ";
      }).join(""),
      start: i+1,
    });
  }
  return (
    <div style={{ fontFamily:"monospace", fontSize:11, lineHeight:1.7, overflowX:"auto" }}>
      {chunks.map((c, i) => (
        <div key={i} style={{ marginBottom:12 }}>
          <div style={{ color:"#555", whiteSpace:"pre" }}>
            <span style={{ color:"#aaa", display:"inline-block", width:52 }}>Qry {c.start.toString().padStart(4)}</span>
            <span>{c.q}</span>
          </div>
          <div style={{ color:"#1D9E75", whiteSpace:"pre" }}>
            <span style={{ display:"inline-block", width:52 }}></span>
            <span>{c.m}</span>
          </div>
          <div style={{ color:"#3498DB", whiteSpace:"pre" }}>
            <span style={{ color:"#aaa", display:"inline-block", width:52 }}>Tmpl {c.start.toString().padStart(4)}</span>
            <span>{c.t}</span>
          </div>
        </div>
      ))}
    </div>
  );
}

export default function HomologyViewer({ result, loading }) {
  if (loading) return (
    <div style={{ textAlign:"center", padding:"48px 0", color:"#aaa" }}>
      <div style={{ fontSize:32, marginBottom:12 }}>⏳</div>
      <div style={{ fontSize:14 }}>Running Smith-Waterman template search…</div>
    </div>
  );
  if (!result) return <EmptyState />;

  const { query, seq_identity, coverage, model_quality, best_template, top_templates } = result;
  const qColor = QUALITY_COLOR[model_quality] || "#888";
  const qBg    = QUALITY_BG[model_quality]    || "#f5f5f5";
  const identityWarning = seq_identity < 20 ? "Low sequence identity (<20%) — use this model with caution. Backbone topology likely correct, but side-chain positions may be unreliable." : null;

  return (
    <div>
      {/* Pipeline badge */}
      <div style={{ display:"flex", gap:8, marginBottom:16, alignItems:"center", flexWrap:"wrap" }}>
        <span style={{ fontSize:12, color:"#888" }}>Method:</span>
        <span style={{ fontSize:11, fontWeight:600, padding:"2px 10px", borderRadius:10,
          background:"#FAECE7", color:"#712B13", border:"0.5px solid #F0997B" }}>
          Smith-Waterman local alignment · BLOSUM62
        </span>
        <span style={{ fontSize:11, padding:"2px 10px", borderRadius:10,
          background:"#f5f5f5", color:"#888", border:"0.5px solid #ddd" }}>
          {top_templates?.length || 0} templates searched
        </span>
      </div>

      {/* Quality + stats */}
      <div style={{ display:"flex", gap:12, marginBottom:20, flexWrap:"wrap" }}>
        <div style={{ flex:"0 0 auto", background:qBg, border:`2px solid ${qColor}`,
          borderRadius:12, padding:"16px 24px", textAlign:"center", minWidth:100 }}>
          <div style={{ fontSize:18, fontWeight:700, color:qColor, textTransform:"capitalize" }}>{model_quality}</div>
          <div style={{ fontSize:11, color:"#777", marginTop:4 }}>Model quality</div>
        </div>
        {[
          { label:"Sequence identity", value:`${seq_identity?.toFixed(1)}%`, color:qColor },
          { label:"Alignment coverage", value:`${coverage?.toFixed(1)}%`,   color:"#3498DB" },
          { label:"Best template",     value:best_template?.id,             color:"#9B59B6" },
          { label:"SW score",          value:best_template?.score?.toFixed(0), color:"#E67E22" },
        ].map(s => (
          <div key={s.label} style={{ flex:"1 1 100px", background:"#fafafa", border:"1px solid #eee",
            borderRadius:10, padding:"12px 14px", textAlign:"center" }}>
            <div style={{ fontSize:18, fontWeight:700, color:s.color }}>{s.value}</div>
            <div style={{ fontSize:10, color:"#777", marginTop:2 }}>{s.label}</div>
          </div>
        ))}
      </div>

      {identityWarning && (
        <div style={{ background:"#FFF9E6", border:"1px solid #F1C40F", borderRadius:8, padding:"10px 14px", marginBottom:16, fontSize:12, color:"#856404", display:"flex", gap:8, alignItems:"flex-start" }}>
          <span>⚠️</span><span>{identityWarning}</span>
        </div>
      )}

      {/* Template hits */}
      <div style={{ background:"#fafafa", border:"1px solid #eee", borderRadius:10, padding:"16px 18px", marginBottom:20 }}>
        <div style={{ fontSize:13, fontWeight:600, color:"#333", marginBottom:12 }}>Template hits</div>
        <table style={{ width:"100%", borderCollapse:"collapse", fontSize:12 }}>
          <thead>
            <tr style={{ color:"#888", borderBottom:"1px solid #eee" }}>
              {["Rank","PDB ID","Name","SW score","Identity","Coverage"].map(h => (
                <th key={h} style={{ padding:"4px 10px", textAlign:h==="Name"?"left":"right",
                  textAlign:["Rank","PDB ID","Name"].includes(h)?"left":"right", fontWeight:500 }}>{h}</th>
              ))}
            </tr>
          </thead>
          <tbody>
            {(top_templates||[]).map((t,i) => (
              <tr key={t.id} style={{ borderBottom:"0.5px solid #f0f0f0",
                background: i===0 ? "#f0fff8" : "transparent" }}>
                <td style={{ padding:"5px 10px", color:"#aaa" }}>#{i+1}</td>
                <td style={{ padding:"5px 10px", fontFamily:"monospace", fontWeight:700, color:"#1D9E75" }}>{t.id}</td>
                <td style={{ padding:"5px 10px", color:"#333" }}>{t.name}</td>
                <td style={{ padding:"5px 10px", textAlign:"right", color:"#E67E22", fontWeight:600 }}>{t.score}</td>
                <td style={{ padding:"5px 10px", textAlign:"right" }}>
                  <span style={{ color: t.identity>=30?"#27AE60":t.identity>=20?"#F39C12":"#E74C3C", fontWeight:600 }}>
                    {t.identity}%
                  </span>
                </td>
                <td style={{ padding:"5px 10px", textAlign:"right", color:"#3498DB" }}>{t.coverage}%</td>
              </tr>
            ))}
          </tbody>
        </table>
        <div style={{ marginTop:10, fontSize:11, color:"#aaa" }}>
          Identity ≥30% → good model · 20–29% → moderate · &lt;20% → low confidence
        </div>
      </div>

      {/* Best alignment */}
      <div style={{ background:"#fafafa", border:"1px solid #eee", borderRadius:10, padding:"16px 18px", marginBottom:20 }}>
        <div style={{ display:"flex", justifyContent:"space-between", alignItems:"center", marginBottom:12 }}>
          <div style={{ fontSize:13, fontWeight:600, color:"#333" }}>
            Best alignment — {best_template?.id} ({best_template?.name})
          </div>
          <div style={{ display:"flex", gap:12, fontSize:11, color:"#888" }}>
            <span><span style={{ color:"#555", fontFamily:"monospace" }}>|</span> identical</span>
            <span><span style={{ color:"#1D9E75", fontFamily:"monospace" }}>.</span> similar</span>
            <span><span style={{ color:"#bbb", fontFamily:"monospace" }}>-</span> gap</span>
          </div>
        </div>
        <AlignmentDisplay
          aligned_query={best_template?.aligned_query}
          aligned_template={best_template?.aligned_template}
        />
      </div>

      {/* Quality guide */}
      <div style={{ background:"#fafafa", border:"1px solid #eee", borderRadius:10, padding:"14px 18px" }}>
        <div style={{ fontSize:12, fontWeight:600, color:"#555", marginBottom:8 }}>Model reliability guide</div>
        <div style={{ display:"flex", gap:12, flexWrap:"wrap" }}>
          {[
            { level:"Good",     range:"≥30% identity", tip:"Side-chain positions roughly correct", color:QUALITY_COLOR.good, bg:QUALITY_BG.good },
            { level:"Moderate", range:"20–29%",         tip:"Overall fold likely correct",          color:QUALITY_COLOR.moderate, bg:QUALITY_BG.moderate },
            { level:"Low",      range:"<20% identity",  tip:"Backbone topology only, use with care",color:QUALITY_COLOR.low, bg:QUALITY_BG.low },
          ].map(q => (
            <div key={q.level} style={{ flex:"1 1 160px", background:q.bg, borderRadius:8,
              padding:"8px 12px", border:`0.5px solid ${q.color}44` }}>
              <div style={{ fontSize:12, fontWeight:700, color:q.color }}>{q.level} · {q.range}</div>
              <div style={{ fontSize:11, color:"#666", marginTop:3 }}>{q.tip}</div>
            </div>
          ))}
        </div>
      </div>
    </div>
  );
}
