import { useState, useCallback } from "react";
import SequenceInput    from "./components/SequenceInput";
import SSViewer         from "./components/SSViewer";
import HPViewer         from "./components/HPViewer";
import EnergyViewer     from "./components/EnergyViewer";
import ValidationViewer from "./components/ValidationViewer";
import MDViewer         from "./components/MDViewer";
import HomologyViewer   from "./components/HomologyViewer";

const TABS = [
  { id: "ss",        label: "Secondary Structure" },
  { id: "hp",        label: "HP Lattice"          },
  { id: "energy",    label: "Energy"               },
  { id: "rama",      label: "Validation"           },
  { id: "md",        label: "MD Simulation"        },
  { id: "homology",  label: "Homology"             },
];

const API = process.env.REACT_APP_API_URL || "http://localhost:5000/api";

const post = (endpoint, body) =>
  fetch(`${API}/${endpoint}`, {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify(body),
  }).then(r => r.json());

export default function App() {
  const [tab,       setTab]    = useState("ss");
  const [loading,   setLoad]   = useState(false);
  const [error,     setError]  = useState(null);
  const [ssResult,  setSS]     = useState(null);
  const [hpResult,  setHP]     = useState(null);
  const [enResult,  setEn]     = useState(null);
  const [valResult, setVal]    = useState(null);
  const [mdResult,  setMD]     = useState(null);
  const [hmResult,  setHM]     = useState(null);

  const analyze = useCallback(async (inputSeq) => {
    setLoad(true);
    setError(null);
    setSS(null); setHP(null); setEn(null);
    setVal(null); setMD(null); setHM(null);

    try {
      // ── Step 1: SS (independent) + Homology (independent) run in parallel ──
      const [ssRes, hmRes] = await Promise.all([
        post("predict_ss",    { sequence: inputSeq }),
        post("homology_model",{ sequence: inputSeq.slice(0, 150) }),
      ]);

      if (!ssRes.error)  setSS(ssRes);
      if (!hmRes.error)  setHM(hmRes);

      const errors = [ssRes, hmRes].filter(r => r.error).map(r => r.error);

      // ── Step 2: HP fold (depends on sequence, not SS result) ──
      const hpSeq = inputSeq.slice(0, 40);
      const hpRes = await post("hp_fold", { sequence: hpSeq, steps: 5000 });
      if (!hpRes.error) setHP(hpRes);
      else errors.push(hpRes.error);

      // ── Step 3: Energy minimization (uses HP lattice coords) ──
      const enSeq    = inputSeq.slice(0, 60);
      const hpCoords = (hpRes.coords_3d && !hpRes.error) ? hpRes.coords_3d : null;
      const enRes = await post("minimize", {
        sequence:   enSeq,
        max_steps:  300,
        coords:     hpCoords,
      });
      if (!enRes.error) setEn(enRes);
      else errors.push(enRes.error);

      // ── Step 4: Validation + MD both use minimized coords ──
      const minCoords = (enRes.minimized_coords && !enRes.error) ? enRes.minimized_coords : null;

      const [valRes, mdRes] = await Promise.all([
        post("validate", {
          sequence:  inputSeq.slice(0, 200),
          coords:    minCoords,
          ss_string: ssRes?.prediction || null,   // enables accurate phi/psi from SS
        }),
        post("md_simulate", {
          sequence:    enSeq,
          n_steps:     500,
          temperature: 300,
          coords:      minCoords,
        }),
      ]);

      if (!valRes.error) setVal(valRes);
      else errors.push(valRes.error);
      if (!mdRes.error) setMD(mdRes);
      else errors.push(mdRes.error);

      if (errors.length > 0) setError(errors[0]);

    } catch (e) {
      setError(e.message);
    } finally {
      setLoad(false);
    }
  }, []);

  return (
    <div style={{ maxWidth: 960, margin: "0 auto", padding: "2rem 1rem", fontFamily: "system-ui, sans-serif" }}>

      {/* Header */}
      <div style={{ display: "flex", alignItems: "center", gap: 12, marginBottom: 24 }}>
        <div style={{ width: 40, height: 40, borderRadius: 10, background: "#1D9E75", display: "flex", alignItems: "center", justifyContent: "center", fontSize: 20 }}>🧬</div>
        <div>
          <h1 style={{ fontSize: 22, fontWeight: 500, margin: 0 }}>ProteinIQ</h1>
          <p style={{ fontSize: 13, color: "#888", margin: 0 }}>SS → HP Fold → Energy Min → Validation · MD · Homology</p>
        </div>
      </div>

      <SequenceInput onAnalyze={analyze} loading={loading} />

      {error && (
        <div style={{ background: "#FCEBEB", border: "0.5px solid #F09595", borderRadius: 8, padding: "10px 14px", marginBottom: 16, fontSize: 13, color: "#A32D2D" }}>
          ⚠️ {error}
        </div>
      )}

      {/* Pipeline indicator */}
      {(loading || ssResult) && (
        <div style={{ display: "flex", alignItems: "center", gap: 6, marginBottom: 18, flexWrap: "wrap", fontSize: 11, color: "#888" }}>
          {[
            { label: "SS", done: !!ssResult,  color: "#1D9E75" },
            { label: "HP fold", done: !!hpResult, color: "#7F77DD" },
            { label: "Energy min", done: !!enResult, color: "#EF9F27" },
            { label: "Validation", done: !!valResult, color: "#27AE60" },
            { label: "MD sim", done: !!mdResult, color: "#3498DB" },
            { label: "Homology", done: !!hmResult, color: "#D85A30" },
          ].map((s, i) => (
            <span key={s.label} style={{ display: "flex", alignItems: "center", gap: 4 }}>
              {i > 0 && <span style={{ color: "#ccc" }}>→</span>}
              <span style={{
                padding: "2px 8px", borderRadius: 10, fontSize: 11, fontWeight: 500,
                background: s.done ? s.color + "18" : loading ? "#f5f5f5" : "#f5f5f5",
                color: s.done ? s.color : "#aaa",
                border: `0.5px solid ${s.done ? s.color + "44" : "#e0e0e0"}`,
              }}>{s.done ? "✓ " : loading ? "… " : ""}{s.label}</span>
            </span>
          ))}
        </div>
      )}

      {/* Tabs */}
      <div style={{ display: "flex", gap: 2, borderBottom: "0.5px solid #ddd", marginBottom: 24, overflowX: "auto" }}>
        {TABS.map(t => (
          <button key={t.id} onClick={() => setTab(t.id)} style={{
            padding: "8px 14px", fontSize: 13, fontWeight: 500, border: "none",
            background: "transparent", cursor: "pointer", whiteSpace: "nowrap",
            color: tab === t.id ? "#1D9E75" : "#666",
            borderBottom: tab === t.id ? "2px solid #1D9E75" : "2px solid transparent",
            marginBottom: -1,
          }}>{t.label}</button>
        ))}
      </div>

      {tab === "ss"       && <SSViewer         result={ssResult}  loading={loading} />}
      {tab === "hp"       && <HPViewer         result={hpResult}  loading={loading} />}
      {tab === "energy"   && <EnergyViewer     result={enResult}  loading={loading} hpResult={hpResult} />}
      {tab === "rama"     && <ValidationViewer result={valResult} loading={loading} />}
      {tab === "md"       && <MDViewer         result={mdResult}  loading={loading} />}
      {tab === "homology" && <HomologyViewer   result={hmResult}  loading={loading} />}

      <div style={{ marginTop: 32, paddingTop: 16, borderTop: "0.5px solid #eee", fontSize: 12, color: "#bbb", display: "flex", justifyContent: "space-between", flexWrap: "wrap", gap: 8 }}>
        <span>ProteinIQ v2 · Flask + React</span>
        <span>SS → HP → Energy → Validation · MD · Homology</span>
      </div>
    </div>
  );
}
