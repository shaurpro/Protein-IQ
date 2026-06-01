import { useState } from "react";

const EXAMPLE = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYTHMKALRPDEDRLSPLHSVYVDQWDWERVMGDGERQFSTLKSTVEAIWAGIKATEAAVSEEFGLAPFLPDQIHFVHSQELLSRYPDLDAKGRERAIAKDLGAVFLVGIGGKLSDGHRHDVRAPDYDDWSTPSELGHAGLNGDILVWNPVLEDAFELSSMGIRVDADTLKHQLALTGEDEDT";

const VALID_AA = new Set("ACDEFGHIKLMNPQRSTVWY");

export default function SequenceInput({ onAnalyze, loading }) {
  const [seq, setSeq] = useState("");
  const [err, setErr] = useState("");

  const validate = (s) => {
    const clean = s.toUpperCase().replace(/\s/g, "");
    if (!clean) return "Please enter a sequence.";
    if (clean.length < 6) return "Sequence too short (min 6 residues).";
    if (clean.length > 200) return "Sequence too long (max 200 residues).";
    const invalid = [...new Set(clean)].filter(c => !VALID_AA.has(c));
    if (invalid.length) return `Invalid characters: ${invalid.join(", ")}`;
    return null;
  };

  const handleSubmit = () => {
    const clean = seq.toUpperCase().replace(/\s/g, "");
    const e = validate(clean);
    if (e) { setErr(e); return; }
    setErr("");
    onAnalyze(clean);
  };

  const handleChange = (v) => {
    setSeq(v);
    if (err) setErr("");
  };

  const loadExample = () => {
    setSeq(EXAMPLE);
    setErr("");
  };

  const charCount = seq.replace(/\s/g, "").length;

  return (
    <div style={{ marginBottom: 24 }}>
      <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", marginBottom: 6 }}>
        <label style={{ fontSize: 13, fontWeight: 500, color: "#333" }}>Amino Acid Sequence</label>
        <button onClick={loadExample} style={{ fontSize: 12, color: "#1D9E75", background: "none", border: "none", cursor: "pointer", textDecoration: "underline" }}>
          Load example
        </button>
      </div>
      <textarea
        value={seq}
        onChange={e => handleChange(e.target.value)}
        placeholder="Enter single-letter amino acid sequence (e.g. MKTAYIAK...)"
        rows={4}
        style={{
          width: "100%", boxSizing: "border-box", padding: "10px 12px", fontSize: 13,
          fontFamily: "monospace", letterSpacing: 1,
          border: err ? "1px solid #F09595" : "1px solid #ddd",
          borderRadius: 8, resize: "vertical", outline: "none", color: "#222", lineHeight: 1.6,
        }}
      />
      <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", marginTop: 6 }}>
        <div>
          {err && <span style={{ fontSize: 12, color: "#C0392B" }}>⚠ {err}</span>}
          {!err && charCount > 0 && <span style={{ fontSize: 12, color: "#888" }}>{charCount} residue{charCount !== 1 ? "s" : ""}</span>}
        </div>
        <button
          onClick={handleSubmit}
          disabled={loading || !seq.trim()}
          style={{
            padding: "8px 20px", fontSize: 13, fontWeight: 500,
            background: loading || !seq.trim() ? "#ccc" : "#1D9E75",
            color: "#fff", border: "none", borderRadius: 7,
            cursor: loading || !seq.trim() ? "not-allowed" : "pointer",
            display: "flex", alignItems: "center", gap: 6,
          }}
        >
          {loading ? (
            <><span style={{ display: "inline-block", width: 12, height: 12, border: "2px solid #fff", borderTopColor: "transparent", borderRadius: "50%", animation: "spin 0.7s linear infinite" }} />Analyzing…</>
          ) : "Analyze →"}
        </button>
      </div>
      <style>{`@keyframes spin { to { transform: rotate(360deg); } }`}</style>
    </div>
  );
}