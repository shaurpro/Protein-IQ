"""
app.py  —  ProteinIQ Flask REST API  (v2)
-----------------------------------------
Endpoints
  POST /api/predict_ss      → KNN secondary structure prediction (independent)
  POST /api/hp_fold         → HP lattice folding (uses SS sequence)
  POST /api/minimize        → CHARMM energy minimisation (accepts hp_coords)
  POST /api/validate        → Ramachandran + Z-score (accepts minimized coords)
  POST /api/md_simulate     → NVT molecular dynamics (accepts minimized coords)
  POST /api/homology_model  → Smith-Waterman homology modelling
  GET  /api/health          → health check

Pipeline:
  SS (independent) → HP fold → Energy minimization (hp_coords) →
  Validation (minimized_coords) + MD Simulation (minimized_coords) + Homology
"""

from flask import Flask, request, jsonify
from flask_cors import CORS
import numpy as np
import traceback
import hashlib
import functools

from models.knn_predictor    import chou_fasman_predict, encode_sequence, KNNSSPredictor
from models.hp_model         import to_hp_string, monte_carlo_fold, conformation_to_dict
from models.energy_minimizer import (random_coil_coords, residue_charges,
                                      gradient_descent, energy_breakdown)
from models.ramachandran     import validate_structure
from models.homology_model   import ss_to_coords

app = Flask(__name__)
CORS(app)

# ── Load pre-trained KNN SS predictor ───────────────────────────────────────
import os as _os
_KNN_PATH = _os.path.join(_os.path.dirname(__file__), "models", "knn_ss.pkl")
if not _os.path.exists(_KNN_PATH):
    print("KNN model not found — training now (one-time, ~5 s)...")
    try:
        import subprocess, sys
        subprocess.run(
            [sys.executable, _os.path.join(_os.path.dirname(__file__), "models", "train_knn.py")],
            check=True
        )
    except Exception as _te:
        print(f"Auto-training failed: {_te}")
try:
    _knn_predictor = KNNSSPredictor.load(_KNN_PATH)
    print(f"Loaded KNN SS model from {_KNN_PATH}")
except Exception as _e:
    _knn_predictor = None
    print(f"KNN model not found ({_e}), will fall back to Chou-Fasman")

_CACHE: dict[str, dict] = {}

def _cache_key(endpoint: str, seq: str, **kwargs) -> str:
    payload = endpoint + ":" + seq + ":" + str(sorted(kwargs.items()))
    return hashlib.sha256(payload.encode()).hexdigest()

def cached(endpoint: str):
    def decorator(fn):
        @functools.wraps(fn)
        def wrapper(*args, **kwargs):
            data = request.get_json(force=True)
            seq  = data.get("sequence", "").upper().strip()
            key  = _cache_key(endpoint, seq)
            if key in _CACHE:
                return jsonify(_CACHE[key])
            result = fn(*args, **kwargs)
            try:
                body = result.get_json()
                if body and "error" not in body:
                    _CACHE[key] = body
            except Exception:
                pass
            return result
        return wrapper
    return decorator


def validate_sequence(seq: str, max_len: int = 200,
                       min_len: int = 4) -> tuple[str, str | None]:
    valid_aa = set("ACDEFGHIKLMNPQRSTVWY")
    seq = seq.upper().strip().replace(" ", "").replace("\n", "")
    if not seq:
        return "", "Sequence is empty"
    if len(seq) < min_len:
        return "", f"Sequence too short (minimum {min_len} residues required)"
    if len(seq) > max_len:
        return "", f"Sequence too long (max {max_len} residues for demo)"
    invalid = set(seq) - valid_aa
    if invalid:
        return "", f"Invalid amino acid characters: {', '.join(sorted(invalid))}"
    return seq, None


@app.get("/api/health")
def health():
    return jsonify({"status": "ok", "version": "2.0.0"})


@app.post("/api/predict_ss")
@cached("predict_ss")
def predict_ss():
    try:
        data = request.get_json(force=True)
        seq, err = validate_sequence(data.get("sequence", ""))
        if err:
            return jsonify({"error": err}), 400

        from models.knn_predictor import CF_HELIX, CF_STRAND

        if _knn_predictor is not None:
            prediction = _knn_predictor.predict(seq)
            # Per-residue probabilities from KNN
            try:
                proba = _knn_predictor.predict_proba(seq)   # shape (N, 3)
                classes = list(_knn_predictor.le.classes_)  # e.g. ['C','E','H']
                h_idx = classes.index('H') if 'H' in classes else None
                e_idx = classes.index('E') if 'E' in classes else None
                c_idx = classes.index('C') if 'C' in classes else None
            except Exception:
                proba = None
            method = "KNN (k=15, window=9) + Chou-Fasman corpus"
        else:
            prediction = chou_fasman_predict(seq)
            proba = None
            method = "Chou-Fasman + context window (fallback)"

        per_residue = []
        for i, (aa, ss) in enumerate(zip(seq, prediction)):
            if proba is not None:
                ph = float(proba[i][h_idx]) if h_idx is not None else 0.0
                pe = float(proba[i][e_idx]) if e_idx is not None else 0.0
                pc = float(proba[i][c_idx]) if c_idx is not None else 0.0
                conf = max(ph, pe, pc)
            else:
                ph = CF_HELIX.get(aa, 1.0)
                pe = CF_STRAND.get(aa, 1.0)
                pc = 1.0 / (ph + pe + 0.1)
                total = ph + pe + pc
                ph, pe, pc = ph/total, pe/total, pc/total
                conf = max(ph, pe, pc)
            per_residue.append({
                "index":      i,
                "aa":         aa,
                "ss":         ss,
                "confidence": round(conf, 3),
                "p_helix":    round(ph, 3),
                "p_strand":   round(pe, 3),
                "p_coil":     round(pc, 3),
            })

        counts = {s: prediction.count(s) for s in ("H", "E", "C")}

        return jsonify({
            "sequence":    seq,
            "prediction":  prediction,
            "per_residue": per_residue,
            "counts":      counts,
            "method":      method,
        })

    except Exception:
        return jsonify({"error": traceback.format_exc()}), 500


@app.post("/api/hp_fold")
@cached("hp_fold")
def hp_fold():
    try:
        data  = request.get_json(force=True)
        seq, err = validate_sequence(data.get("sequence", ""), max_len=60)
        if err:
            return jsonify({"error": err}), 400

        steps  = min(int(data.get("steps", 5000)), 20_000)
        hp_str = to_hp_string(seq)
        result = monte_carlo_fold(hp_str, steps=steps)

        trace = result["energy_trace"]
        if len(trace) > 100:
            import math
            step_size = max(1, math.ceil(len(trace) / 100))
            trace = trace[::step_size]

        conf = result["best_conformation"]
        conf_dict = conformation_to_dict(conf, hp_str)

        # Build 3D coords from 2D lattice positions (z=0 plane, scaled to Cα distances)
        positions = conf_dict.get("positions", [])
        scale = 3.8  # Å per lattice unit
        coords_3d = [[p[0] * scale, p[1] * scale, 0.0] for p in positions]

        return jsonify({
            "sequence":      seq,
            "hp_string":     hp_str,
            "conformation":  conf_dict,
            "final_energy":  result["final_energy"],
            "n_hh_contacts": result["n_contacts"],
            "energy_trace":  trace,
            "steps_run":     steps,
            "coords_3d":     coords_3d,
        })

    except Exception:
        return jsonify({"error": traceback.format_exc()}), 500


@app.post("/api/minimize")
@cached("minimize")
def minimize():
    try:
        data  = request.get_json(force=True)
        seq, err = validate_sequence(data.get("sequence", ""), max_len=60)
        if err:
            return jsonify({"error": err}), 400

        # Numerical gradient is O(N) energy evals/step — cap to keep response fast
        n_res     = len(coords) if "coords" in dir() else 50
        step_cap  = max(50, min(200, 6000 // max(len(seq), 1)))
        max_steps = min(int(data.get("max_steps", step_cap)), step_cap)

        # Use HP lattice coords if provided, else random coil
        if "coords" in data and data["coords"]:
            raw = np.array(data["coords"], dtype=float)
            n = len(seq)
            if len(raw) >= n:
                coords = raw[:n]
            else:
                # Pad with random coil if HP was trimmed shorter
                extra = random_coil_coords(n - len(raw))
                if len(raw) > 0:
                    extra = extra + raw[-1]
                coords = np.vstack([raw, extra])
        else:
            coords = random_coil_coords(len(seq))

        charges = residue_charges(seq)

        before = energy_breakdown(coords, charges)
        result = gradient_descent(coords, charges, max_steps=max_steps,
                                   log_every=max(1, max_steps // 50))
        after  = energy_breakdown(result.final_coords, charges)

        def to_float(x):
            return float(x) if hasattr(x, '__float__') else x

        return jsonify({
            "sequence":           seq,
            "converged":          bool(result.converged),
            "n_steps":            int(result.n_steps),
            "energy_before":      {k: to_float(v) for k, v in before.items()},
            "energy_after":       {k: to_float(v) for k, v in after.items()},
            "energy_trace":       [to_float(v) for v in result.energy_trace],
            "reduction_pct":      to_float(round(100 * (before["total"] - after["total"]) /
                                           max(abs(before["total"]), 1e-9), 2)),
            "minimized_coords":   result.final_coords.tolist(),
        })

    except Exception:
        return jsonify({"error": traceback.format_exc()}), 500


@app.post("/api/validate")
@cached("validate")
def validate():
    try:
        data  = request.get_json(force=True)
        seq, err = validate_sequence(data.get("sequence", ""), max_len=200)
        if err:
            return jsonify({"error": err}), 400

        if "coords" in data and data["coords"]:
            coords = np.array(data["coords"], dtype=float)
        else:
            coords = random_coil_coords(len(seq))

        # If the caller supplies an SS string, generate phi/psi directly from
        # idealised backbone geometry — far more accurate than reconstructing
        # angles from Cα coordinates via inverse kinematics.
        phi_psi = None
        ss_string = data.get("ss_string") or None
        if ss_string and len(ss_string) >= len(seq):
            _, phi_psi = ss_to_coords(ss_string[:len(seq)])
        elif data.get("phi_psi"):
            phi_psi = data["phi_psi"]

        report = validate_structure(coords, sequence=seq, phi_psi=phi_psi)

        return jsonify({
            "sequence":          seq,
            "grade":             report.grade,
            "pct_core":          report.pct_core,
            "pct_allowed":       report.pct_allowed,
            "pct_outliers":      report.pct_outliers,
            "z_score":           report.z_score,
            "z_interpretation":  report.z_interpretation,
            "counts": {
                "core":     report.n_core,
                "allowed":  report.n_allowed,
                "generous": report.n_generous,
                "outliers": report.n_outliers,
            },
            "per_residue": report.per_residue,
        })

    except Exception:
        return jsonify({"error": traceback.format_exc()}), 500


@app.post("/api/md_simulate")
def md_simulate():
    try:
        from models.md_simulation import run_md, trajectory_to_dict

        data  = request.get_json(force=True)
        seq, err = validate_sequence(data.get("sequence", ""), max_len=60)
        if err:
            return jsonify({"error": err}), 400

        n_steps = min(int(data.get("n_steps", 500)), 1000)
        T       = float(data.get("temperature", 300.0))

        # Use minimized coords if provided — if not, quick-minimize random coil
        # so MD doesn't start in a high-energy (exploding forces) state
        if "coords" in data and data["coords"]:
            coords = np.array(data["coords"], dtype=float)[:len(seq)]
        else:
            raw     = random_coil_coords(len(seq), seed=1)
            charges = residue_charges(seq)
            coords  = gradient_descent(raw, charges, max_steps=30,
                                       log_every=30).final_coords

        traj, final = run_md(coords, T_target=T, n_steps=n_steps,
                              save_every=max(1, n_steps // 50), seed=42)

        return jsonify({
            "sequence":    seq,
            "n_steps":     n_steps,
            "temperature": T,
            "trajectory":  trajectory_to_dict(traj),
            "final_rmsd":  traj.rmsds[-1] if traj.rmsds else 0.0,
            "mean_temp":   round(float(np.mean(traj.temperatures)), 1) if traj.temperatures else 0.0,
            "used_minimized_coords": ("coords" in data and bool(data["coords"])),
        })

    except Exception:
        return jsonify({"error": traceback.format_exc()}), 500


@app.post("/api/homology_model")
def homology_model():
    try:
        from models.homology_model import build_homology_model, homology_model_to_dict

        data  = request.get_json(force=True)
        seq, err = validate_sequence(data.get("sequence", ""), max_len=150)
        if err:
            return jsonify({"error": err}), 400

        model = build_homology_model(seq, top_k=3, seed=42)
        return jsonify(homology_model_to_dict(model))

    except Exception:
        return jsonify({"error": traceback.format_exc()}), 500


if __name__ == "__main__":
    print("🧬 ProteinIQ API v2 — http://localhost:5000")
    app.run(debug=True, port=5000, threaded=True)
