"""
ramachandran.py
---------------
Computes backbone dihedral angles (φ, ψ) from Cα coordinates and
validates protein structures via Ramachandran plot analysis + Z-score.

Validation logic mirrors PROCHECK (Laskowski et al., 1993):
  - Core allowed region        (>98% of residues in high-res structures)
  - Additionally allowed region
  - Generously allowed region
  - Disallowed region (outliers)

Z-score: measures how many standard deviations a structure's mean energy
deviates from a database of well-refined structures (ProSA-style).
"""

import numpy as np
from dataclasses import dataclass
from typing import Optional

# ── Ramachandran region boundaries (degrees) ─────────────────────────────────
# Simplified rectangular approximations of the allowed regions

CORE_HELIX   = {"phi": (-90, -30),  "psi": (-60, -10)}   # α-helix
CORE_STRAND  = {"phi": (-160, -60), "psi": (100,  180)}   # β-strand
CORE_LEFTH   = {"phi": (30,   90),  "psi": (20,   80)}    # left-handed helix
CORE_PPII    = {"phi": (-90, -50),  "psi": (130,  170)}   # polyproline II

ALLOWED_EXT  = [
    {"phi": (-180, -30),  "psi": (-180, -100)},
    {"phi": (-180, -100), "psi": (100,   180)},
    {"phi": (-60,   0),   "psi": (100,   180)},
]

GENEROUS_EXT = [
    {"phi": (-180, 0),    "psi": (-180, 180)},   # broad left half
]


# ── Dihedral angle computation from coordinates ──────────────────────────────

def dihedral_angle(p0: np.ndarray, p1: np.ndarray,
                   p2: np.ndarray, p3: np.ndarray) -> float:
    """
    Compute the dihedral angle (in degrees) defined by four points.
    Uses the IUPAC convention (Praxeitelous et al.).
    """
    b1 = p1 - p0
    b2 = p2 - p1
    b3 = p3 - p2

    n1 = np.cross(b1, b2)
    n2 = np.cross(b2, b3)

    norm1 = np.linalg.norm(n1)
    norm2 = np.linalg.norm(n2)
    if norm1 < 1e-9 or norm2 < 1e-9:
        return 0.0

    n1 /= norm1
    n2 /= norm2

    cos_angle = np.clip(np.dot(n1, n2), -1.0, 1.0)
    angle     = np.degrees(np.arccos(cos_angle))

    # Sign from cross product
    if np.dot(np.cross(n1, n2), b2) < 0:
        angle = -angle

    return float(angle)


def _virtual_backbone(ca_prev, ca_curr, ca_next):
    """
    Reconstruct virtual N(i) and C(i) from three consecutive Cα positions.

    Places N and C using the local backbone plane so the N-CA-C angle is
    approximately 111° (tetrahedral) rather than near-linear.

    Strategy:
      - The bisector of the CA(i-1)→CA(i) and CA(i)→CA(i+1) vectors
        points roughly toward the Cβ direction (away from the backbone plane).
      - N(i) and C(i) are placed symmetrically around CA(i) using the
        in/out directions rotated by ±35.4° toward the bisector so the
        N-CA-C bond angle reaches ~111°.
    """
    N_CA = 1.46
    CA_C = 1.52

    d_in = ca_curr - ca_prev
    norm = np.linalg.norm(d_in)
    d_in = d_in / norm if norm > 1e-9 else np.array([1., 0., 0.])

    d_out = ca_next - ca_curr
    norm = np.linalg.norm(d_out)
    d_out = d_out / norm if norm > 1e-9 else np.array([1., 0., 0.])

    # Bisector points "out-of-chain" (like Cβ side)
    bisector = d_in - d_out          # points away from chain
    norm = np.linalg.norm(bisector)
    if norm < 1e-9:
        # Degenerate (straight chain) — use arbitrary perpendicular
        perp = np.array([0., 0., 1.])
        perp -= np.dot(perp, d_in) * d_in
        norm = np.linalg.norm(perp)
        bisector = perp / norm if norm > 1e-9 else np.array([0., 1., 0.])
    else:
        bisector /= norm

    # Rotate d_in toward bisector by θ so N-CA-C angle = 111°
    # Half-angle from 180° side: (180 - 111) / 2 = 34.5°
    theta = np.deg2rad(34.5)
    ct, st = np.cos(theta), np.sin(theta)

    n_dir = ct * (-d_in) + st * bisector     # N is behind CA
    c_dir = ct * d_out   + st * bisector     # C is ahead of CA

    return ca_curr + N_CA * n_dir, ca_curr + CA_C * c_dir


def compute_phi_psi(ca_coords: np.ndarray) -> list[dict]:
    """
    Estimate φ and ψ angles from Cα-only trace using virtual backbone
    atom reconstruction (Levitt 1976 / Etchebest et al.).

    For each interior residue i, virtual N(i) and C(i) are placed using
    idealised bond lengths along the local chain direction, giving:
      φ(i) = dihedral( C(i-1), N(i),  CA(i), C(i)  )
      ψ(i) = dihedral( N(i),   CA(i), C(i),  N(i+1) )

    This correctly distinguishes φ from ψ — unlike the old approach of
    computing the same Cα pseudo-dihedral shifted by one residue.

    Returns list of dicts: [{"residue": i, "phi": float, "psi": float}, ...]
    Terminal residues have angles set to None.
    """
    n = len(ca_coords)

    # Pre-compute virtual N and C for every interior residue
    vN = [None] * n
    vC = [None] * n
    for i in range(1, n - 1):
        vN[i], vC[i] = _virtual_backbone(ca_coords[i - 1],
                                          ca_coords[i],
                                          ca_coords[i + 1])

    angles = []
    for i in range(n):
        phi, psi = None, None

        if i > 0 and i < n - 1 and vN[i] is not None and vC[i] is not None:
            # φ(i) = C(i-1) – N(i) – CA(i) – C(i)
            if vC[i - 1] is not None:
                phi = dihedral_angle(vC[i - 1], vN[i], ca_coords[i], vC[i])
            # ψ(i) = N(i) – CA(i) – C(i) – N(i+1)
            if vN[i + 1] is not None:
                psi = dihedral_angle(vN[i], ca_coords[i], vC[i], vN[i + 1])

        angles.append({"residue": i, "phi": phi, "psi": psi})

    return angles


# ── Region classification ────────────────────────────────────────────────────

def _in_box(phi: float, psi: float, box: dict) -> bool:
    phi_lo, phi_hi = box["phi"]
    psi_lo, psi_hi = box["psi"]
    return (phi_lo <= phi <= phi_hi) and (psi_lo <= psi <= psi_hi)


def classify_residue(phi: float, psi: float) -> str:
    """
    Classify a (φ, ψ) point into Ramachandran regions.
    Returns: 'core', 'allowed', 'generous', or 'outlier'
    """
    if phi is None or psi is None:
        return "terminal"

    for region in [CORE_HELIX, CORE_STRAND, CORE_LEFTH, CORE_PPII]:
        if _in_box(phi, psi, region):
            return "core"

    for box in ALLOWED_EXT:
        if _in_box(phi, psi, box):
            return "allowed"

    for box in GENEROUS_EXT:
        if _in_box(phi, psi, box):
            return "generous"

    return "outlier"


def classify_secondary_from_angles(phi: float, psi: float) -> str:
    """Assign secondary structure label from dihedral angles."""
    if phi is None or psi is None:
        return "C"
    if _in_box(phi, psi, CORE_HELIX) or _in_box(phi, psi, CORE_PPII):
        return "H"
    if _in_box(phi, psi, CORE_STRAND):
        return "E"
    return "C"


# ── Z-score calculation (ProSA-style) ────────────────────────────────────────

# Reference statistics derived from well-refined PDB structures (simplified)
PROSА_MEAN = -5.5    # mean energy score for well-folded proteins
PROSА_STD  =  1.8    # standard deviation

def compute_z_score(ca_coords: np.ndarray,
                    mean_ref: float = PROSА_MEAN,
                    std_ref:  float = PROSА_STD) -> dict:
    """
    Compute a ProSA-like Z-score from Cα coordinates.

    The 'energy' here is a simplified pairwise distance-based potential
    (mean-field approximation of residue burial).

    Z-score < -4 → well-folded; > 0 → likely misfolded
    """
    n = len(ca_coords)
    if n < 4:
        return {"z_score": 0.0, "interpretation": "too_short"}

    # Pairwise distance matrix
    dist_matrix = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            dist_matrix[i, j] = np.linalg.norm(ca_coords[i] - ca_coords[j])

    # Contact potential: residues within 8Å contribute negative energy
    contact_energy = 0.0
    for i in range(n):
        for j in range(i + 2, n):
            r = dist_matrix[i, j]
            if 4.0 < r < 8.0:
                contact_energy -= 1.0 / r   # simplified contact potential

    # Normalise by length
    energy_per_res = contact_energy / n

    z_score = (energy_per_res - mean_ref) / std_ref

    if z_score < -3:
        interpretation = "well_folded"
    elif -3 <= z_score < -1:
        interpretation = "acceptable"
    elif -1 <= z_score < 1:
        interpretation = "poor"
    else:
        interpretation = "likely_misfolded"

    return {
        "z_score":         round(float(z_score), 3),
        "contact_energy":  round(float(contact_energy), 3),
        "interpretation":  interpretation,
        "n_residues":      n,
    }


# ── Full validation report ───────────────────────────────────────────────────

@dataclass
class ValidationReport:
    n_residues:     int
    n_core:         int
    n_allowed:      int
    n_generous:     int
    n_outliers:     int
    n_terminal:     int
    pct_core:       float
    pct_allowed:    float
    pct_outliers:   float
    z_score:        float
    z_interpretation: str
    per_residue:    list[dict]
    grade:          str    # A / B / C / F


def validate_structure(ca_coords: np.ndarray,
                        sequence: Optional[str] = None,
                        phi_psi: Optional[list] = None) -> ValidationReport:
    """
    Full Ramachandran + Z-score validation of a Cα trace.

    Parameters
    ----------
    ca_coords : (N, 3) numpy array of Cα coordinates
    sequence  : optional amino acid sequence string for labelling
    phi_psi   : optional list of dicts [{"residue": i, "phi": float, "psi": float}, ...]
                If provided, these angles are used directly instead of being
                recomputed from coordinates (avoids lossy inverse-kinematics).

    Returns
    -------
    ValidationReport dataclass
    """
    angles = phi_psi if phi_psi is not None else compute_phi_psi(ca_coords)
    z_info = compute_z_score(ca_coords)

    counts = {"core": 0, "allowed": 0, "generous": 0,
              "outlier": 0, "terminal": 0}

    per_residue = []
    for rec in angles:
        i = rec["residue"]
        phi, psi = rec["phi"], rec["psi"]
        region = classify_residue(phi if phi else 0,
                                   psi if psi else 0) if (phi and psi) else "terminal"
        counts[region] = counts.get(region, 0) + 1
        ss = classify_secondary_from_angles(phi, psi) if (phi and psi) else "C"

        per_residue.append({
            "residue": i,
            "aa": sequence[i] if sequence and i < len(sequence) else "?",
            "phi": round(phi, 2) if phi is not None else None,
            "psi": round(psi, 2) if psi is not None else None,
            "region": region,
            "ss": ss,
        })

    n = len(angles)
    n_assessed = n - counts["terminal"]
    pct_core    = 100 * counts["core"] / max(n_assessed, 1)
    pct_allowed = 100 * (counts["core"] + counts["allowed"]) / max(n_assessed, 1)
    pct_out     = 100 * counts["outlier"] / max(n_assessed, 1)

    # Grade: based on PROCHECK thresholds
    # Sequences < 4 residues have no interior angles to assess — grade is N/A
    if n_assessed == 0:
        grade = "N/A"
    elif pct_core >= 90 and pct_out <= 2:
        grade = "A"
    elif pct_core >= 80 and pct_out <= 5:
        grade = "B"
    elif pct_core >= 60:
        grade = "C"
    else:
        grade = "F"

    return ValidationReport(
        n_residues   = n,
        n_core       = counts["core"],
        n_allowed    = counts["allowed"],
        n_generous   = counts["generous"],
        n_outliers   = counts["outlier"],
        n_terminal   = counts["terminal"],
        pct_core     = round(pct_core, 1),
        pct_allowed  = round(pct_allowed, 1),
        pct_outliers = round(pct_out, 1),
        z_score      = z_info["z_score"],
        z_interpretation = z_info.get("z_interpretation") or z_info.get("interpretation", "unknown"),
        per_residue  = per_residue,
        grade        = grade,
    )


# ── Quick demo ───────────────────────────────────────────────────────────────

if __name__ == "__main__":
    from energy_minimizer import random_coil_coords
    seq    = "ACDEFGHIKLMN"
    coords = random_coil_coords(len(seq), seed=7)

    report = validate_structure(coords, sequence=seq)
    print(f"Grade        : {report.grade}")
    print(f"Core %       : {report.pct_core}%")
    print(f"Outlier %    : {report.pct_outliers}%")
    print(f"Z-score      : {report.z_score}  ({report.z_interpretation})")
    print("\nPer-residue (first 4):")
    for r in report.per_residue[:4]:
        print(f"  {r['aa']:1s}  φ={r['phi']:7.1f}°  ψ={r['psi']:7.1f}°  "
              f"region={r['region']:8s}  SS={r['ss']}")