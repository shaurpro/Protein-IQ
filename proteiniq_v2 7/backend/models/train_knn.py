"""
train_knn.py — ProteinIQ KNN secondary structure trainer
---------------------------------------------------------
Run once: python3 train_knn.py  →  saves knn_ss.pkl

Synthetic corpus strategy
-------------------------
Each sequence is built from alternating SS blocks. The key requirement
for a useful KNN is that neighbours within a block share strong
SS-specific amino acid preferences, teaching the model that context
matters — a Val in a strand block looks different to a Val surrounded
by helix formers.

Helix  — A E L M K Q (CF helix-only formers, threshold >=1.10 AND strand <1.10)
Strand — V I F Y W T (CF strand-only or strong strand preference)
Coil   — G P D N S R + random

Blocks are interleaved and the class balance is enforced at ~33% each.
"""

import os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
from knn_predictor import KNNSSPredictor, chou_fasman_predict, CF_HELIX, CF_STRAND

AA = list("ACDEFGHIKLMNPQRSTVWY")
rng = np.random.default_rng(7)

# Exclusive formers — amino acids that STRONGLY prefer one SS over the other
HELIX_ONLY  = [aa for aa in AA
               if CF_HELIX.get(aa, 1.0) >= 1.10 and CF_STRAND.get(aa, 1.0) < 1.10]
STRAND_ONLY = [aa for aa in AA
               if CF_STRAND.get(aa, 1.0) >= 1.10 and CF_HELIX.get(aa, 1.0) < 1.10]
COIL_PREF   = list("GPNDSR")   # known coil/breaker residues
print(f"Helix-only  ({len(HELIX_ONLY)}): {HELIX_ONLY}")
print(f"Strand-only ({len(STRAND_ONLY)}): {STRAND_ONLY}")

def _pick(pool, n=1):
    return [pool[i % len(pool)] for i in rng.integers(0, len(pool) * 1000, n)]

def helix_block():
    n = int(rng.integers(5, 16))
    s, l = [], []
    for _ in range(n):
        # 85% chance to pick exclusive helix former, rest any non-breaker
        aa = _pick(HELIX_ONLY)[0] if rng.random() < 0.85 else _pick(AA)[0]
        if aa in ('P', 'G'):           # hard stop
            s.append(aa); l.append('C'); break
        s.append(aa); l.append('H')
    return s, l

def strand_block():
    n = int(rng.integers(3, 10))
    s, l = [], []
    for j in range(n):
        # alternating pattern: odd positions get strong strand formers
        if j % 2 == 0:
            aa = _pick(STRAND_ONLY)[0] if rng.random() < 0.85 else _pick(AA)[0]
        else:
            aa = _pick(STRAND_ONLY + AA)[0]   # any, but biased toward strand
        if aa in ('P',):
            s.append(aa); l.append('C'); break
        s.append(aa); l.append('E')
    return s, l

def coil_block():
    n = int(rng.integers(2, 7))
    aas = _pick(COIL_PREF + AA, n)   # biased toward coil-preferring residues
    # force at least one breaker if long enough
    if n >= 3 and rng.random() < 0.6:
        aas[int(rng.integers(0, n))] = _pick(COIL_PREF)[0]
    return aas, ['C'] * n

def generate_one(min_len=40, max_len=100):
    seq, lab = [], []
    h_n = e_n = c_n = 0
    target = int(rng.integers(min_len, max_len + 1))
    while len(seq) < target:
        n = len(seq) or 1
        h_w = max(0, 0.33 - h_n / n)
        e_w = max(0, 0.33 - e_n / n)
        c_w = max(0, 0.34 - c_n / n)
        t = h_w + e_w + c_w + 1e-9
        r = rng.random()
        if   r < h_w / t: s, l = helix_block()
        elif r < (h_w + e_w) / t: s, l = strand_block()
        else: s, l = coil_block()
        rem = target - len(seq)
        seq.extend(s[:rem]); lab.extend(l[:rem])
        h_n += l[:rem].count('H')
        e_n += l[:rem].count('E')
        c_n += l[:rem].count('C')
    return "".join(seq), "".join(lab)


N = 400
seqs, labs = zip(*[generate_one() for _ in range(N)])
seqs, labs = list(seqs), list(labs)
total = sum(len(s) for s in seqs)
dist = {c: sum(l.count(c) for l in labs) / total for c in "HEC"}
print(f"\nCorpus: {N} seqs, {total} residues — H={dist['H']:.1%} E={dist['E']:.1%} C={dist['C']:.1%}")

# Grid search k
best_k, best_score = 7, 0.0
for k in [5, 7, 9, 11, 15]:
    p = KNNSSPredictor(n_neighbors=k, window_size=9)
    cv = p.cross_validate(seqs, labs, cv=5)
    flag = " ←" if cv['mean_q3'] > best_score else ""
    print(f"  k={k:2d}  Q3={cv['mean_q3']:.3f} ± {cv['std']:.3f}{flag}")
    if cv['mean_q3'] > best_score:
        best_score, best_k = cv['mean_q3'], k

print(f"\nBest k={best_k}  Q3={best_score:.3f} — training final model")
predictor = KNNSSPredictor(n_neighbors=best_k, window_size=9)
predictor.fit(seqs, labs)

save_path = os.path.join(os.path.dirname(__file__), "knn_ss.pkl")
predictor.save(save_path)
print(f"Saved → {save_path}")

for seq in ["AAAAAAAAAAAAAAAAAAAAAA",   # pure helix
            "VVVVVVVVVVVVVVVVVVVVVV",   # pure strand
            "AAAAAAAAAPAAAAAAAAAA",       # proline break
            "AAALLLAAAVVIYYVVICCC"]:      # mixed
    cf  = chou_fasman_predict(seq)
    knn = predictor.predict(seq)
    print(f"{seq}\n  CF : {cf}\n  KNN: {knn}")
