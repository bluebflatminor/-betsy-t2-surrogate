"""
Follow-up: does intensity (|E|^2) readout of SUPERPOSED inputs lift r_eff
past the linear ceiling N_in?

Linear ceiling: single-port columns -> rank(M_total) <= N_in = 12, regardless
of Nf (demonstrated in previous run, both geometries).

Quadratic hypothesis: readout intensity for input vector a is
  I_i(w) = | sum_j a_j E_ij(w) |^2  = sum_{j,l} a_j a_l* E_ij E_il*
i.e. features live in the space of field products -> ceiling ~ N_in(N_in+1)/2
real dofs (78 for N_in=12) per... but note: still bounded by the number of
independent E_ij products the cavity actually provides, which is where
scatterers and frequency diversity should matter.

Method: re-solve fields per port per frequency (same solver), store complex
fields at probes. Then draw K random real input vectors, build intensity
feature vectors of length Nf*N_read, SVD over the ensemble, r_eff at the
same pre-registered eps. Compare integrable vs disordered, and rank vs Nf.
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import json, time

rng = np.random.default_rng(11)
exec(open("/home/claude/betsy_rank_surrogate.py").read().split('def run_geometry')[0])  # reuse grid/ports/ops

def solve_fields(with_scatterers, label):
    n2, scats = build_index(with_scatterers)
    F = np.zeros((Nf, N_read, N_in), dtype=complex)   # complex field at probes
    t0 = time.time()
    for kf, k0 in enumerate(k0s):
        A, idx = interior_operator(n2, k0)
        lu = spla.splu(A.tocsc())
        B = np.zeros((A.shape[0], N_in), dtype=complex)
        for j in range(N_in):
            p = idx[in_ix[j], in_iy]
            if p >= 0: B[p, j] = 1.0/h**2
        E = lu.solve(B)
        for i in range(N_read):
            p = idx[pr_ix[i], pr_iy[i]]
            if p >= 0: F[kf, i, :] = E[p, :]
        if kf % 10 == 0:
            print(f"  [{label}] {kf+1}/{Nf} t={time.time()-t0:.0f}s", flush=True)
    return F

EPS = 1e-3
K = 300  # random input ensemble size

def quad_rank(F, label):
    out = {"label": label}
    A_in = rng.standard_normal((N_in, K))            # real SLM-like amplitude patterns
    A_in /= np.linalg.norm(A_in, axis=0)
    scaling = []
    for nf in [1, 2, 5, 10, 20, 30, 40]:
        feats = np.zeros((nf*N_read, K))
        for k in range(nf):
            Ek = F[k] @ A_in                          # (N_read, K) complex
            feats[k*N_read:(k+1)*N_read, :] = np.abs(Ek)**2
        # normalize per-column (AGC surrogate)
        feats /= (np.abs(feats).max(axis=0, keepdims=True) + 1e-30)
        s = np.linalg.svd(feats, compute_uv=False)
        reff = int((s/s[0] >= EPS).sum())
        scaling.append((nf, reff))
    out["quad_rank_scaling"] = scaling
    out["ceilings"] = {"linear_Nin": N_in,
                      "quadratic_NinNin1_2": N_in*(N_in+1)//2,
                      "readout_rows_at_Nf40": 40*N_read,
                      "ensemble_K": K}
    return out

print("Solving fields, integrable geometry...")
F0 = solve_fields(False, "no-scat")
print("Solving fields, disordered geometry...")
F1 = solve_fields(True, "scat")

res = {"no_scatterers": quad_rank(F0, "integrable"),
       "with_scatterers": quad_rank(F1, "disordered"),
       "eps": EPS}
with open("/home/claude/quadratic_results.json", "w") as f:
    json.dump(res, f, indent=1)
print(json.dumps(res, indent=1))
