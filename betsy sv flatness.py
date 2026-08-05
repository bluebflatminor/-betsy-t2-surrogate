"""
Decisive follow-up: scatterers didn't change raw rank (both geometries hit the
counting ceiling). The remaining physical claim is that engineered disorder
FLATTENS the singular value spectrum -> more rank surviving at realistic
noise floors. Test: r_eff at multiple eps cutoffs, plus sv spectra.
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import json, time

rng = np.random.default_rng(11)
exec(open("/home/claude/betsy_rank_surrogate.py").read().split('def run_geometry')[0])

def solve_fields(with_scatterers, label):
    n2, scats = build_index(with_scatterers)
    F = np.zeros((Nf, N_read, N_in), dtype=complex)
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
        if kf % 10 == 0: print(f"  [{label}] {kf+1}/{Nf} t={time.time()-t0:.0f}s", flush=True)
    return F

def sv_profile(F):
    K = 300
    A_in = rng.standard_normal((N_in, K)); A_in /= np.linalg.norm(A_in, axis=0)
    feats = np.zeros((Nf*N_read, K))
    for k in range(Nf):
        Ek = F[k] @ A_in
        feats[k*N_read:(k+1)*N_read, :] = np.abs(Ek)**2
    feats /= (np.abs(feats).max(axis=0, keepdims=True) + 1e-30)
    s = np.linalg.svd(feats, compute_uv=False)
    s_rel = s/s[0]
    eps_list = [1e-1, 3e-2, 1e-2, 3e-3, 1e-3]
    reffs = {f"{e:g}": int((s_rel >= e).sum()) for e in eps_list}
    return reffs, s_rel[:90].tolist()

print("Integrable...")
F0 = solve_fields(False, "no-scat")
print("Disordered...")
F1 = solve_fields(True, "scat")

r0, s0 = sv_profile(F0)
r1, s1 = sv_profile(F1)
res = {"r_eff_vs_eps": {"integrable": r0, "disordered": r1},
       "sv_first90": {"integrable": [round(v,5) for v in s0],
                      "disordered": [round(v,5) for v in s1]}}
with open("/home/claude/sv_flatness_results.json","w") as f: json.dump(res,f,indent=1)
print(json.dumps(res["r_eff_vs_eps"], indent=1))
print("sv indices where rel-sv crosses 0.01:",
      "integrable", int(np.searchsorted(-np.array(s0), -0.01)),
      "| disordered", int(np.searchsorted(-np.array(s1), -0.01)))
