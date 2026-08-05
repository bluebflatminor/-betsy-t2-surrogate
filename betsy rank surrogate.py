"""
Betsy rank-stacking surrogate — 2D frequency-domain Helmholtz solve.

WHAT THIS IS: a scaled 2D test of the core T2 hypothesis: that stacking
coupling matrices M(w_k) across a frequency sweep increases effective rank
r_eff in a cavity with scatterers (mixed/chaotic) vs. without (integrable).

WHAT THIS IS NOT: the T2 simulation. Wrong scale (tens of wavelengths, not
~20,000), 2D not 2.5D axisymmetric, no graphene dispersion, no gold Drude
model, no pre-registered noise-model epsilon. Results are directional
evidence about the MECHANISM only, never about Betsy's actual numbers.

Geometry: half-disk cavity (flat base = mirror, curved arc = wall),
dielectric interior n=2.4 (diamond-like), small uniform loss to model
finite Q. Dirichlet walls. Interior circular scatterers (n=1.44) optional.

Inputs:  N_in point sources spaced along the base (SLM-shaped injection
         surrogate). Readout: |E|^2 at N_read probes along the arc
         (photonic skin surrogate).

For each frequency k: solve (lap + k^2 n^2(x,y)) E = -S_j for each input j,
record intensity at probes -> M(w_k). Stack over frequencies -> SVD ->
r_eff at cutoff eps (fixed BEFORE looking at spectra, same value for both
geometries).
"""

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import json, time

rng = np.random.default_rng(7)

# ---------------- grid ----------------
L = 44.0            # domain width in vacuum wavelengths (lambda0 = 1)
H = 24.0            # domain height
h = 0.10            # grid step (10 pts per vacuum wavelength; ~4.2/wl in n=2.4 — coarse, noted)
nx, ny = int(L/h), int(H/h)
x = np.linspace(0, L, nx)
y = np.linspace(0, H, ny)
X, Y = np.meshgrid(x, y, indexing="ij")

CXc, CYc = L/2, 0.0     # center of half-disk on the base (y=0)
R = 20.0                # cavity radius in wavelengths

n_diamond = 2.4
n_scat = 1.44
loss = 0.004            # imaginary index -> finite Q surrogate

inside = ((X-CXc)**2 + (Y-CYc)**2 <= R**2) & (Y >= 0)

def build_index(with_scatterers, n_scatterers=24, scat_r=0.9, seed=3):
    n2 = np.ones((nx, ny), dtype=complex)          # outside: vacuum (irrelevant, walls are Dirichlet)
    n2[inside] = (n_diamond + 1j*loss)**2
    scat_list = []
    if with_scatterers:
        r2 = np.random.default_rng(seed)
        placed = 0
        while placed < n_scatterers:
            a = r2.uniform(0.15, np.pi-0.15)
            rr = r2.uniform(0.25*R, 0.88*R)
            sx, sy = CXc + rr*np.cos(a), rr*np.sin(a)
            if sy < 1.5: continue
            mask = ((X-sx)**2 + (Y-sy)**2 <= scat_r**2)
            n2[mask] = (n_scat + 1j*loss)**2
            scat_list.append((sx, sy))
            placed += 1
    return n2, scat_list

# ---------------- ports & probes ----------------
N_in = 12
in_x = np.linspace(CXc - 0.65*R, CXc + 0.65*R, N_in)
in_iy = int(0.8/h)                       # sources slightly above the base
in_ix = (in_x/h).astype(int)

N_read = 32
angles = np.linspace(0.06*np.pi, 0.94*np.pi, N_read)
probe_r = 0.985*R
pr_ix = ((CXc + probe_r*np.cos(angles))/h).astype(int)
pr_iy = ((probe_r*np.sin(angles))/h).astype(int)

# ---------------- frequency sweep ----------------
Nf = 40
# fractional sweep chosen so that k*R changes by ~ tens of linewidths (scaled analog of 50 GHz @ 193 THz)
k0s = 2*np.pi*np.linspace(1.000, 1.030, Nf)   # 3% sweep — scaled-up analog; noted as surrogate liberty

def interior_operator(n2, k0):
    """5-point Helmholtz on interior nodes only, Dirichlet elsewhere."""
    idx = -np.ones((nx, ny), dtype=int)
    ii, jj = np.where(inside)
    idx[ii, jj] = np.arange(len(ii))
    N = len(ii)
    rows, cols, vals = [], [], []
    inv_h2 = 1.0/h**2
    for d, (di, dj) in enumerate([(1,0),(-1,0),(0,1),(0,-1)]):
        ni, nj = ii+di, jj+dj
        ok = (ni>=0)&(ni<nx)&(nj>=0)&(nj<ny)
        nb = np.where(ok, idx[np.clip(ni,0,nx-1), np.clip(nj,0,ny-1)], -1)
        m = nb >= 0
        rows.append(idx[ii[m], jj[m]]); cols.append(nb[m]); vals.append(np.full(m.sum(), inv_h2))
    rows.append(np.arange(N)); cols.append(np.arange(N))
    vals.append(-4.0*inv_h2 + (k0**2)*n2[ii, jj])
    A = sp.csr_matrix((np.concatenate(vals),
                       (np.concatenate(rows), np.concatenate(cols))), shape=(N, N))
    return A, idx

def run_geometry(with_scatterers, label):
    n2, scats = build_index(with_scatterers)
    M_blocks = []
    t0 = time.time()
    for kf, k0 in enumerate(k0s):
        A, idx = interior_operator(n2, k0)
        lu = spla.splu(A.tocsc())
        B = np.zeros((A.shape[0], N_in), dtype=complex)
        for j in range(N_in):
            p = idx[in_ix[j], in_iy]
            if p >= 0: B[p, j] = 1.0/h**2
        E = lu.solve(B)
        Mk = np.zeros((N_read, N_in))
        for i in range(N_read):
            p = idx[pr_ix[i], pr_iy[i]]
            if p >= 0: Mk[i, :] = np.abs(E[p, :])**2
        # normalize each frequency block (detector AGC surrogate)
        Mk /= (Mk.max() + 1e-30)
        M_blocks.append(Mk)
        if kf % 10 == 0:
            print(f"  [{label}] freq {kf+1}/{Nf}  t={time.time()-t0:.0f}s", flush=True)
    return np.array(M_blocks), scats

EPS = 1e-3   # pre-registered singular-value cutoff (relative to sigma_1) — fixed before any spectra seen

def analyze(M_blocks, label):
    out = {"label": label}
    # rank scaling with Nf
    scaling = []
    for nf in [1, 2, 5, 10, 20, 30, 40]:
        Mtot = M_blocks[:nf].reshape(nf*N_read, N_in)
        s = np.linalg.svd(Mtot, compute_uv=False)
        reff = int((s/s[0] >= EPS).sum())
        scaling.append((nf, reff))
    out["rank_scaling"] = scaling
    # spectral correlation: mean corr between adjacent-frequency output vectors (input 0..N_in avg)
    cors = []
    for dk in range(1, 12):
        cs = []
        for j in range(N_in):
            for k in range(Nf-dk):
                a, b = M_blocks[k, :, j], M_blocks[k+dk, :, j]
                na, nb_ = np.linalg.norm(a), np.linalg.norm(b)
                if na > 0 and nb_ > 0:
                    cs.append(a @ b / (na*nb_))
        cors.append((dk, float(np.mean(cs))))
    out["spectral_corr_vs_step"] = cors
    return out

print("Running WITHOUT scatterers (integrable control)...")
Mb0, _ = run_geometry(False, "no-scat")
print("Running WITH scatterers (engineered disorder)...")
Mb1, scats = run_geometry(True, "scat")

res = {"grid": [nx, ny], "R_wavelengths": R, "N_in": N_in, "N_read": N_read,
       "Nf": Nf, "eps": EPS, "n_scatterers": len(scats),
       "no_scatterers": analyze(Mb0, "integrable"),
       "with_scatterers": analyze(Mb1, "disordered")}

with open("/home/claude/surrogate_results.json", "w") as f:
    json.dump(res, f, indent=1)
print(json.dumps(res, indent=1))
