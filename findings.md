# FINDINGS — Betsy Rank-Stacking Surrogate

**Status:** Preliminary. Single execution, AI-generated, not independently
replicated. Treat every number below as an instrument reading awaiting
verification, not a result.

**Setup common to all runs:** 2D frequency-domain Helmholtz solve
(finite-difference, sparse LU) of a half-disk cavity — flat base as mirror
plane, curved Dirichlet wall, dielectric interior n = 2.4 with small uniform
loss as a finite-Q surrogate. Radius 20 vacuum wavelengths. N_in = 12 input
ports along the base, N_read = 32 intensity probes along the arc, N_f = 40
frequency steps spanning a ~3% fractional sweep. Disordered variant adds 24
circular dielectric scatterers (n = 1.44) in the interior. Pre-registered
singular-value cutoff ε = 10⁻³ relative to σ₁, fixed before any spectra
were examined and applied identically to both geometries.

---

## Run 1 — Single-port excitation: the N_input ceiling

**Question:** With the coupling matrix built exactly as §7.5.2 of the
concept document specifies — one column per input port — does frequency
stacking raise effective rank?

**Result:** No. r_eff = 12 = N_in at every N_f from 1 to 40, for both the
integrable and the disordered geometry.

**Interpretation:** This is linear algebra, not wave physics. M_total has
shape (N_f · N_read) × N_in; stacking frequencies adds rows and can never
raise rank above N_in. The §7.6 rank-scaling hypothesis (slope 8–15 per
frequency step) is impossible *as formulated* unless the effective input
dimension is large. The concept document needs one clarifying paragraph
pinning down what physically constitutes N_input (SLM wavefront channels,
honeycomb cell configuration, or otherwise), because the kill condition's
reachability depends on it before any cavity physics enters.

---

## Run 2 — Superposed inputs with intensity detection: the quadratic lift

**Question:** Intensity detection is quadratic in the field. If inputs are
excited in superposition (as an SLM actually does), the feature space spans
field products. Does that lift the ceiling?

**Result:** Yes, exactly as the algebra predicts. With random input
superpositions over the same 12 ports, r_eff rose 12 → 78, saturating at
precisely N_in(N_in + 1)/2 = 78 within ~5 frequency steps. Identical for
both geometries.

**Interpretation:** r_eff > 50 is achievable in principle with modest input
counts (any N_in ≥ 10 clears 50 at the quadratic ceiling). But this cuts
both ways: at a loose noise cutoff, clearing the kill threshold is close to
a *counting identity* — min(N_f · N_read, quadratic input ceiling) — rather
than a statement about cavity physics. This sharpens why the concept
document's ε pre-registration from a real noise model is the load-bearing
step: the physically meaningful question is how much rank survives at the
true noise floor, not how much exists at machine precision.

---

## Run 3 — Scatterers vs no scatterers: a null result

**Question:** Does engineered disorder (the Berry-Robnik premise) improve
effective rank or singular-spectrum conditioning?

**Result:** No measurable difference in this surrogate. At cutoffs from
10⁻³ up to a harsh 10⁻¹ (a 10% noise floor), r_eff for integrable vs
disordered was 78/78, 78/78, 78/78, 74/75, 27/28. The singular-value
spectra are near-identical.

**Interpretation — read carefully before treating this as a kill:**
The surrogate's fractional frequency sweep (~3%) is more than 100× wider
than Betsy's real one (50 GHz at 193 THz ≈ 0.026%). At this width,
frequency diversity alone is so abundant that it saturates the available
rank in either geometry, drowning any scatterer contribution. The
hypothesis this leaves standing — now the sharpest open question for T2 —
is that **scatterers matter precisely when frequency diversity is scarce**,
i.e., in Betsy's actual regime. Alternatively, the disorder benefit may be
genuinely smaller than the concept document assumes. This surrogate cannot
distinguish those possibilities.

---

## What this changes about T2

The decisive T2 question is reframed. Not primarily "does r_eff exceed 50"
— which the quadratic lift makes nearly automatic at generous cutoffs — but:

1. **At the true 0.026% fractional sweep and realistic loaded Q, is
   Δf_corr small enough that 50 frequency steps are genuinely
   decorrelated?** (§7.5.4 of the concept document.)
2. **When frequency diversity is scarce, do scatterers rescue the rank?**
   This is the Berry-Robnik premise's real test, and this surrogate could
   not reach it.
3. **How much rank survives at the pre-registered noise ε** derived from
   the §7.8 noise budget — the only cutoff at which the kill condition is
   physically meaningful.

## Known limitations of the surrogate

- 2D, not 2.5D axisymmetric; no hemispherical mode structure.
- ~20 wavelength radius vs ~20,000 for the real cavity; mode density is
  qualitatively different.
- Grid resolution ~4 points per wavelength inside the dielectric — coarse;
  no convergence sweep was performed.
- No graphene surface conductivity, no dispersive gold, no honeycomb
  modulation layer; loss is a uniform imaginary index.
- Fractional sweep ~100× the realistic value (see Run 3).
- Random input ensemble K = 300; per-column AGC normalization is a crude
  detector surrogate.
- Single execution of each script; no independent replication.

Any one of these could qualitatively change a conclusion. That is why they
are listed.
