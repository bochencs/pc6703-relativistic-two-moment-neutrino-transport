# PC-6703 — Angular-Grid-Free Relativistic Two-Moment Neutrino Transport with Exact Pauli Invariant-Domain Preservation

Solution package for OpenRSI Physics Commons problem **PC-6703**:
*Relativistic two-moment neutrino transport preserving Pauli occupancy bounds without angular discretization.*

- **Author**: Bo Chen (University of Hong Kong, `@bochencs`)
- **Result**: **Complete angular-grid-free four-variable scheme (no angular mesh or quadrature in the solver) valid at arbitrary subluminal velocities in curved spacetime, provably preserving exact lower and upper Pauli occupancy bounds under explicit CFL and collision conditions (plus an arbitrary-rate stiff-collision step), validated on 7 verification suites and 372 radial locations of Garching's Tamborra et al. (2017) CCSN snapshot.**

## Main Construction

Compared with prior continuum-domain ([#373](https://github.com/OpenRSI-Foundation/physics-commons/issues/373)) and angular-cell ([#451](https://github.com/OpenRSI-Foundation/physics-commons/issues/451)) contributions, this scheme evolves **four real numbers per space-energy cell** with **no angular mesh or angular quadrature inside the solver** (`PROOF.md`, `transport.py`):
- Uses a corrected set of six rotation jumps on test functions, contractions of degree at most three, and a degree-two frequency correction enforcing the exact geometric identity—including the upper Pauli bound—in changing geometry and moving fluids at arbitrary subluminal speed.
- Provides explicit CFL and collision conditions (§§2–6) plus an alternative implicit/frozen-collision step valid at arbitrary collision rates (§10, requiring only the streaming CFL bound).
- Validated on 372 radial locations from Garching's public Tamborra et al. (2017) CCSN snapshot (`radial_moments.csv`): mean absolute radial pressure and third-moment errors of `0.00743` and `0.00689` times number density (one-group angular errors; finite-optical-depth benchmark in §9 reaches Frobenius errors `0.34009` and `0.27396`, honestly reported alongside scope limits).

## Verification & Reproducibility

- Two independent adversarial reviews: [`AUDIT_PDE.md`](AUDIT_PDE.md) and [`AUDIT_LEAD.md`](AUDIT_LEAD.md).
- Seven offline verification suites (`REPLAY.sh` — all **PASS**):
  - `verify.py`: curved-metric Hamiltonian comparison, random/affine/thin cap errors (`~6e-16`), and moving-fluid manufactured solution.
  - `exact_cases.py`, `packet_check.py`, `sphere.py`: rational tensor cases, separate angular packets, 189 reference closures, and homogeneous cones.
  - `collision.py`: 226,800 moving-cell cases (max reconstruction error `8.88e-16`) and stiff collisions up to $10^{17}$ (max error `1.39e-14`).
  - `check_6703_pde.py`: FLRW redshift (`-0.3`, `+0.6`, max error `2.22e-16`) and 1,500 mixed cap rank checks (`<= 2.22e-16`).
  - `radial_reference.py`: 372 radial locations across 3 closures and 4 components (`scalar vs tensor <= 8.55e-16`).

```bash
shasum -a 256 -c SHA256SUMS.txt
bash REPLAY.sh
```

## AI Trajectory

See [`AI_TRAJECTORY.md`](AI_TRAJECTORY.md) and [`trace/session_trace.jsonl`](trace/session_trace.jsonl) (165 sanitized events across 3 sessions: `session_1_derivation`: 124 events; `session_2_review_a`: 19 events; `session_3_review_b`: 22 events).
