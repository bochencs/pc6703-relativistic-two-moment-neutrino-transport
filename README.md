# PC-6703 — Angular-Grid-Free Relativistic Two-Moment Neutrino Transport with Exact Pauli Invariant-Domain Preservation and Global Symmetric Hyperbolicity

Solution package for OpenRSI Physics Commons problem **PC-6703**:
*Relativistic two-moment neutrino transport preserving Pauli occupancy bounds without angular discretization.*

- **Author**: Bo Chen (University of Hong Kong, `@bochencs`)
- **Result**: **Complete angular-grid-free four-variable scheme (no angular mesh or quadrature in the solver) valid at arbitrary subluminal velocities in curved spacetime, provably preserving exact lower and upper Pauli occupancy bounds under explicit CFL and collision conditions (plus an arbitrary-rate stiff-collision step), globally symmetric hyperbolic with discrete entropy-metric $L^2$-contraction for constant-state frozen-coefficient spatial streaming via the closed-form weighted Fermi–Dirac maximum-entropy ($M_1$-FD) closure, validated on 8 verification suites and 372 radial locations of Garching's Tamborra et al. (2017) CCSN snapshot.**

## Main Construction

Compared with prior continuum-domain ([#373](https://github.com/OpenRSI-Foundation/physics-commons/issues/373)) and angular-cell ([#451](https://github.com/OpenRSI-Foundation/physics-commons/issues/451)) contributions, this scheme evolves **four real numbers per space-energy cell** with **no angular mesh or angular quadrature inside the solver** (`PROOF.md`, `transport.py`):
- **Default globally symmetric hyperbolic $M_1$-FD closure (`closure='maxent'`, §2.2)**: maximizes the weighted Fermi–Dirac entropy $\mathcal H_W[f]=-\langle W(n)[f\ln f+(1-f)\ln(1-f)]\rangle$ subject to $\langle W(n)lf\rangle=U$. Evaluated in closed form via 1D logistic Taylor series ($r\le 1$) and Cohen–Villegas–Zagier polylogarithms $\operatorname{Li}_{1..4}$ ($r>1$) with exact boundary cap detection (§2.1). Provably symmetric hyperbolic ($G_U=D_\alpha U\succ 0$, real characteristic coordinate speeds in $[\min_n(A^s/W),\,\max_n(A^s/W)]$, reducing to $[-1,1]$ in a physical orthonormal frame) and $L^2$-contractive in the entropy metric $G_U$ for the constant-state, frozen-coefficient spatial Lax–Friedrichs streaming update under its spatial CFL bound (9) (with explicit scope note on rotating tetrads with $C'\ne 0$).
- **Explicit legacy comparison (`closure='affine_cap'`, §2.3 & §7.2)**: retains the earlier affine/cap interpolation option and explicitly documents its loss of hyperbolicity (complex characteristic pair $-0.5280777272 \pm 0.0270330046\,i$ and growing Fourier modes under CFL-scaled refinement at the boosted interior state $v=(0,0,12/13)$, $(m,j)=(1/20,19/1000,0,329/32500)$, $s=(4/5,0,-3/5)$).
- Uses a corrected set of six rotation jumps on test functions, contractions of degree at most three, and a degree-two frequency correction enforcing the exact geometric identity—including the upper Pauli bound—in changing geometry and moving fluids at arbitrary subluminal speed.
- Provides explicit CFL and collision conditions (§§2–6) plus an alternative implicit/frozen-collision step valid at arbitrary collision rates (§10, requiring only the streaming CFL bound).
- Validated on 189 finite-optical-depth emitting-sphere cases (§9, where zero-parameter `maxent` achieves mean Frobenius errors `0.02685`/`0.02531` and max `0.29134`/`0.24896`, improving on all three legacy $\lambda\in\{0,0.5,1\}$ choices) and on 372 radial locations from Garching's public Tamborra et al. (2017) CCSN snapshot (`radial_moments.csv`, `maxent` mean radial $K,L$ errors `0.00809` and `0.00831` times number density).

## Verification & Reproducibility

- Two independent adversarial reviews: [`AUDIT_PDE.md`](AUDIT_PDE.md) and [`AUDIT_LEAD.md`](AUDIT_LEAD.md).
- Eight offline verification suites (`REPLAY.sh` — all **PASS** with `python3 -B -W error`):
  - `verify.py`: curved-metric Hamiltonian comparison, random/interior $M_1$-FD/thin-cap/vacancy errors, 20-step strong-gravity evolution, and 3D moving-fluid convergence on both a **non-affine** exact $M_1$-FD conformal Killing solution ($40.3\%$ non-affine cells) and the legacy affine solution.
  - `hyperbolicity_test.py`: reproduces the legacy complex pair & growing Fourier modes (`21.8x` linearized; `1.0 -> 1.075` nonlinear), verifies `maxent` real characteristic speeds in $[\min_n(A^s/W),\,\max_n(A^s/W)]$, constant-state frozen-coefficient 1D/3D spatial streaming contraction $\|\hat S(\boldsymbol\theta)\|_2\le 1$ across 2,000 boosted interior states (`|v|<=0.99`), first-order CFL-scaled non-affine self-convergence (`order 0.918 -> 0.957 -> 0.977`), monotonic nonlinear contraction (`1.0 -> 0.955 -> 0.918`), the lapse-2 coordinate-speed check ($\pm 2/\sqrt{3}\in[-2,2]$), and the rotating-tetrad scope check (`1.005125` frozen-$G_U^{-1}$ amplification with preserved Pauli realizability).
  - `exact_cases.py`, `packet_check.py`, `sphere.py`: rational tensor cases, separate angular packets, 189 reference closures (`maxent` + legacy $\lambda=0,0.5,1$), and homogeneous cones.
  - `collision.py`: 226,800 moving-cell cases and stiff collisions up to $10^{16}/\Delta t$.
  - `check_6703_pde.py`: FLRW redshift (`-0.3`, `+0.6`, max error `2.22e-16`) and 1,500 legacy mixed cap rank checks (`<= 2.22e-16`).
  - `radial_reference.py`: 372 radial locations across `maxent` (`max res/J = 4.56e-14`) and 3 legacy closures (`scalar vs tensor <= 8.55e-16`).

```bash
shasum -a 256 -c SHA256SUMS.txt
bash REPLAY.sh
```

## AI Trajectory

See [`AI_TRAJECTORY.md`](AI_TRAJECTORY.md) and [`trace/session_trace.jsonl`](trace/session_trace.jsonl) (165 sanitized events across 3 sessions: `session_1_derivation`: 124 events; `session_2_review_a`: 19 events; `session_3_review_b`: 22 events).
