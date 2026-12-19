# AI Trajectory — PC-6703

- **Problem**: PC-6703 — *Angular-grid-free invariant-domain relativistic two-moment neutrino transport*
- **Contributor**: Bo Chen (University of Hong Kong, `@bochencs`)
- **Primary Model**: GPT-6 series (`xhigh`)
- **Harness**: Codex CLI (local analytical derivation, NumPy solver & seven verification suites including Garching supernova snapshot radial benchmarks, and two independent adversarial audits)
- **Trace file**: [`trace/session_trace.jsonl`](trace/session_trace.jsonl)
- **Sessions recorded**: 3 (`session_1_derivation`: 124 events; `session_2_review_a`: 19 events; `session_3_review_b`: 22 events)
- **Total events**: 165 (`assistant_message`: 4, `reasoning_summary`: 3, `tool_call`: 93, `tool_output`: 65)
- **UTC time span**: `2026-12-19T12:07:08.147Z` to `2026-12-19T13:33:55.750Z`

## Summary of Sessions

1. **Derivation, solver & verification (`session_1_derivation`, 124 events)**:
   - Constructed an angular-grid-free four-variable relativistic two-moment neutrino transport scheme (`PROOF.md`, `transport.py`) valid at arbitrary subluminal velocities, enforcing both lower and upper Pauli occupancy bounds in curved spacetime via six corrected rotation jumps, contractions of degree at most three, and an exact degree-two frequency correction, plus an arbitrary-rate stiff-collision step (§10).
   - Verified across seven suites (`verify.py`, `exact_cases.py`, `packet_check.py`, `sphere.py`, `collision.py`, `check_6703_pde.py`, `radial_reference.py`) covering rational tensor cases, angular packets, FLRW redshift, curved metric with shift, 226,800 moving-cell reconstructions, stiff collisions up to $10^{17}$, and 372 radial profiles from Garching's Tamborra et al. (2017) CCSN snapshot.
2. **Independent mathematical & numerical reviews (41 events across review sessions)**:
   - Completed two independent adversarial reviews (`AUDIT_PDE.md` and `AUDIT_LEAD.md`, including separate scalar verification of the radial closure errors).

## Privacy & Hygiene

The exported trace in `trace/session_trace.jsonl` contains only sanitized problem-specific derivation, verification, and audit events for PC-6703, with all local machine paths, credentials, unrelated tasks, and user/system wrapper prompts removed.
