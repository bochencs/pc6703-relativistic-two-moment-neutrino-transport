"""Hyperbolicity, discrete L2 stability, and CFL-scaled non-affine refinement tests.

Reproduces the loss of hyperbolicity and growing Fourier modes of the legacy
affine/cap closure at the boosted interior state v=(0,0,12/13),
(m,j)=(1/20,19/1000,0,329/32500), s=(4/5,0,-3/5), and verifies global symmetric
hyperbolicity, discrete entropy-metric L2 stability, and stable CFL-scaled
refinement for the default weighted Fermi-Dirac maximum-entropy (M1-FD) closure.
"""
import time
import numpy as np
import transport as tr
from verify import frame, now, vmax


def exact_referee_setup():
    v = np.array([0.0, 0.0, 12.0 / 13.0])
    s = np.array([4.0 / 5.0, 0.0, -3.0 / 5.0])
    u_norm = np.array([1.0 / 20.0, 19.0 / 1000.0, 0.0, 329.0 / 32500.0])
    e = frame(np.array(1.0), np.zeros(3), np.ones(3), v)
    W = tr.coeff(e, 0)
    A = np.stack([tr.coeff(e, j) for j in (1, 2, 3)], axis=0)
    As = s @ A
    P = tr.Poly(As[0], As[1:])
    U0 = u_norm * W[0]
    return v, s, u_norm, e, W, As, P, U0


def fd_jacobians(U0, W, P, closure, dilute=0.5, eps=1e-7):
    JF = np.zeros((4, 4))
    JU = np.zeros((4, 4))
    for k in range(4):
        dU = np.zeros(4)
        dU[k] = eps * W[0]
        up = tr.reconstruct(U0 + dU, W, closure=closure, dilute=dilute)
        um = tr.reconstruct(U0 - dU, W, closure=closure, dilute=dilute)
        JF[:, k] = (P.apply(up) - P.apply(um)) / (2.0 * eps * W[0])
        JU[:, k] = (tr.vector(*up[:2]) - tr.vector(*um[:2])) / (2.0 * eps * W[0])
    return JF, JU


def test_referee_state():
    print("=== 1. Referee interior state characteristic & Fourier analysis ===", now())
    v, s, u_norm, _, W, As, P, U0 = exact_referee_setup()
    a_bound = P.bound()
    w_min = W[0] - tr.norm(W[1:])

    # Verify the stated physical occupation witness f = 0.43 on n_x >= 0.9, 0.03 elsewhere
    h_w = (1.0 - 0.9) / 2.0  # 0.05
    cap_w = tr.cap(np.array(h_w), np.array([1.0, 0.0, 0.0]))
    iso_w = tr.affine(np.array(0.03), np.zeros(3))
    wit = tuple(0.40 * c + i for c, i in zip(cap_w, iso_w))
    U_wit = tr.weighted(W, wit)
    assert vmax(U_wit - U0) < 1e-15

    # Legacy affine/cap closure (dilute=0.5 and dilute=0.0)
    for dil in (0.5, 0.0):
        JF_old, JU_old = fd_jacobians(U0, W, P, closure='affine_cap', dilute=dil)
        eigs_old = np.linalg.eigvals(JF_old)
        max_im = float(np.max(np.abs(eigs_old.imag)))
        idx_im = int(np.argmax(eigs_old.imag))
        print(f"Legacy affine_cap (dilute={dil}): complex pair = "
              f"{eigs_old[idx_im].real:.10f} +/- {eigs_old[idx_im].imag:.10f} i")
        assert abs(eigs_old[idx_im].real - (-0.5280777272)) < 2e-6
        assert abs(eigs_old[idx_im].imag - 0.0270330046) < 2e-6

    # Default repaired M1-FD closure (analytical + FD cross-check)
    M_new, alp_new = tr.reconstruct_maxent(U0, W, return_alpha=True)
    res_new = vmax(tr.weighted(W, M_new) - U0)
    G_U, G_F, G_1, J_ana = tr.maxent_jacobians(alp_new, W, As)
    JF_new, JU_new = fd_jacobians(U0, W, P, closure='maxent')
    assert res_new < 1e-14
    assert vmax(J_ana - JF_new) < 1e-8
    assert vmax(G_1 @ np.linalg.inv(G_U) - JU_new) < 1e-8

    eig_GU = np.linalg.eigvalsh(G_U)
    assert eig_GU[0] > 0.0
    # Symmetrized characteristic matrix G_U^{-1/2} G_F G_U^{-1/2}
    vals_u, vecs_u = np.linalg.eigh(G_U)
    inv_sqrt = (vecs_u / np.sqrt(vals_u)) @ vecs_u.T
    sqrt_u = (vecs_u * np.sqrt(vals_u)) @ vecs_u.T
    sym_J = inv_sqrt @ G_F @ inv_sqrt
    eigs_new = np.linalg.eigvalsh(sym_J)
    eigs_raw = np.linalg.eigvals(J_ana)
    assert np.max(np.abs(eigs_raw.imag)) < 1e-13
    assert np.all((eigs_new >= -1.0) & (eigs_new <= 1.0))
    print(f"Repaired maxent (M1-FD): alpha = {alp_new}, res = {res_new:.2e}, "
          f"min eig(G_U) = {eig_GU[0]:.6f}")
    print(f"Repaired maxent real eigenvalues: {np.round(eigs_new, 8)} (max |imag| = {np.max(np.abs(eigs_raw.imag)):.2e})")

    # Linearized CFL-scaled Fourier amplification factor at CFL=0.9, T=20, k=1
    JF_old, JU_old = fd_jacobians(U0, W, P, closure='affine_cap', dilute=0.5)
    CFL = 0.9
    nu = CFL * w_min / (2.0 * a_bound)
    T = 20.0
    print(f"\nLinearized Lax-Friedrichs Fourier amplification (CFL={CFL}, T={T}, k=1):")
    print(f"{'N':>6s} {'steps':>8s} {'rho_old':>14s} {'amp_old(T)':>14s} {'rho_new':>14s} {'||S_new||_2':>14s} {'amp_new(T)':>14s}")
    max_amp_old = 0.0
    for N in (64, 128, 256, 512, 1024, 2048):
        dt = nu / N
        nsteps = int(round(T / dt))
        th = 2.0 * np.pi / N
        G_old = np.eye(4) - nu * (1j * np.sin(th) * JF_old + a_bound * (1.0 - np.cos(th)) * JU_old)
        G_new = np.eye(4) - nu * (1j * np.sin(th) * J_ana + a_bound * (1.0 - np.cos(th)) * (G_1 @ np.linalg.inv(G_U)))
        S_new = sqrt_u @ (inv_sqrt @ inv_sqrt @ G_new.T).T @ inv_sqrt  # Wait: G_U^{1/2} (G_U^{-1} G_hat_alpha) G_U^{-1/2}
        # Exact symmetrizer in dual variables: S_hat = G_U^{-1/2} (G_U - nu*(i*sin(th)*G_F + a*(1-cos(th))*G_1)) G_U^{-1/2}
        S_dual = np.eye(4) - nu * (1j * np.sin(th) * (inv_sqrt @ G_F @ inv_sqrt)
                                   + a_bound * (1.0 - np.cos(th)) * (inv_sqrt @ G_1 @ inv_sqrt))
        rho_old = float(np.max(np.abs(np.linalg.eigvals(G_old))))
        rho_new = float(np.max(np.abs(np.linalg.eigvals(G_new))))
        snorm = float(np.linalg.norm(S_dual, 2))
        amp_old = rho_old ** nsteps
        amp_new = rho_new ** nsteps
        max_amp_old = max(max_amp_old, amp_old)
        print(f"{N:6d} {nsteps:8d} {rho_old:14.10f} {amp_old:14.6e} {rho_new:14.10f} {snorm:14.10f} {amp_new:14.6e}")
        assert rho_new <= 1.0 + 1e-13
        assert snorm <= 1.0 + 1e-13
        assert amp_new <= 1.0 + 1e-10
    assert max_amp_old > 20.0  # Legacy closure amplifies by >21x at N=2048!


def test_global_hyperbolicity_sweep():
    print("\n=== 2. Global hyperbolicity & discrete L2-stability sweep (2,000 boosted states) ===", now())
    rng = np.random.default_rng(20261221)
    n_states = 2000
    # Boost velocities up to |v| = 0.99
    v_dir = rng.normal(size=(n_states, 3))
    v_dir /= tr.norm(v_dir)[:, None]
    speeds = rng.uniform(0.0, 0.99, size=(n_states, 1))
    v = v_dir * speeds
    # Random interior M1-FD parameters covering dilute, degenerate, mild, and sharp beams
    # (kept strictly inside float64 interior so 0 < m < 1 and D_alpha U > 0 in binary64)
    r_mag = 10.0 ** rng.uniform(-3.0, 1.4, size=n_states)
    x0 = rng.uniform(-1.1, 1.1, size=n_states)
    a0 = np.clip(-r_mag * x0, -18.0, 18.0)
    e_dir = rng.normal(size=(n_states, 3))
    e_dir /= tr.norm(e_dir)[:, None]
    alpha_true = np.concatenate((a0[:, None], r_mag[:, None] * e_dir), axis=-1)

    M_true, _, _, _ = tr.fd_tensors(alpha_true)
    # Build exact Lorentz tetrad for each velocity
    e_mat = frame(np.ones(n_states), np.zeros((n_states, 3)), np.ones((n_states, 3)), v)
    W = tr.coeff(e_mat, 0)
    U = tr.weighted(W, M_true)

    t0 = time.perf_counter()
    M_rec, alp_rec = tr.reconstruct_maxent(U, W, return_alpha=True)
    elapsed = time.perf_counter() - t0
    max_res = vmax(tr.weighted(W, M_rec) - U)

    # Random unit propagation direction s for each state
    s = rng.normal(size=(n_states, 3))
    s /= tr.norm(s)[:, None]
    A_all = np.stack([tr.coeff(e_mat, j) for j in (1, 2, 3)], axis=-2)  # (n, 3, 4)
    As = np.einsum('ni,nij->nj', s, A_all)
    G_U, G_F, G_1, J_U = tr.maxent_jacobians(alp_rec, W, As)

    min_eig_GU = np.inf
    max_imag = 0.0
    max_speed = 0.0
    max_snorm = 0.0
    a_bounds = np.abs(As[:, 0]) + tr.norm(As[:, 1:])
    w_mins = W[:, 0] - tr.norm(W[:, 1:])
    nus = 0.95 * w_mins / (2.0 * a_bounds)
    thetas = (0.05, 0.5, 1.5, np.pi)

    for i in range(n_states):
        vals_u, vecs_u = np.linalg.eigh(0.5 * (G_U[i] + G_U[i].T))
        min_eig_GU = min(min_eig_GU, float(vals_u[0]))
        assert vals_u[0] > 0.0
        inv_s = (vecs_u / np.sqrt(vals_u)) @ vecs_u.T
        sym_F = inv_s @ (0.5 * (G_F[i] + G_F[i].T)) @ inv_s
        sym_1 = inv_s @ (0.5 * (G_1[i] + G_1[i].T)) @ inv_s
        eigs = np.linalg.eigvalsh(sym_F)
        eigs_raw = np.linalg.eigvals(J_U[i])
        max_imag = max(max_imag, float(np.max(np.abs(eigs_raw.imag))))
        max_speed = max(max_speed, float(np.max(np.abs(eigs))))
        for th in thetas:
            S_mat = np.eye(4) - nus[i] * (1j * np.sin(th) * sym_F + a_bounds[i] * (1.0 - np.cos(th)) * sym_1)
            max_snorm = max(max_snorm, float(np.linalg.norm(S_mat, 2)))

    print(f"2,000 boosted interior states (|v|<=0.99) solved in {elapsed*1e3:.1f} ms:")
    print(f"  max weighted residual = {max_res:.3e}")
    print(f"  min eig(D_alpha U)    = {min_eig_GU:.3e} (> 0)")
    print(f"  max |imag(eig)|       = {max_imag:.3e}")
    print(f"  max |characteristic|  = {max_speed:.8f} (<= 1)")
    print(f"  max ||S_dual(th)||_2  = {max_snorm:.12f} (<= 1 at CFL=0.95)")
    assert max_res < 5e-13
    assert min_eig_GU > 0.0
    assert max_imag < 1e-11
    assert max_speed <= 1.0 + 1e-12
    assert max_snorm <= 1.0 + 1e-12


def test_nonlinear_cfl_refinement():
    print("\n=== 3. Nonlinear 1D streaming CFL-scaled refinement around referee state ===", now())
    v, s, u_norm, e, W, As, P, U0 = exact_referee_setup()
    a_bound = P.bound()
    w_min = W[0] - tr.norm(W[1:])
    CFL = 0.8
    nu = CFL * w_min / (2.0 * a_bound)

    # Rotate spatial axes so x-axis aligns with s=(4/5, 0, -3/5):
    # e_rot has spatial coordinate x' = s.x, so coeff(e_rot, 1) == As!
    # Build orthonormal matrix R with row 0 = s, row 1 = (0,1,0), row 2 = s x (0,1,0)
    r0 = s
    r1 = np.array([0.0, 1.0, 0.0])
    r2 = np.cross(r0, r1)
    R = np.stack((r0, r1, r2), axis=0)
    e_rot = e.copy()
    e_rot[:, 1:] = e[:, 1:] @ R.T
    assert vmax(tr.coeff(e_rot, 0) - W) < 1e-15
    assert vmax(tr.coeff(e_rot, 1) - As) < 1e-15

    # Smooth non-affine wave perturbation around the referee's exact state U0 (amp = 2e-3)
    # Using the exact unstable eigenvector direction of the legacy closure so any
    # non-hyperbolic instability is directly excited!
    JF_old, _ = fd_jacobians(U0, W, P, closure='affine_cap', dilute=0.5)
    vals, vecs = np.linalg.eig(JF_old)
    ev = vecs[:, int(np.argmax(vals.imag))].real
    ev /= np.linalg.norm(ev)

    # Entropy metric G_U^{-1} at U0 for exact L2-stability norm verification
    _, alp0 = tr.reconstruct_maxent(U0, W, return_alpha=True)
    G_U0, _, _, _ = tr.maxent_jacobians(alp0, W, As)
    G_U0_inv = np.linalg.inv(G_U0)
    def entropy_norm(dU):
        return float(np.sqrt(np.mean(np.einsum('ni,ij,nj->n', dU, G_U0_inv, dU))))

    T = 0.25
    results = {}
    print(f"Smooth non-affine wave around referee state (T={T}, CFL={CFL}):")
    for N in (32, 64, 128, 256, 512):
        dx = 1.0 / N
        dt = nu * dx
        nsteps = int(round(T / dt))
        dt = T / nsteps
        xc = (np.arange(N) + 0.5) * dx
        U = U0[None, :] + (2e-3 * W[0]) * np.sin(2.0 * np.pi * xc)[:, None] * ev[None, :]
        mass0 = float(np.sum(U[:, 0]) * dx)
        e0_norm = entropy_norm(U - U0[None, :])

        # Run exact Lax-Friedrichs streaming step (same stencil as transport.step along x')
        W_b = np.broadcast_to(W, U.shape)
        for _ in range(nsteps):
            u = tr.reconstruct(U, W_b, closure='maxent')
            right = tuple(np.roll(x, -1, axis=0) for x in u[:3])
            F = 0.5 * (P.apply(u) + P.apply(right) + a_bound * (tr.vector(*u[:2]) - tr.vector(*right[:2])))
            U = U - (dt / dx) * (F - np.roll(F, 1, axis=0))
        u_end = tr.reconstruct(U, W_b, closure='maxent')
        max_res_step = vmax(tr.weighted(W_b, u_end) - U)
        mass1 = float(np.sum(U[:, 0]) * dx)
        e1_norm = entropy_norm(U - U0[None, :])
        results[N] = U
        print(f"  N={N:3d} (steps={nsteps:5d}): ||dU(T)||_GU / ||dU(0)||_GU = {e1_norm/e0_norm:.6f}, "
              f"mass err = {abs(mass1-mass0)/mass0:.2e}, end res = {max_res_step:.2e}")
        assert e1_norm <= e0_norm + 1e-12
        assert abs(mass1 - mass0) / mass0 < 1e-13
        assert max_res_step < 5e-14

    # Check Cauchy self-convergence rate under CFL-scaled refinement
    print("\nCauchy L1 self-convergence under CFL-scaled refinement (maxent):")
    prev = None
    for N in (32, 64, 128, 256):
        U_coarse = results[N]
        U_fine = 0.5 * (results[2 * N][0::2] + results[2 * N][1::2])
        diff = float(np.mean(np.abs(U_fine - U_coarse) / W[0]))
        rate = np.log2(prev / diff) if prev is not None else float('nan')
        print(f"  N={N:3d} -> {2*N:3d}: mean L1 diff = {diff:.6e}" + (f" (order = {rate:.3f})" if prev is not None else ""))
        if prev is not None:
            assert rate > 0.85
        prev = diff

    # Direct nonlinear mode-growth test at k=1, T=1.0, N=256 (CFL=0.9) initialized in the exact
    # unstable eigenmode of the legacy closure:
    # - Legacy affine_cap grows strictly from t=0 -> T/2 -> T in BOTH Euclidean and entropy norms.
    # - Repaired maxent is strictly contractive (||dU(T)||_GU < ||dU(T/2)||_GU < ||dU(0)||_GU).
    print("\nNonlinear mode-growth test at referee state (N=256, k=1, T=1.0, CFL=0.9):")
    N = 256
    dx = 1.0 / N
    nu9 = 0.9 * w_min / (2.0 * a_bound)
    dt = nu9 * dx
    nsteps = int(round(1.0 / dt))
    half = nsteps // 2
    dt = 1.0 / nsteps
    xc = (np.arange(N) + 0.5) * dx
    v_c = vecs[:, int(np.argmax(vals.imag))]
    v_c /= np.linalg.norm(v_c)
    pert = np.real(np.exp(2j * np.pi * xc)[:, None] * v_c[None, :])
    U_init = U0[None, :] + (1e-4 * W[0]) * pert
    e0 = entropy_norm(U_init - U0[None, :])
    l0 = float(np.sqrt(np.mean(np.sum(((U_init - U0[None, :]) / W[0]) ** 2, axis=-1))))
    W_b = np.broadcast_to(W, U_init.shape)

    t0 = time.perf_counter()
    U_old = U_init.copy()
    e_old_mid = l_old_mid = 0.0
    for step_i in range(1, nsteps + 1):
        u = tr.reconstruct(U_old, W_b, closure='affine_cap', dilute=0.5)
        right = tuple(np.roll(x, -1, axis=0) for x in u[:3])
        F = 0.5 * (P.apply(u) + P.apply(right) + a_bound * (tr.vector(*u[:2]) - tr.vector(*right[:2])))
        U_old = U_old - (dt / dx) * (F - np.roll(F, 1, axis=0))
        if step_i == half:
            e_old_mid = entropy_norm(U_old - U0[None, :])
            l_old_mid = float(np.sqrt(np.mean(np.sum(((U_old - U0[None, :]) / W[0]) ** 2, axis=-1))))
    e_old_end = entropy_norm(U_old - U0[None, :])
    l_old_end = float(np.sqrt(np.mean(np.sum(((U_old - U0[None, :]) / W[0]) ** 2, axis=-1))))
    t_old = time.perf_counter() - t0

    t0 = time.perf_counter()
    U_new = U_init.copy()
    e_new_mid = 0.0
    for step_i in range(1, nsteps + 1):
        u = tr.reconstruct(U_new, W_b, closure='maxent')
        right = tuple(np.roll(x, -1, axis=0) for x in u[:3])
        F = 0.5 * (P.apply(u) + P.apply(right) + a_bound * (tr.vector(*u[:2]) - tr.vector(*right[:2])))
        U_new = U_new - (dt / dx) * (F - np.roll(F, 1, axis=0))
        if step_i == half:
            e_new_mid = entropy_norm(U_new - U0[None, :])
    e_new_end = entropy_norm(U_new - U0[None, :])
    t_new = time.perf_counter() - t0
    print(f"  OLD affine_cap ({t_old:.1f}s): ||dU||_2 ratio 1.0 -> {l_old_mid/l0:.6f} -> {l_old_end/l0:.6f}; "
          f"||dU||_GU ratio 1.0 -> {e_old_mid/e0:.6f} -> {e_old_end/e0:.6f} (GROWING > 1)")
    print(f"  NEW maxent     ({t_new:.1f}s): ||dU||_GU ratio 1.0 -> {e_new_mid/e0:.6f} -> {e_new_end/e0:.6f} "
          f"(MONOTONICALLY CONTRACTIVE < 1)")
    assert l_old_end > l_old_mid > l0 * 1.02
    assert e_old_end > e_old_mid > e0 * 1.02
    assert e_new_end < e_new_mid < e0


def test_coordinate_speeds_and_scope():
    print("\n=== 4. General-coordinate speed bound & frozen-metric scope checks ===", now())
    # (a) General coordinate chart ds^2 = -4 dt^2 + dx^2 + dy^2 + dz^2 (lapse alpha=2),
    # rest fluid, f=1/2: coordinate null velocity A^s/W spans [-2, 2], characteristic speeds +/- 2/sqrt(3).
    e_lapse2 = frame(np.array(2.0), np.zeros(3), np.ones(3), np.zeros(3))
    W_l2 = tr.coeff(e_lapse2, 0)
    Ax_l2 = tr.coeff(e_lapse2, 1)
    alp_half = np.array([0.0, 0.0, 0.0, 0.0])  # f = 1/2
    _, _, _, J_l2 = tr.maxent_jacobians(alp_half, W_l2, Ax_l2)
    eigs_l2 = np.sort(np.linalg.eigvals(J_l2).real)
    # Exact coordinate null-cone bounds min_n(Ax/W), max_n(Ax/W):
    # Here W = (1,0,0,0), Ax = (0,2,0,0) => Ax/W = 2 n_x in [-2, 2]
    lo_c = (Ax_l2[0] - tr.norm(Ax_l2[1:])) / W_l2[0]
    hi_c = (Ax_l2[0] + tr.norm(Ax_l2[1:])) / W_l2[0]
    expected = np.array([-2.0 / np.sqrt(3.0), 0.0, 0.0, 2.0 / np.sqrt(3.0)])
    print(f"  Lapse=2 rest f=1/2: eigs = {np.round(eigs_l2, 8)}, coord null cone = [{lo_c:.1f}, {hi_c:.1f}]")
    assert vmax(eigs_l2 - expected) < 1e-14
    assert np.all((eigs_l2 >= lo_c - 1e-14) & (eigs_l2 <= hi_c + 1e-14))

    # (b) 3D constant-state, frozen-coefficient spatial streaming contraction ||S(theta)||_2 <= 1
    v, _, _, e_ref, W_ref, _, _, U0 = exact_referee_setup()
    _, alp0 = tr.reconstruct_maxent(U0, W_ref, return_alpha=True)
    A_xyz = [tr.coeff(e_ref, j) for j in (1, 2, 3)]
    a_xyz = [abs(Aj[0]) + float(tr.norm(Aj[1:])) for Aj in A_xyz]
    w_min = float(W_ref[0] - tr.norm(W_ref[1:]))
    # Spatial CFL sum_j 2*nu_j*a_j = 0.95 * w_min
    nu_3d = 0.95 * w_min / (2.0 * sum(a_xyz))
    G_U, _, G_1, _ = tr.maxent_jacobians(alp0, W_ref, A_xyz[0])
    G_Aj = [tr.maxent_jacobians(alp0, W_ref, Aj)[1] for Aj in A_xyz]
    vals_u, vecs_u = np.linalg.eigh(0.5 * (G_U + G_U.T))
    inv_s = (vecs_u / np.sqrt(vals_u)) @ vecs_u.T
    sym_1 = inv_s @ G_1 @ inv_s
    sym_Aj = [inv_s @ g @ inv_s for g in G_Aj]
    rng = np.random.default_rng(6703)
    max_s3d = 0.0
    for th in rng.uniform(0.0, 2.0 * np.pi, size=(200, 3)):
        S3 = np.eye(4, dtype=complex)
        for j in range(3):
            S3 -= nu_3d * (1j * np.sin(th[j]) * sym_Aj[j] + a_xyz[j] * (1.0 - np.cos(th[j])) * sym_1)
        max_s3d = max(max_s3d, float(np.linalg.norm(S3, 2)))
    print(f"  3D frozen-coeff spatial streaming (CFL=0.95, 200 wavevectors): max ||S(theta)||_2 = {max_s3d:.12f}")
    assert max_s3d <= 1.0 + 1e-12

    # (c) Rotating flat-spacetime tetrad scope check: W=1, B=0, C_z=1, f=logistic(10 n_x),
    # h=0.1, dt=0.03 on unit cells. Satisfies CFL (9) and Pauli realizability (§6), while
    # amplifying a uniform transverse-flux perturbation in the frozen G_U^{-1} norm by ~1.005125.
    W_rot = np.array([1.0, 0.0, 0.0, 0.0])
    alp_rot = np.array([0.0, 10.0, 0.0, 0.0])
    M_rot, _, _, _ = tr.fd_tensors(alp_rot)
    U_rot = tr.weighted(W_rot, M_rot)
    G_U_rot, _, _, _ = tr.maxent_jacobians(alp_rot, W_rot, np.array([0.0, 1.0, 0.0, 0.0]))
    G_U_rot_inv = np.linalg.inv(G_U_rot)
    h_rot = 0.1
    dt_rot = 0.03
    C_rot = [tr.Poly(np.array(0.0), np.zeros(3), np.zeros((3, 3))),
             tr.Poly(np.array(0.0), np.zeros(3), np.zeros((3, 3))),
             tr.Poly(np.array(1.0), np.zeros(3), np.zeros((3, 3)))]
    rates_rot = tr.jump(C_rot, h_rot)
    # Check CFL (9): 3 spatial axes with a=1, dx=1 => 6; angular => (1+h^2/4)/h = 10.025 => limit=16.025
    cfl_rot = dt_rot * (6.0 + sum(float(a) for _, a in rates_rot) * (1.0 + 0.25 * h_rot * h_rot) / h_rot)
    assert cfl_rot <= 1.0
    # Uniform spatial state => spatial fluxes cancel identically; only angular jump L* acts:
    def rot_step(U_in):
        u_in = tr.reconstruct(U_in, W_rot, closure='maxent')
        out = U_in.copy()
        out[1:] += dt_rot * tr.angular(u_in, rates_rot, h_rot)
        return out
    # Linearized Jacobian of uniform-state update at U_rot
    J_rot = np.zeros((4, 4))
    eps_fd = 1e-7
    for k in range(4):
        dU = np.zeros(4); dU[k] = eps_fd
        J_rot[:, k] = (rot_step(U_rot + dU) - rot_step(U_rot - dU)) / (2.0 * eps_fd)
    # Operator norm in the frozen G_U^{-1} metric: ||G_U^{-1/2} J_rot G_U^{1/2}||_2
    vr, Vr = np.linalg.eigh(G_U_rot)
    sr = (Vr * np.sqrt(vr)) @ Vr.T
    isr = (Vr / np.sqrt(vr)) @ Vr.T
    rot_norm = float(np.linalg.norm(isr @ J_rot @ sr, 2))
    # Also test uniform transverse-flux (j_y) perturbation directly
    e_y = np.array([0.0, 0.0, 1.0, 0.0])
    jy_ratio = float(np.sqrt((J_rot @ e_y) @ G_U_rot_inv @ (J_rot @ e_y)) / np.sqrt(e_y @ G_U_rot_inv @ e_y))
    # Verify Pauli realizability after the step
    U_after = rot_step(U_rot)
    tr.reconstruct(U_after, W_rot, closure='maxent')
    print(f"  Rotating tetrad (W=1, C_z=1, f=logistic(10 n_x), h=0.1, dt=0.03, CFL={cfl_rot:.4f}): "
          f"frozen G_U^-1 amp(j_y) = {jy_ratio:.6f}, ||S_rot||_2 = {rot_norm:.6f} (Pauli realizable)")
    assert abs(jy_ratio - 1.005125) < 5e-5


if __name__ == '__main__':
    print(now(), np.__version__)
    test_referee_state()
    test_global_hyperbolicity_sweep()
    test_nonlinear_cfl_refinement()
    test_coordinate_speeds_and_scope()
    print("PASS", now())
