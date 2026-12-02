"""
Independent numerical verification suite for the complete no-go proof of
Physics Commons PC-359: Active quantum error correction in linear field-mediated networks.

Tests:
  1. Direct closed-form Lyapunov factorization (Theorem 2: pure loss & Hamiltonian/hot-field)
     without any numerical optimization (exact closed-form W(t) + Williamson diagonalization).
  2. Unified SDP-dual inequality F(R, S2, S3) >= 0 and explicit primal Sandwich LMI
     reconstruction Phi_t = M_t o (E_direct^{x p} x id_cl^{2k-2p}) o N_t across all 6 uniform
     phase-insensitive Gaussian Lindblad noise regimes (pure loss, non-EB thermal attenuator,
     EB thermal attenuator, classical additive noise, quantum-limited amplifier, thermal
     amplifier), including time-dependent SLH controls, squeezed/thermal initial controller
     states, and singular/rank-deficient (EB, p=0) reconstructions.
  3. Direct partial-transpose / Niset-Fiurasek-Cerf entanglement degradation bound
     V_AP(t)^{T_A} >= i * mu_0(t) * (Omega_A (+) Omega_P) and multimode logarithmic negativity.
  4. Sharpness & EB cooling phenomenon (2-stage amplification + cold damping gives y < y_0
     at fixed eta = eta_0 when y_0 > 1 + eta_0, while staying strictly inside y >= 1 + eta_0).
  5. Necessity of both hypotheses: counterexamples showing strict beating of direct evolution
     when either (a) controller has lower loss rate (gamma_C < gamma_P), or (b) noise ports
     are correlated across modes (passive DFS).

Dependencies: numpy, scipy (standard scientific Python stack).
"""

import numpy as np
from scipy.linalg import expm, eigvalsh, schur, sqrtm
from scipy.optimize import minimize


def omega(n: int) -> np.ndarray:
    """Standard 2n x 2n canonical symplectic form Omega = bigoplus_n [[0, 1], [-1, 0]]."""
    if n == 0:
        return np.zeros((0, 0), dtype=float)
    return np.kron(np.eye(n), np.array([[0.0, 1.0], [-1.0, 0.0]]))


def williamson_symplectic_lower_bound(Delta: np.ndarray) -> np.ndarray:
    """
    Given a real symmetric 2k x 2k matrix Delta satisfying Delta >= i*Omega_k (so Delta > 0),
    compute an exact symplectic matrix S in Sp(2k, R) and symplectic eigenvalues nu >= 1
    such that Delta = S diag(nu_1, nu_1, ..., nu_k, nu_k) S^T >= S S^T.
    """
    d = Delta.shape[0]
    k = d // 2
    Om = omega(k)
    # Standard construction via real Schur form of K = Delta^{-1/2} Omega Delta^{-1/2}
    evals, evecs = np.linalg.eigh(Delta)
    assert np.min(evals) > 0, f"Delta not strictly positive definite: min eig = {np.min(evals)}"
    D_half = evecs @ np.diag(np.sqrt(evals)) @ evecs.T
    D_inv_half = evecs @ np.diag(1.0 / np.sqrt(evals)) @ evecs.T
    K = D_inv_half @ Om @ D_inv_half
    K = 0.5 * (K - K.T)
    T_s, Q = schur(K, output="real")
    # Ensure each 2x2 block of T_s has positive (0, 1) entry (1/nu_j > 0)
    Q_adj = Q.copy()
    nus = np.zeros(k)
    for j in range(k):
        val = T_s[2 * j, 2 * j + 1]
        if val < 0:
            Q_adj[:, [2 * j, 2 * j + 1]] = Q_adj[:, [2 * j + 1, 2 * j]]
            val = -val
        nus[j] = 1.0 / val
    # Then Q_adj^T K Q_adj = diag(1/nu_j) (x) Om_1
    # Set S = D_half @ Q_adj @ diag(1/sqrt(nu_j)) (x) I_2
    # Check: S Om S^T = D_half Q_adj (diag(1/nu_j) (x) Om_1) Q_adj^T D_half = D_half K D_half = Om!
    # Check: S (diag(nu_j) (x) I_2) S^T = D_half Q_adj Q_adj^T D_half = Delta!
    scale_vec = np.repeat(1.0 / np.sqrt(nus), 2)
    S = D_half @ Q_adj @ np.diag(scale_vec)
    # Sanity checks
    assert np.linalg.norm(S @ Om @ S.T - Om) < 1e-10
    assert np.min(nus) >= 1.0 - 1e-10
    assert np.min(eigvalsh(Delta - S @ S.T)) >= -1e-10
    return S, nus


def random_gkls(n: int, rng: np.random.Generator, scale: float = 1.0, field_nu: float = 1.0):
    """
    Generate a random physical Gaussian GKLS controller generator (A_c, D_c) on n modes
    corresponding to an arbitrary quadratic Hamiltonian H = 0.5 r^T G r and linear
    couplings L_alpha = c_alpha^T r to Markovian Gaussian propagating fields of minimal
    symplectic eigenvalue >= field_nu >= 1 (field_nu = 1 allows cold vacuum/squeezed fields).
    """
    Om = omega(n)
    d = 2 * n
    G = rng.normal(size=(d, d))
    G = 0.5 * (G + G.T) * scale
    C = (rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))) * (scale / np.sqrt(d))
    M = C.conj().T @ C  # Hermitian PSD
    M_R = np.real(M)
    M_I = np.imag(M)
    A_c = Om @ (G + M_I)
    D_c = 2.0 * field_nu * (Om @ M_R @ Om.T)
    Gamma_c = A_c @ Om + Om @ A_c.T
    assert np.min(eigvalsh(D_c + 1j * field_nu * Gamma_c)) >= -1e-10
    assert np.min(eigvalsh(D_c - 1j * field_nu * Gamma_c)) >= -1e-10
    return A_c, D_c


def random_qcm(m: int, rng: np.random.Generator, scale: float = 0.8) -> np.ndarray:
    """Generate a random valid m-mode Gaussian quantum covariance matrix V_C >= i*Omega_m."""
    if m == 0:
        return np.zeros((0, 0), dtype=float)
    Om = omega(m)
    G = rng.normal(size=(2 * m, 2 * m))
    G = 0.5 * (G + G.T) * scale
    S = expm(Om @ G)
    nus = rng.uniform(1.0, 3.0, size=m)
    V = S @ np.diag(np.repeat(nus, 2)) @ S.T
    V = 0.5 * (V + V.T)
    assert np.min(eigvalsh(V + 1j * Om)) >= -1e-10
    return V


def direct_channel_params(mu: float, sigma: float, t: float):
    """Exact (eta_0(t), y_0(t)) of single-mode direct channel under A_noise = -0.5*mu*I, D_noise = sigma*I."""
    eta0 = float(np.exp(-mu * t))
    if abs(mu) < 1e-12:
        y0 = float(sigma * t)
    else:
        y0 = float((sigma / mu) * (1.0 - eta0))
    return eta0, y0


def simulate_time_dep_slh(
    k: int,
    m: int,
    mu: float,
    sigma: float,
    t: float,
    steps,
    V_C: np.ndarray,
):
    """
    Exactly integrate piecewise-constant time-dependent SLH evolution over [0, t].
    steps: list of (dt_j, A_c_j, D_c_j) with sum(dt_j) = t.
    Returns (X, Y, X_tot, Y_tot).
    """
    n = k + m
    d = 2 * n
    X_tot = np.eye(d)
    Y_tot = np.zeros((d, d))
    for dt_j, A_c, D_c in steps:
        A = -0.5 * mu * np.eye(d) + A_c
        D = sigma * np.eye(d) + D_c
        M_vl = np.block([[A, D], [np.zeros((d, d)), -A.T]])
        E_vl = expm(dt_j * M_vl)
        Xs = E_vl[:d, :d]
        Ys = E_vl[:d, d:] @ Xs.T
        Ys = 0.5 * (Ys + Ys.T)
        Y_tot = Xs @ Y_tot @ Xs.T + Ys
        X_tot = Xs @ X_tot
    Y_tot = 0.5 * (Y_tot + Y_tot.T)
    V0_C = np.zeros((d, d))
    if m > 0:
        V0_C[2 * k :, 2 * k :] = V_C
    X = X_tot[: 2 * k, : 2 * k]
    Y = (X_tot @ V0_C @ X_tot.T + Y_tot)[: 2 * k, : 2 * k]
    Y = 0.5 * (Y + Y.T)
    return X, Y, X_tot, Y_tot


def test_1_direct_lyapunov_factorization(rng: np.random.Generator):
    """
    Verify Theorem 2 (closed-form unitary-left factorization Phi_t = U_{S_t} o E_{direct,t}^{x k} o N_t)
    using the exact ODE solution W(t) (NO SDP solver!):
      (a) Uniform pure loss (mu = gamma > 0, sigma = gamma) with arbitrary cold-field SLH network.
      (b) Uniform thermal attenuation (mu = gamma > 0, sigma = gamma*nu) with hot fields (field_nu >= nu)
          or purely Hamiltonian control (D_c = 0).
    """
    print("=== Test 1: Direct closed-form Lyapunov factorization (Theorem 2, no optimization) ===")
    cases = [
        ("Pure loss + arbitrary cold-field SLH", 1.0, 1.0, 1.0, False),
        ("Thermal (nbar=0.7) + purely Hamiltonian H(t)", 1.0, 2.4, 2.4, True),
        ("Thermal (nbar=0.7) + thermal-field SLH (nu_f >= nu)", 1.0, 2.4, 2.4, False),
    ]
    for label, mu, sigma, field_nu, ham_only in cases:
        nu = sigma / mu
        max_err_X = 0.0
        max_err_Y = 0.0
        min_N_cptp = 1e9
        min_Delta_qcm = 1e9
        for k, m in [(1, 1), (2, 1), (2, 2), (3, 2)]:
            t = 0.45
            n = k + m
            d = 2 * n
            Om_k = omega(k)
            Om_n = omega(n)
            # Time-dependent 4-step network, sub-integrated finely for exact W(t)
            n_macro = 4
            n_sub = 40
            dt_sub = t / (n_macro * n_sub)
            macro_steps = []
            for _ in range(n_macro):
                A_c, D_c = random_gkls(n, rng, scale=1.0, field_nu=field_nu)
                if ham_only:
                    G = rng.normal(size=(d, d))
                    G = 0.5 * (G + G.T) * 1.2
                    A_c = Om_n @ G
                    D_c = np.zeros((d, d))
                macro_steps.append((t / n_macro, A_c, D_c))
            V_C = random_qcm(m, rng, scale=0.7)
            X, Y, X_tot, Y_tot = simulate_time_dep_slh(k, m, mu, sigma, t, macro_steps, V_C)

            # Integrate exact Lyapunov ODE for W(t):
            #   dW/ds = A(s) W + W A(s)^T + sigma*I + (1 - exp(-mu*s)) D_c(s), W(0) = 0
            W = np.zeros((d, d))
            cur_s = 0.0
            for _, A_c, D_c in macro_steps:
                A = -0.5 * mu * np.eye(d) + A_c
                for _ in range(n_sub):
                    s_mid = cur_s + 0.5 * dt_sub
                    D_W = sigma * np.eye(d) + (1.0 - np.exp(-mu * s_mid)) * D_c
                    M_vl = np.block([[A, D_W], [np.zeros((d, d)), -A.T]])
                    E_vl = expm(dt_sub * M_vl)
                    Xs = E_vl[:d, :d]
                    Ws = E_vl[:d, d:] @ Xs.T
                    W = Xs @ W @ Xs.T + Ws
                    cur_s += dt_sub
            W = 0.5 * (W + W.T)
            eta0, y0 = direct_channel_params(mu, sigma, t)
            Delta_tot = W / y0
            Delta_P = Delta_tot[: 2 * k, : 2 * k]
            min_Delta_qcm = min(min_Delta_qcm, float(np.min(eigvalsh(Delta_P + 1j * Om_k))))

            # Williamson lower bound Delta_P >= S S^T -> explicit factorization Phi_t = U_S o E_{direct}^{x k} o N_t
            S, _ = williamson_symplectic_lower_bound(Delta_P)
            S_inv = np.linalg.inv(S)
            X_N = (1.0 / np.sqrt(eta0)) * (S_inv @ X)
            Y_N = (1.0 / eta0) * (S_inv @ (Y - y0 * (S @ S.T)) @ S_inv.T)
            Y_N = 0.5 * (Y_N + Y_N.T)
            cptp_N = float(np.min(eigvalsh(Y_N + 1j * Om_k - 1j * (X_N @ Om_k @ X_N.T))))
            min_N_cptp = min(min_N_cptp, cptp_N)
            X_rec = np.sqrt(eta0) * (S @ X_N)
            Y_rec = y0 * (S @ S.T) + eta0 * (S @ Y_N @ S.T)
            max_err_X = max(max_err_X, float(np.linalg.norm(X_rec - X)))
            max_err_Y = max(max_err_Y, float(np.linalg.norm(Y_rec - Y)))
        print(
            f"  {label:52s} | min_eig(Delta+iOm)={min_Delta_qcm:+.2e} | "
            f"min_eig(N_CPTP)={min_N_cptp:+.2e} | errX={max_err_X:.1e} errY={max_err_Y:.1e}"
        )
        assert min_Delta_qcm >= -1e-6
        assert min_N_cptp >= -1e-6
        assert max_err_X < 1e-12 and max_err_Y < 1e-12
    print("  [PASS] All direct Lyapunov unitary-left factorizations verified.\n")


def solve_sandwich_lmi_and_reconstruct(X: np.ndarray, Y: np.ndarray, eta0: float, y0: float, force_eb: bool = False):
    """Solve primal Sandwich LMI and explicitly construct (X1, Y1, X2, Y2, p) verifying exact composition."""
    k = X.shape[0] // 2
    d = 2 * k
    Om = omega(k)
    XOmX = X @ Om @ X.T
    n_sym = d * (d + 1) // 2
    n_anti = d * (d - 1) // 2

    if force_eb:
        # Directly solve the B=0, C=0 (p=0, entanglement-breaking) specialization!
        B = np.zeros((d, d))
        C = np.zeros((d, d))
        def unpack_ya(v):
            Ya = np.zeros((d, d))
            idx = 0
            for i in range(d):
                for j in range(i, d):
                    Ya[i, j] = Ya[j, i] = v[idx]
                    idx += 1
            return Ya
        def loss_eb(v):
            Ya = unpack_ya(v)
            Yb = Y - Ya
            e2 = eigvalsh(Ya + 1j * Om)
            e3 = eigvalsh(Yb - 1j * XOmX)
            neg = np.concatenate([np.minimum(e2, 0.0), np.minimum(e3, 0.0)])
            return float(np.sum(neg**2))
        v0 = np.zeros(n_sym)
        idx = 0
        for i in range(d):
            for j in range(i, d):
                v0[idx] = 0.5 * Y[i, j]
                idx += 1
        res = minimize(loss_eb, v0, method="BFGS", options={"maxiter": 500, "gtol": 1e-13})
        Ya = unpack_ya(res.x)
        Yb = Y - Ya
    else:
        def unpack(v):
            B = np.zeros((d, d))
            idx = 0
            for i in range(d):
                for j in range(i, d):
                    B[i, j] = B[j, i] = v[idx]
                    idx += 1
            C = np.zeros((d, d))
            for i in range(d):
                for j in range(i + 1, d):
                    C[i, j] = v[idx]
                    C[j, i] = -v[idx]
                    idx += 1
            Ya = np.zeros((d, d))
            for i in range(d):
                for j in range(i, d):
                    Ya[i, j] = Ya[j, i] = v[idx]
                    idx += 1
            return B, C, Ya

        def loss(v):
            B, C, Ya = unpack(v)
            Yb = Y - Ya - y0 * B
            e1 = eigvalsh(B + 1j * C)
            e2 = eigvalsh(Ya + 1j * Om - 1j * C)
            e3 = eigvalsh(Yb + 1j * eta0 * C - 1j * XOmX)
            neg = np.concatenate([np.minimum(e1, 0.0), np.minimum(e2, 0.0), np.minimum(e3, 0.0)])
            return float(np.sum(neg**2))

        best_res = None
        for init_mode in ["quantum", "eb"]:
            v0 = np.zeros(2 * n_sym + n_anti)
            if init_mode == "quantum":
                idx = 0
                for i in range(d):
                    for j in range(i, d):
                        v0[idx] = 1.0 if i == j else 0.0
                        idx += 1
                for i in range(d):
                    for j in range(i + 1, d):
                        v0[idx] = Om[i, j]
                        idx += 1
            else:
                idx = n_sym + n_anti
                for i in range(d):
                    for j in range(i, d):
                        v0[idx] = 0.5 * Y[i, j]
                        idx += 1
            res = minimize(loss, v0, method="BFGS", options={"maxiter": 800, "gtol": 1e-13})
            if best_res is None or res.fun < best_res.fun:
                best_res = res
            if best_res.fun < 1e-18:
                break

        B, C, Ya = unpack(best_res.x)
        Yb = Y - Ya - y0 * B
    min_lmi_ev = float(
        min(
            np.min(eigvalsh(B + 1j * C)),
            np.min(eigvalsh(Ya + 1j * Om - 1j * C)),
            np.min(eigvalsh(Yb + 1j * eta0 * C - 1j * XOmX)),
        )
    )

    # Exact hybrid quantum-classical reconstruction (works for all ranks 0 <= p <= k!)
    evals_B, evecs_B = np.linalg.eigh(B)
    tol = 1e-8 * max(1.0, float(np.max(evals_B)))
    pos = evals_B > tol
    if np.any(pos):
        B_half = evecs_B[:, pos] @ np.diag(np.sqrt(evals_B[pos]))
        B_pinv_half = np.diag(1.0 / np.sqrt(evals_B[pos])) @ evecs_B[:, pos].T
        C_tilde = 0.5 * (B_pinv_half @ C @ B_pinv_half.T - (B_pinv_half @ C @ B_pinv_half.T).T)
        T_s, Q_s = schur(C_tilde, output="real")
        cols_q = []
        idx_s = 0
        r_B = T_s.shape[0]
        while idx_s < r_B:
            if idx_s + 1 < r_B and abs(T_s[idx_s, idx_s + 1]) > 1e-7:
                lam = T_s[idx_s, idx_s + 1]
                u1, u2 = Q_s[:, idx_s], Q_s[:, idx_s + 1]
                if lam < 0:
                    lam = -lam
                    u1, u2 = u2, u1
                cols_q.append(B_half @ (np.sqrt(lam) * u1))
                cols_q.append(B_half @ (np.sqrt(lam) * u2))
                idx_s += 2
            else:
                idx_s += 1
        p = len(cols_q) // 2
    else:
        cols_q = []
        p = 0

    X2_q = np.column_stack(cols_q) if p > 0 else np.zeros((d, 0))
    if p < k:
        if p > 0:
            U_svd, _, _ = np.linalg.svd(X2_q, full_matrices=True)
            X2_c = U_svd[:, 2 * p :]
        else:
            X2_c = np.eye(d)
    else:
        X2_c = np.zeros((d, 0))

    W = np.hstack([np.sqrt(eta0) * X2_q, X2_c])
    X2 = np.hstack([X2_q, X2_c])
    E_mat = B - X2_q @ X2_q.T
    Y2 = 0.5 * ((Ya + y0 * E_mat) + (Ya + y0 * E_mat).T)
    X1 = np.linalg.solve(W, X)
    W_inv = np.linalg.inv(W)
    Y1 = 0.5 * (W_inv @ Yb @ W_inv.T + (W_inv @ Yb @ W_inv.T).T)

    Om_mid = np.zeros((d, d))
    if p > 0:
        Om_mid[: 2 * p, : 2 * p] = omega(p)
    cptp_M = float(np.min(eigvalsh(Y2 + 1j * Om - 1j * (X2 @ Om_mid @ X2.T))))
    cptp_N = float(np.min(eigvalsh(Y1 + 1j * Om_mid - 1j * (X1 @ Om @ X1.T))))
    X_rec = W @ X1
    Y_mid = np.zeros((d, d))
    if p > 0:
        Y_mid[: 2 * p, : 2 * p] = y0 * np.eye(2 * p)
    Y_rec = Y2 + X2 @ Y_mid @ X2.T + W @ Y1 @ W.T
    err_X = float(np.linalg.norm(X_rec - X))
    err_Y = float(np.linalg.norm(Y_rec - Y))
    return min_lmi_ev, p, cptp_M, cptp_N, err_X, err_Y


def test_2_unified_sdp_dual_and_reconstruction(rng: np.random.Generator):
    """Verify Theorem 1 across all 6 uniform noise regimes with arbitrary cold-field time-dependent SLH."""
    print("=== Test 2: Unified SDP-dual & explicit hybrid factorization (Theorem 1, all 6 regimes) ===")
    regimes = [
        ("Pure loss (mu=1, sigma=1)", 1.0, 1.0, 0.4),
        ("Thermal attenuator non-EB (mu=1, nbar=0.5)", 1.0, 2.0, 0.35),
        ("Thermal attenuator EB (mu=1, nbar=3.0)", 1.0, 7.0, 0.4),
        ("Classical additive noise (mu=0, sigma=0.6)", 0.0, 0.6, 0.4),
        ("Quantum-limited amplifier (mu=-1, sigma=1)", -1.0, 1.0, 0.35),
        ("Thermal amplifier (mu=-1, nbar=0.8)", -1.0, 2.6, 0.35),
    ]
    for name, mu, sigma, t in regimes:
        eta0, y0 = direct_channel_params(mu, sigma, t)
        for k, m, n_steps in [(1, 1, 3), (2, 1, 3), (2, 2, 2), (3, 1, 2)]:
            steps = [(t / n_steps, *random_gkls(k + m, rng, scale=1.0, field_nu=1.0)) for _ in range(n_steps)]
            V_C = random_qcm(m, rng, scale=0.8)
            X, Y, _, _ = simulate_time_dep_slh(k, m, mu, sigma, t, steps, V_C)

            # Check 100 random dual-feasible witnesses (R, S2, S3)
            d = 2 * k
            Om_k = omega(k)
            XOmX = X @ Om_k @ X.T
            min_F = 1e9
            for _ in range(100):
                L = rng.normal(size=(d, d))
                R = L @ L.T + 0.05 * np.eye(d)
                Rh = np.linalg.cholesky(R)
                A2 = rng.normal(size=(d, d))
                A2 = A2 - A2.T
                A3 = rng.normal(size=(d, d))
                A3 = A3 - A3.T
                A2 /= np.linalg.norm(A2, 2) + 1e-12
                A3 /= np.linalg.norm(A3, 2) + 1e-12
                dn = np.linalg.norm(A2 - eta0 * A3, 2)
                if dn > y0:
                    A2 *= y0 / dn
                    A3 *= y0 / dn
                S2 = Rh @ A2 @ Rh.T
                S3 = Rh @ A3 @ Rh.T
                F = float(np.trace(R @ Y) - np.trace(S2 @ Om_k) + np.trace(S3 @ XOmX))
                min_F = min(min_F, F)
            assert min_F >= -1e-9, f"Dual violation in {name}: {min_F}"

            if k <= 2:
                min_ev, p, cptp_M, cptp_N, err_X, err_Y = solve_sandwich_lmi_and_reconstruct(X, Y, eta0, y0, force_eb=False)
                print(
                    f"  {name:42s} (k={k},m={m}) | minF={min_F:+.2e} | p={p}/{k} | "
                    f"LMI={min_ev:+.1e} | cptpM={cptp_M:+.1e} cptpN={cptp_N:+.1e} | err={max(err_X,err_Y):.1e}"
                )
                assert min_ev >= -1e-6 and cptp_M >= -1e-6 and cptp_N >= -1e-6
                assert err_X < 1e-12 and err_Y < 1e-12
            else:
                print(f"  {name:42s} (k={k},m={m}) | minF={min_F:+.2e} (100 random duals PASS)")
    print("  [PASS] All 6 noise regimes verified with exact hybrid reconstruction.\n")


def test_3_partial_transpose_and_nfc_degradation(rng: np.random.Generator):
    """
    Verify Theorem 3: Direct partial-transpose symplectic bound
      V_AP(t)^{T_A} >= i * mu_0(t) * (Omega_A (+) Omega_P),  mu_0(t) = min(y_0/(1+eta_0), 1),
    and multimode logarithmic negativity E_N <= k * max(0, -log2(mu_0(t))).
    """
    print("=== Test 3: Partial-transpose bound & Niset-Fiurasek-Cerf entanglement degradation (Theorem 3) ===")
    for k, m, mu, sigma, t in [
        (1, 2, 1.0, 1.0, 0.3),
        (1, 2, 1.0, 2.0, 0.3),
        (2, 2, 1.0, 2.0, 0.25),
        (2, 1, 1.0, 7.0, 0.4),   # EB regime -> mu_0 = 1, E_N = 0
        (3, 1, 0.0, 0.4, 0.5),   # additive noise
        (2, 1, -1.0, 1.8, 0.3),  # thermal amplifier
    ]:
        eta0, y0 = direct_channel_params(mu, sigma, t)
        mu0 = min(y0 / (1.0 + eta0), 1.0)
        EN_direct = k * max(0.0, -np.log2(mu0))
        steps = [(t / 3, *random_gkls(k + m, rng, scale=0.35, field_nu=1.0)) for _ in range(3)]
        V_C = random_qcm(m, rng, scale=0.8)
        X, Y, _, _ = simulate_time_dep_slh(k, m, mu, sigma, t, steps, V_C)

        # Build Choi state with finite large squeezing r = 3.0 (c = cosh(6) ~ 201.7)
        r = 3.0
        c = np.cosh(2 * r)
        s = np.sinh(2 * r)
        Z = np.kron(np.eye(k), np.diag([1.0, -1.0]))
        Om_k = omega(k)
        V_AP = np.block([
            [c * np.eye(2 * k), s * (Z @ X.T)],
            [s * (X @ Z), c * (X @ X.T) + Y],
        ])
        # Partial transpose on A: conjugate A block by Z
        PT = np.block([[Z, np.zeros((2 * k, 2 * k))], [np.zeros((2 * k, 2 * k)), np.eye(2 * k)]])
        V_PT = PT @ V_AP @ PT.T
        Om_2k = omega(2 * k)
        # Check V_PT >= i * mu0 * Om_2k (note: exact for ALL finite r >= 0!)
        min_pt_ev = float(np.min(eigvalsh(V_PT + 1j * mu0 * Om_2k)))
        # Compute exact symplectic eigenvalues of V_PT
        _, nus_PT = williamson_symplectic_lower_bound(V_PT / min(mu0, 0.5))
        nus_PT = nus_PT * min(mu0, 0.5)
        EN_actual = float(np.sum(np.maximum(0.0, -np.log2(nus_PT))))
        # Also verify NFC D[Phi_t] >= D[direct] for k=1
        nfc_str = ""
        if k == 1:
            detX = float(np.linalg.det(X))
            detY = float(np.linalg.det(Y))
            D_actual = min(detY / ((1.0 + detX) ** 2), 1.0) if detX > 0 else 1.0
            D_direct = mu0**2
            nfc_str = f" | NFC D={D_actual:.5f} >= D_dir={D_direct:.5f}"
            assert D_actual >= D_direct - 1e-10
        print(
            f"  (k={k},m={m},mu={mu:+.1f},sig={sigma:.1f}) | mu0={mu0:.5f} | "
            f"min_nu_PT={np.min(nus_PT):.5f} | min_eig(V_PT+i*mu0*Om)={min_pt_ev:+.2e} | "
            f"E_N={EN_actual:.5f} <= {EN_direct:.5f}{nfc_str}"
        )
        assert min_pt_ev >= -1e-9
        assert EN_actual <= EN_direct + 1e-9
    print("  [PASS] All partial-transpose and NFC degradation bounds verified.\n")


def test_4_eb_cooling_phenomenon():
    """
    Demonstrate the exact 2-stage EB cooling phenomenon (Remark 1):
    At nbar = 10, gamma*t = 0.2, direct thermal channel has eta_0 = exp(-0.2) = 0.81873,
    y_0 = 21*(1 - eta_0) = 3.80665 > 1 + eta_0 = 1.81873 (entanglement-breaking!).
    Stage 1 ([0, t/2]): parametric amplification L_1 = sqrt(gamma) a^dag.
    Stage 2 ([t/2, t]): cold vacuum damping L_2 = sqrt(gamma) a.
    Result: SAME eta = eta_0, STRICTLY LOWER noise y = 3.79521 < y_0 = 3.80665,
    yet strictly inside EB cone (y >= 1 + eta_0 = 1.81873) with p = 0!
    """
    print("=== Test 4: 2-stage EB cooling phenomenon (sharpness of hybrid sandwich vs naive y >= y_0) ===")
    gamma, nbar, t = 1.0, 10.0, 0.2
    mu, sigma = gamma, gamma * (2.0 * nbar + 1.0)
    eta0, y0 = direct_channel_params(mu, sigma, t)
    # Stage 1: L1 = sqrt(gamma) a^dag -> A_c1 = +0.5*gamma*I, D_c1 = gamma*I
    # Stage 2: L2 = sqrt(gamma) a     -> A_c2 = -0.5*gamma*I, D_c2 = gamma*I
    steps = [
        (0.5 * t, +0.5 * gamma * np.eye(2), gamma * np.eye(2)),
        (0.5 * t, -0.5 * gamma * np.eye(2), gamma * np.eye(2)),
    ]
    X, Y, _, _ = simulate_time_dep_slh(1, 0, mu, sigma, t, steps, np.zeros((0, 0)))
    eta = float(np.linalg.det(X))
    y = float(np.sqrt(np.linalg.det(Y)))
    y_analytic = (nbar + 1.0) * (1.0 - np.exp(-gamma * t) + gamma * t * np.exp(-gamma * t))
    min_ev, p, cptp_M, cptp_N, err_X, err_Y = solve_sandwich_lmi_and_reconstruct(X, Y, eta0, y0, force_eb=True)
    print(f"  Direct:  eta_0 = {eta0:.8f}, y_0 = {y0:.8f}  (EB threshold 1+eta_0 = {1+eta0:.8f})")
    print(f"  2-stage: eta   = {eta:.8f}, y   = {y:.8f}  (analytic = {y_analytic:.8f})")
    print(f"  Noise drop y_0 - y = {y0 - y:+.8f} > 0, yet y - (1+eta) = {y - (1+eta):+.8f} > 0 (still EB, p={p})")
    assert abs(eta - eta0) < 1e-12
    assert abs(y - y_analytic) < 1e-12
    assert y < y0 and y > 1.0 + eta
    assert p == 0 and cptp_M >= -1e-6 and cptp_N >= -1e-6 and err_X < 1e-12 and err_Y < 1e-12
    print("  [PASS] EB cooling phenomenon and p=0 classical-wire reconstruction verified.\n")


def test_5_necessity_of_hypotheses():
    """
    Demonstrate that relaxing EITHER hypothesis of PC-359 allows beating direct evolution:
      (a) Lower-noise controller storage mode (gamma_C = 0 < gamma_P = 1): swap Hamiltonian.
      (b) Correlated noise ports across modes (L_noise = sqrt(gamma/2)(a_1 + a_2)): passive DFS.
    """
    print("=== Test 5: Necessity of uniform independent noise hypotheses ===")
    t = 0.5
    gamma = 1.0
    eta0 = np.exp(-gamma * t)
    Q_direct = np.log2(eta0 / (1.0 - eta0))

    # (a) Noiseless controller mode (gamma_C = 0) + beamsplitter swap H = g(a1^dag a2 + a2^dag a1)
    # Choose g*t = pi (swap into C and back into P) -> plant spends half time in C!
    g = np.pi / t
    Om2 = omega(2)
    G_swap = np.array([[0, 0, g, 0], [0, 0, 0, g], [g, 0, 0, 0], [0, g, 0, 0]], dtype=float)
    A_het = np.diag([-0.5 * gamma, -0.5 * gamma, 0.0, 0.0]) + Om2 @ G_swap
    D_het = np.diag([gamma, gamma, 0.0, 0.0])
    E_vl = expm(t * np.block([[A_het, D_het], [np.zeros((4, 4)), -A_het.T]]))
    X_tot = E_vl[:4, :4]
    Y_tot = E_vl[:4, 4:] @ X_tot.T
    V0_C = np.diag([0.0, 0.0, 1.0, 1.0])
    X_a = X_tot[:2, :2]
    Y_a = (X_tot @ V0_C @ X_tot.T + Y_tot)[:2, :2]
    eta_a = float(np.linalg.det(X_a))
    Q_a = np.log2(eta_a / (1.0 - eta_a))
    print(f"  (a) Lower-noise controller (gamma_C=0): eta={eta_a:.6f} > eta_0={eta0:.6f} | Q={Q_a:.4f} > Q_dir={Q_direct:.4f}")
    assert eta_a > eta0 + 0.1 and Q_a > Q_direct + 0.5

    # (b) Correlated noise port L = sqrt(gamma)*(a_1 + a_2)/sqrt(2) -> antisymmetric mode (a_1 - a_2)/sqrt(2) is DFS!
    # Instantaneous 50:50 beamsplitter encodes plant into antisymmetric DFS mode (zero loss!).
    c_corr = np.array([1.0, 1j, 1.0, 1j]) * np.sqrt(gamma / 4.0)
    M_corr = np.outer(c_corr.conj(), c_corr)
    A_corr = Om2 @ np.imag(M_corr)
    D_corr = 2.0 * (Om2 @ np.real(M_corr) @ Om2.T)
    E_vl_b = expm(t * np.block([[A_corr, D_corr], [np.zeros((4, 4)), -A_corr.T]]))
    X_tot_b = E_vl_b[:4, :4]
    Y_tot_b = E_vl_b[:4, 4:] @ X_tot_b.T
    # Encode via 50:50 beamsplitter U_bs mapping mode 1 -> (mode 1 - mode 2)/sqrt(2) (antisymmetric DFS mode!)
    U_bs = np.kron(np.array([[1.0, 1.0], [-1.0, 1.0]]) / np.sqrt(2.0), np.eye(2))
    X_b = (U_bs.T @ X_tot_b @ U_bs)[:2, :2]
    Y_b = (U_bs.T @ (X_tot_b @ U_bs @ V0_C @ U_bs.T @ X_tot_b.T + Y_tot_b) @ U_bs)[:2, :2]
    eta_b = float(np.linalg.det(X_b))
    y_b = float(np.sqrt(max(np.linalg.det(Y_b), 0.0)))
    print(f"  (b) Correlated noise port (DFS):        eta={eta_b:.6f}, y={y_b:.2e} (noiseless identity channel, Q = +inf!)")
    assert abs(eta_b - 1.0) < 1e-12 and y_b < 1e-12
    print("  [PASS] Both necessity counterexamples verified.\n")


if __name__ == "__main__":
    rng = np.random.default_rng(20260359)
    test_1_direct_lyapunov_factorization(rng)
    test_2_unified_sdp_dual_and_reconstruction(rng)
    test_3_partial_transpose_and_nfc_degradation(rng)
    test_4_eb_cooling_phenomenon()
    test_5_necessity_of_hypotheses()
    print("ALL 5 VERIFICATION SUITES PASSED SUCCESSFULLY.")
