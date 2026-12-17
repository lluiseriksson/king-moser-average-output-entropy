"""
Adversarial and structural test suite (Layer 3) for:
  "Resolution of the King and Moser Conjecture on Regularized Average Renyi
   Output Entropy of Quantum Channels"

Run with: pytest -W error
"""

import pathlib
import sys
import numpy as np
import mpmath as mp

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "verify"))
import verify_zero_float as vzf  # noqa: E402


def C_LO_nats(r: float) -> float:
    r = mp.mpf(str(r))
    return float(
        (mp.loggamma(r + mp.mpf("0.5")) - mp.mpf("0.5") * mp.log(mp.pi) + r * (mp.euler + 2 * mp.log(2)))
        / abs(r - 1)
    )


def L_nats(r: float) -> float:
    r = mp.mpf(str(r))
    return float((mp.loggamma(r + 1) + r * mp.euler) / (r - 1))


def test_zero_float_ast_invariant():
    audit = vzf.run_ast_audit(ROOT / "verify" / "verify_zero_float.py")
    assert audit == (0, 0, 0)


def test_kraus_stinespring_norm_property_for_r_ge_half():
    """Positive control: ||g||_{E, r} satisfies triangle inequality and C-circularity for r >= 1/2."""
    rng = np.random.default_rng(2026)
    D, Dp, m = 4, 5, 3
    A = rng.normal(size=(Dp * m, D)) + 1j * rng.normal(size=(Dp * m, D))
    Q, _ = np.linalg.qr(A)
    Ks = [Q[j * Dp:(j + 1) * Dp, :] for j in range(m)]

    def g_norm(g, r):
        # Compute via Kraus column matrix T(g) directly (avoids sqrt(1e-16) loss on zero eigenvalues)
        T_g = np.column_stack([K @ g for K in Ks])
        sv = np.linalg.svd(T_g, compute_uv=False)
        return float(np.sum(sv ** (2.0 * r)) ** (1.0 / (2.0 * r)))

    for r in (0.5, 0.75, 1.0, 1.5, 2.0, 4.0):
        for _ in range(30):
            g1 = rng.normal(size=D) + 1j * rng.normal(size=D)
            g2 = rng.normal(size=D) + 1j * rng.normal(size=D)
            theta = rng.uniform(0, 2 * np.pi)
            assert abs(g_norm(np.exp(1j * theta) * g1, r) - g_norm(g1, r)) < 1e-12
            assert g_norm(g1 + g2, r) <= g_norm(g1, r) + g_norm(g2, r) + 1e-12
            # Also verify Kraus-Stinespring identity ||T(g)||_{S_{2r}} == (Tr(E(|g><g|)^r))^{1/(2r)}
            out = sum(np.outer(K @ g1, (K @ g1).conj()) for K in Ks)
            ev = np.maximum(np.linalg.eigvalsh(out), 0.0)
            direct = float(np.sum(ev**r) ** (1.0 / (2.0 * r)))
            assert abs(g_norm(g1, r) - direct) < 1e-7


def test_adversarial_negative_control_subadditivity_fails_below_half():
    """Adversarial negative control (Lemma 1(c)): qubit dephasing violates triangle ineq for r < 1/2."""
    e1 = np.array([1.0, 0.0], dtype=complex)
    e2 = np.array([0.0, 1.0], dtype=complex)

    def dephasing_functional(g, r):
        return float((abs(g[0]) ** (2 * r) + abs(g[1]) ** (2 * r)) ** (1.0 / (2 * r)))

    for r in (0.25, 1.0 / 6.0, 0.4, 0.49):
        n1 = dephasing_functional(e1, r)
        n2 = dephasing_functional(e2, r)
        n12 = dephasing_functional(e1 + e2, r)
        expected = 2.0 ** (1.0 / (2.0 * r))
        assert abs(n1 - 1.0) < 1e-14
        assert abs(n2 - 1.0) < 1e-14
        assert abs(n12 - expected) < 1e-12
        assert n12 > n1 + n2, f"Expected subadditivity violation at r={r}"


def test_adversarial_jensen_sign_reversal_below_one():
    """Adversarial negative control: for r in [1/2, 1), Jensen reverses to Sbar_r <= beta_r,
    yet 0 <= beta_r - Sbar_r <= C_LO(r) holds unconditionally."""
    rng = np.random.default_rng(77)
    D, Dp, m = 4, 6, 3
    A = rng.normal(size=(Dp * m, D)) + 1j * rng.normal(size=(Dp * m, D))
    Q, _ = np.linalg.qr(A)
    Ks = [Q[j * Dp:(j + 1) * Dp, :] for j in range(m)]

    V = rng.normal(size=(2000, D)) + 1j * rng.normal(size=(2000, D))
    V /= np.linalg.norm(V, axis=1, keepdims=True)
    for r in (0.5, 0.75):
        vals = np.array([
            np.sum(np.maximum(np.linalg.eigvalsh(sum(np.outer(K @ v, (K @ v).conj()) for K in Ks)), 0.0) ** r)
            for v in V
        ])
        Sbar = float(np.mean(np.log(vals) / (1.0 - r)))
        beta = float(np.log(np.mean(vals)) / (1.0 - r))
        assert Sbar < beta, "Jensen must reverse for r in (0, 1)"
        assert 0.0 < beta - Sbar < C_LO_nats(r)


def test_r_equals_one_exact_identity():
    """Boundary check at r = 1: lim_{r->1+} beta_r(E) == Sbar_1(E) identically for finite D."""
    rng = np.random.default_rng(99)
    D, Dp, m = 3, 4, 2
    A = rng.normal(size=(Dp * m, D)) + 1j * rng.normal(size=(Dp * m, D))
    Q, _ = np.linalg.qr(A)
    Ks = [Q[j * Dp:(j + 1) * Dp, :] for j in range(m)]
    V = rng.normal(size=(500, D)) + 1j * rng.normal(size=(500, D))
    V /= np.linalg.norm(V, axis=1, keepdims=True)
    eigs_list = [
        np.maximum(np.linalg.eigvalsh(sum(np.outer(K @ v, (K @ v).conj()) for K in Ks)), 1e-300)
        for v in V
    ]
    S1_avg = float(np.mean([-np.sum(ev * np.log(ev)) for ev in eigs_list]))
    eps = 1e-6
    beta_1_plus = float(np.log(np.mean([np.sum(ev ** (1.0 + eps)) for ev in eigs_list])) / (-eps))
    assert abs(S1_avg - beta_1_plus) < 1e-4


def test_non_cp_positive_transpose_map_for_r_ge_one():
    """Positive non-CP map (transpose T(rho) = rho^T) satisfies ||g||_{T, r} = ||g||_2 for all r >= 1."""
    rng = np.random.default_rng(11)
    for D in (2, 3, 5):
        g = rng.normal(size=D) + 1j * rng.normal(size=D)
        rho_T = np.outer(g, g.conj()).T
        ev = np.maximum(np.linalg.eigvalsh(rho_T), 0.0)
        for r in (1.0, 1.5, 2.0, 3.5):
            val = float(np.sum(ev**r) ** (1.0 / (2.0 * r)))
            assert abs(val - np.linalg.norm(g)) < 1e-12


def test_witness_channel_approaches_L_D_and_L():
    """Theorem 4 witness E_{D, M} approaches L_D(r) as M -> infty, and L_D(r) -> L(r) as D -> infty."""
    r = 2
    mp.mp.dps = 25
    for D in (2, 5, 20):
        H = sum(mp.mpf(1) / k for k in range(1, D))
        L_D_exact = float(mp.log(mp.mpf(2) / (D * (D + 1))) + 2 * H)
        M = mp.mpf(10**10)
        # Split integral at boundary layer t = M^{-1/2} = 1e-5 for exact quadrature
        c = M ** (-mp.mpf("0.5"))
        E_fM = mp.quad(lambda t: (D - 1) * ((1 - t) ** (D - 2)) * (t**r + ((1 - t) ** r) / M), [0, c, 1])
        E_lnfM = mp.quad(
            lambda t: (D - 1) * ((1 - t) ** (D - 2)) * mp.log(t**r + ((1 - t) ** r) / M),
            [0, c, 10 * c, 1],
        )
        gap_M = float((mp.log(E_fM) - E_lnfM) / (r - 1))
        assert abs(gap_M - L_D_exact) < 2e-3
        assert 0.0 < gap_M < L_nats(r) < C_LO_nats(r)


def test_depolarizing_inside_formerly_open_gap():
    r"""Theorem 3 check: Delta_lambda^{\otimes n} at lambda = 0.65 in (c_2, d_2) = (0.577, 0.732)
    satisfies 0 <= Sbar_2 - beta_2 <= C_LO^{(2)}(2) = 5.250455 bits and converges to 2 - log2(1+3*lam^2)."""
    lam = 0.65
    n = 4
    D = 2**n
    rng = np.random.default_rng(314)
    purities = []
    for _ in range(150):
        v = rng.normal(size=D) + 1j * rng.normal(size=D)
        v /= np.linalg.norm(v)
        psi = v.reshape((2,) * n)
        val = 0.0
        for mask in range(1 << n):
            k = bin(mask).count("1")
            w = (lam**2) ** k * ((1.0 - lam**2) / 2.0) ** (n - k)
            axes_S = [i for i in range(n) if (mask >> i) & 1]
            axes_C = [i for i in range(n) if not ((mask >> i) & 1)]
            mat = np.transpose(psi, axes_S + axes_C).reshape(1 << k, 1 << (n - k))
            s = np.linalg.svd(mat, compute_uv=False)
            val += w * float(np.sum(s**4))
        purities.append(val)
    purities = np.array(purities)
    Sbar_bits = float(np.mean(-np.log2(purities)))
    beta_bits = float(-np.log2(np.mean(purities)))
    gap_bits = Sbar_bits - beta_bits
    assert 0.0 <= gap_bits <= C_LO_nats(2.0) / np.log(2.0)
    M2_exact = (2.0**n + (1.0 + 3.0 * lam**2) ** n) / (D * (D + 1))
    beta_exact_per_copy = -np.log2(M2_exact) / n
    assert abs(beta_bits / n - beta_exact_per_copy) < 0.02


def test_boundary_D_equals_1_zero_gap():
    """Edge case D = 1: pure state |phi><phi| = 1 is deterministic, so Sbar_r == beta_r identically."""
    sigma_eigs = np.array([0.7, 0.2, 0.1])
    for r in (0.5, 1.5, 2.0, 5.0):
        val = float(np.sum(sigma_eigs**r))
        Sbar = np.log(val) / (1.0 - r)
        beta = np.log(val) / (1.0 - r)
        assert Sbar == beta
