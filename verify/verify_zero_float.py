#!/usr/bin/env python3
"""
Zero-float exact rational interval certification for:
  "Resolution of the King and Moser Conjecture on Regularized Average Renyi
   Output Entropy of Quantum Channels"

AST invariant: (0, 0, 0) -- zero float literals, zero float() calls,
zero floating-point library imports (pure stdlib fractions.Fraction + int).
"""

import ast
import json
import pathlib
import sys
from fractions import Fraction


# ---------------------------------------------------------------------------
# 0. Self-AST Audit: (float_literals, float_calls, banned_imports) == (0,0,0)
# ---------------------------------------------------------------------------
BANNED_IMPORTS = {"math", "cmath", "numpy", "scipy", "mpmath", "decimal", "statistics", "random"}


def run_ast_audit(path: pathlib.Path):
    src = path.read_text(encoding="utf-8")
    tree = ast.parse(src, filename=str(path))
    float_literals = 0
    float_calls = 0
    banned_imports = 0
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            float_literals += 1
        elif isinstance(node, ast.Call):
            if isinstance(node.func, ast.Name) and node.func.id == "float":
                float_calls += 1
            elif isinstance(node.func, ast.Attribute) and node.func.attr == "float":
                float_calls += 1
        elif isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name.split(".")[0] in BANNED_IMPORTS:
                    banned_imports += 1
        elif isinstance(node, ast.ImportFrom):
            if node.module and node.module.split(".")[0] in BANNED_IMPORTS:
                banned_imports += 1
    return (float_literals, float_calls, banned_imports)


# ---------------------------------------------------------------------------
# 1. Exact integer combinatorics and exact rational interval arithmetic
# ---------------------------------------------------------------------------
def int_factorial(n: int) -> int:
    assert n >= 0
    res = 1
    for k in range(2, n + 1):
        res *= k
    return res


def int_odd_double_factorial(r: int) -> int:
    assert r >= 0
    res = 1
    for k in range(r):
        res *= (2 * k + 1)
    return res


def int_binom(n: int, k: int) -> int:
    assert 0 <= k <= n
    return int_factorial(n) // (int_factorial(k) * int_factorial(n - k))


def harmonic_frac(n: int) -> Fraction:
    assert n >= 0
    s = Fraction(0)
    for k in range(1, n + 1):
        s += Fraction(1, k)
    return s


class Iv:
    """Closed exact rational interval [lo, hi] with lo <= hi."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo: Fraction, hi: Fraction = None):
        if not isinstance(lo, Fraction):
            lo = Fraction(lo)
        if hi is None:
            hi = lo
        elif not isinstance(hi, Fraction):
            hi = Fraction(hi)
        assert lo <= hi, f"Invalid interval [{lo}, {hi}]"
        self.lo = lo
        self.hi = hi

    def __add__(self, other):
        if not isinstance(other, Iv):
            other = Iv(other)
        return Iv(self.lo + other.lo, self.hi + other.hi)

    def __radd__(self, other):
        return Iv(other) + self

    def __neg__(self):
        return Iv(-self.hi, -self.lo)

    def __sub__(self, other):
        if not isinstance(other, Iv):
            other = Iv(other)
        return Iv(self.lo - other.hi, self.hi - other.lo)

    def __rsub__(self, other):
        return Iv(other) - self

    def __mul__(self, other):
        if not isinstance(other, Iv):
            other = Iv(other)
        ps = (self.lo * other.lo, self.lo * other.hi, self.hi * other.lo, self.hi * other.hi)
        return Iv(min(ps), max(ps))

    def __rmul__(self, other):
        return Iv(other) * self

    def inv(self):
        assert self.lo > 0 or self.hi < 0, "Interval contains zero"
        return Iv(Fraction(1, 1) / self.hi, Fraction(1, 1) / self.lo)

    def __truediv__(self, other):
        if not isinstance(other, Iv):
            other = Iv(other)
        return self * other.inv()

    def __rtruediv__(self, other):
        return Iv(other) * self.inv()

    def pow_int(self, n: int):
        assert n >= 0
        if n == 0:
            return Iv(1)
        if n % 2 == 1:
            return Iv(self.lo ** n, self.hi ** n)
        if self.lo >= 0:
            return Iv(self.lo ** n, self.hi ** n)
        if self.hi <= 0:
            return Iv(self.hi ** n, self.lo ** n)
        return Iv(Fraction(0), max(self.lo ** n, self.hi ** n))

    def width(self) -> Fraction:
        return self.hi - self.lo

    def contains(self, x: Fraction) -> bool:
        return self.lo <= x <= self.hi

    def format_dec(self, digits: int) -> str:
        """Format to `digits` decimal places ONLY if rounded lo and hi agree identically."""
        scale = 10 ** digits
        half = Fraction(1, 2)
        n_lo = (self.lo * scale + half).numerator // (self.lo * scale + half).denominator
        n_hi = (self.hi * scale + half).numerator // (self.hi * scale + half).denominator
        assert n_lo == n_hi, f"Interval too wide for {digits} digits: {n_lo} != {n_hi}"
        sign = "-" if n_lo < 0 else ""
        n_abs = abs(n_lo)
        ip = n_abs // scale
        fp = n_abs % scale
        return f"{sign}{ip}.{fp:0{digits}d}"


def iv_sqrt_frac(q: Fraction, bits: int = 100) -> Iv:
    """Exact rational enclosure of sqrt(q) for q > 0 using pure-integer Newton isqrt."""
    assert q > 0
    shift = 2 * bits
    num = (q.numerator * q.denominator) << shift
    x = 1 << ((num.bit_length() + 1) // 2)
    while True:
        y = (x + num // x) >> 1
        if y >= x:
            break
        x = y
    assert x * x <= num < (x + 1) * (x + 1)
    denom = q.denominator << bits
    lo = Fraction(x, denom)
    hi = Fraction(x + 1, denom)
    assert lo * lo <= q <= hi * hi
    return Iv(lo, hi)


def iv_atan_frac(x: Fraction, terms: int = 24) -> Iv:
    """Alternating series enclosure of arctan(x) for 0 < x < 1."""
    assert 0 < x < 1, f"Require 0 < x < 1, got {x}"
    s = Fraction(0)
    x2 = x * x
    xp = x
    for k in range(terms):
        term = xp / (2 * k + 1)
        if k % 2 == 0:
            s += term
        else:
            s -= term
        xp *= x2
    next_term = xp / (2 * terms + 1)
    if terms % 2 == 0:
        return Iv(s, s + next_term)
    else:
        return Iv(s - next_term, s)


def iv_pi(terms: int = 24) -> Iv:
    """Machin's formula: pi = 16*arctan(1/5) - 4*arctan(1/239)."""
    return Iv(16) * iv_atan_frac(Fraction(1, 5), terms) - Iv(4) * iv_atan_frac(Fraction(1, 239), terms)


def iv_artanh_frac(y: Fraction, terms: int = 28) -> Iv:
    """Rigorous enclosure of artanh(y) = sum_{k>=0} y^(2k+1)/(2k+1) for |y| < 1."""
    assert abs(y) < 1, f"Convergence condition |y| < 1 violated: y={y}"
    s = Fraction(0)
    y2 = y * y
    yp = y
    for k in range(terms):
        s += yp / (2 * k + 1)
        yp *= y2
    ay = abs(y)
    tail = (ay ** (2 * terms + 1)) / ((2 * terms + 1) * (Fraction(1) - y2))
    if y >= 0:
        return Iv(s, s + tail)
    else:
        return Iv(s - tail, s)


def iv_ln2(terms: int = 28) -> Iv:
    """ln(2) = 2 * artanh(1/3), with |y| = 1/3 < 1."""
    return Iv(2) * iv_artanh_frac(Fraction(1, 3), terms)


def iv_ln_frac(q: Fraction, ln2_iv: Iv, terms: int = 26) -> Iv:
    """Rigorous enclosure of ln(q) for rational q > 0 via power-of-2 reduction."""
    assert q > 0
    k = 0
    u = q
    while u > Fraction(4, 3):
        u /= 2
        k += 1
    while u < Fraction(2, 3):
        u *= 2
        k -= 1
    y = (u - 1) / (u + 1)
    assert abs(y) <= Fraction(1, 5) < 1
    return Iv(k) * ln2_iv + Iv(2) * iv_artanh_frac(y, terms)


def iv_ln_iv(x: Iv, ln2_iv: Iv, terms: int = 26) -> Iv:
    """Monotone interval enclosure of ln([lo, hi]) for lo > 0."""
    assert x.lo > 0
    return Iv(iv_ln_frac(x.lo, ln2_iv, terms).lo, iv_ln_frac(x.hi, ln2_iv, terms).hi)


def iv_euler_gamma(ln2_iv: Iv) -> Iv:
    """
    Rigorous Euler-Maclaurin enclosure of Euler-Mascheroni constant gamma:
      gamma = H_m - ln(m) - 1/(2m) + sum_{k=1}^{K} B_{2k} / (2k * m^{2k}) + R_K(m),
    for m = 64 (= 2^6, so ln(m) = 6*ln(2)) and K = 6 (first omitted term B_14 > 0).
    """
    m = 64
    hm = harmonic_frac(m)
    ln_m = Iv(6) * ln2_iv
    bernoulli_even = [
        (2, Fraction(1, 6)),
        (4, Fraction(-1, 30)),
        (6, Fraction(1, 42)),
        (8, Fraction(-1, 30)),
        (10, Fraction(5, 66)),
        (12, Fraction(-691, 2730)),
    ]
    b14 = Fraction(7, 6)
    base = Iv(hm - Fraction(1, 2 * m)) - ln_m
    for two_k, bval in bernoulli_even:
        base = base + Iv(bval / (two_k * (m ** two_k)))
    tail = b14 / (14 * (m ** 14))
    assert tail > 0
    return Iv(base.lo, base.hi + tail)


def iv_gauss_int(x: Fraction, terms: int = 24) -> Iv:
    """
    Exact alternating-series enclosure of I(x) = int_0^x exp(-t^2/2) dt
    valid with strictly decreasing alternating terms whenever 0 < x <= 1.
    """
    assert 0 < x <= 1
    s = Fraction(0)
    x2 = x * x
    xp = x
    fact = 1
    pow2 = 1
    for k in range(terms):
        if k > 0:
            fact *= k
            pow2 *= 2
        term = xp / (pow2 * fact * (2 * k + 1))
        if k % 2 == 0:
            s += term
        else:
            s -= term
        xp *= x2
    next_fact = fact * terms
    next_pow2 = pow2 * 2
    next_term = xp / (next_pow2 * next_fact * (2 * terms + 1))
    if terms % 2 == 0:
        return Iv(s, s + next_term)
    else:
        return Iv(s - next_term, s)


def certify_a0(pi_iv: Iv) -> Iv:
    """
    Certify a_0 = Phi^{-1}(3/4), unique positive root of
      int_0^x exp(-t^2/2) dt = (1/2) * sqrt(pi/2),
    by exact bisection on [2/3, 17/25].
    """
    sqrt_pi_over_2 = Iv(
        iv_sqrt_frac((pi_iv / Iv(2)).lo, 90).lo,
        iv_sqrt_frac((pi_iv / Iv(2)).hi, 90).hi,
    )
    target = Iv(Fraction(1, 2)) * sqrt_pi_over_2
    lo = Fraction(2, 3)
    hi = Fraction(17, 25)
    assert iv_gauss_int(lo).hi < target.lo, "Lower bracket failed for a0"
    assert iv_gauss_int(hi).lo > target.hi, "Upper bracket failed for a0"
    for _ in range(65):
        mid = (lo + hi) / 2
        val = iv_gauss_int(mid)
        if val.hi < target.lo:
            lo = mid
        elif val.lo > target.hi:
            hi = mid
        else:
            break
    assert Fraction(2, 3) < lo < hi < Fraction(17, 25)
    return Iv(lo, hi)


# ---------------------------------------------------------------------------
# 2. Exact C_LO(r), L(r), Delta_rad(D, r), L_D(r), K_0(r), and Table 1
# ---------------------------------------------------------------------------
def iv_C_LO(r: Fraction, pi_iv: Iv, ln2_iv: Iv, gamma_iv: Iv) -> Iv:
    assert r != 1
    if r.denominator == 1:
        ri = r.numerator
        assert ri >= 2
        ratio_q = Fraction(int_odd_double_factorial(ri), 2 ** ri)
        ln_ratio = iv_ln_frac(ratio_q, ln2_iv)
        num = ln_ratio + Iv(r) * (gamma_iv + Iv(2) * ln2_iv)
    elif r == Fraction(1, 2) or r == Fraction(3, 2):
        num = Iv(Fraction(-1, 2)) * iv_ln_iv(pi_iv, ln2_iv) + Iv(r) * (gamma_iv + Iv(2) * ln2_iv)
    else:
        raise ValueError(f"Unsupported rational r={r}")
    return num / Iv(abs(r - 1))


def iv_L_low(r: Fraction, pi_iv: Iv, ln2_iv: Iv, gamma_iv: Iv) -> Iv:
    if not isinstance(r, Fraction):
        r = Fraction(r)
    assert r > 1
    if r.denominator == 1:
        ln_gam = iv_ln_frac(Fraction(int_factorial(r.numerator)), ln2_iv)
    elif r == Fraction(3, 2):
        # Gamma(5/2) = (3/4) * sqrt(pi)
        ln_gam = iv_ln_frac(Fraction(3, 4), ln2_iv) + Iv(Fraction(1, 2)) * iv_ln_iv(pi_iv, ln2_iv)
    else:
        raise ValueError(f"Unsupported rational r={r}")
    return (ln_gam + Iv(r) * gamma_iv) / Iv(r - 1)


def iv_delta_rad(D: int, r: int, ln2_iv: Iv, gamma_iv: Iv) -> Iv:
    assert D >= 1 and r >= 1
    prod = 1
    for j in range(r):
        prod *= (D + j)
    ln_prod = iv_ln_frac(Fraction(prod), ln2_iv)
    psi_D = Iv(harmonic_frac(D - 1)) - gamma_iv
    return ln_prod - Iv(r) * psi_D


def iv_L_D(D: int, r: int, ln2_iv: Iv) -> Iv:
    assert D >= 2 and r >= 2
    denom = 1
    for j in range(r):
        denom *= (D + j)
    ratio = Fraction(int_factorial(r), denom)
    return (iv_ln_frac(ratio, ln2_iv) + Iv(r) * Iv(harmonic_frac(D - 1))) / Iv(r - 1)


def iv_K0(r: int, a0_iv: Iv, ln2_iv: Iv) -> Iv:
    assert r >= 2
    term1 = ln2_iv / Iv(2 * r)
    ratio = Iv(int_odd_double_factorial(r)) / a0_iv.pow_int(2 * r)
    term2 = iv_ln_iv(Iv(1) + ratio, ln2_iv) / Iv(2 * r)
    assert term2.lo > term1.hi
    return term2


def certify_table1_root_c(r: int) -> Iv:
    def g(lam: Fraction) -> Fraction:
        return ((1 + 3 * lam) / 2) ** r + 3 * ((1 - lam) / 2) ** r - 2

    if r == 3:
        assert g(Fraction(1, 2)) == 0
        return Iv(Fraction(1, 2), Fraction(1, 2))
    lo = Fraction(1, 3)
    hi = Fraction(7, 10)
    assert g(lo) < 0 and g(hi) > 0
    for _ in range(70):
        mid = (lo + hi) / 2
        val = g(mid)
        if val < 0:
            lo = mid
        elif val > 0:
            hi = mid
        else:
            lo = hi = mid
            break
    return Iv(lo, hi)


def certify_table1_root_d(r: int, sqrt2_iv: Iv) -> Iv:
    inv_sqrt2 = Iv(1) / sqrt2_iv

    def h(lam: Fraction) -> Iv:
        q_scaled = ((1 + 3 * lam) ** r + 3 * ((1 - lam) ** r)) / Fraction(4 ** r)
        return Iv(q_scaled - (1 - lam) / 2) - Iv(lam) * inv_sqrt2

    lo = Fraction(6, 10) if r < 10 else Fraction(9, 10)
    hi = Fraction(1)
    assert h(lo).hi < 0 and h(hi).lo > 0
    for _ in range(70):
        mid = (lo + hi) / 2
        val = h(mid)
        if val.hi < 0:
            lo = mid
        elif val.lo > 0:
            hi = mid
        else:
            break
    return Iv(lo, hi)


def run_all_certifications():
    audit = run_ast_audit(pathlib.Path(__file__))
    print(f"AST_AUDIT: {audit} [float_literals={audit[0]}, float_calls={audit[1]}, banned_imports={audit[2]}]")
    assert audit == (0, 0, 0), f"Zero-float AST audit failed: {audit}"

    pi_iv = iv_pi()
    ln2_iv = iv_ln2()
    gamma_iv = iv_euler_gamma(ln2_iv)
    sqrt2_iv = iv_sqrt_frac(Fraction(2), 100)
    a0_iv = certify_a0(pi_iv)

    e_ln_z = -(gamma_iv + ln2_iv) / Iv(2)
    shift = e_ln_z - iv_ln_iv(a0_iv, ln2_iv)
    lam2_sq_iv = (pi_iv.pow_int(2) / Iv(8)) + shift.pow_int(2)
    pi_sq_over_8_iv = pi_iv.pow_int(2) / Iv(8)
    lam2_iv = Iv(iv_sqrt_frac(lam2_sq_iv.lo, 90).lo, iv_sqrt_frac(lam2_sq_iv.hi, 90).hi)

    res_ratio_iv = (gamma_iv + ln2_iv) / gamma_iv

    print(f"pi         = {pi_iv.format_dec(12)}")
    print(f"pi^2/8     = {pi_sq_over_8_iv.format_dec(12)}")
    print(f"ln(2)      = {ln2_iv.format_dec(12)}")
    print(f"gamma      = {gamma_iv.format_dec(12)}")
    print(f"a_0        = {a0_iv.format_dec(12)}  (in (2/3, 17/25))")
    print(f"Lambda_2^2 = {lam2_sq_iv.format_dec(12)}")
    print(f"Lambda_2   = {lam2_iv.format_dec(12)}")
    print(f"res_ratio  = {res_ratio_iv.format_dec(10)}")

    for r in range(1, 201):
        assert int_odd_double_factorial(r) * (2 ** r) == int_binom(2 * r, r) * int_factorial(r)
    print("PASS: Exact integer identity (2r-1)!! * 2^r == binom(2r, r) * r! verified for r = 1..200.")

    results = {
        "constants": {
            "pi_6": pi_iv.format_dec(6),
            "pi_sq_over_8_6": pi_sq_over_8_iv.format_dec(6),
            "ln2_6": ln2_iv.format_dec(6),
            "gamma_6": gamma_iv.format_dec(6),
            "a0_6": a0_iv.format_dec(6),
            "a0_10": a0_iv.format_dec(10),
            "Lambda2_sq_6": lam2_sq_iv.format_dec(6),
            "Lambda2_6": lam2_iv.format_dec(6),
            "residue_C_LO_6": (gamma_iv + ln2_iv).format_dec(6),
            "residue_L_6": gamma_iv.format_dec(6),
            "residue_ratio_4": res_ratio_iv.format_dec(4),
            "asymp_diff_2ln2_6": (Iv(2) * ln2_iv).format_dec(6),
        },
        "bounds": {},
        "finite_D": {},
        "table1": {},
        "K0": {},
    }

    for r_str, r_frac in [
        ("1/2", Fraction(1, 2)),
        ("3/2", Fraction(3, 2)),
        ("2", Fraction(2)),
        ("3", Fraction(3)),
        ("4", Fraction(4)),
        ("5", Fraction(5)),
        ("10", Fraction(10)),
        ("100", Fraction(100)),
    ]:
        c_nats = iv_C_LO(r_frac, pi_iv, ln2_iv, gamma_iv)
        c_bits = c_nats / ln2_iv
        entry = {
            "C_LO_nats_6": c_nats.format_dec(6),
            "C_LO_bits_6": c_bits.format_dec(6),
        }
        if r_frac > 1:
            l_nats = iv_L_low(r_frac, pi_iv, ln2_iv, gamma_iv)
            l_bits = l_nats / ln2_iv
            diff_nats = c_nats - l_nats
            if r_frac.denominator == 1:
                ri = r_frac.numerator
                exact_diff = iv_ln_frac(Fraction(int_binom(2 * ri, ri)), ln2_iv) / Iv(ri - 1)
                assert max(diff_nats.lo, exact_diff.lo) <= min(diff_nats.hi, exact_diff.hi)
                entry["diff_nats_6"] = exact_diff.format_dec(6)
            else:
                entry["diff_nats_6"] = diff_nats.format_dec(6)
            ratio = c_nats / l_nats
            entry["L_nats_6"] = l_nats.format_dec(6)
            entry["L_bits_6"] = l_bits.format_dec(6)
            entry["ratio_6"] = ratio.format_dec(6)
        results["bounds"][r_str] = entry
        print(
            f"r={r_str:>3}: C_LO={entry['C_LO_nats_6']} nats ({entry['C_LO_bits_6']} bits)"
            + (f" | L={entry['L_nats_6']} nats | C/L={entry['ratio_6']}" if "L_nats_6" in entry else "")
        )

    for D in (2, 3, 4, 10, 100):
        for r in (2, 3, 4):
            drad = iv_delta_rad(D, r, ln2_iv, gamma_iv)
            assert drad.lo > 0
            l_d = iv_L_D(D, r, ln2_iv)
            l_inf = iv_L_low(Fraction(r), pi_iv, ln2_iv, gamma_iv)
            rhs = l_inf - drad / Iv(r - 1)
            assert max(l_d.lo, rhs.lo) <= min(l_d.hi, rhs.hi)
            c_d = iv_C_LO(Fraction(r), pi_iv, ln2_iv, gamma_iv) - drad / Iv(r - 1)
            assert c_d.lo > l_d.hi
            results["finite_D"][f"D={D},r={r}"] = {
                "Delta_rad_6": drad.format_dec(6),
                "L_D_nats_6": l_d.format_dec(6),
                "C_LO_D_nats_6": c_d.format_dec(6),
            }
    print("PASS: Interval-overlap numerical consistency verified for L_D(r) and L(r) - Delta_rad(D,r)/(r-1).")

    for r in (2, 3, 4, 10, 100):
        cr = certify_table1_root_c(r)
        dr = certify_table1_root_d(r, sqrt2_iv)
        assert cr.hi < dr.lo, f"Gap empty at r={r}"
        results["table1"][str(r)] = {
            "c_r_6": cr.format_dec(6),
            "d_r_6": dr.format_dec(6),
            "gap_width_6": (dr - cr).format_dec(6),
        }
        print(f"Table 1 r={r:>3}: c_r={cr.format_dec(6)}, d_r={dr.format_dec(6)}, gap={(dr - cr).format_dec(6)}")

    for r in (2, 3, 4, 10, 100):
        k0 = iv_K0(r, a0_iv, ln2_iv)
        results["K0"][str(r)] = k0.format_dec(6)
        print(f"K_0({r:>3}) = {k0.format_dec(6)}")

    out_path = pathlib.Path(__file__).parent / "certified_constants.json"
    out_path.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {out_path}")
    return results


def _extract_table_rows(tex: str, label: str):
    """Parse every data row (between \\midrule and \\bottomrule) of a labeled LaTeX table."""
    marker = f"\\label{{{label}}}"
    pos = tex.find(marker)
    assert pos != -1, f"Table label {label} not found"
    mid = tex.find("\\midrule", pos)
    bot = tex.find("\\bottomrule", mid)
    assert mid != -1 and bot != -1, f"Malformed booktabs table for {label}"
    body = tex[mid + len("\\midrule"):bot]
    rows = []
    for raw_line in body.splitlines():
        line = raw_line.strip()
        if not line or line.startswith("%"):
            continue
        if line.endswith("\\\\"):
            line = line[:-2].strip()
        cells = [c.strip().strip("$") for c in line.split("&")]
        rows.append(cells)
    return rows


def check_tex_parity(tex_path: pathlib.Path, results: dict):
    """Parse every numerical cell of Tables 1, 2, and Appendix Table 4 by row and column,
    plus all standalone prose constants, rejecting swapped, missing, or misplaced values."""
    tex = tex_path.read_text(encoding="utf-8")
    checked = 0

    prose_required = [
        results["constants"]["gamma_6"],
        results["constants"]["a0_6"],
        results["constants"]["Lambda2_sq_6"],
        results["constants"]["pi_sq_over_8_6"],
        results["constants"]["residue_C_LO_6"],
        results["constants"]["residue_ratio_4"],
        results["constants"]["asymp_diff_2ln2_6"],
    ]
    for val in prose_required:
        assert val in tex, f"Missing standalone constant {val} in {tex_path}"
        checked += 1

    rows_bounds = _extract_table_rows(tex, "tab:bounds")
    expected_r_order = ["1/2", "3/2", "2", "3", "4", "5", "10", "100"]
    assert len(rows_bounds) == len(expected_r_order)
    for row, r_key in zip(rows_bounds, expected_r_order):
        assert len(row) == 5 and row[0] == r_key, f"Unexpected row in tab:bounds: {row}"
        b = results["bounds"][r_key]
        assert row[1] == b["C_LO_nats_6"], f"tab:bounds r={r_key} col1 {row[1]} != {b['C_LO_nats_6']}"
        assert row[2] == b["C_LO_bits_6"], f"tab:bounds r={r_key} col2 {row[2]} != {b['C_LO_bits_6']}"
        checked += 2
        if r_key == "1/2":
            assert "n/a" in row[3] and "n/a" in row[4]
        else:
            assert row[3] == b["L_nats_6"], f"tab:bounds r={r_key} col3 {row[3]} != {b['L_nats_6']}"
            assert row[4] == b["ratio_6"], f"tab:bounds r={r_key} col4 {row[4]} != {b['ratio_6']}"
            checked += 2

    rows_t1 = _extract_table_rows(tex, "tab:table1")
    expected_t1 = ["2", "3", "4", "10", "100"]
    assert len(rows_t1) == len(expected_t1)
    for row, r_key in zip(rows_t1, expected_t1):
        assert len(row) == 5 and row[0] == r_key, f"Unexpected row in tab:table1: {row}"
        t = results["table1"][r_key]
        assert row[1] == t["c_r_6"], f"tab:table1 r={r_key} c_r mismatch"
        assert row[2] == t["d_r_6"], f"tab:table1 r={r_key} d_r mismatch"
        assert row[3] == t["gap_width_6"], f"tab:table1 r={r_key} gap mismatch"
        assert row[4] == results["K0"][r_key], f"tab:table1 r={r_key} K0 mismatch"
        checked += 4

    rows_fd = _extract_table_rows(tex, "tab:finiteD")
    expected_fd = [("2", "2"), ("3", "2"), ("4", "3"), ("10", "2"), ("100", "2"), ("100", "4")]
    assert len(rows_fd) == len(expected_fd)
    for row, (d_key, r_key) in zip(rows_fd, expected_fd):
        assert len(row) == 5 and row[0] == d_key and row[1] == r_key, f"Unexpected row in tab:finiteD: {row}"
        f = results["finite_D"][f"D={d_key},r={r_key}"]
        assert row[2] == f["Delta_rad_6"], f"tab:finiteD D={d_key},r={r_key} Delta_rad mismatch"
        assert row[3] == f["L_D_nats_6"], f"tab:finiteD D={d_key},r={r_key} L_D mismatch"
        assert row[4] == f["C_LO_D_nats_6"], f"tab:finiteD D={d_key},r={r_key} C_LO_D mismatch"
        checked += 3

    print(f"TEX_PARITY_PASS: All {checked} cell-indexed table entries and prose constants verified in {tex_path}.")


if __name__ == "__main__":
    res = run_all_certifications()
    if "--check-tex" in sys.argv:
        idx = sys.argv.index("--check-tex")
        check_tex_parity(pathlib.Path(sys.argv[idx + 1]), res)
    print("ZERO_FLOAT_ALL_PASS")
