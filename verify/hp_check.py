#!/usr/bin/env python3
"""
50-digit high-precision mpmath verification (Layer 2) for:
  "Resolution of the King and Moser Conjecture on Regularized Average Renyi
   Output Entropy of Quantum Channels"
"""

import json
import pathlib
import mpmath as mp

mp.mp.dps = 55


def main():
    gamma = mp.euler
    ln2 = mp.log(2)
    pi = mp.pi

    def C_LO(r):
        r = mp.mpf(r)
        return (mp.loggamma(r + mp.mpf("0.5")) - mp.mpf("0.5") * mp.log(pi) + r * (gamma + 2 * ln2)) / abs(r - 1)

    def L_low(r):
        r = mp.mpf(r)
        return (mp.loggamma(r + 1) + r * gamma) / (r - 1)

    def delta_rad(D, r):
        D, r = mp.mpf(D), mp.mpf(r)
        return mp.loggamma(D + r) - mp.loggamma(D) - r * mp.digamma(D)

    E_ln_Z = mp.quad(lambda x: mp.log(x) * mp.sqrt(2 / pi) * mp.exp(-x**2 / 2), [0, mp.inf])
    exact_E_ln_Z = -(gamma + ln2) / 2
    assert abs(E_ln_Z - exact_E_ln_Z) < mp.mpf("1e-45")

    a0 = mp.sqrt(2) * mp.erfinv(mp.mpf("0.5"))
    assert mp.mpf(2) / 3 < a0 < mp.mpf(17) / 25
    Lam2_sq_exact = pi**2 / 8 + ((gamma + ln2) / 2 + mp.log(a0))**2
    Lam2_sq_quad = mp.quad(lambda x: (mp.log(x / a0))**2 * mp.sqrt(2 / pi) * mp.exp(-x**2 / 2), [0, mp.inf])
    assert abs(Lam2_sq_exact - Lam2_sq_quad) < mp.mpf("1e-45")

    for r in (2, 3, 4, 5, 10, 50, 100):
        diff = C_LO(r) - L_low(r)
        exact = mp.log(mp.binomial(2 * r, r)) / (r - 1)
        assert abs(diff - exact) < mp.mpf("1e-45")

    for D in (2, 3, 5, 10):
        for r in (mp.mpf("1.5"), mp.mpf("2"), mp.mpf("3")):
            E_Tr = mp.quad(lambda t: (D - 1) * (t**r) * ((1 - t)**(D - 2)), [0, 1])
            E_Tr_exact = mp.gamma(r + 1) * mp.gamma(D) / mp.gamma(D + r)
            assert abs(E_Tr - E_Tr_exact) < mp.mpf("1e-45")
            E_lnT = mp.quad(lambda t: (D - 1) * mp.log(t) * ((1 - t)**(D - 2)), [0, 1])
            H_Dm1 = mp.fsum(mp.mpf(1) / k for k in range(1, D))
            assert abs(E_lnT - (-H_Dm1)) < mp.mpf("1e-45")
            L_D = (mp.log(E_Tr_exact) - r * (-H_Dm1)) / (r - 1)
            rhs = L_low(r) - delta_rad(D, r) / (r - 1)
            assert abs(L_D - rhs) < mp.mpf("1e-45")

    eps = mp.mpf("1e-12")
    assert abs(eps * C_LO(1 + eps) - (gamma + ln2)) < mp.mpf("1e-10")
    assert abs(eps * L_low(1 + eps) - gamma) < mp.mpf("1e-10")

    R_big = mp.mpf("1e6")
    assert abs((C_LO(R_big) - mp.log(R_big)) - (gamma + 2 * ln2 - 1)) < mp.mpf("1e-4")
    assert abs((L_low(R_big) - mp.log(R_big)) - (gamma - 1)) < mp.mpf("1e-4")

    cert_path = pathlib.Path(__file__).parent / "certified_constants.json"
    if cert_path.exists():
        cert = json.loads(cert_path.read_text(encoding="utf-8"))
        assert abs(a0 - mp.mpf(cert["constants"]["a0_10"])) < mp.mpf("6e-11")
        for r_str, r_val in [
            ("1/2", mp.mpf("0.5")),
            ("3/2", mp.mpf("1.5")),
            ("2", 2),
            ("3", 3),
            ("4", 4),
            ("5", 5),
            ("10", 10),
            ("100", 100),
        ]:
            c_hp = C_LO(r_val)
            assert abs(c_hp - mp.mpf(cert["bounds"][r_str]["C_LO_nats_6"])) < mp.mpf("6e-7")
            if "L_nats_6" in cert["bounds"][r_str]:
                assert abs(L_low(r_val) - mp.mpf(cert["bounds"][r_str]["L_nats_6"])) < mp.mpf("6e-7")

        for r in (2, 3, 4, 10, 100):
            f_c = lambda l: ((1 + 3 * l) / 2)**r + 3 * ((1 - l) / 2)**r - 2
            c_r = mp.findroot(f_c, (mp.mpf("0.33"), mp.mpf("0.7")), solver="bisect", tol=mp.mpf("1e-50"))
            f_d = lambda l: (((1 + 3 * l) / 2)**r + 3 * ((1 - l) / 2)**r) / (2**r) - (l + (1 - l) / mp.sqrt(2)) / mp.sqrt(2)
            d_r = mp.findroot(f_d, (mp.mpf("0.6"), mp.mpf("0.9999")), solver="bisect", tol=mp.mpf("1e-50"))
            assert abs(c_r - mp.mpf(cert["table1"][str(r)]["c_r_6"])) < mp.mpf("6e-7")
            assert abs(d_r - mp.mpf(cert["table1"][str(r)]["d_r_6"])) < mp.mpf("6e-7")
            k0_hp = mp.log(1 + (2**r * mp.gamma(r + mp.mpf("0.5")) / mp.sqrt(pi)) / (a0 ** (2 * r))) / (2 * r)
            assert abs(k0_hp - mp.mpf(cert["K0"][str(r)])) < mp.mpf("6e-7")

    print("HP_ALL_PASS")


if __name__ == "__main__":
    main()
