"""Independent 80-digit mpmath numerical cross-check for C_89e ([Col2026-89e])."""

import json
import sys
from pathlib import Path
import mpmath as mp


def mp_eval_poly(r_terms, b_terms, denom, p0, p2, r0, r1):
    tr = mp.mpf(0)
    for a, b, e, f, c in r_terms:
        tr += mp.mpf(c) * (p0 ** a) * (p2 ** b) * ((1 - r0) ** e) * ((1 - r1) ** f)
    tb = mp.mpf(0)
    for a, b, e, f, c in b_terms:
        tb += mp.mpf(c) * ((1 - p0) ** a) * ((1 - p2) ** b) * (r0 ** e) * (r1 ** f)
    return tr / mp.mpf(denom), tb / mp.mpf(denom)


def main():
    mp.mp.dps = 80
    cert_path = Path(__file__).resolve().parent / "cert_c89e_col2026.json"
    cert = json.loads(cert_path.read_text(encoding="utf-8"))

    rt = cert["graphon"]["rates"]
    p0 = mp.mpf(rt["p0"][0]) / mp.mpf(rt["p0"][1])
    p2 = mp.mpf(rt["p2"][0]) / mp.mpf(rt["p2"][1])
    r0 = mp.mpf(rt["r0"][0]) / mp.mpf(rt["r0"][1])
    r1 = mp.mpf(rt["r1"][0]) / mp.mpf(rt["r1"][1])

    poly = cert["polynomial"]
    vr, vb = mp_eval_poly(poly["red_terms"], poly["blue_terms"], poly["denom"], p0, p2, r0, r1)
    vt = vr + vb

    ev = cert["exact_evaluation"]
    ex_r = mp.mpf(ev["red_scaled_2p27"][0]) / mp.mpf(ev["red_scaled_2p27"][1])
    ex_b = mp.mpf(ev["blue_scaled_2p27"][0]) / mp.mpf(ev["blue_scaled_2p27"][1])
    ex_t = mp.mpf(ev["total_scaled_2p27"][0]) / mp.mpf(ev["total_scaled_2p27"][1])
    ub = mp.mpf(ev["upper_bound_scaled_2p27"][0]) / mp.mpf(ev["upper_bound_scaled_2p27"][1])
    sha = mp.mpf(ev["prior_sha2026_upper_bound_scaled_2p27"][0]) / mp.mpf(ev["prior_sha2026_upper_bound_scaled_2p27"][1])

    tol = mp.mpf("1e-70")
    if abs(vr - ex_r) > tol or abs(vb - ex_b) > tol or abs(vt - ex_t) > tol:
        print("FAIL: 80-digit mpmath evaluation disagrees with exact rational evaluation", file=sys.stderr)
        sys.exit(1)
    if not (vt < ub < sha):
        print("FAIL: strict bound ordering violated in 80-digit mpmath", file=sys.stderr)
        sys.exit(1)

    # W_0 positive control
    w0r, w0b = mp_eval_poly(poly["red_terms"], poly["blue_terms"], poly["denom"], mp.mpf(0), mp.mpf(0), mp.mpf(0), mp.mpf(0))
    if abs(w0r - mp.mpf(644884569) / mp.mpf(1 << 31)) > tol:
        print("FAIL: W_0 Red mpmath mismatch", file=sys.stderr)
        sys.exit(1)
    if abs(w0b - mp.mpf(720781425) / mp.mpf(1 << 31)) > tol:
        print("FAIL: W_0 Blue mpmath mismatch", file=sys.stderr)
        sys.exit(1)

    # K_4 128-block positive control
    k4 = cert["positive_controls"]["k4_d2_t4_exact_128blocks"]
    k4r, k4b = mp_eval_poly(k4["red_terms"], k4["blue_terms"], k4["raw_denom"], p0, p2, r0, r1)
    k4t = (k4r + k4b) * mp.mpf(32)
    ex_k4 = mp.mpf(k4["eval_scaled_2p5"][0]) / mp.mpf(k4["eval_scaled_2p5"][1])
    if abs(k4t - ex_k4) > tol:
        print("FAIL: K_4 mpmath mismatch", file=sys.stderr)
        sys.exit(1)

    gain = sha - ub
    print("MPMATH 80-DIGIT CROSS-CHECK PASS:")
    print("  F_8 * 2^27 (50 dps):", mp.nstr(vt, 50))
    print("  Red  * 2^27 (30 dps):", mp.nstr(vr, 30))
    print("  Blue * 2^27 (30 dps):", mp.nstr(vb, 30))
    print("  Claimed UB  * 2^27:", mp.nstr(ub, 20))
    print("  Prior [Sha] * 2^27:", mp.nstr(sha, 20))
    print("  Improvement vs [Sha]: -" + mp.nstr(gain, 15) + " * 2^{-27}")
    print("  Max residual vs exact rational: " + mp.nstr(max(abs(vr - ex_r), abs(vb - ex_b), abs(vt - ex_t)), 6))


if __name__ == "__main__":
    main()
