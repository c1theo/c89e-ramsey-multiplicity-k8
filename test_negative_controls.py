"""Adversarial negative-control test suite for verify_c89e_v1.py and verify_c89e_v2.py.

Generates 22 hostile tampered certificates covering schema, JSON float/NaN injection,
rate bounds, denominator tampering, positive-control tampering, evaluation tampering,
and consistent polynomial-coefficient forgery (which can only be caught by full from-scratch
K_8 recomputation!), and verifies 22/22 are rejected with non-zero exit code by BOTH V1 and V2
running under `python -B -O -I -S`.
"""

import copy
import json
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path


def eval_poly_exact(r_terms, b_terms, denom, rates):
    p0 = Fraction(rates["p0"][0], rates["p0"][1])
    p2 = Fraction(rates["p2"][0], rates["p2"][1])
    r0 = Fraction(rates["r0"][0], rates["r0"][1])
    r1 = Fraction(rates["r1"][0], rates["r1"][1])

    def pw(x):
        out = [Fraction(1, 1)]
        for _ in range(28):
            out.append(out[-1] * x)
        return out

    pp0, pp2, ps0, ps1 = pw(p0), pw(p2), pw(1 - r0), pw(1 - r1)
    pq0, pq2, pr0, pr1 = pw(1 - p0), pw(1 - p2), pw(r0), pw(r1)
    vr = sum(Fraction(c, 1) * pp0[a] * pp2[b] * ps0[e] * ps1[f] for a, b, e, f, c in r_terms) * Fraction(1, denom)
    vb = sum(Fraction(c, 1) * pq0[a] * pq2[b] * pr0[e] * pr1[f] for a, b, e, f, c in b_terms) * Fraction(1, denom)
    return vr, vb


def build_negative_controls(base_cert, base_text):
    cases = []

    def add_dict(name, fn):
        c = copy.deepcopy(base_cert)
        fn(c)
        cases.append((name, json.dumps(c) + "\n"))

    # NC01: Float literal injection in JSON
    cases.append(("NC01_json_float_injection", base_text.replace('"num_blocks": 4096', '"num_blocks": 4096.0', 1)))
    # NC02: NaN constant injection in JSON
    cases.append(("NC02_json_nan_injection", base_text.replace('"d": 4', '"d": NaN', 1)))
    # NC03: Infinity constant injection in JSON
    cases.append(("NC03_json_inf_injection", base_text.replace('"n_low": 3', '"n_low": Infinity', 1)))
    # NC04: Wrong schema version
    add_dict("NC04_wrong_schema", lambda c: c.__setitem__("schema_version", "c89e-fake-v0"))
    # NC05: Wrong constant ID
    add_dict("NC05_wrong_constant", lambda c: c.__setitem__("constant", "C_89d"))
    # NC06: Wrong block count (8192 instead of 4096)
    add_dict("NC06_wrong_blocks", lambda c: c["graphon"].__setitem__("num_blocks", 8192))
    # NC07: cross_fiber_hard set to False
    add_dict("NC07_cross_fiber_false", lambda c: c["graphon"].__setitem__("cross_fiber_hard", False))
    # NC08: Negative rate p0 < 0
    add_dict("NC08_negative_rate", lambda c: c["graphon"]["rates"].__setitem__("p0", [-1, 100]))
    # NC09: Rate > 1 (p2 > 1)
    add_dict("NC09_rate_gt_one", lambda c: c["graphon"]["rates"].__setitem__("p2", [5000001, 5000000]))
    # NC10: Zero denominator in rate r0
    add_dict("NC10_zero_rate_denom", lambda c: c["graphon"]["rates"].__setitem__("r0", [1, 0]))
    # NC11: Boolean disguised as int in num_blocks
    add_dict("NC11_bool_as_int", lambda c: c["graphon"].__setitem__("d", True))
    # NC12: Tampered polynomial denominator (2^38 instead of 2^37)
    add_dict("NC12_wrong_poly_denom", lambda c: c["polynomial"].__setitem__("denom", 1 << 38))
    # NC13: Duplicate monomial key in red_terms
    add_dict("NC13_duplicate_monomial", lambda c: (
        c["polynomial"]["red_terms"].append(list(c["polynomial"]["red_terms"][0])),
        c["polynomial"].__setitem__("red_term_count", len(c["polynomial"]["red_terms"])),
    ))
    # NC14: Zero/negative coefficient in blue_terms
    add_dict("NC14_nonpositive_coeff", lambda c: c["polynomial"]["blue_terms"][0].__setitem__(4, 0))
    # NC15: Claimed upper bound too tight (below actual exact total!)
    add_dict("NC15_ub_below_exact", lambda c: c["exact_evaluation"].__setitem__("upper_bound_scaled_2p27", [630579272482604, 1000000000000000]))
    # NC16: Claimed upper bound does not beat [Sha2026-89e]
    add_dict("NC16_ub_not_beating_prior", lambda c: c["exact_evaluation"].__setitem__("upper_bound_scaled_2p27", [630994008288546, 1000000000000000]))
    # NC17: Swapped Red and Blue exact evaluations
    add_dict("NC17_swapped_red_blue_eval", lambda c: (
        c["exact_evaluation"].__setitem__("red_scaled_2p27", list(base_cert["exact_evaluation"]["blue_scaled_2p27"])),
        c["exact_evaluation"].__setitem__("blue_scaled_2p27", list(base_cert["exact_evaluation"]["red_scaled_2p27"])),
    ))
    # NC18: Tampered total_scaled_2p27 by -1 in numerator
    add_dict("NC18_tampered_total_num", lambda c: c["exact_evaluation"]["total_scaled_2p27"].__setitem__(0, base_cert["exact_evaluation"]["total_scaled_2p27"][0] - 1))
    # NC19: Tampered W_0 positive control
    add_dict("NC19_tampered_w0_ctrl", lambda c: c["positive_controls"]["w0_base_graphon"]["red_scaled_2p27"].__setitem__(0, 644884568))
    # NC20: Tampered K_4 128-block positive control coefficient (even with recomputed K_4 eval!)
    def tamper_k4(c):
        k4 = c["positive_controls"]["k4_d2_t4_exact_128blocks"]
        k4["red_terms"][0][4] -= 1
        vr, vb = eval_poly_exact(k4["red_terms"], k4["blue_terms"], k4["raw_denom"], c["graphon"]["rates"])
        tot = (vr + vb) * 32
        k4["eval_scaled_2p5"] = [tot.numerator, tot.denominator]
    add_dict("NC20_consistent_forged_k4_poly", tamper_k4)

    # NC21: HOSTILE CONSISTENT K_8 RED POLYNOMIAL FORGERY!
    # Decrement a non-(0,0,*,*) red term (so W_0 is UNCHANGED!) AND recompute exact_evaluation consistently!
    # Only a genuine from-scratch K_8 polynomial recomputation can catch this!
    def tamper_k8_red_consistent(c):
        for row in c["polynomial"]["red_terms"]:
            if row[0] > 0:
                row[4] -= 1
                break
        vr, vb = eval_poly_exact(c["polynomial"]["red_terms"], c["polynomial"]["blue_terms"], c["polynomial"]["denom"], c["graphon"]["rates"])
        vt = vr + vb
        c["exact_evaluation"]["red_scaled_2p27"] = [vr.numerator, vr.denominator]
        c["exact_evaluation"]["blue_scaled_2p27"] = [vb.numerator, vb.denominator]
        c["exact_evaluation"]["total_scaled_2p27"] = [vt.numerator, vt.denominator]
    add_dict("NC21_consistent_forged_k8_red_poly", tamper_k8_red_consistent)

    # NC22: HOSTILE CONSISTENT K_8 BLUE POLYNOMIAL FORGERY!
    # Decrement a blue term with e2 > 0 (so W_0 is UNCHANGED!) AND recompute exact_evaluation consistently!
    def tamper_k8_blue_consistent(c):
        for row in c["polynomial"]["blue_terms"]:
            if row[2] > 0:
                row[4] -= 1
                break
        vr, vb = eval_poly_exact(c["polynomial"]["red_terms"], c["polynomial"]["blue_terms"], c["polynomial"]["denom"], c["graphon"]["rates"])
        vt = vr + vb
        c["exact_evaluation"]["red_scaled_2p27"] = [vr.numerator, vr.denominator]
        c["exact_evaluation"]["blue_scaled_2p27"] = [vb.numerator, vb.denominator]
        c["exact_evaluation"]["total_scaled_2p27"] = [vt.numerator, vt.denominator]
    add_dict("NC22_consistent_forged_k8_blue_poly", tamper_k8_blue_consistent)

    return cases


def main():
    root = Path(__file__).resolve().parent
    cert_path = root / "cert_c89e_col2026.json"
    v1_path = root / "verify_c89e_v1.py"
    v2_path = root / "verify_c89e_v2.py"

    base_text = cert_path.read_text(encoding="utf-8")
    base_cert = json.loads(base_text)
    cases = build_negative_controls(base_cert, base_text)

    passed = 0
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp = Path(tmpdir)
        for name, payload in cases:
            f = tmp / (name + ".json")
            f.write_text(payload, encoding="utf-8", newline="\n")
            r1 = subprocess.run([sys.executable, "-B", "-O", "-I", "-S", str(v1_path), str(f)], capture_output=True, text=True)
            r2 = subprocess.run([sys.executable, "-B", "-O", "-I", "-S", str(v2_path), str(f)], capture_output=True, text=True)
            if r1.returncode == 0 or r2.returncode == 0:
                print(f"FAIL {name}: V1_rc={r1.returncode}, V2_rc={r2.returncode}", file=sys.stderr)
                sys.exit(1)
            passed += 1
            print(f"  [REJECTED BY V1 & V2] {name}")

    print(f"NEGATIVE CONTROLS PASS: {passed}/{len(cases)} rejected by BOTH V1 and V2 under -B -O -I -S!")


if __name__ == "__main__":
    main()
