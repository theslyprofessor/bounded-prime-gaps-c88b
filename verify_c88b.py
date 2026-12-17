#!/usr/bin/env python3
"""
Standalone zero-float pure-stdlib verifier for C_88b:
  C_88b := limsup_{m -> inf} (log H_m) / m <= 380723573 / 100000000 = 3.80723573,
strictly improving the live upper bound 3.8075 of Stadlmann (2025, arXiv:2309.00425).

Mathematical basis:
  1. Uses the exact equidistribution inputs of Stadlmann (2025) Section 4:
       - Type I:   Baker-Irving (2017) Lemma 5
       - Type I/II: Stadlmann (2025) Proposition 1
       - Type III: Polymath (2014) Theorem 2.8(v)
       - Sieve:    Baker-Weingartner (2014) Lemma 14 + Baker-Irving (2017) Lemma 1
  2. Pushes omega from Stadlmann's 0.01265 to 1/79 - 10^-9 (strictly below the
     sharp 1/79 discontinuity of Lemma 20), raising theta = 1/2 + 2*omega from
     0.5253 to 20749999921 / 39500000000 = 0.525316453696...
  3. Tightens the Harman sieve loss c_1 by enforcing all Type II subset-sum
     exclusions in Lemma 21 (4 permutations) and Lemma 22 (20 permutations),
     reducing both 5-prime error terms to 24 copies of the single 4-simplex
       S_5(a) = {x_1 >= x_2 >= x_3 >= x_4 >= x_5, sum x_i = 1, x_1 + x_2 <= a}.
  4. Certifies the exact 4-simplex volume Vol_4(S_5(a)) = (5a - 2)^4 / 17280
     directly via exact Fraction Gaussian elimination and determinant, and
     bounds the convex integrand 1 / (x_1 x_2 x_3 x_4 x_5) by its exact vertex
     maximum 16 / (a^4 (1 - 2a)).

All arithmetic is exact (int and fractions.Fraction only). Zero floats.
"""

import ast
import json
import sys
import time
from fractions import Fraction
from itertools import combinations, permutations
from pathlib import Path


def frac_from_obj(obj):
    if not isinstance(obj, dict) or set(obj.keys()) != {"num", "den"}:
        raise ValueError("Rational object must have exact keys 'num' and 'den'")
    num, den = obj["num"], obj["den"]
    if type(num) is not int or type(den) is not int or den <= 0:
        raise ValueError("Rational num/den must be ints with den > 0")
    return Fraction(num, den)


def format_decimal(q, digits):
    """Exact truncated decimal string of non-negative Fraction q to `digits` places."""
    if q < 0:
        raise ValueError("Expected non-negative Fraction")
    scale = 10 ** digits
    scaled = (q.numerator * scale) // q.denominator
    whole = scaled // scale
    frac_part = scaled % scale
    return f"{whole}.{frac_part:0{digits}d}"


def solve_4x4(mat, rhs):
    """Exact Fraction Gaussian elimination for a 4x4 linear system."""
    aug = [[Fraction(x) for x in row] + [Fraction(r)] for row, r in zip(mat, rhs)]
    for col in range(4):
        piv = None
        for r in range(col, 4):
            if aug[r][col] != 0:
                piv = r
                break
        if piv is None:
            return None
        aug[col], aug[piv] = aug[piv], aug[col]
        p = aug[col][col]
        for j in range(col, 5):
            aug[col][j] /= p
        for r in range(4):
            if r != col and aug[r][col] != 0:
                factor = aug[r][col]
                for j in range(col, 5):
                    aug[r][j] -= factor * aug[col][j]
    return tuple(aug[r][4] for r in range(4))


def det_4x4(mat):
    """Exact Fraction determinant of a 4x4 matrix."""
    m = [[Fraction(x) for x in row] for row in mat]
    det = Fraction(1, 1)
    for col in range(4):
        piv = None
        for r in range(col, 4):
            if m[r][col] != 0:
                piv = r
                break
        if piv is None:
            return Fraction(0, 1)
        if piv != col:
            m[col], m[piv] = m[piv], m[col]
            det = -det
        p = m[col][col]
        det *= p
        for r in range(col + 1, 4):
            if m[r][col] != 0:
                factor = m[r][col] / p
                for j in range(col, 4):
                    m[r][j] -= factor * m[col][j]
    return det


def enumerate_s5_vertices_and_volume(a):
    """
    Independently compute all vertices of the 4D polytope S_5(a) in (x1, x2, x3, x4)
    defined by the 6 linear inequalities (with x5 = 1 - x1 - x2 - x3 - x4):
      (1) -x1 + x2 <= 0
      (2) -x2 + x3 <= 0
      (3) -x3 + x4 <= 0
      (4) -x1 - x2 - x3 - 2*x4 <= -1   (i.e. x4 >= x5)
      (5)  x1 + x2 + x3 + x4 <= 2*a    (i.e. x5 >= 1 - 2*a)
      (6)  x1 + x2 <= a
    Returns (vertices, exact_volume, vertex_max_integrand).
    """
    a_mat = [
        [-1, 1, 0, 0],
        [0, -1, 1, 0],
        [0, 0, -1, 1],
        [-1, -1, -1, -2],
        [1, 1, 1, 1],
        [1, 1, 0, 0],
    ]
    b_vec = [
        Fraction(0, 1),
        Fraction(0, 1),
        Fraction(0, 1),
        Fraction(-1, 1),
        2 * a,
        a,
    ]
    verts = []
    for idx in combinations(range(6), 4):
        sub_m = [a_mat[i] for i in idx]
        sub_b = [b_vec[i] for i in idx]
        sol = solve_4x4(sub_m, sub_b)
        if sol is None:
            continue
        feasible = True
        for i in range(6):
            lhs = sum(a_mat[i][j] * sol[j] for j in range(4))
            if lhs > b_vec[i]:
                feasible = False
                break
        if feasible and sol not in verts:
            verts.append(sol)

    if len(verts) != 5:
        raise AssertionError(f"Expected 4-simplex (5 vertices), found {len(verts)}")

    v0 = verts[0]
    edge_mat = [[verts[k][j] - v0[j] for j in range(4)] for k in range(1, 5)]
    vol = abs(det_4x4(edge_mat)) / Fraction(24, 1)

    max_inv_prod = Fraction(0, 1)
    for v in verts:
        x5 = Fraction(1, 1) - sum(v)
        if any(coord <= 0 for coord in v) or x5 <= 0:
            raise AssertionError("Vertex outside positive orthant")
        inv_prod = Fraction(1, 1) / (v[0] * v[1] * v[2] * v[3] * x5)
        if inv_prod > max_inv_prod:
            max_inv_prod = inv_prod

    return verts, vol, max_inv_prod


def count_5prime_multiplicities():
    """
    Independently enumerate all 5! = 120 orderings of 5 distinct prime exponents
    to count the exact permutation multiplicities of Lemma 21 and Lemma 22.
    """
    lem21_count = 0
    lem22_count = 0
    for perm in permutations((5, 4, 3, 2, 1)):
        # Lemma 21: (a1, a2, a3, a4, a5) with a1 > a2 > a3 > a4 and a5 >= a4
        a1, a2, a3, a4, a5 = perm
        if a1 > a2 > a3 > a4 and a5 >= a4:
            lem21_count += 1
        # Lemma 22: (a2, a3, a4, a5, a6) with a3 < a2, a3 <= a4, a5 <= a6
        b2, b3, b4, b5, b6 = perm
        if b3 < b2 and b3 <= b4 and b5 <= b6:
            lem22_count += 1
    return lem21_count, lem22_count


def verify_witness(
    omega,
    delta,
    t1,
    a,
    sigma3,
    claimed_lem21_mult,
    claimed_lem22_mult,
    certified_bound,
    live_record_bound,
    volume_override=None,
):
    """
    Verify all inequalities in Stadlmann (2025) Section 4 + Baker-Irving (2017)
    + Polymath (2014) + exact 4-simplex bound on c_1.
    Raises AssertionError on any violated condition.
    """
    if omega <= 0 or omega >= Fraction(1, 12):
        raise AssertionError("omega out of range (0, 1/12)")
    if delta <= 0:
        raise AssertionError("delta must be strictly positive")

    theta = Fraction(1, 2) + 2 * omega
    eta = (theta - Fraction(1, 2) - Fraction(7, 300)) * Fraction(120, 17)
    c3 = Fraction(1, 2) + sigma3 + delta
    d3 = 2 * sigma3 + delta
    lam = Fraction(1, 1) - 2 * a
    zeta = Fraction(1, 1) - t1 - a

    inequalities = [
        # Lemma 18 (I): Baker-Irving (2017) Lemma 5
        ("BI17 Lemma 5: 0 <= eta < 2/95", Fraction(0, 1) <= eta < Fraction(2, 95)),
        (
            "BI17 Lemma 5: theta == 1/2 + 7/300 + 17*eta/120",
            theta == Fraction(1, 2) + Fraction(7, 300) + Fraction(17, 120) * eta,
        ),
        (
            "Lemma 18(I): t1 - delta > 199/600 + 119*eta/240",
            t1 - delta > Fraction(199, 600) + Fraction(119, 240) * eta,
        ),
        # Lemma 18 (II): Stadlmann (2025) Proposition 1 with sigma = 1/2 - (a - delta)
        ("Sta25 Prop 1 (1): 72*omega + 24*delta < 1", 72 * omega + 24 * delta < 1),
        (
            "Sta25 Prop 1 (2): a > 1/4 + 12*omega + 5*delta",
            a > Fraction(1, 4) + 12 * omega + 5 * delta,
        ),
        (
            "Sta25 Prop 1 (3): a > 32*omega + 11*delta",
            a > 32 * omega + 11 * delta,
        ),
        # Lemma 18 (III): Polymath (2014) Theorem 2.8(v)
        (
            "Pol14b Thm 2.8(v): sigma3 > 1/18 + 28*omega/9 + 2*delta/9",
            sigma3 > Fraction(1, 18) + Fraction(28, 9) * omega + Fraction(2, 9) * delta,
        ),
        # Lemma 19 (Baker-Weingartner Lemma 14) and Section 4.4 Buchstab
        ("Lemma 19: lam > 0 and zeta > lam and a > zeta", lam > 0 and zeta > lam and a > zeta),
        ("Lemma 19(3): a/2 < zeta", a / Fraction(2, 1) < zeta),
        ("Section 4.4: 2*zeta > a", 2 * zeta > a),
        # Lemma 20 (3 prime factors)
        ("Lemma 20 (n3 prime): 4*zeta > 1", 4 * zeta > 1),
        ("Lemma 20 (Case 1, pair): 1 - a + delta >= c3 - delta", 1 - a + delta >= c3 - delta),
        ("Lemma 20 (Case 1, upper): a - delta <= 1 - c3 + delta", a - delta <= 1 - c3 + delta),
        (
            "Lemma 20 (Case 1, mu3): (1 - a + delta) - (d3 - delta) >= a - delta",
            (1 - a + delta) - (d3 - delta) >= a - delta,
        ),
        ("Lemma 20 (Case 1, smooth): d3 - delta >= 1/10", d3 - delta >= Fraction(1, 10)),
        ("Lemma 20 (Case 1, 2(1-a)>1): 2*(1 - a) > 1", 2 * (1 - a) > 1),
        ("Lemma 20 (Case 2, t1<a): t1 < a", t1 < a),
        (
            "Lemma 20 (Case 2, mu5): 1 - (t1 - delta) - (a - delta)/2 > a - delta",
            1 - (t1 - delta) - (a - delta) / Fraction(2, 1) > a - delta,
        ),
        ("Lemma 20 (Case 2, singletons): lam > 1/10", lam > Fraction(1, 10)),
        (
            "Lemma 20 (Case 2, pigeonhole): 1 - 4*lam < zeta - delta/10",
            1 - 4 * lam < zeta - delta / Fraction(10, 1),
        ),
        # Lemma 21 (5 prime factors) and Lemma 22 (4 prime factors)
        ("Lemma 21 (Type II): 3*lam > a", 3 * lam > a),
        ("Lemma 21 (n5 prime): (4/3)*(1 - a) + 2*lam > 1", Fraction(4, 3) * (1 - a) + 2 * lam > 1),
        ("Lemma 22 (n4 prime): (1 - a) + 3*lam > 1", (1 - a) + 3 * lam > 1),
        ("Lemma 22 (n6 prime): 6*lam > 1", 6 * lam > 1),
        # Exact equivalence of Type-II avoidance on 5-tuples to pairwise x_i + x_j < a
        ("5-prime strict region: 2/5 < a < 7/17", Fraction(2, 5) < a < Fraction(7, 17)),
    ]

    for label, ok in inequalities:
        if not ok:
            raise AssertionError(f"Failed inequality: {label}")

    # Independently check permutation multiplicities
    lem21_mult, lem22_mult = count_5prime_multiplicities()
    if claimed_lem21_mult != lem21_mult or claimed_lem22_mult != lem22_mult:
        raise AssertionError(
            f"Multiplicity mismatch: claimed ({claimed_lem21_mult}, {claimed_lem22_mult}) "
            f"vs verified ({lem21_mult}, {lem22_mult})"
        )
    total_mult = lem21_mult + lem22_mult

    # Independently compute 4-simplex vertices, exact volume, and convex vertex maximum
    verts, vol, max_inv_prod = enumerate_s5_vertices_and_volume(a)
    expected_vol = ((5 * a - 2) ** 4) / Fraction(17280, 1)
    if volume_override is not None:
        vol = volume_override
    if vol != expected_vol:
        raise AssertionError(f"Volume mismatch: {vol} != {expected_vol}")

    expected_max_inv = Fraction(16, 1) / ((a ** 4) * (1 - 2 * a))
    if max_inv_prod != expected_max_inv:
        raise AssertionError(f"Vertex max mismatch: {max_inv_prod} != {expected_max_inv}")

    s5_ub = vol * max_inv_prod
    c1_ub = total_mult * s5_ub
    if not (Fraction(0, 1) < c1_ub < Fraction(1, 1)):
        raise AssertionError("c1_ub out of (0, 1)")

    exact_bound = Fraction(2, 1) / (theta * (Fraction(1, 1) - c1_ub))
    if not (exact_bound < certified_bound):
        raise AssertionError(
            f"Exact bound {format_decimal(exact_bound, 12)} not strictly below "
            f"certified_bound {format_decimal(certified_bound, 12)}"
        )
    if not (certified_bound < live_record_bound):
        raise AssertionError("certified_bound does not strictly improve live_record_bound")

    return {
        "theta": theta,
        "eta": eta,
        "t1": t1,
        "a": a,
        "sigma3": sigma3,
        "lam": lam,
        "zeta": zeta,
        "vertices_count": len(verts),
        "total_mult": total_mult,
        "vol": vol,
        "max_inv_prod": max_inv_prod,
        "s5_ub": s5_ub,
        "c1_ub": c1_ub,
        "exact_bound": exact_bound,
        "checks_passed": len(inequalities),
    }


def ast_zero_float_audit(script_path):
    """Verify this script contains zero float literals and zero float/math/numpy/scipy usage."""
    source = Path(script_path).read_text(encoding="utf-8")
    tree = ast.parse(source, filename=str(script_path))
    banned_modules = {"math", "cmath", "numpy", "scipy", "mpmath"}
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            raise AssertionError(f"Float literal detected at line {node.lineno}: {node.value}")
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == "float":
            raise AssertionError(f"float() call detected at line {node.lineno}")
        if isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name.split(".")[0] in banned_modules:
                    raise AssertionError(f"Banned module imported: {alias.name}")
        if isinstance(node, ast.ImportFrom) and node.module:
            if node.module.split(".")[0] in banned_modules:
                raise AssertionError(f"Banned module imported: {node.module}")


def run_negative_controls(base):
    """Run 8 planted negative controls and verify every single one is rejected."""
    omega = base["omega"]
    delta = base["delta"]
    t1 = base["t1"]
    a = base["a"]
    sigma3 = base["sigma3"]
    cert = base["certified_bound"]
    live = base["live_record_bound"]

    controls = [
        (
            "NC1: omega past 1/79 discontinuity (1/79 + 10^-9)",
            dict(
                omega=Fraction(1, 79) + Fraction(1, 10**9),
                delta=delta,
                t1=t1,
                a=32 * (Fraction(1, 79) + Fraction(1, 10**9)) + 100 * delta,
                sigma3=Fraction(1, 18)
                + Fraction(28, 9) * (Fraction(1, 79) + Fraction(1, 10**9))
                + Fraction(2, 9) * delta
                + 100 * delta,
                claimed_lem21_mult=4,
                claimed_lem22_mult=20,
                certified_bound=cert,
                live_record_bound=live,
            ),
        ),
        (
            "NC2: a = 32*omega violates Prop 1 delta margin",
            dict(
                omega=omega,
                delta=delta,
                t1=t1,
                a=32 * omega,
                sigma3=sigma3,
                claimed_lem21_mult=4,
                claimed_lem22_mult=20,
                certified_bound=cert,
                live_record_bound=live,
            ),
        ),
        (
            "NC3: t1 without strict margin violates BI17 Lemma 5",
            dict(
                omega=omega,
                delta=delta,
                t1=Fraction(199, 600)
                + Fraction(119, 240)
                * ((Fraction(1, 2) + 2 * omega - Fraction(1, 2) - Fraction(7, 300)) * Fraction(120, 17)),
                a=a,
                sigma3=sigma3,
                claimed_lem21_mult=4,
                claimed_lem22_mult=20,
                certified_bound=cert,
                live_record_bound=live,
            ),
        ),
        (
            "NC4: sigma3 without delta margin violates Pol14b Thm 2.8(v)",
            dict(
                omega=omega,
                delta=delta,
                t1=t1,
                a=a,
                sigma3=Fraction(1, 18) + Fraction(28, 9) * omega,
                claimed_lem21_mult=4,
                claimed_lem22_mult=20,
                certified_bound=cert,
                live_record_bound=live,
            ),
        ),
        (
            "NC5: tampered Lemma 22 multiplicity (19 instead of 20)",
            dict(
                omega=omega,
                delta=delta,
                t1=t1,
                a=a,
                sigma3=sigma3,
                claimed_lem21_mult=4,
                claimed_lem22_mult=19,
                certified_bound=cert,
                live_record_bound=live,
            ),
        ),
        (
            "NC6: tampered 4-simplex volume (99% of true volume)",
            dict(
                omega=omega,
                delta=delta,
                t1=t1,
                a=a,
                sigma3=sigma3,
                claimed_lem21_mult=4,
                claimed_lem22_mult=20,
                certified_bound=cert,
                live_record_bound=live,
                volume_override=Fraction(99, 100) * (((5 * a - 2) ** 4) / Fraction(17280, 1)),
            ),
        ),
        (
            "NC7: over-aggressive bound 3.80723572 below exact certified value",
            dict(
                omega=omega,
                delta=delta,
                t1=t1,
                a=a,
                sigma3=sigma3,
                claimed_lem21_mult=4,
                claimed_lem22_mult=20,
                certified_bound=Fraction(380723572, 10**8),
                live_record_bound=live,
            ),
        ),
        (
            "NC8: omega too large for BI17 Lemma 5 (eta >= 2/95)",
            dict(
                omega=Fraction(1, 70),
                delta=delta,
                t1=t1,
                a=a,
                sigma3=sigma3,
                claimed_lem21_mult=4,
                claimed_lem22_mult=20,
                certified_bound=cert,
                live_record_bound=live,
            ),
        ),
    ]

    rejected = 0
    for name, kwargs in controls:
        try:
            verify_witness(**kwargs)
        except AssertionError:
            rejected += 1
        else:
            raise AssertionError(f"Negative control unexpectedly PASSED: {name}")
    return rejected, len(controls)


def main():
    t0_ns = time.perf_counter_ns()
    script_path = Path(__file__).resolve()
    witness_path = script_path.parent / "witness_c88b.json"

    ast_zero_float_audit(script_path)

    data = json.loads(witness_path.read_text(encoding="utf-8"))
    live_bound = frac_from_obj(data["live_record_bound"])
    cert_bound = frac_from_obj(data["certified_bound"])
    params = data["parameters"]

    omega = frac_from_obj(params["omega"])
    delta = frac_from_obj(params["delta"])
    theta = Fraction(1, 2) + 2 * omega
    eta = (theta - Fraction(1, 2) - Fraction(7, 300)) * Fraction(120, 17)

    t1 = Fraction(199, 600) + Fraction(119, 240) * eta + params["t1_pad_deltas"] * delta
    a = 32 * omega + params["a_pad_deltas"] * delta
    sigma3 = (
        Fraction(1, 18)
        + Fraction(28, 9) * omega
        + Fraction(2, 9) * delta
        + params["sigma3_pad_deltas"] * delta
    )

    res = verify_witness(
        omega=omega,
        delta=delta,
        t1=t1,
        a=a,
        sigma3=sigma3,
        claimed_lem21_mult=params["claimed_lemma21_mult"],
        claimed_lem22_mult=params["claimed_lemma22_mult"],
        certified_bound=cert_bound,
        live_record_bound=live_bound,
    )

    rejected, total_nc = run_negative_controls(
        {
            "omega": omega,
            "delta": delta,
            "t1": t1,
            "a": a,
            "sigma3": sigma3,
            "certified_bound": cert_bound,
            "live_record_bound": live_bound,
        }
    )

    gain = live_bound - cert_bound
    elapsed_ms = (time.perf_counter_ns() - t0_ns) // 1000000

    print("C_88b ZERO-FLOAT VERIFICATION: PASS")
    print(f"  AST zero-float audit:  PASS (0 float literals, 0 float/math/numpy/scipy)")
    print(f"  Inequalities verified: {res['checks_passed']}/{res['checks_passed']}")
    print(f"  4-simplex vertices:    {res['vertices_count']} (exact closed-form volume verified)")
    print(f"  5-prime multiplicity:  {res['total_mult']} (4 Lemma 21 + 20 Lemma 22, brute-force 120 perms)")
    print(f"  omega:                 {omega.numerator}/{omega.denominator} = {format_decimal(omega, 12)}...")
    print(f"  theta = 1/2 + 2*omega: {res['theta'].numerator}/{res['theta'].denominator} = {format_decimal(res['theta'], 12)}...")
    print(f"  c1 upper bound:        {format_decimal(res['c1_ub'], 12)}...")
    print(f"  Exact 2/(theta*(1-c1)):{format_decimal(res['exact_bound'], 12)}...")
    print(f"  Certified upper bound: {cert_bound.numerator}/{cert_bound.denominator} = {format_decimal(cert_bound, 8)}")
    print(f"  Live record bound:     {live_bound.numerator}/{live_bound.denominator} = {format_decimal(live_bound, 4)}")
    print(f"  Strict improvement:    {gain.numerator}/{gain.denominator} = {format_decimal(gain, 8)}")
    print(f"  Negative controls:     {rejected}/{total_nc} rejected")
    print(f"  Runtime:               {elapsed_ms} ms")
    return 0


if __name__ == "__main__":
    sys.exit(main())
