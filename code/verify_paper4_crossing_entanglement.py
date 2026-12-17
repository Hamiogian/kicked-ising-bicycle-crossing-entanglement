#!/usr/bin/env python3
"""
Exact integer and outward-rounded rational verification suite for Paper IV:
  "Unconditional Arbitrary-Dimension Finite-Fidelity Crossing-Entanglement Lower Bounds
   and the Exact 3 -> sqrt(5) -> 2 -> sqrt(3) Branch-Count Hierarchy"

Strictly pure integer and fractions.Fraction arithmetic (zero float, zero Decimal,
zero math floating-point calls; standard library only). Must be executed without -O.

Verified finite instances, outward-rounded rational intervals, and algebraic/combinatorial certificates:
  Part A: Outward-rounded pure-Fraction certification of pi (Machin), strict alternating-series
          single-point and non-degenerate interval nesting tests (blocking inward truncation
          errors on atan, sqrt2*atan, and sin_bounds on both points and pi/(2M) intervals for M=2..8),
          explicit TypeError/ValueError runtime domain and type guards on sin_bounds and
          sqrt_rat_bounds, exact grid-point and tiny-positive checks on sqrt_rat_bounds,
          half-angle identity cos(2*arctan(1/sqrt(2))) = 1/3, Delta_2 = 2*sqrt(2),
          Delta_3 in (3.3247585438, 3.3247585439), and regular 2M-gon widths
          Delta_{2M}^{poly} = 2*M*sin(pi/(2*M)) for M = 2, 3, 4.
  Part B: Universal quadratic root polynomial identity on a degree-determining grid, negative
          unnormalized dot-product witness on hexagon cut (+++) with weights (4, 1, 1),
          exact cyclotomic-ring Z[z]/(z^M + 1) identity (1 - z) sum_{j=1}^M sigma_{r,j} z^{j-1} = 2 z^r
          for M = 2..16 (1-based j, 0-based r), regular hexagon Gram norms and explicit relabeling
          bridge (swap channels 2, 3) to the PSD-optimal matrix G_rel = (3I - u u^T)/2 with exact
          characteristic polynomial lambda*(lambda - 3/2)^2, null vector G_rel u = 0, exact dual
          identity S_1 + S_2 + S_3 = 12 - u^T G u, and exact 3x3 determinant/Cramer & elimination
          proof of unique equality solution (a, b, c) = (-1/2, 1/2, 1/2).
  Part C: Exhaustive signed-permutation group B_3 transitivity on all 1-, 2-, 3-, and 4-subsets
          of the 4 antipodal bipartitions of 3 Bell channels (orbit sizes 4, 6, 4, 1);
          parameter-driven shifted-crossing exponent and explicit 6-endpoint cut-compatibility
          verification for K = 2 (including grouping/ungrouping), K = 3 (including Branch 1
          parameter derivation), and recursive d = 2..6 (K = 2^{d-1}, balanced and unbalanced).
  Part D: Exact single-cut leg-swap comparisons for balanced cross-polytopes (d = 2..8) and
          regular 2M-gons (M = 2..8), parameter-driven finite-m counterexample (m = 5, K = 2, F = 1
          on hexagon) illustrating why geometric superiority is asymptotic in leading slope, and
          outward-rounded rational enclosures for the m = 100, F = 1/16 lower-bound expressions.
"""

import ast
from fractions import Fraction
from itertools import combinations, permutations, product
from pathlib import Path

if not __debug__:
    raise RuntimeError("verify_paper4_crossing_entanglement.py must be run without -O.")


# ---------------------------------------------------------------------------
# 0. Self-audit: zero float / Decimal / math imports or float constants
# ---------------------------------------------------------------------------

def self_audit_exact_ast() -> None:
    src = Path(__file__).read_text(encoding="utf-8")
    tree = ast.parse(src)
    forbidden_names = {"float", "Decimal", "complex"}
    forbidden_mods = {"math", "cmath", "decimal", "numpy", "scipy", "sympy"}
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and type(node.value).__name__ in {"float", "complex"}:
            raise AssertionError(f"Forbidden numeric constant: {node.value!r}")
        if isinstance(node, ast.Name) and node.id in forbidden_names:
            raise AssertionError(f"Forbidden identifier: {node.id}")
        if isinstance(node, ast.ImportFrom) and node.module in forbidden_mods:
            raise AssertionError(f"Forbidden import module: {node.module}")
        if isinstance(node, (ast.Import, ast.ImportFrom)):
            for alias in node.names:
                if alias.name in forbidden_mods:
                    raise AssertionError(f"Forbidden import: {alias.name}")


# ---------------------------------------------------------------------------
# 1. Outward-rounded pure-Fraction elementary bounds
# ---------------------------------------------------------------------------

def atan_inv_bounds(inv_x: int, terms: int) -> tuple[Fraction, Fraction]:
    """
    Outward-rounded bounds [lo, hi] for arctan(1 / inv_x) via the alternating Taylor series
    sum_{k>=0} (-1)^k / ((2k+1) * inv_x^{2k+1}), valid for integer inv_x >= 1.
    Requires even `terms >= 2`: partial sum up to odd index k = terms - 1 gives lo < val,
    and adding the next positive term k = terms gives hi > val.
    """
    assert type(inv_x) is int and inv_x >= 1
    assert type(terms) is int and terms >= 2 and (terms % 2 == 0)
    s = Fraction(0)
    inv_x2 = inv_x * inv_x
    denom_pow = inv_x
    for k in range(terms):
        term = Fraction(1, (2 * k + 1) * denom_pow)
        if k & 1:
            s -= term
        else:
            s += term
        denom_pow *= inv_x2
    lo = s
    hi = s + Fraction(1, (2 * terms + 1) * denom_pow)
    assert lo < hi
    return lo, hi


def pi_bounds(terms: int = 30) -> tuple[Fraction, Fraction]:
    """Machin's identity: pi = 16*arctan(1/5) - 4*arctan(1/239)."""
    a5_lo, a5_hi = atan_inv_bounds(5, terms)
    a239_lo, a239_hi = atan_inv_bounds(239, terms)
    lo = 16 * a5_lo - 4 * a239_hi
    hi = 16 * a5_hi - 4 * a239_lo
    assert lo < hi
    return lo, hi


def sqrt2_atan_inv_sqrt2_bounds(terms: int = 60) -> tuple[Fraction, Fraction]:
    """
    Exact alternating series:
      sqrt(2) * arctan(1/sqrt(2)) = sum_{j>=0} (-1)^j / (2^j * (2j + 1)).
    """
    assert type(terms) is int and terms >= 2 and (terms % 2 == 0)
    s = Fraction(0)
    pow2 = 1
    for j in range(terms):
        term = Fraction(1, pow2 * (2 * j + 1))
        if j & 1:
            s -= term
        else:
            s += term
        pow2 <<= 1
    lo = s
    hi = s + Fraction(1, pow2 * (2 * terms + 1))
    assert lo < hi
    return lo, hi


def sin_bounds(
    x_lo: Fraction,
    x_hi: Fraction,
    terms: int = 20,
    audit_log: set[tuple[Fraction, Fraction, int]] | None = None,
) -> tuple[Fraction, Fraction]:
    """
    Outward-rounded bounds for sin(x) on the strictly monotonic safe domain
    0 < x_lo <= x <= x_hi <= 1 (< pi/2), with strict Fraction type (TypeError)
    and domain/parity checks (ValueError) enforced prior to any division.
    """
    if type(x_lo) is not Fraction or type(x_hi) is not Fraction:
        raise TypeError("sin_bounds requires exact Fraction endpoints.")
    if type(terms) is not int:
        raise TypeError("sin_bounds requires exact int terms.")
    if not (Fraction(0) < x_lo <= x_hi <= Fraction(1)):
        raise ValueError("sin_bounds requires 0 < x_lo <= x_hi <= 1.")
    if terms < 2 or (terms % 2 != 0):
        raise ValueError("sin_bounds requires even terms >= 2.")

    def eval_series(x: Fraction) -> tuple[Fraction, Fraction]:
        s = Fraction(0)
        x2 = x * x
        num = x
        fact = 1
        for k in range(terms):
            if k > 0:
                fact *= (2 * k) * (2 * k + 1)
            term = num / fact
            if k & 1:
                s -= term
            else:
                s += term
            num *= x2
        lo = s
        fact_next = fact * (2 * terms) * (2 * terms + 1)
        hi = s + num / fact_next
        assert lo < hi
        return lo, hi

    lo_l, _ = eval_series(x_lo)
    _, hi_r = eval_series(x_hi)
    assert type(lo_l) is Fraction and type(hi_r) is Fraction
    assert lo_l < hi_r
    if audit_log is not None:
        audit_log.add((x_lo, x_hi, terms))
    return lo_l, hi_r


def int_isqrt(n: int) -> int:
    """Exact integer floor(sqrt(n)) via pure-integer Newton iteration (zero math import)."""
    if type(n) is not int:
        raise TypeError("int_isqrt requires exact int.")
    if n < 0:
        raise ValueError("int_isqrt requires n >= 0.")
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 1) >> 1)
    while True:
        y = (x + n // x) >> 1
        if y >= x:
            assert x * x <= n < (x + 1) * (x + 1)
            return x
        x = y


def sqrt_rat_bounds(val: Fraction, scale_pow10: int = 20) -> tuple[Fraction, Fraction]:
    """Outward-rounded pure-Fraction bounds [lo, hi] for sqrt(val), val > 0."""
    if type(val) is not Fraction or type(scale_pow10) is not int:
        raise TypeError("sqrt_rat_bounds requires exact Fraction val and exact int scale_pow10.")
    if val <= 0 or scale_pow10 < 0:
        raise ValueError("sqrt_rat_bounds requires val > 0 and scale_pow10 >= 0.")
    S = 10 ** scale_pow10
    scaled_floor = (val.numerator * S * S) // val.denominator
    k = int_isqrt(scaled_floor)
    lo = Fraction(k, S)
    hi = Fraction(k + 1, S)
    assert lo * lo <= val < hi * hi
    return lo, hi


# ---------------------------------------------------------------------------
# Part A: Alternating-series nesting guards & Delta_2, Delta_3, Delta_{2M}^{poly}
# ---------------------------------------------------------------------------

def verify_part_a() -> None:
    # A.1: Strict single-point alternating-series nesting checks (kills inward truncation mutants!)
    for inv_x in (1, 5, 239):
        a_lo4, a_hi4 = atan_inv_bounds(inv_x, 4)
        a_lo6, a_hi6 = atan_inv_bounds(inv_x, 6)
        assert a_lo4 < a_lo6 < a_hi6 < a_hi4

    sa_lo6, sa_hi6 = sqrt2_atan_inv_sqrt2_bounds(6)
    sa_lo8, sa_hi8 = sqrt2_atan_inv_sqrt2_bounds(8)
    assert sa_lo6 < sa_lo8 < sa_hi8 < sa_hi6

    # Independent factorial sin Taylor partial sum helper (used for point AND interval checks)
    def indep_sin_partial(x: Fraction, n_terms: int) -> Fraction:
        acc = Fraction(0)
        fact = 1
        xp = x
        x2 = x * x
        for k in range(n_terms):
            if k > 0:
                fact *= (2 * k) * (2 * k + 1)
            acc += (-xp if (k & 1) else xp) / fact
            xp *= x2
        return acc

    # Direct single-point nesting, boundary x = 1 tests (kills sin-end), and independent factorial checks
    x_half = Fraction(1, 2)
    s_lo20, s_hi20 = sin_bounds(x_half, x_half, 20)
    s_lo22, s_hi22 = sin_bounds(x_half, x_half, 22)
    assert s_lo20 < s_lo22 < s_hi22 < s_hi20
    assert s_lo20 < indep_sin_partial(x_half, 22) < s_hi20
    # Valid upper-boundary x_hi = 1 checks: point (1, 1, 2) and non-degenerate interval (1/2, 1, 2)
    try:
        s_one_lo, s_one_hi = sin_bounds(Fraction(1), Fraction(1), 2)
        s_iv1_lo, s_iv1_hi = sin_bounds(x_half, Fraction(1), 2)
    except Exception as exc:
        raise AssertionError(f"sin_bounds rejected valid x_hi = 1 input: {exc!r}") from exc
    assert (s_one_lo, s_one_hi) == (Fraction(5, 6), Fraction(101, 120))
    assert s_iv1_lo == sin_bounds(x_half, x_half, 2)[0] and s_iv1_hi == Fraction(101, 120)

    # Strict TypeError / ValueError boundary checks on sin_bounds (kills sin-type, sin-domain, sin-zero)
    for bad_type_args in (
        (1, 1, 2),
        (Fraction(1, 2), 1, 2),
        (1, Fraction(1, 2), 2),
        (True, Fraction(1, 2), 2),
        (Fraction(1, 2), Fraction(1, 2), True),
    ):
        exc_type: type[BaseException] | None = None
        try:
            sin_bounds(bad_type_args[0], bad_type_args[1], bad_type_args[2])  # type: ignore[arg-type]
        except Exception as exc:
            exc_type = type(exc)
        assert exc_type is TypeError, f"sin_bounds expected TypeError on {bad_type_args!r}, got {exc_type!r}"

    for bad_val_args in (
        (Fraction(1), Fraction(19, 10), 2),
        (Fraction(0), Fraction(1, 2), 2),
        (Fraction(3, 4), Fraction(1, 2), 2),
        (Fraction(1, 2), Fraction(1, 2), 3),
        (Fraction(1), Fraction(1), 0),
        (Fraction(1, 2), Fraction(1, 2), -2),
    ):
        exc_type = None
        try:
            sin_bounds(bad_val_args[0], bad_val_args[1], bad_val_args[2])
        except Exception as exc:
            exc_type = type(exc)
        assert exc_type is ValueError, f"sin_bounds expected ValueError on {bad_val_args!r}, got {exc_type!r}"

    # Strict TypeError / ValueError and exact grid-point tests on sqrt_rat_bounds (kills sqrt-scale & sqrt-square)
    for bad_sq_type in ((4, 2), (Fraction(4), True), (Fraction(4), "1")):
        exc_type = None
        try:
            sqrt_rat_bounds(bad_sq_type[0], bad_sq_type[1])  # type: ignore[arg-type]
        except Exception as exc:
            exc_type = type(exc)
        assert exc_type is TypeError, f"sqrt_rat_bounds expected TypeError on {bad_sq_type!r}, got {exc_type!r}"

    for bad_sq_val in ((Fraction(4), -1), (Fraction(0), 2), (Fraction(-1), 2)):
        exc_type = None
        try:
            sqrt_rat_bounds(bad_sq_val[0], bad_sq_val[1])
        except Exception as exc:
            exc_type = type(exc)
        assert exc_type is ValueError, f"sqrt_rat_bounds expected ValueError on {bad_sq_val!r}, got {exc_type!r}"

    # Exact grid points (lo^2 == val < hi^2), tiny positive (k = 0), and non-grid point
    sq4_lo, sq4_hi = sqrt_rat_bounds(Fraction(4), 0)
    assert sq4_lo == Fraction(2) and sq4_hi == Fraction(3) and sq4_lo * sq4_lo == Fraction(4) < sq4_hi * sq4_hi
    sqq_lo, sqq_hi = sqrt_rat_bounds(Fraction(1, 4), 10)
    assert sqq_lo == Fraction(1, 2) and sqq_hi == Fraction(5 * 10**9 + 1, 10**10)
    sqt_lo, sqt_hi = sqrt_rat_bounds(Fraction(1, 10**30), 0)
    assert sqt_lo == Fraction(0) and sqt_hi == Fraction(1)
    sq2_lo, sq2_hi = sqrt_rat_bounds(Fraction(2), 10)
    assert sq2_lo * sq2_lo < Fraction(2) < sq2_hi * sq2_hi

    # Non-degenerate interval nesting checks on sin_bounds across all 28 pi/(2M) intervals
    # ({24, 30} x {2..8} x {20, 22}), locked directly at the sin_bounds evaluator boundary.
    observed_sin_iv: set[tuple[Fraction, Fraction, int]] = set()
    for p_terms in (24, 30):
        p_lo, p_hi = pi_bounds(p_terms)
        for M in range(2, 9):
            xl, xr = p_lo / (2 * M), p_hi / (2 * M)
            assert xl < xr
            iv_lo20, iv_hi20 = sin_bounds(xl, xr, 20, audit_log=observed_sin_iv)
            iv_lo22, iv_hi22 = sin_bounds(xl, xr, 22, audit_log=observed_sin_iv)
            pt_lo20, _ = sin_bounds(xl, xl, 20)
            _, pt_hi20 = sin_bounds(xr, xr, 20)
            assert iv_lo20 == pt_lo20 and iv_hi20 == pt_hi20
            # Strict nesting of two computed non-degenerate interval enclosures (20-term strictly encloses 22-term)
            assert iv_lo20 < iv_lo22 < indep_sin_partial(xl, 24)
            assert indep_sin_partial(xr, 24) < iv_hi22 < iv_hi20

    expected_sin_iv: set[tuple[Fraction, Fraction, int]] = set()
    for p_terms in (24, 30):
        p_lo_e, p_hi_e = pi_bounds(p_terms)
        for m_val in (2, 3, 4, 5, 6, 7, 8):
            expected_sin_iv.add((p_lo_e / (2 * m_val), p_hi_e / (2 * m_val), 20))
            expected_sin_iv.add((p_lo_e / (2 * m_val), p_hi_e / (2 * m_val), 22))
    assert len(expected_sin_iv) == 28
    assert observed_sin_iv == expected_sin_iv

    # A.2: Machin pi, half-angle identity, Delta_2, Delta_3, and Delta_{2M}^{poly} (M = 2, 3, 4)
    pi_lo, pi_hi = pi_bounds(30)
    assert Fraction(314159265358, 10**11) < pi_lo < pi_hi < Fraction(314159265359, 10**11)

    t2 = Fraction(1, 2)
    assert (1 - t2) / (1 + t2) == Fraction(1, 3)

    sa_lo, sa_hi = sqrt2_atan_inv_sqrt2_bounds(60)
    d3_lo = 12 * sa_lo / pi_hi
    d3_hi = 12 * sa_hi / pi_lo
    assert Fraction(33247585438, 10**10) < d3_lo < d3_hi < Fraction(33247585439, 10**10)

    d2_lo, d2_hi = sqrt_rat_bounds(Fraction(8))
    assert Fraction(2828427124, 10**9) < d2_lo < d2_hi < Fraction(2828427125, 10**9)

    s2_lo, s2_hi = sin_bounds(pi_lo / 4, pi_hi / 4)
    assert Fraction(2828427124, 10**9) < 4 * s2_lo < 4 * s2_hi < Fraction(2828427125, 10**9)

    s3_lo, s3_hi = sin_bounds(pi_lo / 6, pi_hi / 6)
    assert 6 * s3_lo < Fraction(3) < 6 * s3_hi
    assert Fraction(2999999999, 10**9) < 6 * s3_lo < 6 * s3_hi < Fraction(3000000001, 10**9)

    s4_lo, s4_hi = sin_bounds(pi_lo / 8, pi_hi / 8)
    assert Fraction(3061467, 10**6) < 8 * s4_lo < 8 * s4_hi < Fraction(3061468, 10**6)

    assert d2_hi < Fraction(3) < 8 * s4_lo < 8 * s4_hi < pi_lo < pi_hi < d3_lo
    print("[PASS] Part A: Strict alternating-series nesting + pi, Delta_2, Delta_3, Delta_{2M}^{poly} (M=2,3,4).")


# ---------------------------------------------------------------------------
# Part B: Root bound, 1-based cyclotomic sums, and hexagon PSD optimality
# ---------------------------------------------------------------------------

def verify_part_b() -> None:
    # B.1: Polynomial identity (1 - eps*c + eps^2/2)^2 - (1 - 2*eps*c + eps^2) == eps^2*(c - eps/2)^2
    # Checked on a grid exceeding degree (2, 4) in (c, eps) (algebraic proof is in Lemma 1).
    grid_c = [Fraction(k, 10) for k in range(-10, 11)]
    grid_e = [Fraction(k, 10) for k in range(0, 11)]
    for c in grid_c:
        for eps in grid_e:
            rhs = 1 - eps * c + (eps * eps) / 2
            rad = 1 - 2 * eps * c + eps * eps
            assert rhs >= Fraction(1, 2) and rad >= 0
            assert rhs * rhs - rad == (eps * eps) * (c - eps / 2) * (c - eps / 2)

    # B.2: Unnormalized negative dot-product witness on regular hexagon cut (+++) with weights (4, 1, 1):
    # v_1 = (1, 0), v_2 = (1/2, sqrt(3)/2), v_3 = (-1/2, sqrt(3)/2).
    G_hex = [
        [Fraction(1), Fraction(1, 2), Fraction(-1, 2)],
        [Fraction(1, 2), Fraction(1), Fraction(1, 2)],
        [Fraction(-1, 2), Fraction(1, 2), Fraction(1)],
    ]
    w_neg = [Fraction(4), Fraction(1), Fraction(1)]
    assert sum(w_neg[j] * G_hex[2][j] for j in range(3)) == Fraction(-1, 2) < 0

    # B.3: Exact cyclotomic identity in Z[z]/(z^M + 1) for M = 2..16 with 1-based j = 1..M
    # and 0-based cut index r = 0..M-1: sigma_{r, j} = -1 iff 1 <= j <= r, else +1.
    # (1 - z) * sum_{j=1}^M sigma_{r, j} z^{j-1} == 2 * z^r (mod z^M + 1).
    for M in range(2, 17):
        seen_cuts: set[tuple[int, ...]] = set()
        for r in range(M):
            sig = tuple(-1 if (1 <= j <= r) else 1 for j in range(1, M + 1))
            seen_cuts.add(sig)
            prod_c = [0] * M
            prod_c[0] = sig[0] + sig[M - 1]
            for k in range(1, M):
                prod_c[k] = sig[k] - sig[k - 1]
            expected = [2 if k == r else 0 for k in range(M)]
            assert prod_c == expected
        assert len(seen_cuts) == M

    # B.4: Regular hexagon 3-cut squared norms on (+++), (-++), (--+)
    hex_cuts = [(1, 1, 1), (-1, 1, 1), (-1, -1, 1)]
    def norm_sq(G: list[list[Fraction]], t: tuple[Fraction, ...], s: tuple[int, ...]) -> Fraction:
        return sum(
            (s[i] * t[i]) * (s[j] * t[j]) * G[i][j]
            for i in range(len(t))
            for j in range(len(t))
        )

    for t_int in ((1, 1, 1), (2, 3, 5), (4, 1, 1), (3, 7, 11)):
        t = tuple(Fraction(x) for x in t_int)
        t1, t2, t3 = t
        D = t1 * t1 + t2 * t2 + t3 * t3
        expected = [
            D + t1 * t2 + t2 * t3 - t1 * t3,
            D - t1 * t2 + t2 * t3 + t1 * t3,
            D + t1 * t2 - t2 * t3 + t1 * t3,
        ]
        assert [norm_sq(G_hex, t, s) for s in hex_cuts] == expected
    assert [norm_sq(G_hex, (Fraction(2), Fraction(3), Fraction(5)), s) for s in hex_cuts] == [
        Fraction(49), Fraction(57), Fraction(39)
    ]

    # B.5: Explicit relabeling bridge (swap channels 2 and 3: w = (v_1, v_3, v_2))
    # maps hexagon cuts {(+++), (-++), (--+)} -> {(+++), (-++), (+-+)} (up to global flip of (-+-)).
    perm = (0, 2, 1)
    G_rel = [[G_hex[perm[i]][perm[j]] for j in range(3)] for i in range(3)]
    assert G_rel == [
        [Fraction(1), Fraction(-1, 2), Fraction(1, 2)],
        [Fraction(-1, 2), Fraction(1), Fraction(1, 2)],
        [Fraction(1, 2), Fraction(1, 2), Fraction(1)],
    ]
    # Verify relabeled cuts match {(+++), (-++), (+-+)} up to global sign flip
    rel_cuts = []
    for s in hex_cuts:
        sp = (s[perm[0]], s[perm[1]], s[perm[2]])
        rel_cuts.append(sp if sp[2] == 1 else (-sp[0], -sp[1], -sp[2]))
    assert rel_cuts == [(1, 1, 1), (-1, 1, 1), (1, -1, 1)]

    # Verify G_rel == (3*I - u*u^T)/2 for u = (1, 1, -1)^T, G_rel * u = 0, PSD charpoly lambda*(lambda - 3/2)^2,
    # and all three cut squared norms equal 4 at m = 1.
    u = [Fraction(1), Fraction(1), Fraction(-1)]
    for i in range(3):
        for j in range(3):
            target = (Fraction(3) if i == j else Fraction(0)) - u[i] * u[j]
            assert G_rel[i][j] == target / 2
    assert [sum(G_rel[i][j] * u[j] for j in range(3)) for i in range(3)] == [Fraction(0)] * 3
    # Characteristic polynomial of 3x3 matrix G_rel: det(lam*I - G_rel) = lam^3 - tr*lam^2 + p2*lam - det
    tr = sum(G_rel[i][i] for i in range(3))
    p2 = (
        (G_rel[0][0] * G_rel[1][1] - G_rel[0][1] * G_rel[1][0])
        + (G_rel[0][0] * G_rel[2][2] - G_rel[0][2] * G_rel[2][0])
        + (G_rel[1][1] * G_rel[2][2] - G_rel[1][2] * G_rel[2][1])
    )
    det_g = (
        G_rel[0][0] * (G_rel[1][1] * G_rel[2][2] - G_rel[1][2] * G_rel[2][1])
        - G_rel[0][1] * (G_rel[1][0] * G_rel[2][2] - G_rel[1][2] * G_rel[2][0])
        + G_rel[0][2] * (G_rel[1][0] * G_rel[2][1] - G_rel[1][1] * G_rel[2][0])
    )
    # Match (lam)*(lam - 3/2)^2 = lam^3 - 3*lam^2 + (9/4)*lam - 0 -> eigenvalues (3/2, 3/2, 0) >= 0 (PSD, rank 2)
    assert (tr, p2, det_g) == (Fraction(3), Fraction(9, 4), Fraction(0))
    assert [norm_sq(G_rel, (Fraction(1), Fraction(1), Fraction(1)), s) for s in rel_cuts] == [
        Fraction(4), Fraction(4), Fraction(4)
    ]

    # Exact algebraic uniqueness of equality S_1 = S_2 = S_3 = 4:
    # Linear system M * [a, b, c]^T = [1, 1, 1]^T where S_i = 3 + (M * [a, b, c]^T)_i.
    def det3(mat: list[list[Fraction]]) -> Fraction:
        return (
            mat[0][0] * (mat[1][1] * mat[2][2] - mat[1][2] * mat[2][1])
            - mat[0][1] * (mat[1][0] * mat[2][2] - mat[1][2] * mat[2][0])
            + mat[0][2] * (mat[1][0] * mat[2][1] - mat[1][1] * mat[2][0])
        )

    M_lin = [
        [Fraction(2), Fraction(2), Fraction(2)],
        [Fraction(-2), Fraction(-2), Fraction(2)],
        [Fraction(-2), Fraction(2), Fraction(-2)],
    ]
    rhs_eq = [Fraction(1), Fraction(1), Fraction(1)]
    det_M = det3(M_lin)
    assert det_M == Fraction(-32) and det_M != 0  # invertible => unique solution over all of R^3
    sol_cramer = []
    for col in range(3):
        M_col = [[rhs_eq[r] if c == col else M_lin[r][c] for c in range(3)] for r in range(3)]
        sol_cramer.append(det3(M_col) / det_M)
    a_u, b_u, c_u = sol_cramer
    assert (a_u, b_u, c_u) == (Fraction(-1, 2), Fraction(1, 2), Fraction(1, 2))
    # Independent symbolic row-difference elimination directly on M_lin (without substituting sol_cramer):
    # Row 0 - Row 1 = (4, 4, 0) => b = -a; Row 0 - Row 2 = (4, 0, 4) => c = -a;
    # substituting (a, -a, -a) into Row 0 gives coeff_a * a = rhs_eq[0] => a = -1/2.
    diff_01 = [M_lin[0][j] - M_lin[1][j] for j in range(3)]
    diff_02 = [M_lin[0][j] - M_lin[2][j] for j in range(3)]
    assert diff_01 == [Fraction(4), Fraction(4), Fraction(0)] and rhs_eq[0] - rhs_eq[1] == 0
    assert diff_02 == [Fraction(4), Fraction(0), Fraction(4)] and rhs_eq[0] - rhs_eq[2] == 0
    ratio_b_over_a = -diff_01[0] / diff_01[1]
    ratio_c_over_a = -diff_02[0] / diff_02[2]
    eff_a_coeff = M_lin[0][0] + M_lin[0][1] * ratio_b_over_a + M_lin[0][2] * ratio_c_over_a
    assert eff_a_coeff != 0
    a_elim = rhs_eq[0] / eff_a_coeff
    elim_sol = (a_elim, a_elim * ratio_b_over_a, a_elim * ratio_c_over_a)
    assert elim_sol == (a_u, b_u, c_u)
    assert [3 + sum(M_lin[r][c] * sol_cramer[c] for c in range(3)) for r in range(3)] == [Fraction(4)] * 3

    # Exact dual affine identity S_1 + S_2 + S_3 == 12 - u^T G u checked over degree-determining sample
    for a in (Fraction(-1, 2), Fraction(0), Fraction(1, 3), Fraction(1, 2)):
        for b in (Fraction(-1, 2), Fraction(0), Fraction(1, 2)):
            for c in (Fraction(-1, 2), Fraction(0), Fraction(1, 2)):
                s1 = 3 + 2 * (a + b + c)
                s2 = 3 + 2 * (-a - b + c)
                s3 = 3 + 2 * (-a + b - c)
                uGu = 3 + 2 * a - 2 * b - 2 * c
                assert s1 + s2 + s3 == 12 - uGu
                if s1 == 4 and s2 == 4 and s3 == 4:
                    assert (a, b, c) == (Fraction(-1, 2), Fraction(1, 2), Fraction(1, 2))

    print("[PASS] Part B: Root bound, 1-based cyclotomic sums (M=2..16), relabeling bridge & PSD optimality.")


# ---------------------------------------------------------------------------
# Part C: B_3 transitivity & parameter-driven crossing-construction checks
# ---------------------------------------------------------------------------

def verify_part_c() -> None:
    cuts = [(1, 1, 1), (-1, 1, 1), (1, -1, 1), (-1, -1, 1)]

    def canon(s: tuple[int, int, int]) -> tuple[int, int, int]:
        return s if s[2] == 1 else (-s[0], -s[1], -s[2])

    group_actions = []
    for perm in permutations(range(3)):
        for flips in product((-1, 1), repeat=3):
            def make_act(p, f):
                return lambda s: canon((f[0] * s[p[0]], f[1] * s[p[1]], f[2] * s[p[2]]))
            group_actions.append(make_act(perm, flips))
    assert len(group_actions) == 48
    # Action on the 4 antipodal cuts yields all 24 permutations (S_4)
    distinct_perms = {tuple(act(c) for c in cuts) for act in group_actions}
    assert len(distinct_perms) == 24

    expected_sizes = {1: 4, 2: 6, 3: 4, 4: 1}
    for k in (1, 2, 3, 4):
        subsets = [frozenset(sub) for sub in combinations(cuts, k)]
        assert len(subsets) == expected_sizes[k]
        orbit = {frozenset(act(c) for c in subsets[0]) for act in group_actions}
        assert orbit == set(subsets)

    for c1, c2 in combinations(cuts, 2):
        same = sum(1 for x, y in zip(c1, c2) if x == y)
        same_flipped = sum(1 for x, y in zip(c1, c2) if x == -y)
        assert max(same, same_flipped) == 2 and min(same, same_flipped) == 1

    # Parameter-driven shifted-crossing helper (squared exponents)
    def shifted_split_sq(t_sq: Fraction, u_sq: Fraction, delta: Fraction) -> tuple[Fraction, Fraction]:
        S = t_sq + u_sq
        assert -S < delta < S
        return S + delta, S - delta

    # Helper enforcing strict antipodal 3:3 membership (one endpoint per channel per side,
    # complementary across sides) BEFORE canonicalizing to the 3-channel antipodal cut vector.
    all_ends = frozenset(["1+", "1-", "2+", "2-", "3+", "3-"])
    def antipodal_cut_sign(sp: frozenset[str], sn: frozenset[str]) -> tuple[int, int, int]:
        assert sp.isdisjoint(sn) and (sp | sn) == all_ends
        assert len(sp) == 3 and len(sn) == 3
        for j in (1, 2, 3):
            has_p = f"{j}+" in sp
            has_m = f"{j}-" in sp
            assert has_p != has_m, f"non-antipodal cut on channel {j}: {sp!r}"
            assert (f"{j}+" in sn) == has_m and (f"{j}-" in sn) == has_p
        v = tuple(1 if f"{j}+" in sp else -1 for j in (1, 2, 3))
        return canon(v)

    # K = 2 construction: explicit 6-endpoint grouping of agreeing channels (1, 2) into super-channel
    # G+ = {1+, 2+}, G- = {1-, 2-} (weight 1 + 1 = 2 -> t^2 = 4) vs channel 3 (weight 1 -> u^2 = 1), delta = 0
    g_pos, g_neg = frozenset(["1+", "2+"]), frozenset(["1-", "2-"])
    assert len(g_pos) == 2 and len(g_neg) == 2 and g_pos.isdisjoint(g_neg)
    assert all((f"{j}+" in g_pos) and (f"{j}-" in g_neg) for j in (1, 2))
    t_grp = Fraction(1) + Fraction(1)
    u_rem = Fraction(1)
    k2_p, k2_m = shifted_split_sq(t_grp * t_grp, u_rem * u_rem, Fraction(0))
    assert k2_p == Fraction(5) and k2_m == Fraction(5)
    k2_b1_pos, k2_b1_neg = g_pos | frozenset(["3+"]), g_neg | frozenset(["3-"])
    k2_b2_pos, k2_b2_neg = g_pos | frozenset(["3-"]), g_neg | frozenset(["3+"])
    k2_cuts = set()
    for sp, sn in ((k2_b1_pos, k2_b1_neg), (k2_b2_pos, k2_b2_neg)):
        assert g_pos.issubset(sp) and g_neg.issubset(sn)
        k2_cuts.add(antipodal_cut_sign(sp, sn))
    assert {(k2_b1_pos, k2_b1_neg), (k2_b2_pos, k2_b2_neg)} == {
        (frozenset(["1+", "2+", "3+"]), frozenset(["1-", "2-", "3-"])),
        (frozenset(["1+", "2+", "3-"]), frozenset(["1-", "2-", "3+"])),
    }
    assert k2_cuts == {(1, 1, 1), (-1, -1, 1)}

    # K = 3 construction on 6 endpoints {1+, 1-, 2+, 2-, 3+, 3-}:
    # Stage 1: split channels 1, 3 with (t^2, u^2, delta) = (1, 1, -1)
    t_ch1, t_ch2, t_ch3 = Fraction(1), Fraction(1), Fraction(1)
    s1_same_sq, s1_opp_sq = shifted_split_sq(t_ch1 * t_ch1, t_ch3 * t_ch3, Fraction(-1))
    assert s1_same_sq == Fraction(1) and s1_opp_sq == Fraction(3)
    # Branch T_1 = A otimes E_2: derived from parameters (sqrt(s1_same_sq) = t_A = 1, plus t_ch2 = 1 -> 2, sq = 4)
    t_branch_a = Fraction(1)
    assert t_branch_a * t_branch_a == s1_same_sq
    t1_combined_sq = (t_branch_a + t_ch2) * (t_branch_a + t_ch2)
    assert t1_combined_sq == Fraction(4)
    t1_pos = frozenset(["1+", "3+"]) | frozenset(["2+"])
    t1_neg = frozenset(["1-", "3-"]) | frozenset(["2-"])
    t1_cut = antipodal_cut_sign(t1_pos, t1_neg)

    # Stage 2: split (E(r) with sq exp s1_opp_sq = 3, E_2 with sq exp t_ch2^2 = 1) using delta = 0
    s2_b1_sq, s2_b2_sq = shifted_split_sq(s1_opp_sq, t_ch2 * t_ch2, Fraction(0))
    assert s2_b1_sq == t1_combined_sq and s2_b2_sq == t1_combined_sq
    L_side = frozenset(["1-", "3+"])
    R_side = frozenset(["1+", "3-"])
    assert len(L_side) == 2 and len(R_side) == 2 and L_side.isdisjoint(R_side)
    b1_pos, b1_neg = L_side | frozenset(["2+"]), R_side | frozenset(["2-"])
    b2_pos, b2_neg = L_side | frozenset(["2-"]), R_side | frozenset(["2+"])
    k3_cuts = {t1_cut}
    for sp, sn in ((b1_pos, b1_neg), (b2_pos, b2_neg)):
        assert L_side.issubset(sp) and R_side.issubset(sn)
        k3_cuts.add(antipodal_cut_sign(sp, sn))
    assert k3_cuts == {(1, 1, 1), (-1, 1, 1), (-1, -1, 1)}

    # Recursive d = 2..6 arbitrary-weight (unbalanced AND balanced) delta = 0 construction compatibility
    observed_rec_cases: set[tuple[int, tuple[Fraction, ...]]] = set()
    for d in range(2, 7):
        for weights in (
            [Fraction(j + 1) for j in range(d)],
            [Fraction(1) for _ in range(d)],
        ):
            branches = [(frozenset([(0, 1)]), frozenset([(0, -1)]), weights[0] * weights[0])]
            for j in range(1, d):
                next_branches = []
                tj2 = weights[j] * weights[j]
                for s_pos, s_neg, sq_exp in branches:
                    sp_sq, sm_sq = shifted_split_sq(sq_exp, tj2, Fraction(0))
                    p1, n1 = s_pos | {(j, 1)}, s_neg | {(j, -1)}
                    p2, n2 = s_pos | {(j, -1)}, s_neg | {(j, 1)}
                    next_branches.append((p1, n1, sp_sq))
                    next_branches.append((p2, n2, sm_sq))
                branches = next_branches

            assert len(branches) == (1 << (d - 1))
            seen_orthants = set()
            expected_sq = sum(w * w for w in weights)
            full_set = frozenset((i, sg) for i in range(d) for sg in (-1, 1))
            for s_pos, s_neg, sq_exp in branches:
                assert sq_exp == expected_sq
                assert s_pos.isdisjoint(s_neg) and (s_pos | s_neg) == full_set
                for i in range(d):
                    assert ((i, 1) in s_pos) != ((i, -1) in s_pos)
                vec = tuple(1 if (i, 1) in s_pos else -1 for i in range(d))
                assert vec[0] == 1
                seen_orthants.add(vec)
            assert len(seen_orthants) == (1 << (d - 1))
            observed_rec_cases.add((d, tuple(weights)))
    expected_rec_cases = {
        (d_val, tuple(Fraction(j + 1) for j in range(d_val))) for d_val in (2, 3, 4, 5, 6)
    } | {
        (d_val, tuple(Fraction(1) for _ in range(d_val))) for d_val in (2, 3, 4, 5, 6)
    }
    assert len(expected_rec_cases) == 10 and observed_rec_cases == expected_rec_cases

    print("[PASS] Part C: B_3 transitivity (S_4, orbits 4/6/4/1) + K=2,3 and d=2..6 recursive compatibility.")


# ---------------------------------------------------------------------------
# Part D: Leg-swap benchmark, finite-m caveat, and m = 100 numerical examples
# ---------------------------------------------------------------------------

def verify_part_d() -> None:
    # D.1: Single-cut leg-swap asymptotic leading slope on balanced cross-polytopes (d = 2..8)
    observed_cp_d: set[int] = set()
    for d in range(2, 9):
        cuts = [(1,) + c for c in product((-1, 1), repeat=d - 1)]
        A = cuts[0]
        max_p = max(
            min(sum(1 for x, y in zip(A, B) if x != y), d - sum(1 for x, y in zip(A, B) if x != y))
            for B in cuts
        )
        leg_swap_coeff = d - 2 * max_p
        assert leg_swap_coeff == (0 if (d % 2 == 0) else 1)
        assert d > leg_swap_coeff * leg_swap_coeff
        observed_cp_d.add(d)
    assert observed_cp_d == {2, 3, 4, 5, 6, 7, 8}

    # D.2: Single-cut leg-swap asymptotic leading slope on balanced regular 2M-gons (M = 2..8)
    pi_lo, pi_hi = pi_bounds(24)
    observed_poly_m: set[int] = set()
    for M in range(2, 9):
        cuts = [tuple(-1 if (1 <= j <= r) else 1 for j in range(1, M + 1)) for r in range(M)]
        A = cuts[0]
        max_p = max(
            min(sum(1 for x, y in zip(A, B) if x != y), M - sum(1 for x, y in zip(A, B) if x != y))
            for B in cuts
        )
        leg_swap_coeff = M - 2 * max_p
        assert leg_swap_coeff == (0 if (M % 2 == 0) else 1)
        _, s_hi = sin_bounds(pi_lo / (2 * M), pi_hi / (2 * M))
        assert Fraction(1) / s_hi > Fraction(leg_swap_coeff)
        observed_poly_m.add(M)
    assert observed_poly_m == {2, 3, 4, 5, 6, 7, 8}

    # D.3: Parameter-driven small-m counterexample showing geometric superiority is asymptotic:
    # Balanced hexagon (M = 3, s = 3*m, Delta = 3, lead = 2*m, pen^2 = s*Delta*q = 9*m*q),
    # locked fixture (m, K, F) = (5, 2, 1) => exact q = log_2(K/F) = 1:
    #   Leg-swap bound: m - q = 4.
    #   Penalized geometric bound: 2*m - sqrt(9*m*q) = 10 - sqrt(45) < 4  <=>  (10 - 4)^2 = 36 < 45.
    m_small, k_small, f_small = Fraction(5), Fraction(2), Fraction(1)
    assert (m_small, k_small, f_small) == (Fraction(5), Fraction(2), Fraction(1))
    ratio_small = k_small / f_small
    assert ratio_small.denominator == 1 and ratio_small.numerator > 0
    q_small = Fraction(1)
    assert q_small.denominator == 1 and (1 << q_small.numerator) * f_small == k_small
    s_small = 3 * m_small
    delta_small = Fraction(3)
    legswap_small = m_small - q_small
    geom_lead_small = 2 * m_small
    geom_pen_sq_small = s_small * delta_small * q_small
    assert (legswap_small, geom_lead_small, geom_pen_sq_small) == (
        Fraction(4), Fraction(10), Fraction(45)
    )
    assert geom_lead_small > legswap_small
    assert (geom_lead_small - legswap_small) ** 2 < geom_pen_sq_small

    # D.4: Finite-parameter numerical illustrations at m = 100, F = 1/16:
    # 1) Balanced 3D octahedron (K = 4, log_2(K/F) = 6):
    #    100*sqrt(3) - sqrt(1800*Delta_3) in (95.845, 95.846) -> strictly > 95.8 bits.
    pi_lo, pi_hi = pi_bounds(30)
    sa_lo, sa_hi = sqrt2_atan_inv_sqrt2_bounds(60)
    d3_lo = 12 * sa_lo / pi_hi
    d3_hi = 12 * sa_hi / pi_lo
    s3_lo, s3_hi = sqrt_rat_bounds(Fraction(3))
    pen_lo, _ = sqrt_rat_bounds(1800 * d3_lo)
    _, pen_hi = sqrt_rat_bounds(1800 * d3_hi)
    lb_lo = 100 * s3_lo - pen_hi
    lb_hi = 100 * s3_hi - pen_lo
    assert Fraction(95845, 1000) < lb_lo < lb_hi < Fraction(95846, 1000)

    # 2) Balanced regular hexagon (K = 3, F = 1/16 -> K/F = 48 < 64, so log_2(K/F) < 6):
    #    Conservative q = 6 geometric bound: 200 - 3*sqrt(600) = 200 - sqrt(5400) in (126.515, 126.516) > 126.5.
    #    Exact leg-swap bound is 100 - log_2(48) < 94.5 (since 48^2 = 2304 > 2048 = 2^11 -> log_2(48) > 5.5),
    #    and q <= 6 relaxed leg-swap bound is 100 - 6 = 94; gap exceeds 32 bits in both comparisons.
    hex_pen_lo, hex_pen_hi = sqrt_rat_bounds(Fraction(5400))
    assert Fraction(126515, 1000) < 200 - hex_pen_hi < 200 - hex_pen_lo < Fraction(126516, 1000)
    assert 48 * 48 > (1 << 11) and (200 - hex_pen_hi) - Fraction(945, 10) > Fraction(32)

    print("[PASS] Part D: Leg-swap comparisons (d,M=2..8), small-m caveat, and m=100 rational enclosures.")


def main() -> None:
    self_audit_exact_ast()
    verify_part_a()
    verify_part_b()
    verify_part_c()
    verify_part_d()
    print("ALL PAPER IV EXACT RATIONAL & COMBINATORIAL CHECKS PASSED.")


if __name__ == "__main__":
    main()
