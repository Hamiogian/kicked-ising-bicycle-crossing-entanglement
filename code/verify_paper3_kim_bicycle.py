#!/usr/bin/env python3
"""
Exact integer-arithmetic verification suite for Paper III:
  "Exact Graph-Bicycle Complexity, Dimensional Parity Transitions,
   and All-Time Ballistic Magic in Pure Two-Body Kicked Ising Dynamics"

Strictly pure integer arithmetic (zero float, zero Fraction, zero Decimal,
standard library only). Must be executed without -O so every assertion runs.

Verified finite instances and algebraic certificates:
  Part A: Exact 1-T edge identity in the 16th cyclotomic ring Z[zeta_16] (w^8 = -1) with
          exhaustive 64-pair basis multiplication and multi-term convolution/cancellation
          checks, single-edge PTM exact anchors X_u -> (X_u - Y_u Z_v)/rho,
          Y_u -> (Y_u + X_u Z_v)/rho and orthogonality; exhaustive consistency verification of
          Theorem 1's rank formula sde = rank(L_cut) over all 33,866 (G, a) cut pairs at b = 0
          for simple graphs on N <= 5 vertices, independent cut/cycle-space intersection
          cross-check for N <= 4, exhaustive b-invariance across all 16,932 (G, a, b) columns
          on N <= 4 (with audited full-edge call boundary and exact observed-set lock), and
          Theorem 1(3) zero-bicycle top-layer support checks on N <= 4.
  Part B: Path F_2-Laplacian characteristic polynomials p_L(x) = x F_L(x) = (x Q_m(x)^2)^{2^v}
          (L = 1..64), Theorem 3(3) 2D gcd specialization checked against direct full-graph
          GF(2) Laplacian elimination on all 324 2D grids (1..18 x 1..18, confirming
          gcd(L_1, L_2) - 1), and Theorem 3(2) arbitrary-dimension Jordan-block bicycle formula
          checked on all 343 3D grids (1..7)^3 and 8 fresh 3D/4D mixed-parity and edge-case
          grids (7 mixed-parity + 1 all-odd 4D).
  Part C: Three 3D pairwise-coprime odd counterexamples (3,11,31) [dim B = 20],
          (7,19,27) [dim B = 36], (9,11,31) [dim B = 20] verified by both full-graph
          GF(2) elimination and splitting-field root-sum formula; direct GF(2) rank
          verification of zero-bicycle 3D grids (3,5,7), (3,7,31), (5,7,31); exact F_2[x]
          algebraic certificates for the Frobenius/Mersenne family q in {3, 5, 7, 9, 11}
          (including composite odd q = 9 -> L = 511).
  Part D: Exact Z[sqrt(2)] PTM evolution for multi-step KIM U = (prod e^{i pi/8 Z_e}) H^{otimes N}:
          P_3 full PTM (T = 1..12, s = 2T), all three 5-vertex tree isomorphism classes
          (checkerboard column (a_*, a_*) with explicit odd diagonal constant term, T = 1..10, s = 4T),
          P_2 (Clifford at T = 4, PTM identity at T = 16), K_4 (dim B = 2 explicitly asserted;
          Clifford at T = 12, PTM identity at T = 48), C_4 (exact sde(1..28) and minimal
          Clifford = PTM identity period T = 24), and P_4 (s_1 = 3, s_T = T + 4 for T = 2..12
          PLUS exact 15-block Newton-identity Cayley-Hamilton certificate proving s_T = T + 4
          for all T >= 2).
  Part E: Exact localized boundary-defect recursion E_{j+1} = D B_j (H^{S_j} E_j H^{S_j}) B_j^dagger
          verified column-for-column on C_4 with core C_4 minus {e} = P_4 (j = 1..4); exact 2D
          square-grid boundary edge counts m(L) = 4L - 2 (odd L) / 8L - 10 (even L) and
          support-edge bound |E_core(S_j)| <= 4 j L (L = 3..20, j = 0..6); single-step
          top-layer period-space checks: C_4 (s = 2, |supp| = 56, pdim = 1 -> d_L = 1),
          2x3 (5, 64, 6 -> d_L = 0), and 3x5 (14, 32768, 15 -> d_L = 0).
"""

import ast
from collections import deque
from math import gcd
from pathlib import Path

if not __debug__:
    raise RuntimeError("verify_paper3_kim_bicycle.py must be run without -O.")


# ---------------------------------------------------------------------------
# 0. Self-audit: zero float / Decimal / Fraction literals, true-div, or imports
# ---------------------------------------------------------------------------

def self_audit_pure_int_ast() -> None:
    src = Path(__file__).read_text(encoding="utf-8")
    tree = ast.parse(src)
    forbidden_names = {"float", "Decimal", "Fraction", "complex"}
    forbidden_mods = {"decimal", "fractions", "numpy", "scipy", "sympy", "cmath"}
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and type(node.value).__name__ in {"float", "complex"}:
            raise AssertionError(f"Forbidden numeric constant: {node.value!r}")
        if isinstance(node, ast.Name) and node.id in forbidden_names:
            raise AssertionError(f"Forbidden identifier: {node.id}")
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Div):
            raise AssertionError("Forbidden true-division operator '/' in pure-int script.")
        if isinstance(node, ast.ImportFrom):
            if node.module in forbidden_mods:
                raise AssertionError(f"Forbidden import module: {node.module}")
            if node.module == "math":
                for alias in node.names:
                    if alias.name != "gcd":
                        raise AssertionError(f"Forbidden math symbol: {alias.name}")
        if isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name in forbidden_mods or alias.name == "math":
                    raise AssertionError(f"Forbidden import: {alias.name}")


# ---------------------------------------------------------------------------
# 1. Exact GF(2) linear algebra and polynomial arithmetic over F_2[x]
# ---------------------------------------------------------------------------

def gf2_rank(rows: list[int]) -> int:
    """Exact rank over F_2 of a list of integer bitmask rows."""
    basis: dict[int, int] = {}
    for row in rows:
        r = row
        while r:
            p = r.bit_length() - 1
            b = basis.get(p)
            if b is None:
                basis[p] = r
                break
            r ^= b
    return len(basis)


def graph_components(n: int, edges: list[tuple[int, int]]) -> int:
    adj: list[list[int]] = [[] for _ in range(n)]
    for u, v in edges:
        adj[u].append(v)
        adj[v].append(u)
    seen = [False] * n
    comp = 0
    for s in range(n):
        if not seen[s]:
            comp += 1
            seen[s] = True
            q = deque([s])
            while q:
                x = q.popleft()
                for y in adj[x]:
                    if not seen[y]:
                        seen[y] = True
                        q.append(y)
    return comp


def laplacian_rows_gf2(n: int, edges: list[tuple[int, int]]) -> list[int]:
    rows = [0] * n
    for u, v in edges:
        rows[u] ^= (1 << u) | (1 << v)
        rows[v] ^= (1 << u) | (1 << v)
    return rows


def bicycle_dim_direct(n: int, edges: list[tuple[int, int]]) -> tuple[int, int, int, int]:
    """Return (rank_L, kappa, dim_B, cycle_dim) for simple graph (n, edges)."""
    rows = laplacian_rows_gf2(n, edges)
    rank_l = gf2_rank(rows)
    kappa = graph_components(n, edges)
    dim_b = n - rank_l - kappa
    cycle_dim = len(edges) - (n - kappa)
    assert dim_b >= 0 and cycle_dim >= 0
    return rank_l, kappa, dim_b, cycle_dim


def bicycle_dim_from_spaces(n: int, edges: list[tuple[int, int]]) -> int:
    """Independent computation of dim(C_1 cap Z_1) directly in F_2^E."""
    m = len(edges)
    if m == 0:
        return 0
    # Cut space C_1 = row space of B (the V x E incidence matrix, i.e., image of B^T)
    cut_rows = [0] * n
    for idx, (u, v) in enumerate(edges):
        bit = 1 << idx
        cut_rows[u] ^= bit
        cut_rows[v] ^= bit
    cut_basis: list[int] = []
    pivots: dict[int, int] = {}
    for row in cut_rows:
        r = row
        while r:
            p = r.bit_length() - 1
            b = pivots.get(p)
            if b is None:
                pivots[p] = r
                cut_basis.append(r)
                break
            r ^= b
    k = len(cut_basis)
    vertex_constraints: list[int] = []
    for v in range(n):
        mask = 0
        for j, vec in enumerate(cut_basis):
            if (vec & cut_rows[v]).bit_count() & 1:
                mask |= 1 << j
        if mask:
            vertex_constraints.append(mask)
    return k - gf2_rank(vertex_constraints)


def boundary_span_f2(edges: list[tuple[int, int]]) -> set[int]:
    """Exact image of vertex-edge incidence matrix B in F_2^V."""
    span = {0}
    for u, v in edges:
        col = (1 << u) | (1 << v)
        span |= {x ^ col for x in span}
    return span


# Polynomials in F_2[x] encoded as non-negative Python ints (bit k = coeff of x^k)

def poly_deg(p: int) -> int:
    return p.bit_length() - 1


def poly_mul(a: int, b: int) -> int:
    res = 0
    while b:
        lsb = b & -b
        shift = lsb.bit_length() - 1
        res ^= a << shift
        b ^= lsb
    return res


def poly_mod(a: int, m: int) -> int:
    dm = poly_deg(m)
    assert dm >= 0
    while a and poly_deg(a) >= dm:
        a ^= m << (poly_deg(a) - dm)
    return a


def poly_gcd(a: int, b: int) -> int:
    while b:
        a, b = b, poly_mod(a, b)
    return a


def poly_deriv(p: int) -> int:
    res = 0
    k = 1
    while p >> k:
        if (p >> k) & 1:
            res |= 1 << (k - 1)
        k += 2
    return res


def poly_sq(p: int) -> int:
    res = 0
    k = 0
    x = p
    while x:
        if x & 1:
            res |= 1 << (2 * k)
        x >>= 1
        k += 1
    return res


def poly_eval_gf(p: int, alpha: int, mod: int) -> int:
    """Evaluate p(alpha) in F_2[t]/(mod)."""
    res = 0
    d = poly_deg(p)
    for k in range(d, -1, -1):
        res = poly_mod(poly_mul(res, alpha), mod)
        if (p >> k) & 1:
            res ^= 1
    return res


def is_irreducible_f2(p: int) -> bool:
    d = poly_deg(p)
    if d <= 0:
        return False
    if d == 1:
        return True
    xk = 2
    for _ in range(1, d // 2 + 1):
        xk = poly_mod(poly_sq(xk), p)
        if poly_gcd(p, xk ^ 2) != 1:
            return False
    for _ in range(d // 2 + 1, d + 1):
        xk = poly_mod(poly_sq(xk), p)
    return (xk ^ 2) == 0


def path_charpoly_direct(length: int) -> int:
    """Direct tridiagonal determinant det(xI + L_{P_L}) in F_2[x]."""
    if length == 1:
        return 2
    d_prev2 = 1
    d_prev1 = 3
    for _ in range(2, length):
        d_cur = (d_prev1 << 1) ^ d_prev2
        d_prev2, d_prev1 = d_prev1, d_cur
    return poly_mul(3, d_prev1) ^ d_prev2


def path_F_poly(n: int) -> int:
    """Fibonacci-Chebyshev polynomial F_n(x) in F_2[x]: F_0=0, F_1=1, F_{k+1}=xF_k+F_{k-1}."""
    if n == 0:
        return 0
    if n == 1:
        return 1
    a, b = 0, 1
    for _ in range(2, n + 1):
        a, b = b, (b << 1) ^ a
    return b


def path_Q_poly(m: int) -> int:
    """For odd m = 2h + 1, Q_m(x) = F_{h+1}(x) + F_h(x) in F_2[x]."""
    assert m >= 1 and (m & 1) == 1
    h = (m - 1) // 2
    return path_F_poly(h + 1) ^ path_F_poly(h)


def grid_edges(dims: tuple[int, ...]) -> tuple[int, list[tuple[int, int]]]:
    """Return (N, edges) for D-dimensional open grid P_{L_1} box ... box P_{L_D}."""
    n = 1
    strides: list[int] = []
    for d in dims:
        strides.append(n)
        n *= d
    edges: list[tuple[int, int]] = []
    for v in range(n):
        rem = v
        for d, st in zip(dims, strides):
            coord = rem % d
            rem //= d
            if coord + 1 < d:
                edges.append((v, v + st))
    return n, edges


# ---------------------------------------------------------------------------
# 2. Exact Z[sqrt(2)] PTM arithmetic: (A, B) represents A + B * sqrt(2)
# ---------------------------------------------------------------------------

def z2_add(x: tuple[int, int], y: tuple[int, int]) -> tuple[int, int]:
    return (x[0] + y[0], x[1] + y[1])


def z2_mul(x: tuple[int, int], y: tuple[int, int]) -> tuple[int, int]:
    return (x[0] * y[0] + 2 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def z2_mul_rho(x: tuple[int, int]) -> tuple[int, int]:
    """Multiply (A + B*rho) by rho = sqrt(2): (2B, A)."""
    return (2 * x[1], x[0])


def z2_div_rho(x: tuple[int, int]) -> tuple[int, int]:
    """Exact division by rho = sqrt(2): requires A even -> (B, A // 2)."""
    assert (x[0] & 1) == 0
    return (x[1], x[0] >> 1)


def z2_v_rho(x: tuple[int, int]) -> int:
    """Exact rho-adic valuation v_{sqrt(2)}(A + B*sqrt(2)) for nonzero x."""
    a, b = x
    assert a != 0 or b != 0
    v = 0
    while (a & 1) == 0:
        a, b = b, a >> 1
        v += 1
    return v


def reduce_pauli_vec(
    vec: dict[int, tuple[int, int]],
    exp_k: int,
) -> tuple[dict[int, tuple[int, int]], int]:
    """Strip common factors of rho = sqrt(2) from numerator and denominator."""
    assert vec, "Unitary conjugation cannot produce the zero operator."
    if exp_k == 0:
        return vec, 0
    min_v = exp_k
    for coeff in vec.values():
        v = z2_v_rho(coeff)
        if v < min_v:
            min_v = v
            if min_v == 0:
                return vec, exp_k
    out: dict[int, tuple[int, int]] = {}
    for key, coeff in vec.items():
        c = coeff
        for _ in range(min_v):
            c = z2_div_rho(c)
        out[key] = c
    return out, exp_k - min_v


def apply_zz_pi8_to_pauli_vec(
    vec: dict[int, tuple[int, int]],
    exp_k: int,
    n: int,
    u: int,
    v: int,
) -> tuple[dict[int, tuple[int, int]], int]:
    """
    Exact conjugation of a Pauli linear combination (scaled by rho^{-exp_k})
    by U_e = exp(i * pi/8 * Z_u Z_v).
    Convention: Hermitian Pauli P_{a, b} = i^{|a & b|} X^a Z^b, key = (a << n) | b.
    For anticommuting P: U_e P U_e^dagger = (P + i Z_e P) / sqrt(2).
    On the single intersecting qubit q:
      b_q = 0 (X_q): i Z_q X_q = -Y_q (sign -1).
      b_q = 1 (Y_q): i Z_q Y_q = +X_q (sign +1).
    """
    mask = (1 << u) | (1 << v)
    need_scale = any(((key >> n) & mask).bit_count() == 1 for key in vec)
    if not need_scale:
        return vec, exp_k

    new_vec: dict[int, tuple[int, int]] = {}
    for key, coeff in vec.items():
        a = key >> n
        b = key & ((1 << n) - 1)
        inter = a & mask
        if inter.bit_count() == 1:
            cur = new_vec.get(key)
            val = coeff if cur is None else z2_add(cur, coeff)
            if val == (0, 0):
                new_vec.pop(key, None)
            else:
                new_vec[key] = val

            sign = 1 if (b & inter) else -1
            c2 = coeff if sign == 1 else (-coeff[0], -coeff[1])
            key2 = (a << n) | (b ^ mask)
            cur2 = new_vec.get(key2)
            val2 = c2 if cur2 is None else z2_add(cur2, c2)
            if val2 == (0, 0):
                new_vec.pop(key2, None)
            else:
                new_vec[key2] = val2
        else:
            c_scaled = z2_mul_rho(coeff)
            cur = new_vec.get(key)
            val = c_scaled if cur is None else z2_add(cur, c_scaled)
            if val == (0, 0):
                new_vec.pop(key, None)
            else:
                new_vec[key] = val

    return reduce_pauli_vec(new_vec, exp_k + 1)


def apply_hadamard_subset_to_pauli_vec(
    vec: dict[int, tuple[int, int]],
    exp_k: int,
    n: int,
    subset_mask: int,
) -> tuple[dict[int, tuple[int, int]], int]:
    """Exact conjugation by H^{otimes S}: swaps a_q, b_q on q in S, negates each Y_q (q in S)."""
    out: dict[int, tuple[int, int]] = {}
    keep_mask = ((1 << n) - 1) ^ subset_mask
    for key, coeff in vec.items():
        a = key >> n
        b = key & ((1 << n) - 1)
        a_new = (a & keep_mask) | (b & subset_mask)
        b_new = (b & keep_mask) | (a & subset_mask)
        neg = ((a & b & subset_mask).bit_count()) & 1
        c = (-coeff[0], -coeff[1]) if neg else coeff
        out[(a_new << n) | b_new] = c
    return out, exp_k


def apply_ug_to_pauli_vec(
    vec: dict[int, tuple[int, int]],
    exp_k: int,
    n: int,
    edges: list[tuple[int, int]],
    audit_log: set[tuple[int, int, tuple[tuple[int, int], ...]]] | None = None,
) -> tuple[dict[int, tuple[int, int]], int]:
    cur, k = vec, exp_k
    consumed: list[tuple[int, int]] = []
    for u, v in edges:
        consumed.append((u, v))
        cur, k = apply_zz_pi8_to_pauli_vec(cur, k, n, u, v)
    if audit_log is not None:
        assert len(vec) == 1 and exp_k == 0
        entry = (n, next(iter(vec)), tuple(consumed))
        assert entry not in audit_log, f"duplicate audited evaluator call {entry}"
        audit_log.add(entry)
    return cur, k


def apply_ug_inv_to_pauli_vec(
    vec: dict[int, tuple[int, int]],
    exp_k: int,
    n: int,
    edges: list[tuple[int, int]],
) -> tuple[dict[int, tuple[int, int]], int]:
    """Conjugation by U_G^dagger = prod exp(-i pi/8 Z_e): flips the sign of i Z_e P."""
    cur, k = vec, exp_k
    for u, v in reversed(edges):
        mask = (1 << u) | (1 << v)
        need_scale = any(((key >> n) & mask).bit_count() == 1 for key in cur)
        if not need_scale:
            continue
        nxt: dict[int, tuple[int, int]] = {}
        for key, coeff in cur.items():
            a = key >> n
            b = key & ((1 << n) - 1)
            inter = a & mask
            if inter.bit_count() == 1:
                c0 = nxt.get(key)
                val0 = coeff if c0 is None else z2_add(c0, coeff)
                if val0 == (0, 0):
                    nxt.pop(key, None)
                else:
                    nxt[key] = val0
                sign = -1 if (b & inter) else 1
                c2 = coeff if sign == 1 else (-coeff[0], -coeff[1])
                key2 = (a << n) | (b ^ mask)
                c1 = nxt.get(key2)
                val1 = c2 if c1 is None else z2_add(c1, c2)
                if val1 == (0, 0):
                    nxt.pop(key2, None)
                else:
                    nxt[key2] = val1
            else:
                cs = z2_mul_rho(coeff)
                c0 = nxt.get(key)
                val0 = cs if c0 is None else z2_add(c0, cs)
                if val0 == (0, 0):
                    nxt.pop(key, None)
                else:
                    nxt[key] = val0
        cur, k = reduce_pauli_vec(nxt, k + 1)
    return cur, k


def apply_kim_step(
    vec: dict[int, tuple[int, int]],
    exp_k: int,
    n: int,
    edges: list[tuple[int, int]],
) -> tuple[dict[int, tuple[int, int]], int]:
    """Apply U_KIM(G) = U_G * H^{otimes N} conjugation: first H^{otimes N}, then U_G."""
    full_mask = (1 << n) - 1
    cur, k = apply_hadamard_subset_to_pauli_vec(vec, exp_k, n, full_mask)
    return apply_ug_to_pauli_vec(cur, k, n, edges)


def apply_kim_inv_step(
    vec: dict[int, tuple[int, int]],
    exp_k: int,
    n: int,
    edges: list[tuple[int, int]],
) -> tuple[dict[int, tuple[int, int]], int]:
    """Apply U_KIM(G)^dagger = H^{otimes N} * U_G^dagger conjugation."""
    full_mask = (1 << n) - 1
    cur, k = apply_ug_inv_to_pauli_vec(vec, exp_k, n, edges)
    return apply_hadamard_subset_to_pauli_vec(cur, k, n, full_mask)


def build_kim_ptm_columns(
    n: int,
    edges: list[tuple[int, int]],
) -> list[tuple[dict[int, tuple[int, int]], int]]:
    """Build all 4^n columns of R_{U_KIM(G)} exactly over Z[sqrt(2)]."""
    dim = 1 << (2 * n)
    return [apply_kim_step({col: (1, 0)}, 0, n, edges) for col in range(dim)]


# ---------------------------------------------------------------------------
# Part A: Exact 1-T edge identity in Z[zeta_16] & exhaustive N <= 5 cuts
# ---------------------------------------------------------------------------

def verify_part_a() -> None:
    # A.1: Exact 16th cyclotomic ring Z[w]/(w^8 + 1), w = zeta_16 = exp(i * pi / 8).
    # Basis: (c0, c1, c2, c3, c4, c5, c6, c7) representing sum_{k=0}^7 c_k w^k.
    def z16_mul(
        a: tuple[int, ...],
        b: tuple[int, ...],
    ) -> tuple[int, ...]:
        assert len(a) == 8 and len(b) == 8
        out = [0] * 8
        for i in range(8):
            ai = a[i]
            if not ai:
                continue
            for j in range(8):
                p = ai * b[j]
                if i + j < 8:
                    out[i + j] += p
                else:
                    out[i + j - 8] -= p
        return tuple(out)

    one = (1, 0, 0, 0, 0, 0, 0, 0)
    neg_one = (-1, 0, 0, 0, 0, 0, 0, 0)
    w = (0, 1, 0, 0, 0, 0, 0, 0)          # exp(i pi/8) = zeta_16
    w_inv = (0, 0, 0, 0, 0, 0, 0, -1)     # exp(-i pi/8) = -w^7
    t_gate_1 = (0, 0, 1, 0, 0, 0, 0, 0)   # exp(i pi/4) = w^2
    t_dag_1 = (0, 0, 0, 0, 0, 0, -1, 0)   # exp(-i pi/4) = -w^6

    # Exhaustive 64-pair basis multiplication check: w^i * w^j = (-1)^{floor((i+j)/8)} w^{(i+j)%8}
    for i in range(8):
        wi = tuple(1 if t == i else 0 for t in range(8))
        for j in range(8):
            wj = tuple(1 if t == j else 0 for t in range(8))
            s = i + j
            sgn = -1 if s >= 8 else 1
            expected = tuple(sgn if t == (s & 7) else 0 for t in range(8))
            assert z16_mul(wi, wj) == expected
    # Verify ring axioms: w^8 = -1, w^16 = 1, T * T^dagger = 1, wrap-around w^5 * w^5 = -w^2,
    # and multi-term convolution with collisions, cancellation, and high-degree wrap accumulation
    # (kills z16-accumulate mutants that overwrite instead of accumulating).
    p = one
    for _ in range(8):
        p = z16_mul(p, w)
    assert p == neg_one
    assert z16_mul(p, p) == one
    assert z16_mul(w, w_inv) == one
    assert z16_mul(t_gate_1, t_dag_1) == one
    w5 = (0, 0, 0, 0, 0, 1, 0, 0)
    assert z16_mul(w5, w5) == (0, 0, -1, 0, 0, 0, 0, 0)
    one_plus_w = (1, 1, 0, 0, 0, 0, 0, 0)
    one_minus_w = (1, -1, 0, 0, 0, 0, 0, 0)
    assert z16_mul(one_plus_w, one_plus_w) == (1, 2, 1, 0, 0, 0, 0, 0)
    assert z16_mul(one_plus_w, one_minus_w) == (1, 0, -1, 0, 0, 0, 0, 0)
    w4_plus_w7 = (0, 0, 0, 0, 1, 0, 0, 1)
    assert z16_mul(w4_plus_w7, w4_plus_w7) == (-1, 0, 0, -2, 0, 0, -1, 0)
    mix_a = (1, 2, -1, 0, 1, 0, -2, 1)
    mix_b = (2, -1, 1, 1, 0, -1, 1, 1)
    # Independent reference via unreduced degree-14 polynomial convolution then w^8 -> -1
    raw_poly = [0] * 15
    for i in range(8):
        for j in range(8):
            raw_poly[i + j] += mix_a[i] * mix_b[j]
    expected_mix = tuple(raw_poly[k] - (raw_poly[k + 8] if k + 8 < 15 else 0) for k in range(8))
    assert z16_mul(mix_a, mix_b) == expected_mix

    # Diagonal of exp(i pi/8 Z_0 Z_1) on |00>, |01>, |10>, |11>: (w, w^{-1}, w^{-1}, w)
    lhs_diag = [w, w_inv, w_inv, w]
    for idx in range(4):
        x0 = (idx >> 1) & 1
        x1 = idx & 1
        parity = x0 ^ x1
        # exp(i pi/8) * CNOT_{0->1} * (I otimes T_1^dagger) * CNOT_{0->1}
        rhs = z16_mul(w, t_dag_1 if parity else one)
        assert rhs == lhs_diag[idx], f"1-T edge identity failed at basis {idx}"

    # Verify single-edge PTM anchors:
    #   U_e X_0 U_e^dagger = (X_0 - Y_0 Z_1) / rho  (a=0b01, b=0b00 -> {(01,00):+1, (01,11):-1})
    #   U_e Y_0 U_e^dagger = (Y_0 + X_0 Z_1) / rho  (a=0b01, b=0b01 -> {(01,01):+1, (01,10):+1})
    x0_key = (0b01 << 2) | 0b00
    y0_z1_key = (0b01 << 2) | 0b11
    y0_key = (0b01 << 2) | 0b01
    x0_z1_key = (0b01 << 2) | 0b10
    vx, kx = apply_ug_to_pauli_vec({x0_key: (1, 0)}, 0, 2, [(0, 1)])
    assert kx == 1 and vx == {x0_key: (1, 0), y0_z1_key: (-1, 0)}
    vy, ky = apply_ug_to_pauli_vec({y0_key: (1, 0)}, 0, 2, [(0, 1)])
    assert ky == 1 and vy == {y0_key: (1, 0), x0_z1_key: (1, 0)}

    # Verify inverse anchor undoes forward exactly
    vx_back, kx_back = apply_ug_inv_to_pauli_vec(vx, kx, 2, [(0, 1)])
    assert kx_back == 0 and vx_back == {x0_key: (1, 0)}

    # Verify full 16x16 single-edge PTM orthogonality (R^T R = I) and sde == 1
    edge_cols = [apply_ug_to_pauli_vec({c: (1, 0)}, 0, 2, [(0, 1)]) for c in range(16)]
    assert max(k for _, k in edge_cols) == 1
    for i in range(16):
        vi, ki = edge_cols[i]
        for j in range(16):
            vj, kj = edge_cols[j]
            dot = (0, 0)
            for key, ci in vi.items():
                cj = vj.get(key)
                if cj is not None:
                    dot = z2_add(dot, z2_mul(ci, cj))
            if i == j:
                pow_k = ki + kj
                target = (1 << (pow_k // 2), 0) if (pow_k % 2 == 0) else (0, 1 << (pow_k // 2))
                assert dot == target
            else:
                assert dot == (0, 0)

    # A.2: Exhaustive verification of Theorem 1's rank formula on all 33,866 (G, a) cut pairs
    # for N = 1..5 (at b = 0), plus independent cut/cycle-space intersection on N <= 4,
    # exhaustive b-invariance across all 16,932 (G, a, b) columns on N <= 4 (enforcing full
    # graph edges at the call boundary and locking the exact observed tuple set), and
    # Theorem 1(3) zero-bicycle top-layer support checks on all N <= 4.
    total_cuts = 0
    zero_bicycle_checked = 0
    observed_eval_calls: set[tuple[int, int, tuple[tuple[int, int], ...]]] = set()

    def apply_full_graph_column(
        n_val: int,
        g_val: int,
        a_val: int,
        b_val: int,
        passed_edges: list[tuple[int, int]],
    ) -> tuple[dict[int, tuple[int, int]], int]:
        indep_pairs = [(u, v) for u in range(n_val) for v in range(u + 1, n_val)]
        indep_edges = [indep_pairs[i] for i in range(len(indep_pairs)) if (g_val >> i) & 1]
        assert passed_edges == indep_edges, "full-edge column check received non-full edge list"
        return apply_ug_to_pauli_vec(
            {(a_val << n_val) | b_val: (1, 0)},
            0,
            n_val,
            passed_edges,
            audit_log=observed_eval_calls,
        )

    for n in range(1, 6):
        all_pairs = [(u, v) for u in range(n) for v in range(u + 1, n)]
        num_pairs = len(all_pairs)
        mask_n = (1 << n) - 1
        for g_mask in range(1 << num_pairs):
            edges = [all_pairs[i] for i in range(num_pairs) if (g_mask >> i) & 1]
            for a in range(1 << n):
                total_cuts += 1
                cut_edges = [(u, v) for (u, v) in edges if ((a >> u) ^ (a >> v)) & 1]
                vec0, sde0 = apply_ug_to_pauli_vec({a << n: (1, 0)}, 0, n, cut_edges)
                rank_l, kappa, dim_b, _ = bicycle_dim_direct(n, cut_edges)
                cut_rank = n - kappa
                assert sde0 == rank_l == cut_rank - dim_b
                if n <= 4:
                    assert dim_b == bicycle_dim_from_spaces(n, cut_edges)
                    if dim_b == 0:
                        zero_bicycle_checked += 1
                        expected_c = boundary_span_f2(cut_edges)
                        actual_c = {
                            (key & mask_n)
                            for key, (c0, _) in vec0.items()
                            if (c0 & 1) == 1
                        }
                        assert actual_c == expected_c
                    # Exhaustive b-invariance across every b in F_2^n using full graph edges
                    for b in range(1 << n):
                        vec_b, sde_b = apply_full_graph_column(n, g_mask, a, b, edges)
                        assert sde_b == sde0
                        if dim_b == 0:
                            actual_cb = {
                                ((key & mask_n) ^ b)
                                for key, (c0, _) in vec_b.items()
                                if (c0 & 1) == 1
                            }
                            assert actual_cb == expected_c

    expected_eval_calls: set[tuple[int, int, tuple[tuple[int, int], ...]]] = set()
    for nv in range(1, 5):
        nv_pairs = [(u, v) for u in range(nv) for v in range(u + 1, nv)]
        for gv in range(1 << len(nv_pairs)):
            gv_edges = tuple(nv_pairs[i] for i in range(len(nv_pairs)) if (gv >> i) & 1)
            for av in range(1 << nv):
                for bv in range(1 << nv):
                    expected_eval_calls.add((nv, (av << nv) | bv, gv_edges))
    assert len(expected_eval_calls) == 16932
    assert observed_eval_calls == expected_eval_calls
    assert total_cuts == 33866 and zero_bicycle_checked == 1074
    print(
        f"[PASS] Part A: Z[zeta_16] 64-pair+convolution 1-T identity + PTM anchors + {total_cuts} N<=5 cuts "
        f"+ {len(observed_eval_calls)} exact N<=4 (G,a,b) full-edge columns ({zero_bicycle_checked} zero-bicycle pairs)."
    )


# ---------------------------------------------------------------------------
# Part B: Path polynomials & Theorem 3(2) arbitrary-dimension Jordan formula
# ---------------------------------------------------------------------------

def v2(n: int) -> int:
    assert n > 0
    c = 0
    while (n & 1) == 0:
        n >>= 1
        c += 1
    return c


def jordan_formula_from_roots(
    dims: tuple[int, ...],
    roots_by_odd: dict[int, list[int]],
) -> int:
    """
    Evaluate Theorem 3(2) Jordan-block formula:
      dim B = sum_{lambda_i in Lambda_i, sum lambda_i = 0} (prod b_i / max b_i) - 1
    where L_i = a_i * m_i, a_i = 2^{v_2(L_i)}, b_i(0) = a_i, b_i(lambda != 0) = 2 a_i.
    """
    dp: dict[tuple[int, int], int] = {(0, 1): 1}
    for L in dims:
        v = v2(L)
        a = 1 << v
        m = L >> v
        nz_roots = roots_by_odd[m]
        nxt: dict[tuple[int, int], int] = {}
        for (s_val, cur_max), weight in dp.items():
            key0 = (s_val, a if a > cur_max else cur_max)
            nxt[key0] = nxt.get(key0, 0) + weight * a
            b_nz = 2 * a
            m_nz = b_nz if b_nz > cur_max else cur_max
            for lam in nz_roots:
                key1 = (s_val ^ lam, m_nz)
                nxt[key1] = nxt.get(key1, 0) + weight * b_nz
        dp = nxt
    total = 0
    for (s_val, max_b), weight in dp.items():
        if s_val == 0:
            assert weight % max_b == 0
            total += weight // max_b
    return total - 1


def find_roots_in_gf(poly: int, mod: int, deg: int) -> list[int]:
    """Enumerate all roots of poly in F_{2^deg} = F_2[t]/(mod)."""
    return [elem for elem in range(1 << deg) if poly_eval_gf(poly, elem, mod) == 0]


def verify_part_b() -> None:
    # B.1: Path characteristic polynomials L = 1..64: p_L(x) = x F_L(x) = (x Q_m(x)^2)^{2^v}
    observed_paths: set[int] = set()
    for L in range(1, 65):
        p_dir = path_charpoly_direct(L)
        f_l = path_F_poly(L)
        assert p_dir == (f_l << 1), f"p_L != x F_L at L={L}"
        v = v2(L)
        m = L >> v
        qm = path_Q_poly(m)
        assert poly_deg(qm) == (m - 1) // 2
        assert (qm & 1) == 1
        assert poly_gcd(qm, poly_deriv(qm)) == 1
        p_m = poly_sq(qm) << 1
        p_pow = p_m
        for _ in range(v):
            p_pow = poly_sq(p_pow)
        assert p_dir == p_pow, f"p_L != (x Q_m^2)^(2^v) at L={L}"
        observed_paths.add(L)
    assert len(observed_paths) == 64 and observed_paths == set(range(1, 65))

    # B.2: All 324 2D grids 1..18 x 1..18 (direct GF(2) Laplacian vs gcd(L1, L2) - 1)
    observed_2d: set[tuple[int, int]] = set()
    for L1 in range(1, 19):
        for L2 in range(1, 19):
            n, edges = grid_edges((L1, L2))
            _, kappa, dim_b, _ = bicycle_dim_direct(n, edges)
            assert kappa == 1 and dim_b == gcd(L1, L2) - 1
            observed_2d.add((L1, L2))
    assert len(observed_2d) == 324 and observed_2d == {
        (a, b) for a in range(1, 19) for b in range(1, 19)
    }

    # B.3: All 343 3D grids (1..7)^3: direct GF(2) Laplacian vs Theorem 3(2) Jordan formula
    mod6 = (1 << 6) | (1 << 1) | 1  # x^6 + x + 1, irreducible over F_2
    assert is_irreducible_f2(mod6)
    roots_small: dict[int, list[int]] = {}
    for m in (1, 3, 5, 7, 9):
        qm = path_Q_poly(m)
        rts = find_roots_in_gf(qm, mod6, 6)
        assert len(rts) == (m - 1) // 2 and 0 not in rts
        roots_small[m] = rts

    observed_3d: set[tuple[int, int, int]] = set()
    for L1 in range(1, 8):
        for L2 in range(1, 8):
            for L3 in range(1, 8):
                n, edges = grid_edges((L1, L2, L3))
                _, kappa, dim_b, _ = bicycle_dim_direct(n, edges)
                assert kappa == 1
                pred = jordan_formula_from_roots((L1, L2, L3), roots_small)
                assert dim_b == pred
                observed_3d.add((L1, L2, L3))
    assert len(observed_3d) == 343 and observed_3d == {
        (a, b, c) for a in range(1, 8) for b in range(1, 8) for c in range(1, 8)
    }

    # B.4: 8 fresh 3D/4D mixed-parity and edge-case grids (none in (1..7)^3)
    # Includes single-even-side zero-bicycle (1, 2, 3, 5), (2, 3, 5, 7) [dim B check],
    # double-even, and higher factors L = 8, 9.
    extra_grids = [
        (1, 2, 3, 5),
        (2, 3, 5, 7),
        (2, 2, 3, 5),
        (2, 4, 4, 3),
        (3, 3, 3, 3),
        (4, 6, 9),
        (8, 3, 5),
        (8, 6, 9),
    ]
    observed_extra: set[tuple[int, ...]] = set()
    for dims in extra_grids:
        n, edges = grid_edges(dims)
        _, kappa, dim_b, _ = bicycle_dim_direct(n, edges)
        assert kappa == 1
        pred = jordan_formula_from_roots(dims, roots_small)
        assert dim_b == pred
        observed_extra.add(dims)
    assert len(observed_extra) == 8 and observed_extra == {
        (1, 2, 3, 5),
        (2, 3, 5, 7),
        (2, 2, 3, 5),
        (2, 4, 4, 3),
        (3, 3, 3, 3),
        (4, 6, 9),
        (8, 3, 5),
        (8, 6, 9),
    }
    # Explicitly verify single-even-side zero-bicycle criterion on (1, 2, 3, 5) and (8, 3, 5)
    assert jordan_formula_from_roots((1, 2, 3, 5), roots_small) == 0
    assert jordan_formula_from_roots((8, 3, 5), roots_small) == 0

    print("[PASS] Part B: 64 path polys + 324 2D grids + 343 3D grids + 8 fresh 3D/4D grids.")


# ---------------------------------------------------------------------------
# Part C: 3D pairwise-coprime counterexamples & Frobenius/Mersenne family
# ---------------------------------------------------------------------------

def verify_part_c() -> None:
    counterexamples = [
        ((3, 11, 31), 5, (1 << 5) | (1 << 4) | (1 << 2) | (1 << 1) | 1, 20, 5),
        ((7, 19, 27), 9, (1 << 9) | (1 << 4) | 1, 36, 9),
        ((9, 11, 31), 15, (1 << 15) | (1 << 1) | 1, 20, 5),
    ]
    for dims, deg, mod_p, expected_dim_b, expected_tuples in counterexamples:
        assert gcd(dims[0], dims[1]) == 1
        assert gcd(dims[0], dims[2]) == 1
        assert gcd(dims[1], dims[2]) == 1
        assert all((d & 1) == 1 for d in dims)
        assert is_irreducible_f2(mod_p)

        n, edges = grid_edges(dims)
        rank_l, kappa, dim_b, _ = bicycle_dim_direct(n, edges)
        assert kappa == 1 and dim_b == expected_dim_b
        assert rank_l == n - 1 - expected_dim_b

        roots_map = {}
        for m in dims:
            qm = path_Q_poly(m)
            rts = find_roots_in_gf(qm, mod_p, deg)
            assert len(rts) == (m - 1) // 2 and 0 not in rts
            roots_map[m] = rts

        set2 = set(roots_map[dims[2]])
        nz_triples = [
            (r0, r1, r0 ^ r1)
            for r0 in roots_map[dims[0]]
            for r1 in roots_map[dims[1]]
            if (r0 ^ r1) in set2
        ]
        assert len(nz_triples) == expected_tuples
        assert jordan_formula_from_roots(dims, roots_map) == expected_dim_b
        assert 4 * len(nz_triples) == expected_dim_b

    # Direct full-graph GF(2) verification of zero-bicycle 3D grids
    for dims in ((3, 5, 7), (3, 7, 31), (5, 7, 31)):
        n, edges = grid_edges(dims)
        _, kappa, dim_b, _ = bicycle_dim_direct(n, edges)
        assert kappa == 1 and dim_b == 0

    # Exact F_2[x] algebraic certificates for Frobenius/Mersenne exponents q in {3, 5, 7, 9, 11}
    # (note: q = 9 -> L = 511 is a composite odd exponent; {3, 5, 7, 11} and {5, 7, 9, 11}
    # are pairwise-coprime tuples of odd integers >= 3).
    for q_tuple in ((3, 5, 7, 11), (5, 7, 9, 11)):
        for i in range(len(q_tuple)):
            for j in range(i + 1, len(q_tuple)):
                assert gcd(q_tuple[i], q_tuple[j]) == 1
    mersenne_verified: set[tuple[int, int, int]] = set()
    for q in (3, 5, 7, 9, 11):
        L = (1 << q) - 1
        assert L % 3 == 1
        ql = path_Q_poly(L)
        deg_q = poly_deg(ql)
        assert deg_q == (L - 1) // 2
        assert poly_gcd(ql, 6) == 1  # neither 0 nor 1 is a root
        x_pow = 2
        for _ in range(q):
            x_pow = poly_mod(poly_sq(x_pow), ql)
        assert (x_pow ^ 2) == 0
        mersenne_verified.add((q, L, deg_q))
    assert mersenne_verified == {
        (3, 7, 3),
        (5, 31, 15),
        (7, 127, 63),
        (9, 511, 255),
        (11, 2047, 1023),
    }

    print("[PASS] Part C: 3D counterexamples (20/36/20) + zero-bicycle 3D ranks + Mersenne q in {3,5,7,9,11}.")


# ---------------------------------------------------------------------------
# Part D: Multi-step KIM evolution, revivals, and P_4 all-time certificate
# ---------------------------------------------------------------------------

def exact_full_ptm_sde_series(
    n: int,
    edges: list[tuple[int, int]],
    max_t: int,
) -> tuple[list[int], int | None, int | None]:
    """
    Evolve all 4^n columns of R_{U_KIM(G)^T} for T = 1..max_t.
    Returns (sde_list, first_clifford_T, first_ptm_identity_T).
    Note: sde == 0 on the PTM of an actual unitary U over Z[rho] forces every column to
    satisfy sum_i (a_i^2 + 2 b_i^2) = 1, hence a signed permutation normalizing Paulis (Clifford).
    """
    dim = 1 << (2 * n)
    cols: list[tuple[dict[int, tuple[int, int]], int]] = [({c: (1, 0)}, 0) for c in range(dim)]
    sde_list: list[int] = []
    first_cliff: int | None = None
    first_id: int | None = None
    for t in range(1, max_t + 1):
        new_cols = []
        max_k = 0
        is_id = True
        for c, (vec, k) in enumerate(cols):
            v2_vec, k2 = apply_kim_step(vec, k, n, edges)
            if k2 > max_k:
                max_k = k2
            if is_id and (k2 != 0 or len(v2_vec) != 1 or v2_vec.get(c) != (1, 0)):
                is_id = False
            new_cols.append((v2_vec, k2))
        cols = new_cols
        sde_list.append(max_k)
        if max_k == 0 and first_cliff is None:
            first_cliff = t
        if is_id and first_id is None:
            first_id = t
    return sde_list, first_cliff, first_id


def verify_p4_all_time_certificate() -> None:
    """
    Prove s_T(U_KIM(P_4)) = T + 4 for all T >= 2 (with s_1 = 3) via exact
    15-block partition + Newton's identities + Cayley-Hamilton mod rho.
    """
    n = 4
    edges = [(0, 1), (1, 2), (2, 3)]
    dim = 256
    cols = build_kim_ptm_columns(n, edges)
    assert max(k for _, k in cols) == 3

    undir: list[set[int]] = [set() for _ in range(dim)]
    for col, (vec, _) in enumerate(cols):
        for row in vec:
            undir[col].add(row)
            undir[row].add(col)

    seen = [False] * dim
    blocks: list[list[int]] = []
    for s in range(dim):
        if not seen[s]:
            seen[s] = True
            q = deque([s])
            comp = [s]
            while q:
                x = q.popleft()
                for y in undir[x]:
                    if not seen[y]:
                        seen[y] = True
                        q.append(y)
                        comp.append(y)
            comp.sort()
            blocks.append(comp)

    block_sizes = sorted(len(b) for b in blocks)
    assert sum(block_sizes) == dim
    assert block_sizes == sorted([1, 8, 48, 12, 48, 36, 8, 8, 12, 8, 2, 16, 32, 16, 1])

    target_key = (0 << n) | 5
    found_witness_block = False

    for comp in blocks:
        r = len(comp)
        idx_map = {v: i for i, v in enumerate(comp)}
        B_mat: list[list[tuple[int, int]]] = [[(0, 0)] * r for _ in range(r)]
        for j_local, col in enumerate(comp):
            vec, k = cols[col]
            assert k <= 3
            shift = 3 - k
            for row, coeff in vec.items():
                i_local = idx_map[row]
                c = coeff
                for _ in range(shift):
                    c = z2_mul_rho(c)
                B_mat[i_local][j_local] = c

        D_cur: list[list[tuple[int, int]]] = [
            [(4, 0) if i == j else (0, 0) for j in range(r)] for i in range(r)
        ]
        traces_D: list[tuple[int, int]] = [(4 * r, 0)]
        is_target_block = target_key in idx_map
        nz_mod_rho_from_2 = True

        B_rows_nz = [
            [(k_idx, val) for k_idx, val in enumerate(B_mat[i]) if val != (0, 0)]
            for i in range(r)
        ]

        for j in range(1, r + 1):
            D_next: list[list[tuple[int, int]]] = [[(0, 0)] * r for _ in range(r)]
            has_odd_a = False
            for i in range(r):
                row_nz = B_rows_nz[i]
                for col_i in range(r):
                    acc0 = 0
                    acc1 = 0
                    for k_idx, (b0, b1) in row_nz:
                        d0, d1 = D_cur[k_idx][col_i]
                        if d0 or d1:
                            acc0 += b0 * d0 + 2 * b1 * d1
                            acc1 += b0 * d1 + b1 * d0
                    assert (acc0 & 1) == 0 and (acc1 & 1) == 0
                    v0, v1 = acc0 >> 1, acc1 >> 1
                    D_next[i][col_i] = (v0, v1)
                    if (v0 & 1) == 1:
                        has_odd_a = True
            D_cur = D_next
            tr0 = sum(D_cur[i][i][0] for i in range(r))
            tr1 = sum(D_cur[i][i][1] for i in range(r))
            traces_D.append((tr0, tr1))
            if is_target_block and j >= 2 and not has_odd_a:
                nz_mod_rho_from_2 = False

        coeffs: list[tuple[int, int]] = [(1, 0)]
        for k in range(1, r + 1):
            s0 = 0
            s1 = 0
            for i in range(1, k + 1):
                c0, c1 = coeffs[k - i]
                t0, t1 = traces_D[i]
                s0 += c0 * t0 + 2 * c1 * t1
                s1 += c0 * t1 + c1 * t0
            denom = 4 * k
            assert s0 % denom == 0 and s1 % denom == 0
            coeffs.append((-s0 // denom, -s1 // denom))

        if is_target_block:
            assert r == 36
            found_witness_block = True
            assert nz_mod_rho_from_2
            assert (coeffs[1][0] & 1) == 1
            for k in range(2, r + 1):
                assert (coeffs[k][0] & 1) == 0

    assert found_witness_block


def verify_part_d() -> None:
    # D.1: P_3 full PTM T = 1..12 -> s(U^T) = 2T
    s_p3, _, _ = exact_full_ptm_sde_series(3, [(0, 1), (1, 2)], 12)
    assert s_p3 == [2 * t for t in range(1, 13)]

    # D.2: All 3 non-isomorphic 5-qubit trees: track checkerboard column (a_*, a_*) for T = 1..10
    # and assert the diagonal (a_*, a_*) numerator constant term is odd (Theorem 2(1)).
    trees_5 = [
        ("P_5", [(0, 1), (1, 2), (2, 3), (3, 4)], 0b10101),
        ("K_{1,4}", [(0, 1), (0, 2), (0, 3), (0, 4)], 0b00001),
        ("fork_5", [(0, 1), (1, 2), (1, 3), (3, 4)], 0b10010),
    ]
    for name, edges, a_star in trees_5:
        _, kappa, dim_b, _ = bicycle_dim_direct(5, edges)
        assert kappa == 1 and dim_b == 0
        col_key = (a_star << 5) | a_star
        vec, k = {col_key: (1, 0)}, 0
        for t in range(1, 11):
            vec, k = apply_kim_step(vec, k, 5, edges)
            assert k == 4 * t, f"Tree {name} at T={t}: got {k}"
            diag_entry = vec.get(col_key)
            assert diag_entry is not None and (diag_entry[0] & 1) == 1

    # D.3: P_2 (dim B = 0; Clifford revival at T = 4, PTM identity at T = 16)
    assert bicycle_dim_direct(2, [(0, 1)]) == (1, 1, 0, 0)
    s_p2, c_p2, id_p2 = exact_full_ptm_sde_series(2, [(0, 1)], 16)
    assert c_p2 == 4 and id_p2 == 16
    assert s_p2[:8] == [1, 2, 1, 0, 1, 2, 1, 0]

    # D.4: K_4 (dim B = 2 explicitly certified; Clifford revival at T = 12, PTM identity at T = 48)
    k4_edges = [(u, v) for u in range(4) for v in range(u + 1, 4)]
    assert bicycle_dim_direct(4, k4_edges) == (1, 1, 2, 3)
    assert bicycle_dim_from_spaces(4, k4_edges) == 2
    s_k4, c_k4, id_k4 = exact_full_ptm_sde_series(4, k4_edges, 48)
    assert c_k4 == 12 and id_k4 == 48
    assert s_k4[:12] == [3, 6, 6, 6, 6, 6, 6, 6, 6, 6, 3, 0]

    # D.5: C_4 (dim B = 1; exact sde(1..28), minimal Clifford = PTM identity = 24)
    c4_edges = [(0, 1), (1, 2), (2, 3), (3, 0)]
    assert bicycle_dim_direct(4, c4_edges) == (2, 1, 1, 1)
    s_c4, c_c4, id_c4 = exact_full_ptm_sde_series(4, c4_edges, 28)
    expected_c4 = [
        2, 4, 6, 6, 6, 6, 6, 6, 6, 4, 4, 2, 4, 4,
        6, 6, 6, 6, 6, 6, 6, 4, 2, 0, 2, 4, 6, 6,
    ]
    assert s_c4 == expected_c4
    assert c_c4 == 24 and id_c4 == 24

    # D.6: P_4 direct T = 1..12 + all-time 15-block algebraic certificate for all T >= 2
    s_p4, c_p4, _ = exact_full_ptm_sde_series(4, [(0, 1), (1, 2), (2, 3)], 12)
    assert c_p4 is None
    assert s_p4[0] == 3
    assert s_p4[1:] == [t + 4 for t in range(2, 13)]
    verify_p4_all_time_certificate()

    print("[PASS] Part D: P_3, 5-qubit trees, P_2(4/16), K_4(dimB=2, 12/48), C_4(24/24), P_4 certificate.")


# ---------------------------------------------------------------------------
# Part E: Boundary-defect recursion, 2D grid bounds, and single-step d_L
# ---------------------------------------------------------------------------

def check_single_step_lagrangian_degree(n: int, edges: list[tuple[int, int]]) -> tuple[int, int, int]:
    """
    Compute single-step peak s = max_a rank_2(L_{G_a}), reduced top-layer support size
    in F_2^{2n} (coordinates (a, c = b + b')), and exact reduced period-space dimension.
    """
    peak = -1
    peak_cuts: list[tuple[int, list[tuple[int, int]]]] = []
    for a in range(1 << n):
        cut_edges = [(u, v) for (u, v) in edges if ((a >> u) ^ (a >> v)) & 1]
        r = gf2_rank(laplacian_rows_gf2(n, cut_edges))
        if r > peak:
            peak = r
            peak_cuts = [(a, cut_edges)]
        elif r == peak:
            peak_cuts.append((a, cut_edges))

    support: set[int] = set()
    for a, cut_edges in peak_cuts:
        vec, k = apply_ug_to_pauli_vec({a << n: (1, 0)}, 0, n, cut_edges)
        assert k == peak
        for key, (c0, _) in vec.items():
            assert (key >> n) == a
            if c0 & 1:
                c = key & ((1 << n) - 1)
                support.add((a << n) | c)

    anchor = next(iter(support))
    basis: list[int] = []
    span: set[int] = {0}
    for pt in support:
        delta = anchor ^ pt
        if delta in span:
            continue
        if all((x ^ delta) in support for x in support):
            basis.append(delta)
            span |= {s ^ delta for s in span}
    p_dim = len(basis)
    assert p_dim == gf2_rank(basis)
    assert len(span) == (1 << p_dim)
    mask = (1 << n) - 1
    for p1 in basis:
        a1, c1 = p1 >> n, p1 & mask
        for p2 in basis:
            a2, c2 = p2 >> n, p2 & mask
            assert (((a1 & c2).bit_count() ^ (c1 & a2).bit_count()) & 1) == 0
    return peak, len(support), p_dim


def verify_part_e() -> None:
    # E.1: Exact boundary-defect recursion E_{j+1} = D B_j (H^{S_j} E_j H^{S_j}) B_j^dagger
    # Verified column-for-column on C_4 with core C_4 \ {(0, 3)} = P_4 for j = 1..4.
    n = 4
    core_edges = [(0, 1), (1, 2), (2, 3)]
    defect_edges = [(0, 3)]
    full_edges = core_edges + defect_edges
    dim = 256

    def compose_maps(
        outer_cols: list[tuple[dict[int, tuple[int, int]], int]],
        inner_cols: list[tuple[dict[int, tuple[int, int]], int]],
    ) -> list[tuple[dict[int, tuple[int, int]], int]]:
        out: list[tuple[dict[int, tuple[int, int]], int]] = []
        for c in range(dim):
            iv, ik = inner_cols[c]
            max_ok = max(outer_cols[row][1] for row in iv)
            acc: dict[int, tuple[int, int]] = {}
            for row, ic in iv.items():
                ov, ok = outer_cols[row]
                pad = max_ok - ok
                for out_row, oc in ov.items():
                    prod = z2_mul(ic, oc)
                    for _ in range(pad):
                        prod = z2_mul_rho(prod)
                    cur = acc.get(out_row)
                    val = prod if cur is None else z2_add(cur, prod)
                    if val == (0, 0):
                        acc.pop(out_row, None)
                    else:
                        acc[out_row] = val
            out.append(reduce_pauli_vec(acc, ik + max_ok))
        return out

    def support_mask_of_ptm(ptm_cols: list[tuple[dict[int, tuple[int, int]], int]]) -> int:
        supp = 0
        for q in range(n):
            for key in (1 << (n + q), 1 << q):
                v, k = ptm_cols[key]
                if not (k == 0 and len(v) == 1 and v.get(key) == (1, 0)):
                    supp |= 1 << q
                    break
        return supp

    E_rec = [({c: (1, 0)}, 0) for c in range(dim)]
    for step in range(1, 5):
        E_dir = []
        for c in range(dim):
            v, k = {c: (1, 0)}, 0
            for _ in range(step):
                v, k = apply_kim_inv_step(v, k, n, core_edges)
            for _ in range(step):
                v, k = apply_kim_step(v, k, n, full_edges)
            E_dir.append((v, k))

        S_prev = support_mask_of_ptm(E_rec)
        touching = [(u, v) for (u, v) in core_edges if ((S_prev >> u) & 1) or ((S_prev >> v) & 1)]
        b_dag_h = [
            apply_hadamard_subset_to_pauli_vec(
                *apply_ug_inv_to_pauli_vec({c: (1, 0)}, 0, n, touching), n, S_prev
            )
            for c in range(dim)
        ]
        mid = compose_maps(E_rec, b_dag_h)
        d_b_h = [
            apply_ug_to_pauli_vec(
                *apply_ug_to_pauli_vec(
                    *apply_hadamard_subset_to_pauli_vec({c: (1, 0)}, 0, n, S_prev),
                    n,
                    touching,
                ),
                n,
                defect_edges,
            )
            for c in range(dim)
        ]
        E_rec = compose_maps(d_b_h, mid)
        assert E_rec == E_dir

    # E.2: Exact 2D L x L square grid boundary edge counts & |E_core(S_j)| <= 4 j L
    for L in range(3, 21):
        w = L if (L & 1) else (L - 1)
        h = w - 2
        assert gcd(w, h) == 1 and (w & 1) == 1 and (h & 1) == 1
        total_edges = 2 * L * (L - 1)
        core_e_count = w * (h - 1) + h * (w - 1)
        m_del = total_edges - core_e_count
        expected_m = (4 * L - 2) if (L & 1) else (8 * L - 10)
        assert m_del == expected_m

        core_set = {(x, y) for x in range(w) for y in range(h)}
        core_edges_2d = []
        for x in range(w):
            for y in range(h):
                if x + 1 < w:
                    core_edges_2d.append(((x, y), (x + 1, y)))
                if y + 1 < h:
                    core_edges_2d.append(((x, y), (x, y + 1)))
        A_core = {(x, h - 1) for x in range(w)}
        if w < L:
            A_core |= {(w - 1, y) for y in range(h)}
        S_core: set[tuple[int, int]] = set()
        for j in range(0, 7):
            touch = sum(1 for (p, q) in core_edges_2d if (p in S_core) or (q in S_core))
            uw = max(0, w - (j if w < L else 0))
            uh = max(0, h - j)
            untouched = (uw * (uh - 1) + uh * (uw - 1)) if (uw > 0 and uh > 0) else 0
            assert touch == core_e_count - untouched
            assert touch <= 4 * j * L
            nxt = set(A_core) | set(S_core)
            for (x, y) in S_core:
                for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                    nb = (x + dx, y + dy)
                    if nb in core_set:
                        nxt.add(nb)
            S_core = nxt

    # E.3: Single-step Lagrangian period-space & C_4 upper-bound degree checks
    c4_edges = [(0, 1), (1, 2), (2, 3), (3, 0)]
    peak_c4, supp_c4, pdim_c4 = check_single_step_lagrangian_degree(4, c4_edges)
    assert (peak_c4, supp_c4, pdim_c4) == (2, 56, 1)

    # Explicitly verify C_4 d_L <= 1 on lifted Lagrangian L_0 (direction <1111> x 1^perp):
    # each peak a has a 2D affine c-section in 1^perp (size 4, closed under 3-point XOR),
    # shared with a ^ 1111; for 4-edge cuts a in {5, 10}, the c-section is partial(D) = {0, 5, 10, 15},
    # where D = {F subset E(C_4) : |F| even} (dim 3, ker = <E(C_4)>).
    c4_sections: dict[int, set[int]] = {}
    for a in range(16):
        vec, sde_a = apply_ug_to_pauli_vec({a << 4: (1, 0)}, 0, 4, c4_edges)
        if sde_a == 2:
            sec = {(key & 15) for key, (c0, _) in vec.items() if (c0 & 1) == 1}
            assert len(sec) == 4
            assert all(bin(c).count("1") % 2 == 0 for c in sec)
            # Closed under 3-point affine sum => 2D affine plane inside 3D 1^perp => deg_F2 <= 1
            assert all((c1 ^ c2 ^ c3) in sec for c1 in sec for c2 in sec for c3 in sec)
            c4_sections[a] = sec
    assert len(c4_sections) == 14
    for a, sec in c4_sections.items():
        assert c4_sections[a ^ 15] == sec
    # Explicit image partial(D) of even-cardinality edge subsets on 4-edge cuts a in {5, 10}
    partial_d = set()
    for mask in range(16):
        if bin(mask).count("1") % 2 == 0:
            bd = 0
            for idx, (u, v) in enumerate(c4_edges):
                if (mask >> idx) & 1:
                    bd ^= (1 << u) ^ (1 << v)
            partial_d.add(bd)
    assert partial_d == {0, 5, 10, 15}
    assert c4_sections[5] == partial_d and c4_sections[10] == partial_d

    n23, e23 = grid_edges((2, 3))
    assert check_single_step_lagrangian_degree(n23, e23) == (5, 64, 6)

    n35, e35 = grid_edges((3, 5))
    assert check_single_step_lagrangian_degree(n35, e35) == (14, 32768, 15)

    print("[PASS] Part E: Defect recursion (C_4, core P_4, j=1..4) + 2D C=8 bounds + d_L (C_4=1; 2x3,3x5=0).")


def main() -> None:
    self_audit_pure_int_ast()
    verify_part_a()
    verify_part_b()
    verify_part_c()
    verify_part_d()
    verify_part_e()
    print("ALL PAPER III EXACT INTEGER CHECKS PASSED.")


if __name__ == "__main__":
    main()
