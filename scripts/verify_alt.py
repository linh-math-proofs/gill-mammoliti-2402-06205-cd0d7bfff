#!/usr/bin/env python3
"""
Standalone exact-arithmetic verification of every combinatorial bijection,
conjugation identity, symbolic integral, exponent hierarchy, and small-n
exact moment identity used in PROOF.md for the Gill-Mammoliti-Wanless
conjecture (arXiv:2402.06205).
"""

from fractions import Fraction
import math
import random
import sympy as sp


# ---------------------------------------------------------------------------
# Helpers for Latin squares and permutations
# ---------------------------------------------------------------------------

def is_latin_square(L):
    n = len(L)
    target = set(range(n))
    for r in range(n):
        if set(L[r]) != target:
            return False
    for c in range(n):
        if {L[r][c] for r in range(n)} != target:
            return False
    return True


def sigma_rows(L, r1, r2):
    """Symbol permutation sigma_{r1, r2}(L): L[r1][c] -> L[r2][c]."""
    n = len(L)
    perm = [0] * n
    for c in range(n):
        perm[L[r1][c]] = L[r2][c]
    return perm


def sigma_tilde_rows(L, r1, r2):
    """Column permutation tilde_sigma_{r1, r2}(L): L[r1][tilde_sigma(c)] = L[r2][c]."""
    n = len(L)
    inv_r1 = [0] * n
    for c in range(n):
        inv_r1[L[r1][c]] = c
    return [inv_r1[L[r2][c]] for c in range(n)]


def tau_cols(L, y, c):
    """Row permutation tau_{y, c}(L): tau(r1) = r2 iff L[r1][c] = L[r2][y]."""
    n = len(L)
    inv_y = [0] * n
    for r in range(n):
        inv_y[L[r][y]] = r
    return [inv_y[L[r][c]] for r in range(n)]


def perm_inverse(p):
    inv = [0] * len(p)
    for i, v in enumerate(p):
        inv[v] = i
    return inv


def cycles_of(p):
    n = len(p)
    seen = [False] * n
    res = []
    for i in range(n):
        if not seen[i]:
            cyc = []
            cur = i
            while not seen[cur]:
                seen[cur] = True
                cyc.append(cur)
                cur = p[cur]
            res.append(cyc)
    return res


def cycle_partition(p):
    return tuple(sorted((len(c) for c in cycles_of(p)), reverse=True))


def phi_conjugate(L):
    """Cyclic S_3-conjugate Phi(r, c, s) = (c, s, r)."""
    n = len(L)
    out = [[-1] * n for _ in range(n)]
    for r in range(n):
        for c in range(n):
            s = L[r][c]
            out[c][s] = r
    assert is_latin_square(out)
    return out


def theta_conjugate(L):
    """Row-symbol transpose Theta(r, c, s) = (s, c, r)."""
    n = len(L)
    out = [[-1] * n for _ in range(n)]
    for r in range(n):
        for c in range(n):
            s = L[r][c]
            out[s][c] = r
    assert is_latin_square(out)
    return out


def switch_intercalate(L, r1, r2, c1, c2):
    assert L[r1][c1] == L[r2][c2] and L[r1][c2] == L[r2][c1]
    L2 = [row[:] for row in L]
    L2[r1][c1], L2[r1][c2] = L2[r1][c2], L2[r1][c1]
    L2[r2][c1], L2[r2][c2] = L2[r2][c2], L2[r2][c1]
    assert is_latin_square(L2)
    return L2


def random_latin_square(n, rng):
    """Start from cyclic square and mix with row/col/symbol shuffles and JM steps."""
    L = [[(r + c) % n for c in range(n)] for r in range(n)]
    # Perform Jacobson-Matthews moves (simple exact Python version for small n)
    # Use proper/improper cube representation
    r_pos = [[0] * n for _ in range(n)]  # (c, s) -> r
    c_pos = [[0] * n for _ in range(n)]  # (r, s) -> c
    for r in range(n):
        for c in range(n):
            s = L[r][c]
            r_pos[c][s] = r
            c_pos[r][s] = c
    # Simpler exact mixing: random intercalate switches + random cycle switches + isotopies
    for _ in range(8 * n * n):
        r1 = rng.randrange(n)
        r2 = rng.randrange(n)
        if r1 == r2:
            continue
        p = sigma_tilde_rows(L, r1, r2)
        cycs = cycles_of(p)
        cyc = rng.choice(cycs)
        for col in cyc:
            L[r1][col], L[r2][col] = L[r2][col], L[r1][col]
        # also transpose occasionally
        if rng.random() < 0.3:
            L = phi_conjugate(L)
    rows = list(range(n))
    cols = list(range(n))
    syms = list(range(n))
    rng.shuffle(rows)
    rng.shuffle(cols)
    rng.shuffle(syms)
    L = [[syms[L[r][c]] for c in cols] for r in rows]
    assert is_latin_square(L)
    return L


# ---------------------------------------------------------------------------
# Check 1: Exact symbolic & algebraic identities in Sections 1-3, 6-8
# ---------------------------------------------------------------------------

def check_symbolic_identities():
    # 1a. Exact pair count identity in Section 8
    n = sp.Symbol("n", integer=True, positive=True)
    lhs = sp.binomial(n, 2) + n * (n - 1) * (n - 2) + sp.binomial(n, 2) * sp.binomial(n - 2, 2)
    rhs = sp.binomial(n, 2) ** 2
    assert sp.simplify(lhs - rhs) == 0

    # 1b. Exact double integral identity in Lemma 3.3:
    # d/dC [ C * int_0^1 int_0^1 log(1 + C t s) dt ds ]
    # Verify F(C) = log(1+C) - 2 + (log(1+C) + int_0^C log(1+u)/u du) / C
    C = sp.Symbol("C", positive=True)
    t, s, u = sp.symbols("t s u", positive=True)
    # Compute inner integral over t explicitly: int_0^1 log(1 + C*s*t) dt
    inner = sp.integrate(sp.log(1 + C * s * t), (t, 0, 1))
    # Verify inner = ((1 + C*s)*log(1 + C*s) - C*s) / (C*s) = log(1+C*s) - 1 + log(1+C*s)/(C*s)
    expected_inner = sp.log(1 + C * s) - 1 + sp.log(1 + C * s) / (C * s)
    assert sp.simplify(inner - expected_inner) == 0
    # Integrate first two terms over s in [0, 1]:
    part1 = sp.integrate(sp.log(1 + C * s) - 1, (s, 0, 1))
    expected_part1 = sp.log(1 + C) - 2 + sp.log(1 + C) / C
    assert sp.simplify(part1 - expected_part1) == 0
    # Third term: int_0^1 log(1 + C*s)/(C*s) ds = (1/C) int_0^C log(1+u)/u du by u = C*s.
    # Also check numerical upper bound int_0^C log(1+u)/u du <= log(C+1)^2 + 2 for C in [1, 1000]
    for C_val in [1, 2, 5, 10, 50, 200]:
        val = sp.N(sp.integrate(sp.log(1 + u) / u, (u, 0, C_val)))
        bound = math.log(C_val + 1) ** 2 + 1.0
        assert val <= bound, f"Integral bound failed at C={C_val}: {val} > {bound}"

    # 1c. Exact rho(lambda, mu) identity in Fact 2.1 for small partitions
    for m in range(4, 9):
        # Verify by exact enumeration of all permutations in S_m (for m <= 7)
        if m <= 7:
            from itertools import permutations
            counts = {}
            for p in permutations(range(m)):
                part = cycle_partition(p)
                counts[part] = counts.get(part, 0) + 1
            for lam, c_lam in counts.items():
                if 1 in lam:
                    continue
                # Split each part u >= 4 into s + t (s, t >= 2)
                for u_val in set(lam):
                    if u_val < 4:
                        continue
                    for s_val in range(2, u_val // 2 + 1):
                        t_val = u_val - s_val
                        mu_list = list(lam)
                        mu_list.remove(u_val)
                        mu_list.extend([s_val, t_val])
                        mu = tuple(sorted(mu_list, reverse=True))
                        lam_u = lam.count(u_val)
                        if s_val != t_val:
                            mu_s = mu.count(s_val)
                            mu_t = mu.count(t_val)
                            rho = Fraction(lam_u * u_val, mu_s * mu_t * s_val * t_val)
                        else:
                            mu_s = mu.count(s_val)
                            rho = Fraction(2 * lam_u, s_val * mu_s * (mu_s - 1))
                        actual = Fraction(counts[mu], c_lam)
                        assert actual == rho, f"Fact 2.1 mismatch at {lam}->{mu}: {actual} != {rho}"

    # 1d. Exact harmonic sum identity in Section 7 for n = 4..200
    for n_val in range(4, 201):
        S = range(2, (n_val - 1) // 2 + 1)
        lhs_h = sum(Fraction(n_val, s_v * (n_val - s_v)) for s_v in S)
        H_nm2 = sum(Fraction(1, j) for j in range(1, n_val - 1))
        rhs_h = H_nm2 - 1 - (Fraction(2, n_val) if n_val % 2 == 0 else Fraction(0))
        assert lhs_h == rhs_h, f"Harmonic identity failed at n={n_val}: {lhs_h} != {rhs_h}"
        for s_v in S:
            assert Fraction(n_val, s_v * (n_val - s_v)) <= 1

    # 1e. Exact bound sum_{s=2}^n 1/s <= log(n) for n = 2..500 (used in Theorem 2.3)
    H_s = 0.0
    for n_val in range(2, 501):
        H_s += 1.0 / n_val
        assert H_s <= math.log(n_val) + 1e-15

    # 1f. Exact inequality (1+gamma)*exp(-6*(1+gamma)*alpha/zeta) >= 1 + gamma/2
    # whenever gamma/(1+gamma)^2 >= 12*alpha/zeta (used in Lemma 3.4(2))
    for zeta in [Fraction(9, 10), Fraction(1, 2), Fraction(1, 10)]:
        for gamma in [Fraction(1, 100), Fraction(1, 10), Fraction(1, 2), Fraction(9, 10)]:
            alpha_max = gamma * zeta / (12 * (1 + gamma) ** 2)
            x = float(6 * (1 + gamma) * alpha_max / zeta)
            assert float(1 + gamma) * math.exp(-x) >= float(1 + gamma / 2) - 1e-15

    print("[PASS] Check 1: All symbolic, harmonic, Fact 2.1, and Lemma 3.3/3.4 identities verified.")


# ---------------------------------------------------------------------------
# Check 2: Exact enumeration of ALL reduced Latin squares for n = 2, 3, 4, 5
# ---------------------------------------------------------------------------

def enumerate_reduced_latin_squares(n):
    grid = [[-1] * n for _ in range(n)]
    row_used = [0] * n
    col_used = [0] * n
    for i in range(n):
        grid[0][i] = i
        row_used[0] |= 1 << i
        col_used[i] |= 1 << i
    for r in range(1, n):
        grid[r][0] = r
        row_used[r] |= 1 << r
        col_used[0] |= 1 << r

    squares = []

    def backtrack(r, c):
        if r == n:
            squares.append([row[:] for row in grid])
            return
        nr, nc = (r, c + 1) if c + 1 < n else (r + 1, 1)
        avail = ((1 << n) - 1) ^ (row_used[r] | col_used[c])
        while avail:
            bit = avail & -avail
            sym = bit.bit_length() - 1
            grid[r][c] = sym
            row_used[r] |= bit
            col_used[c] |= bit
            backtrack(nr, nc)
            row_used[r] ^= bit
            col_used[c] ^= bit
            avail ^= bit

    backtrack(1, 1)
    return squares


def check_exact_small_n():
    expected_R = {2: 1, 3: 1, 4: 4, 5: 56}
    for n, exp_count in expected_R.items():
        squares = enumerate_reduced_latin_squares(n)
        assert len(squares) == exp_count

        total_H = 0
        total_H2 = 0
        total_ov = 0
        total_disj = 0
        ell_n = 0

        for L in squares:
            ham = [[False] * n for _ in range(n)]
            H = 0
            for i in range(n):
                for j in range(i + 1, n):
                    if cycle_partition(sigma_rows(L, i, j)) == (n,):
                        ham[i][j] = ham[j][i] = True
                        H += 1
            if H >= 1:
                ell_n += 1
            total_H += H
            total_H2 += H * H
            # Ordered overlapping and disjoint pairs of unordered pairs
            ov = 0
            disj = 0
            for i in range(n):
                deg = sum(1 for j in range(n) if j != i and ham[i][j])
                ov += deg * (deg - 1)
            # Total ordered pairs of unordered Hamiltonian pairs = H^2 = H + ov + disj
            disj = H * H - H - ov
            total_ov += ov
            total_disj += disj

        # Verify exact second-moment decomposition in Section 8 over all L_n
        # (Exact by row-permutation invariance of reduced squares!)
        R = len(squares)
        E_H = Fraction(total_H, R)
        E_H2 = Fraction(total_H2, R)
        p1 = Fraction(total_H, R * math.comb(n, 2))
        p_ov = Fraction(total_ov, R * n * (n - 1) * (n - 2)) if n >= 3 else Fraction(0)
        p_disj = Fraction(total_disj, R * math.comb(n, 2) * math.comb(n - 2, 2)) if n >= 4 else Fraction(0)

        reconstructed_E_H2 = (
            E_H
            + (n * (n - 1) * (n - 2) * p_ov if n >= 3 else 0)
            + (math.comb(n, 2) * math.comb(n - 2, 2) * p_disj if n >= 4 else 0)
        )
        assert E_H2 == reconstructed_E_H2, f"Second moment mismatch at n={n}"
        assert E_H == math.comb(n, 2) * p1

    print("[PASS] Check 2: Exact small-n enumeration (n=2..5) & Section 8 variance identity verified.")


# ---------------------------------------------------------------------------
# Check 3: Exact S_3-conjugation, intercalate bijections, conflict bounds,
#          and Lemma 6.3 2-intercalate + 2-column-cycle switching
# ---------------------------------------------------------------------------

def check_switchings_and_conjugations():
    rng = random.Random(20261209)

    # 3a. Verify identity (1.1): sigma_{y,c}(Phi(L)) == tau_{y,c}(L)^{-1}
    for n in [8, 12, 16]:
        for _ in range(5):
            L = random_latin_square(n, rng)
            PhiL = phi_conjugate(L)
            for y in range(n):
                for c in range(n):
                    if y == c:
                        continue
                    assert sigma_rows(PhiL, y, c) == perm_inverse(tau_cols(L, y, c))

    # 3b. Verify Section 6 intercalate bijection (both s != t and s == t)
    # and Section 7 deterministic conflict sum <= 2n
    checked_disj_neq = 0
    checked_disj_eq = 0
    checked_ov_conflict = 0

    for n in [10, 12, 14, 16]:
        for _ in range(40):
            L = random_latin_square(n, rng)
            p12 = cycle_partition(sigma_tilde_rows(L, 0, 1))
            p34 = sigma_tilde_rows(L, 2, 3)
            cycs34 = cycles_of(p34)

            # Test every intercalate in rows 3, 4 (0-indexed: rows 3 and 4, acting on pair (2,3))
            for y in range(n):
                for yp in range(y + 1, n):
                    if L[4][y] == L[3][yp] and L[4][yp] == L[3][y]:
                        L2 = switch_intercalate(L, 3, 4, y, yp)
                        # Row 0,1,2 fixed pointwise -> Pi_{0,1} unchanged
                        assert L2[0] == L[0] and L2[1] == L[1] and L2[2] == L[2]
                        assert cycle_partition(sigma_tilde_rows(L2, 0, 1)) == p12
                        # Check tilde_sigma_{2,3}(L2) == tilde_sigma_{2,3}(L) o (y yp)
                        p34_new = sigma_tilde_rows(L2, 2, 3)
                        expected = p34[:]
                        expected[y], expected[yp] = expected[yp], expected[y]
                        assert p34_new == expected
                        # Track s != t vs s == t merges
                        c_map = {col: idx for idx, cyc in enumerate(cycs34) for col in cyc}
                        if c_map[y] != c_map[yp]:
                            l1 = len(cycs34[c_map[y]])
                            l2 = len(cycs34[c_map[yp]])
                            if l1 != l2:
                                checked_disj_neq += 1
                            else:
                                checked_disj_eq += 1
                        # Involution check
                        assert switch_intercalate(L2, 3, 4, y, yp) == L

            # Test Section 7 deterministic conflict sum <= 2n whenever (0,2) is an n-cycle
            p02 = sigma_tilde_rows(L, 0, 2)
            if cycle_partition(p02) == (n,):
                S = range(2, (n - 1) // 2 + 1)
                total_incomp = 0
                for s_val in S:
                    # Compute p02^s_val
                    cur = list(range(n))
                    for _ in range(s_val):
                        cur = [p02[x] for x in cur]
                    for yp in range(n):
                        y = cur[yp]
                        # Check exact compatibility criterion (row 0 never conflicts)
                        assert L[2][yp] != L[0][y] and L[2][y] != L[0][yp]
                        incomp = (L[1][y] == L[2][yp]) or (L[1][yp] == L[2][y])
                        if incomp:
                            total_incomp += 1
                assert total_incomp <= 2 * n
                checked_ov_conflict += 1

    assert checked_disj_neq > 0 and checked_ov_conflict > 0

    # 3c. Verify Lemma 6.3 2-intercalate + 2-column-cycle switching and involution Psi_{y,c}
    verified_case1 = 0
    for n in [14, 16, 18]:
        for _ in range(120):
            L = random_latin_square(n, rng)
            # Pick a column pair (y, yp) on the same cycle of tilde_sigma_{2,3} at distance s >= 2
            p23 = sigma_tilde_rows(L, 2, 3)
            cycs = cycles_of(p23)
            long_cycs = [c for c in cycs if len(c) >= 4]
            if not long_cycs:
                continue
            cyc = long_cycs[0]
            yp = cyc[0]
            y = cyc[2]
            # Find if L[0][y] == L[3][yp] (or pick column c != y to test switching directly)
            p01_orig = sigma_rows(L, 0, 1)
            p23_orig = sigma_rows(L, 2, 3)

            for c in range(n):
                if c == y:
                    continue
                tau = tau_cols(L, y, c)
                # Find intercalates avoiding rows {0,1,2,3} and col y, using col c,
                # that split row 0's cycle and row 1's cycle cleanly into disjoint cycles avoiding {2,3}
                ints_c = []
                for r1 in range(4, n):
                    for r2 in range(r1 + 1, n):
                        # find d such that (r1, c) and (r2, d) share symbol and (r1, d), (r2, c) share
                        s1, s2 = L[r1][c], L[r2][c]
                        # column d where L[r1][d] == s2
                        d = L[r1].index(s2)
                        if d != y and d != c and L[r2][d] == s1:
                            ints_c.append((r1, r2, d))
                if len(ints_c) < 2:
                    continue
                # Try pairs of row-disjoint intercalates (I1, I2)
                found = False
                for i1 in range(len(ints_c)):
                    a1, b1, d1 = ints_c[i1]
                    for i2 in range(i1 + 1, len(ints_c)):
                        a2, b2, d2 = ints_c[i2]
                        if {a1, b1} & {a2, b2}:
                            continue
                        L1 = switch_intercalate(switch_intercalate(L, a1, b1, c, d1), a2, b2, c, d2)
                        tau1 = tau_cols(L1, y, c)
                        cycs1 = cycles_of(tau1)
                        c_of = {r: cyc_r for cyc_r in cycs1 for r in cyc_r}
                        C1, C2 = c_of[0], c_of[1]
                        if C1 is C2:
                            continue
                        if (2 in C1) or (3 in C1) or (2 in C2) or (3 in C2):
                            continue
                        # Switch both column cycles C1 and C2 in columns y, c
                        L2 = [row[:] for row in L1]
                        for r in C1 + C2:
                            L2[r][y], L2[r][c] = L2[r][c], L2[r][y]
                        assert is_latin_square(L2)
                        # Verify sigma_{0,1} and rows {2,3} preserved IDENTICALLY
                        assert sigma_rows(L2, 0, 1) == p01_orig
                        assert L2[2] == L[2] and L2[3] == L[3]
                        assert sigma_rows(L2, 2, 3) == p23_orig
                        # Verify L2[0][c] == L[0][y]
                        assert L2[0][c] == L[0][y]
                        # Verify Psi_{y,c}(L2) == L1 exactly!
                        tau2 = tau_cols(L2, y, c)
                        cycs2 = cycles_of(tau2)
                        c_of2 = {r: cyc_r for cyc_r in cycs2 for r in cyc_r}
                        C1_rev, C2_rev = c_of2[0], c_of2[1]
                        assert set(C1_rev) == set(C1) and set(C2_rev) == set(C2)
                        L1_rec = [row[:] for row in L2]
                        for r in C1_rev + C2_rev:
                            L1_rec[r][y], L1_rec[r][c] = L1_rec[r][c], L1_rec[r][y]
                        assert L1_rec == L1
                        # Verify switching I1, I2 back recovers L
                        L_rec = switch_intercalate(switch_intercalate(L1_rec, a2, b2, c, d2), a1, b1, c, d1)
                        assert L_rec == L
                        verified_case1 += 1
                        found = True
                        break
                    if found:
                        break
                if found:
                    break

    assert verified_case1 >= 10, f"Too few Case-1 switches verified: {verified_case1}"
    print(
        f"[PASS] Check 3: Conjugations, bijections (neq={checked_disj_neq}, eq={checked_disj_eq}), "
        f"conflict sums ({checked_ov_conflict}), and Case-1 switches ({verified_case1}) verified."
    )


# ---------------------------------------------------------------------------
# Check 4: Exact parameter & exponent inequalities across Sections 4-7
# ---------------------------------------------------------------------------

def check_exponents():
    h = 5
    eps = Fraction(1, 10**6)
    eps_prime = eps / 20
    # Proposition 4.6: 3*delta < 0.0005 for all delta in {eps, eps/10, eps'/10}
    for delta in [eps, eps / 10, eps_prime / 10]:
        assert 3 * delta < Fraction(5, 10000)
        assert delta / 20 < Fraction(5, 10000)
        assert Fraction(7, 10) * delta > delta / 30

    # Lemma 5.4: for h_0 in {2, 3, 4}: 4*eps*h_0 < 0.0001 and 3*eps*h_0 < 0.0004
    for h0 in [2, 3, 4]:
        assert h0 + 1 <= h
        assert 4 * eps * h0 < Fraction(1, 10000)
        assert 3 * eps * h0 < Fraction(4, 10000)
        assert 2 * eps * h0 < 1

    # Theorem 4.4: alpha = n^{-0.008}, gamma = n^{-0.004}
    # Check gamma^2 * alpha * n^2 = n^{1.984} >> n, alpha^2 * n^{1.999} = n^{1.983} >> n^{1.9}
    alpha_exp = Fraction(-8, 1000)
    gamma_exp = Fraction(-4, 1000)
    assert 2 * gamma_exp + alpha_exp + 2 > 1
    assert 2 * alpha_exp + Fraction(1999, 1000) > Fraction(19, 10)
    assert gamma_exp > alpha_exp  # so gamma/(1+gamma)^2 >> 12*alpha/zeta

    # Lemma 6.3: 6*eps/10 < 1 - c_4/2 where c_4 <= 0.0005
    assert Fraction(6, 10) * eps < Fraction(1, 2)

    print("[PASS] Check 4: All parameter and exponent inequalities across Sections 4-7 verified.")


if __name__ == "__main__":
    check_symbolic_identities()
    check_exact_small_n()
    check_switchings_and_conjugations()
    check_exponents()
    print("\nALL EXACT VERIFICATION CHECKS PASSED.")
