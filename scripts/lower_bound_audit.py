"""Audit of elementary lower-bound arguments for Erdos #1082 (no-3-collinear).

Everything here is exact integer arithmetic / finite case verification of
inequalities used in:
  * Szemeredi's isosceles-triangle bound (as reported in Erdos [Er75f]);
  * the report/1082 rounding D(A) >= ceil(n/3);
  * Agoston--Bhowmick (arXiv:2611.25148, Nov 2026) D(A) >= floor(n/3)+1;
  * comparison with the known g(7)=16/ h(7)=15 input and with the explicit
    linear improvements of Bhowmick (HAL hal-05864246, 2026) and McKenna
    (aiXiv 2610.02806, 2026).

We do not reprove Altman's theorem, the planar diameter theorem, or the
published classifications g(1..6); those are named external inputs.  We
verify every finite integer implication and every algebraic inequality chain.
"""
from math import comb, ceil, floor


def F(m, t):
    """min sum C(b_i,2) over 1<=s<=t positive integers summing to m."""
    best = None
    # convexity: use s parts as equal as possible; just brute force s for m<=200
    for s in range(1, min(t, m) + 1):
        q, r = divmod(m, s)
        val = r * comb(q + 1, 2) + (s - r) * comb(q, 2)
        if best is None or val < best:
            best = val
    return best


def verify_szemeredi_and_report_rounding(N=300):
    # At a point: if D(A)<=t then sum_j C(r_j,2) >= F(n-1,t).
    # T = sum_p ... <= n(n-1) (perpendicular bisector has at most 2 points).
    for n in range(2, N + 1):
        t0 = ceil((n - 1) / 3)
        for t in range(1, n):
            contra = n * F(n - 1, t) > n * (n - 1)
            # isosceles counting alone rules out exactly t < ceil((n-1)/3)
            assert contra == (t < t0), (n, t, t0, F(n - 1, t))
        # Check no smaller t than ceil((n-1)/3) passes
        if t0 >= 1:
            assert F(n - 1, t0) <= n - 1
        if t0 >= 2:
            assert F(n - 1, t0 - 1) > n - 1
        # report rounding: t=ceil(n/3)-1 fails unless n=3k+1 and equality case
        tr = ceil(n / 3) - 1
        if tr >= 1:
            if n % 3 == 1:
                assert F(n - 1, tr) == n - 1
            else:
                assert F(n - 1, tr) > n - 1
    # n=3k+1 equality case: every point realizes every global distance
    # exactly 3 times (since all r classes =3), so diameter graph is 3-regular
    # on n vertices -> 3n/2 edges > n (planar diameter theorem: <= n edges).
    for k in range(1, 100):
        n = 3 * k + 1
        # If n is odd a 3-regular graph is already impossible; if n is even
        # the planar diameter theorem gives |E|<=n, while 3-regularity gives 3n/2>n.
        if n % 2 == 0:
            assert (3 * n) // 2 > n
        else:
            assert (3 * n) % 2 == 1


def verify_agoston_bhowmick_algebra(N=400):
    # integer inequalities used in their proof
    for r in range(0, 1000):
        assert r * r >= 7 * r - 12
        assert (r - 3) * (r - 4) >= 0
        assert r * r - 7 * r >= -2 * r - 6
    # If d <= n/3 then derived h >= 4n/5 and h <= 2d+1; integer feasible n?
    feasible = []
    for n in range(4, N + 1):
        for d in range(1, floor(n / 3) + 1):
            lo = ceil(4 * n / 5)
            hi = 2 * d + 1
            if lo <= hi:
                feasible.append((n, d, lo, hi))
    # expected: only (4,1? lo=4 hi=3 no), (5,1...), (6,2: lo=5,hi=5 yes), (7,2: lo=6,hi=5 no)
    print("Agoston-Bhowmick: integer-feasible (n,d,h_low,h_high) with d<=n/3 and h plausible:")
    print(" ", feasible)
    for n, d, lo, hi in feasible:
        # n=6,d=2,h=5 is the exceptional case handled by the circle/rotation argument
        assert (n, d) == (6, 2) and lo == 5 and hi == 5
    # For n>=8 show no (d,h) satisfies both integer inequalities:
    for n in range(8, N + 1):
        assert ceil(4 * n / 5) > 2 * floor(n / 3) + 1


def lower_bound_table(nmax=32):
    # Facts:
    #  * floor(n/3)+1 <= D for n>=4 (Agoston-Bhowmick)
    #  * g(7)=16 and max no-3 subset of every 16-point 7-distance set is 9
    #    (verify_1082.py + Amit-Claude theorem) => h(7)=15 => D>=8 for all n>=16
    #  * Bhowmick linear: D > (1/3+1/4400)n for n>=4 (we record integer ceil)
    print("\nn : elementary-best proven lower bound (not using unproven g(8))")
    for n in range(16, nmax + 1):
        lb_floor = floor(n / 3) + 1
        lb_h7 = 8 if n >= 16 else 0
        lb_lin = floor((1 / 3 + 1 / 4400) * n) + 1  # strict >
        lb = max(lb_floor, lb_h7, lb_lin)
        target = n // 2
        print(f"  n={n:2d}: LB={lb:2d}  (floor(n/3)+1={lb_floor}, h7=>=8, linear>{lb_lin-1})  floor(n/2)={target}  gap={target-lb}")


def check_n18_obstructions():
    """Show why simple isosceles counting alone does not close n=18."""
    n = 18
    M = comb(n, 2)
    for d in [6, 7, 8]:
        # minimum T over point profiles from F
        min_per_point = F(n - 1, d)
        T_lb = n * min_per_point
        # global convexity lower bound from distance multiplicities:
        # sum m_i = M, d values; min sum m_i^2 = equal split; T >= (2/n) sum m_i^2 - M
        q, r = divmod(M, d)
        sum_m2_min = r * (q + 1) ** 2 + (d - r) * q ** 2
        T_lb2 = ceil(2 * sum_m2_min / n - M)
        print(f"n=18,d={d}: T_lb(point profiles)={T_lb}, T_lb(global mults)={T_lb2}, upper n(n-1)={n*(n-1)}"
              f" -> {'CONTRADICTION' if max(T_lb,T_lb2)>n*(n-1) else 'no contradiction'}")


if __name__ == "__main__":
    verify_szemeredi_and_report_rounding()
    print("Szemeredi / report rounding finite implications verified for n<=300.")
    verify_agoston_bhowmick_algebra()
    print("Agoston-Bhowmick algebra + finite n-d feasibility verified.")
    check_n18_obstructions()
    lower_bound_table(32)
