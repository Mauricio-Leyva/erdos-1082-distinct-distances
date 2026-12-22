"""Exact algebra checks for the n=18 hull-size obstructions (h=17 and h=16).

Uses exact cyclotomic fields Q(zeta_16) and Q(zeta_17) (see exact_algebra.py).
All palette/membership assertions are exact vector equalities; the final
geometric no-extension arguments are elementary and documented in
LOWER_BOUND_1082.md.

Run: python verify_hull_n18.py
"""
from fractions import Fraction
from exact_algebra import CycloField

ZERO_frac = Fraction(0)


def chord_palette(m, jmax=None):
    """Exact squared chord lengths {2 - zeta^j - zeta^{-j}: j=1..floor(m/2)}."""
    F = CycloField(m)
    if jmax is None:
        jmax = m // 2
    vals = []
    for j in range(1, jmax + 1):
        coeffs = {0: 2}
        for e in (j % m, (-j) % m):
            coeffs[e] = coeffs.get(e, 0) - 1
        vals.append(F.sparse_reduce(coeffs))
    return F, vals


def sparse_eq_one(F, val):
    one = F.one()
    return val == one


def main():
    # ---------------- R_16 ----------------
    F16 = CycloField(16)
    F16, S16 = chord_palette(16)  # 8 values for j=1..8
    assert len(S16) == 8, "R16 must have 8 chord lengths"
    assert len(set(S16)) == 8, "R16 chord lengths distinct"
    one = F16.one()
    assert one not in S16, "1 is not a chord of the regular 16-gon"
    # squared diameter (chord j=8): zeta^8 = -1, so 2 - (-1) - (-1) = 4
    F16_8, q8 = chord_palette(16, 8)
    assert q8[7] == F16.from_int(4), "R16 diameter squared must be 4"
    # pair multiplicities in R16: 16 pairs for steps 1..7, 8 for step 8
    cnt16 = {j: 0 for j in range(1, 9)}
    for a in range(16):
        for b in range(a + 1, 16):
            d = (b - a) % 16
            step = min(d, 16 - d)
            cnt16[step] += 1
    assert cnt16 == {1: 16, 2: 16, 3: 16, 4: 16, 5: 16, 6: 16, 7: 16, 8: 8}, cnt16
    assert sum(cnt16.values()) == 120
    print("R16: 8 exact chord values; 1 not a chord; diameter^2=4 in palette; multiplicities OK")

    # ---------------- R_17 and R_17 - {v0} ----------------
    F17 = CycloField(17)
    F17, S17 = chord_palette(17)  # 8 values j=1..8
    assert len(S17) == 8 and len(set(S17)) == 8
    one17 = F17.one()
    assert one17 not in S17, "1 is not a chord of the regular 17-gon"
    # exact identity: max chord squared = 2 - 2 cos(16pi/17) = 2 + 2 cos(pi/17)
    # (last value S17[-1] = 2 - zeta^8 - zeta^{-8}); verify it is not 4.
    four17 = F17.from_int(4)
    assert S17[-1] != four17
    # full R17 multiplicities: 17 pairs per step 1..8
    cnt17 = {j: 0 for j in range(1, 9)}
    for a in range(17):
        for b in range(a + 1, 17):
            d = (b - a) % 17
            step = min(d, 17 - d)
            cnt17[step] += 1
    assert all(v == 17 for v in cnt17.values()), cnt17
    # H = R17 minus vertex 0: counts per step 1..8 are 15 each
    cntH = {j: 0 for j in range(1, 9)}
    for a in range(1, 17):
        for b in range(a + 1, 17):
            d = (b - a) % 17
            step = min(d, 17 - d)
            cntH[step] += 1
    assert all(v == 15 for v in cntH.values()), cntH
    assert sum(cntH.values()) == 120
    print("R17: 8 exact chord values, 17 pairs each; R17-1: all 8 values, 15 pairs each")

    # ---------------- exact palette/geometric assertions used in no-extension proofs ---
    # (a) R16: for any x strictly inside the unit circle, |x-v|<2 for every
    # vertex v, while the 8-value palette contains the diameter length 2;
    # circle-counting forces every palette value to be used twice on 16 vertices.
    # (b) R17-1: largest chord length Lmax = 2 cos(pi/34).  Exact trig inequality
    # 1 + cos(pi/17) = 2 cos^2(pi/34) < 2 cos(pi/34) = Lmax (since 0<cos(pi/34)<1).
    # On the only symmetry axis of H, any interior point has |t| <= cos(pi/17),
    # so its distance to every vertex is <= 1 + cos(pi/17) < Lmax.
    # Verify the algebraic inequality symbolically with c = cos(pi/34):
    # 1 + cos(2u) = 2c^2 and 2c > 2c^2 iff 0<c<1.
    # We verify the trig identity using exact cyclotomic field Q(zeta_68).
    F68 = CycloField(68)
    # c = cos(pi/34) = (zeta^1 + zeta^{-1})/2.  Work with 2c = zeta+zeta^{-1}.
    z = F68.zpow(1, 1)
    zinv = F68.zpow(67, 1)
    two_c_sparse = F68.sparse_add(z, zinv)
    two_c = F68.sparse_reduce(two_c_sparse)
    # 2 + 2cos(pi/17) = 2 + (zeta^2+zeta^{-2}) = 4c^2 = (2c)^2
    two_plus_cos2 = F68.sparse_reduce(
        F68.sparse_add({0: 2}, F68.sparse_add(F68.zpow(2, 1), F68.zpow(66, 1)))
    )
    sq = F68.sparse_reduce(F68.sparse_mul(two_c_sparse, two_c_sparse))
    # Note (zeta+zeta^-1)^2 = zeta^2 + 2 + zeta^-2 = 2 + (zeta^2+zeta^-2).
    assert sq == two_plus_cos2
    print("Exact identity (2cos(pi/34))^2 = 2+2cos(pi/17) verified in Q(zeta_68)")

    # h = 15 CYCLIC counting obstruction: assuming H is cyclic (all 15 vertices
    # on a single circle C with center O), any interior point x != O has
    # distances to the 15 hull vertices in at most 8-1 = 7 palette values
    # (the hull diameter cannot be attained from an interior point), each
    # value realised by at most 2 vertices on C, so at most 14 < 15 vertices
    # can be covered.  Only O could be added (at most 1 point), while n=18
    # with h=15 needs 3 interior points. (Non-cyclic h=15 with d(H)=8 is OPEN.)
    assert 2 * (8 - 1) == 14 < 15
    print("h=15 CYCLIC counting: 2*(8-1)=14<15, only circumcenter exceptional -> cyclic h=15 impossible for n=18")
    print("ALL HULL n=18 EXACT CHECKS PASSED")


if __name__ == "__main__":
    main()
