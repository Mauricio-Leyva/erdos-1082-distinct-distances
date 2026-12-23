# $n=18$: a counterexample has no rotational symmetry — Erdős #1082

Date: 2026-12-21.

**Note (2026-12-22).** `N18_GENERAL_1082.md` proves Q1 for $n=18$ and $n=19$ without assuming symmetry. What follows is earlier and independent, and it also classifies the symmetric sets with collinear triples.

**Status.** #1082 (Q1) remains **open**. Here we close the two cases that
`SYMMETRY_THEOREM_1082.md` left pending: rotation of order $2$ and of order $3$.

> **Theorem.** Let $P$ be a set of 18 points in the plane with $d(P)\le8$, invariant under a rotation of
> order $2$ or $3$ (its centre is not in $P$, because $17$ is not a multiple of $2$ or of $3$). Then $P$ is similar to one of two sets in the triangular
> lattice, both with distances$^2$ $\{1,3,4,7,9,12,13,16\}$:
> - $H$: the 19-point hexagon minus its centre (48 collinear triples; orders $2$, $3$ and $6$);
> - $T$: the 18 points at distance$^2$ $\frac13,\frac43,\frac73,\frac{13}3$ from the centre of a lattice triangle
>   (63 collinear triples; order $3$).

> **Corollary.** If $|P|\in\{18,19\}$, $P$ has no three collinear points and $d(P)<\lfloor|P|/2\rfloor$, then
> no nontrivial rotation leaves $P$ invariant.

| Part | Rigour |
|---|---|
| Reduction to linear and quadratic relations (§1, §3) | Written proof |
| Two-cluster lemma (§2), six-point and regular-polygon rules (§4) | Written proof; uses $g(2)=5$ and $g(3)=7$ (Erdős–Fishburn) |
| Enumeration of palettes | Exhaustive, **exact integer arithmetic** (no floating point) |
| Independent check | Python, a different method, no shared code (§6) |

We have not checked whether the result is in the literature, and it is not formalised in Lean.

Notation: $g(d)$ is the maximum number of points in the plane with $d$ distances; $g(2)=5$, $g(3)=7$. The *palette*
$d_1<\dots<d_8$ is the set of distances$^2$; if there are fewer than 8 it is completed with arbitrary values
(smaller than the maximum).

---

## 1. Order 2: nine antipodal pairs

$P=\{\pm z_1,\dots,\pm z_9\}$. The *size* of a pair is $S_w=4|w|^2$, which is in the palette. For two pairs, with
$a=|w-v|^2$ and $b=|w+v|^2$,
$$2(a+b)=S_w+S_v,\qquad 4\,w\cdot v=b-a. \tag{1}$$
The maximum distance is a diameter: $d_8=S_z$ with $z$ of maximum norm. Three vectors in the plane have
zero Gram determinant; with (1), this is a **cubic** in the palette.

**Stage 1 (linear).** Let $m_i$ be the number of pairs of size $d_i$. For fixed $w$, each solution $\{a,b\}$ of (1) gives at
most 2 pairs of a given size (reflected in the line $Ow$), and only 1 if $a=b$. Therefore a pair of size $d_i$
needs solutions of total weight $\ge m_j$ towards size $d_j$ ($\ge m_i-1$ if $j=i$). We run over all the
$(m_i)$ and branch on the relations (1) until the counts hold identically. The sets
of palettes that remain are rational polyhedral cones (*flats*), stored by their extreme rays in the
coordinates $g_i=d_i-d_{i-1}\ge0$. A relation has a solution with all $g_i>0$ in a flat if and only if it is
identically zero on it or takes both signs on its rays: the cut is exact.
The result is 9763 points, 6844 lines and 999 planes (projective dimension).

**Stage 2 (cubic).** A palette $p$ of a flat $V$ either satisfies some relation (1) that does not hold on all of $V$, and then
it lies in a section of smaller dimension (all of these are generated), or it satisfies only those that hold on $V$. In the second case
there are finitely many candidates for each pair, seen from the outer pair $z$, and two candidates are compatible only if
one of their cubics vanishes and $S_z(4w\cdot v)-(4z\cdot w)(4z\cdot v)$ has the correct sign. We subdivide $V$ into
simplices: if the Bernstein coefficients of a form have a single sign, it does not vanish on the cell. The cell is discarded
when no set of 8 pairwise compatible candidates remains, or by the lemma of §2. On the lines, a zero at the endpoint
does not count, because the endpoint is not a palette. On the flats of dimension 0 the palette is an integer one and the search is exact.

**Result** (`rust/src/bin/central_symmetry.rs`, 15 s): **0 undecided cells**; of 127 004 explicit palettes only
one admits 9 pairs, $\{1,3,4,7,9,12,13,16\}$, and in only one way: $H$. $\square$

## 2. Two-cluster lemma

Near degenerate palettes $(0,\dots,0,1,\dots,1)$ the subdivision does not terminate. That case is excluded by hand.

> **Lemma.** Let $P$ be as in §1. It cannot happen that, choosing in each pair the representative closest to $z$, all of them
> satisfy $|w-z|^2\le\sigma$ with $36\sigma<d_8$.

*Proof.* Let $A$ be the set of the 9 representatives, $P=A\cup-A$. Since $2|z|>6\sqrt\sigma$, for $w,v\in A$ we have
$|w-v|\le2\sqrt\sigma$ and $|w+v|>4\sqrt\sigma$. The palette splits into $j$ *small* values (those of $A$) and $L$ *large* ones
$L_1<\dots<L_L$, with $j+L\le8$; the sizes are large. Seen from $O$, $A$ fits in an angle $<45°$.

*Circles.* If $m$ points of $A$ are on the circle of size $L_i$, from one end of the arc we see $m-1$
distinct distances $a$, and the $b=L_i-a$ are large and smaller than $L_i$. So $m\le i$, and $9\le1+\dots+L$ gives $L\ge4$.
Since $g(3)=7<9$, $j\ge4$. So $j=L=4$ and the circles have $(m_1,\dots,m_4)$ equal to
$(0,2,3,4)$, $(1,1,3,4)$, $(1,2,2,4)$ or $(1,2,3,3)$.

*Case $m_4=4$.* From each end of the arc we see the three values $L_3,L_2,L_1$; comparing both ends, the
four points are equally spaced, with angle $2s$, $6s<90°$. With $A_i=\operatorname{sin}^2(is)$ (and $L_4=1$), the small values
include $A_1<A_2<A_3$ and $L_{4-i}=1-A_i$. Two points on the circle $L_3$ give a small value $L_3-L_2=A_2-A_1=:U$ or
$L_3-L_1=A_3-A_1=:V$, and three points give both; two points on the circle $L_2$ give $L_2-L_1=A_3-A_2=:W$. For $0<s<15°$,
$$A_1<U<A_2<W<V<A_3 .$$
($U=\operatorname{sin}3s\operatorname{sin}s$, $V=\operatorname{sin}4s\operatorname{sin}2s$, and with $x=\cos2s$,
$W-A_2=-2(x-1)(x^2-\frac34)>0$.) In all three cases two of $U,V,W$ appear: at least five small values, a contradiction.

*Case $(1,2,3,3)$.* The three points of the circle $L_3$ see only $L_2,L_1$: they are equally spaced with angle
$\beta<45°$, and $X=L_3-L_2=L_3\operatorname{sin}^2\frac\beta2$ and $Y=L_3-L_1=L_3\operatorname{sin}^2\beta$ are small. The
circle $L_2$ gives $L_2-L_1=Y-X$. Moreover $y:=Y/X=4\cos^2\frac\beta2\in(2+\sqrt2,4)$, so the four small values are
$X<Y-X<Y$ and one more, $T$. Let $U=L_4-L_3>0$.
- One end of the circle $L_4$ (3 points) sees two values of $\{U,U+X,U+Y\}$.
- A point of the circle $L_4$ sees the 3 points of the circle $L_3$, with $2a=L_3+L_4-2b$: two values of
  $\{\frac U2,\frac U2+X,\frac U2+Y\}$.

At most one of each couple is $T$, so another one is in $\{X,Y-X,Y\}$. Since $U+Y>Y$, this forces
$U/X\in E$ and $U/(2X)\in E$, with $E=\{1,\,y-2,\,y-1,\,y\}$. For $y\in(2+\sqrt2,4)$ no two elements of $E$ are in ratio
$2$. Contradiction. $\square$

---

## 3. Order 3: six concentric triangles

$P$ is a union of sets $\{w,\omega w,\omega^2w\}$, $\omega=e^{2\pi i/3}$. The size $S_w=3|w|^2$ is the side$^2$. Let $s\ge t$ be the
sizes of two triangles and $a\le b\le c$ the distances$^2$ from a vertex of one to the three of the other. Then
$$a+b+c=s+t,\qquad 3(a^2+b^2+c^2)=(s+t)^2+2st,\qquad 3a\le s,\quad b<s,\quad c>t. \tag{2}$$
If $w$ is the vertex closest to $z$, $\bar zw=\frac16\big(s+t-3a\pm(c-b)\sqrt{-3}\big)$ is **linear** in the palette. From
$\overline{\bar zw}\cdot\bar zv=|z|^2\,\bar wv$ it follows that the three distances between the triangles of $w$ and $v$ are quadratic
forms in the palette divided by $12S_z$. The whole problem reduces to integer linear and quadratic forms.

Stage 1 is as in §1 with the linear part of (2) (each triple gives at most 2 triangles, 1 if two values
coincide). A circle with $m$ triangles gives, from a vertex, $m-1$ distances smaller than the side and at least
$\frac{m-1}2$ larger; and 18 concyclic points give 9 distances. This bounds the $(m_i)$.

In stage 2 each flat (dimension $\le4$) is triangulated and subdivided. On each **open face** of each cell we decide by
signs which relations can hold, whether they reach the counts, and whether there are 5 triangles compatible with an outer
one and with each other. What remains is resolved as in §1: sections by one more relation, or the generic part. On the
lines the generic part is exact: the palette is a root of one of the binary quadratics, and each root (rational or
quadratic irrational) is tested with exact arithmetic.

## 4. Three rules

**Six points.** Let $A$ be formed by one vertex of each triangle, the one closest to $z$, and $\sigma$ the largest $|w-z|^2$. If
$4\sigma<d_3$, the 6 points of $A$ can only have the distances $d_1,d_2$, impossible because $g(2)=5$.

**Regular polygons.** Let there be $m$ triangles on one circle of size $s$, and suppose that the solutions of (2)
towards the circle itself have total weight exactly $m-1$. Then each triangle sees the other $m-1$ in all the
allowed positions, which are the same for all. If $\Theta\subset\mathbb R/120°$ is the set of angles, $\Theta-\theta$ does not
depend on $\theta\in\Theta$, so $\Theta$ is a coset of a subgroup of order $m$ and the $3m$ points form a regular
polygon. For $m=3$ (enneagon, one triple of weight 2) and $m=4$ (dodecagon, one of weight 2 and another of weight 1), the triple
of weight 2 satisfies $\{a,b,c\}/s=\{\frac23(1-\cos\theta)\}$ with $\theta=40°,80°,160°$ or $\theta=30°,90°,150°$ respectively. The program requires
those ratios with rational bounds of $10^{-7}$ on each side.

**Two enneagons.** Suppose there are two circles with 3 triangles each, with angles $\Theta$ and $\Theta'$. If the solutions
of the first towards itself have weight 2, $\Theta$ is a coset of $\langle40°\rangle$. If moreover the solutions of the first
towards the second have total weight exactly 3, $\Theta'-\theta$ does not depend on $\theta\in\Theta$ and $\Theta'$ is invariant under $40°$; the same holds if
the second also has weight 2 towards itself. In both cases $P$ is two concentric regular enneagons, and $d(P)\ge9$
(`SYMMETRY_THEOREM_1082.md`, §3; `verify_threefold.py` recomputes it: if they are not aligned, a vertex sees 9 distances to the
other enneagon; if they are, there are at least 10).

**Result** (`rust/src/bin/threefold_symmetry.rs`): the 910 possible vectors $(m_i)$ give 226 000 lines,
307 000 planes, 44 000 flats of dimension 3 and 859 of dimension 4; **0 undecided flats**. Only the palette
$\{1,3,4,7,9,12,13,16\}$ appears, with $(m_i)=(0,2,0,0,2,2,0,0)$, which is $H$, and $(1,0,1,2,0,0,2,0)$, which is $T$. About 10 minutes with
12 threads. $\square$

---

## 5. Consequences

*Proof of the corollary.* Let $r>1$ be the order of the rotation group of $P$, $n=|P|$. We have $d(P)\le8$ in both cases.
- $n=18$, centre outside $P$: $r\mid18$, there is a rotation of order $2$ or $3$, and $P$ is $H$ or $T$, with collinear triples.
- $n=18$, centre in $P$: $r=17$, and $d\ge9$ by Lemma 3 of `SYMMETRY_THEOREM_1082.md`.
- $n=19$, centre outside $P$: $r=19$ and $P$ is a regular polygon with $d=9$.
- $n=19$, centre in $P$: $r\mid18$. With order $2$, $z,O,-z$ are collinear. With order $3$, $P\setminus\{O\}$ is $H$ or $T$. $\square$

So the symmetry group of a counterexample with 18 or 19 points is trivial or is generated by one reflection.
The searches that impose concentric polygons or rotation orbits (`rings`, the multi-orbit part of `sym_hunt`,
`orbit_search`) cannot find it.

**What is missing for $n=18$.**
1. Symmetry under a **reflection**: $2q$ points in couples and at most 2 on the axis. There is no linear relation as strong as (1) or (2).
2. Sets **with no symmetry**, which is the essential case. The method uses the fact that each orbit ties many distances together; without
   orbits there are no linear relations between the values of the palette.

## 6. Controls

- The programs find what must appear. Order 2: regular hexagon, octagon, decagon and dodecagon (those with an irrational
  palette come out as “undecided”, they are never lost) and the lattice pieces. Order 3: hexagon, enneagon, dodecagon and the set
  of 12 points with 5 distances.
- They find nothing where there should be nothing: 12 points with 5 distances and order 2; 14 with 6; 16 with 7; 15 with 6 and order 3.
- `scripts/verify_central.py` and `scripts/verify_threefold.py` enumerate by direct search the symmetric sets of the lattices
  up to a diameter bound and obtain exactly the same rational palettes. The second also lists all the
  configurations of order 3 with the palette of $H$ and $T$ and counts their collinear triples.
- The $n=18$ computations were run with integer overflow detection enabled
  (`CARGO_PROFILE_RELEASE_OVERFLOW_CHECKS=true`); the one of order 2 also without it, with an identical result.
- These controls do not replace a formalisation: exhaustiveness rests on the two Rust programs.

## 7. Reproduce

```powershell
cd rust; cargo build --release --locked
.\target\release\central_symmetry.exe 8 9 8
0..39 | ForEach-Object { .\target\release\threefold_symmetry.exe 8 6 12 40 $_ }
cd ..; python scripts\verify_central.py; python scripts\verify_threefold.py
```

Arguments: `central_symmetry D PAIRS THREADS`; `threefold_symmetry D TRIANGLES THREADS BLOCKS BLOCK`.
Logs: `results/central_symmetry_log.txt`, `results/threefold_symmetry_log.txt`.
