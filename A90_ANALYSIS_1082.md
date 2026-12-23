# Analysis of Directional Asymmetry at $90^\circ$ ($A_{90}(P)$) under General Position — Erdős #1082

Date: 2026-12-21. Corrected on 2026-12-22.

**Labels.** `PROVEN` means a written proof or exact arithmetic. `VERIFIED` and
`EXACT/VERIFIED` mean a numerical check at the stated precision (up to 105 digits
at $n=8$). They are strong evidence that an exact solution exists, not a rigorous
certificate of it.

Associated tools and scripts:
- `rust/src/bin/min_a90.rs` (multi-threaded optimiser without external
  dependencies: Adam with dynamic orthogonal matching + soft barriers for
  collinearity and for the concyclicity cross-ratio + exact Levenberg–Marquardt
  polisher down to angular error $<10^{-11}$, plus a reduced `U1/U3` mode for
  `scaled 4-fold` families).
- `scripts/verify_a90.py` (independent verifier in Python with exact arithmetic
  in $\mathbb{Q}(\sqrt{5})$, `Decimal` refinement to 105+ digits with symbolic
  certification of syzygies, infinite families and a strict audit of all the JSON
  candidates).

---

## 0. Executive summary and honest verdict

Let $P \subset \mathbb{R}^2$ be a set of $n$ points **with no 3 collinear and no 4
concyclic**, and let
\[
A_{90}(P) := \sum_{\theta \in [0,\pi)} \bigl|n_\theta - n_{\theta+\pi/2}\bigr|
= 2\bigl(\tbinom{n}{2} - 2 \cdot \mathrm{matched}(P)\bigr).
\]
In `LDC_ATTACK_1082.md` §4.2 and §10 it was proved that under this hypothesis
$A_{90}(P) \le 2 B_{\mathrm{bad}} \le 2 D_T \le 12\varepsilon n^2 + O(n)$ when
$d = (\tfrac13+\varepsilon)n$, and the exploratory tests had suggested the
empirical ceiling/floor $A_{90}(P)/n^2 \ge 1/4 = 0.25$ for $n \ge 5$ (`ortho4` gave
$A_{90}=0$ only at $n=4$).

**Main results of this mission (separated by level of rigour):**

1. **$A_{90}(P) \ge \tfrac14 n^2$ was BROKEN both for every finite $n$ tested
   and ASYMPTOTICALLY ($n \to \infty$):**
   - **`A_90 = 0` exists for $n = 5$ (`PROVEN` / `EXACT ALGEBRAIC` in
     $\mathbb{Z}[\sqrt{5}]^2$) and also for $n = 8$ (`EXACT/VERIFIED` to 105+
     digits with 2 exact universal syzygies `PROVEN`).** Therefore `ortho4`
     ($n=4$) is **not** the only exception with $A_{90}=0$.
   - For $n=6$ and $n=7$ (where $\binom{n}{2} \in \{15,21\}$ is odd, so
     $A_{90} \ge 2$ by parity), the **exact global minimum
     $A_{90} = 2$** is attained (`EXACT/VERIFIED` at tolerance $<10^{-10}$).
   - For **every $n \in \{5,6,7,8,9,10,12,16,20,24\}$** valid sets
     (`col=0, conc=0`) were found with $A_{90}/n^2$ strictly less than $0.25$:
     in particular $n=12$ reaches **$A_{90}=12$ ($A_{90}/n^2 = 1/12 \approx 0.0833$)**
     and $n=16$ reaches **$A_{90}=32$ ($A_{90}/n^2 = 1/8 = 0.1250$)**.
   - **Asymptotic break (`PROVEN`):** by mixing in proportion $3:1$ two types
     of orbital windows ($\{0,1,2,3\}$ and $\{0,1,4,5\}$) of a spiral
     similarity $z \mapsto \lambda i z$, one constructs an **infinite valid family
     (`col=0, conc=0`) for every $n = 16k$** with
     \[
     A_{90}(P) = \frac{7}{32}\,n^2 = 0.21875\,n^2 < \frac{1}{4}\,n^2
     \quad\text{exact for all } k \ge 1.
     \]
2. **Exact floor $\tfrac{7}{32}n^2$ over coupled spiral families (`PROVEN`),
   but no counterexample with $A_{90}=o(n^2)$ and no unconditional proof of
   $A_{90} \ge c n^2 - O(n)$ (`FAILED / OPEN`):**
   - By means of an exact sum-of-squares (SOS) identity on the infinite quadratic
     form of window differences, we prove that **no**
     distribution of coupled spiral windows $E_a \cup (E_a+1)$ (of arbitrary
     range $L \to \infty$) can go below **$\tfrac{7}{32}n^2$**.
   - **None** of the constructions with small $A_{90}$ threatens the LDC: in
     all of them **$D_T = n(n-1)$ ($T=0$, or $T=1$ at $n=5$), that is
     $D_T/n^2 = 1 - 1/n \to 1$ and $d/n \approx (n-1)/2$** (`PROVEN` for every
     generic spiral family with transcendental $\lambda>1$). The mechanism that
     reduces $A_{90}$ (spiral similarity with $\lambda \ne 1$ to avoid concyclic
     squares) simultaneously destroys all the isosceles triangles.
   - **Exact wall (`FAILED`):** no unconditional proof was obtained of
     $A_{90}(P) \ge c n^2 - O(n)$ (nor of $D_T(P) \ge c n^2 - O(n)$ via
     real perpendicular bisectors) for general sets outside the spiral ansatz.

---

## 1. Consolidated table of the best verified configurations (`col=0, conc=0`)

All the following candidates were audited independently by
`scripts/verify_a90.py` with `col=0` (threshold $10^{-5}$), `conc=0` (threshold
$10^{-5}$), circular matching modulo $\pi$ free of edge effects and
exact agreement with `dir_asym_test.direction_asym` at angular tolerance
$\le 10^{-8}$ (and in fact angular error $<10^{-10}$ except the numerical $n=5$, where
there is also an exact algebraic witness with error $0$).

| $n$ | $\binom{n}{2}$ | Best $A_{90}$ | $\perp$ pairs (`matched`) | $A_{90}/n^2$ | $D_T$ | $D_T/n^2$ | $d$ | $d/n$ | Max. ang. error | Type / Status |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 4 | 6 | **0** | 3 / 6 | **0.000000** | 12 | 0.7500 | 6 | 1.5000 | `0` (exact) | `ortho4` (`PROVEN`, global min.) |
| 5 | 10 | **0** | 5 / 10 | **0.000000** | 19 | 0.7600 | 9 | 1.8000 | `0` (exact) | $\mathbb{Z}[\sqrt{5}]^2$ (`PROVEN`, global min.) |
| 6 | 15 | **2** | 7 / 15 | **0.055556** | 30 | 0.8333 | 15 | 2.5000 | `9.47e-11` | `EXACT/VERIFIED` (global min. by parity) |
| 7 | 21 | **2** | 10 / 21 | **0.040816** | 42 | 0.8571 | 21 | 3.0000 | `4.44e-16` | `EXACT/VERIFIED` (global min. by parity) |
| 8 | 28 | **0** | 14 / 28 | **0.000000** | 56 | 0.8750 | 28 | 3.5000 | `< 1e-105` | 2 syzygies (`EXACT/VERIFIED` 105 dig., global min.) |
| 9 | 36 | **8** | 16 / 36 | **0.098765** | 72 | 0.8889 | 36 | 4.0000 | `8.88e-16` | `base8` + Thales (`EXACT/VERIFIED` 100 dig.) |
| 10 | 45 | **18** *(22 Rust)* | 18 / 45 | **0.180000** | 90 | 0.9000 | 45 | 4.5000 | `< 1e-14` | `base8` + 2 Thales inters. (`VERIFIED` in `verify_a90.py`) |
| 12 | 66 | **12** | 30 / 66 | **0.083333** | 132 | 0.9167 | 66 | 5.5000 | `9.55e-15` | `scaled4_u13` with syzygy (`VERIFIED` 100 dig.) |
| 16 | 120 | **32** | 52 / 120 | **0.125000** | 240 | 0.9375 | 116 | 7.2500 | `5.98e-12` | antisymmetric `scaled4_u13` (`VERIFIED` 100 dig.) |
| 20 | 190 | **64** | 79 / 190 | **0.160000** | 380 | 0.9500 | 190 | 9.5000 | `2.24e-14` | `scaled4_u13` $4(m-1)^2$ (`VERIFIED`) |
| 24 | 276 | **100** | 113 / 276 | **0.173611** | 552 | 0.9583 | 276 | 11.5000 | `7.26e-14` | `scaled4_u13` $4(m-1)^2$ (`VERIFIED`) |
| $16k$ ($\to\infty$) | $\binom{16k}{2}$ | **$56k^2$** | $\binom{16k}{2}/2 - 14k^2$ | **0.218750** ($=7/32$) | $n(n-1)$ | $1 - 1/n$ | $\binom{n}{2}$ | $\frac{n-1}{2}$ | `0` (exact) | $3:1$ mixture of windows (`PROVEN` $\forall k\ge1$) |

*(Note on $n=10$: the free run of `min_a90.rs` saved $A_{90}=22$
($A_{90}/n^2=0.2200$) in `min_a90_candidates.json`; the analytic extension of
`base8` by two intersections of Thales circles verified in
`scripts/verify_a90.py` gives $A_{90}=18$, $A_{90}/n^2=0.1800$.)*

---

## 2. Exact classification for $n = 5$ and existence of $A_{90} = 0$ at $n = 8$

### 2.1 Elementary parity bound (`PROVEN`)

Since each matched pair uses up 2 edges of $K_n$,
\[
A_{90}(P) = 2\bigl(\tbinom{n}{2} - 2M\bigr) \equiv 2\tbinom{n}{2} \pmod{4}.
\]
If $n \equiv 2, 3 \pmod 4$, $\binom{n}{2}$ is odd and therefore **$A_{90}(P) \ge 2$**
for every set with no 3 collinear. This certifies that $A_{90}=2$ is the
**exact global minimum** at $n=6$ and $n=7$.

### 2.2 Exact algebraic theorem for $n = 5$: $A_{90}(P) = 0$ in $\mathbb{Z}[\sqrt{5}]^2$ (`PROVEN`)

The $9!! = 945$ perfect matchings of the $10$ edges of $K_5$ split
under the action of $S_5$ into **exactly 15 isomorphism classes**:
- 12 orbits have no valid real solutions (they are algebraically
  inconsistent or force degeneration `col > 0` or `conc > 0`, such as the
  extension of `ortho4` by two Thales circles $C_{12} \cap C_{34}$, whose
  only two intersection points are $p_1p_3 \cap p_2p_4$ and $p_1p_4 \cap p_2p_3$,
  both collinear with existing pairs).
- **Exactly 3 orbits** (Orbits 4, 6 and 7 in canonical lexicographic order)
  have 1-dimensional curves of solutions with `col = 0` and `conc = 0`.

**Complete parametrisation of Orbit 4:**
\[
\mathcal{M}_4 = \bigl\{\,\{01, 02\},\ \{03, 12\},\ \{04, 13\},\ \{14, 23\},\ \{24, 34\}\,\bigr\}.
\]
Fixing by Euclidean similarity $p_0=(0,0)$, $p_1=(1,0)$ and $p_2=(0,b)$ ($b \ne 0$):
1. $p_0p_3 \perp p_1p_2 \iff p_3 = (tb,\, t)$ ($t \ne 0$).
2. $p_0p_4 \perp p_1p_3 \iff p_4 = \bigl(-st,\, s(tb-1)\bigr)$ ($s \ne 0$).
3. $p_1p_4 \perp p_2p_3$ is linear in $s$ and determines rationally
   \[
   s = \frac{tb}{b - t(1+b^2)}.
   \]
4. The fifth condition $p_2p_4 \perp p_3p_4$, after cancelling nonzero factors
   $b^2 t / (b - t(1+b^2))^2$, is exactly equivalent to the plane curve
   \[
   Q(b,t) = (b^2+1)t^3 + 2b^3 t^2 - (4b^2+1)t + 2b = 0.
   \]
Substituting $b = u t$ gives a quadratic in $t^2$ with a remarkably simple
discriminant:
\[
(2u^3+u^2)t^4 + (1-4u^2)t^2 + (2u-1) = 0, \qquad
\Delta(u) = (1-4u^2)^2 - 4u^2(4u^2-1) = 1 - 4u^2.
\]
Setting $2u = \frac{1-k^2}{1+k^2}$ and $\sqrt{\Delta} = \frac{2k}{1+k^2}$ ($k>0$),
the positive branch gives
\[
t^2 = \frac{2k(1+k^2)}{(k+1)^2}.
\]
- **There are no solutions in $\mathbb{Q}^2$ on Orbit 4:** $t \in \mathbb{Q}$
  is equivalent to $Y^2 = 2k(1+k^2)$, isomorphic to the congruent number elliptic curve
  $v^2 = x^3 + 4x$ of rank $0$ over $\mathbb{Q}$ (whose only rational points
  give $k \in \{0,1\}$, geometrically degenerate).
- **Explicit witness in $\mathbb{Z}[\sqrt{5}]^2$ ($k = 2$):** taking $k = 2$ one
  obtains $u = -3/10$, $t = \frac{2\sqrt{5}}{3}$, $b = -\frac{\sqrt{5}}{5}$,
  $s = \frac{2}{3\sqrt{5}}$; rescaling by $45$:
  \[
  P_5 = \bigl\{\, (0,0),\ (45,0),\ (0,-9\sqrt{5}),\ (-30,30\sqrt{5}),\ (-20,-10\sqrt{5}) \,\bigr\}.
  \]
  `scripts/verify_a90.py` verifies in exact arithmetic over $\mathbb{Q}(\sqrt{5})$
  that the 10 areas of triples are $\ne 0$ (`col=0`), the 5 concyclicity
  determinants are $\ne 0$ (`conc=0`), and the 5 dot products of
  $\mathcal{M}_4$ are **identically $0$**, hence **$A_{90}(P_5) = 0$** (with
  $D_T = 19$, $T = 1$, $d = 9$).

### 2.3 Isolated algebraic solution with $A_{90}(P) = 0$ for $n = 8$ (`EXACT/VERIFIED` + syzygies `PROVEN`)

For $n = 8$, the space of configurations modulo similarity has dimension
$2n - 4 = 12$, while $A_{90} = 0$ requires $\binom{8}{2}/2 = 14$ disjoint
perpendicularity equations (overdetermined by $2$ in a generic count). However,
`min_a90.rs` discovered the perfect matching of the 28 edges of
$K_8$:
\[
\begin{aligned}
\mathcal{M}_{14} = \bigl\{
&(01,67),\ (02,36),\ (03,07),\ (16,25),\ (04,37),\ (05,35),\ (06,17),\\
&(12,56),\ (13,57),\ (14,24),\ (15,26),\ (23,45),\ (27,34),\ (46,47)
\bigr\}.
\end{aligned}
\]
Writing $f_r(P) := (p_{b_r}-p_{a_r})\cdot(p_{d_r}-p_{c_r})$ ($r=0,\dots,13$),
the 14 quadratic forms satisfy **two universal linear syzygies that hold
identically** in $\mathrm{Sym}^2(\mathbb{R}^8)$ (valid for **any**
$p_0,\dots,p_7 \in \mathbb{R}^2$, verified symbolically in `verify_a90.py`):
1. **Orthocentric syzygy of length 3 on $\{1,2,5,6\}$:**
   \[
   -f_3 - f_7 + f_{10} = -(p_6-p_1)\cdot(p_5-p_2) - (p_2-p_1)\cdot(p_6-p_5) + (p_5-p_1)\cdot(p_6-p_2) \equiv 0.
   \]
2. **Alternating cyclic syzygy of length 7:**
   \[
   f_0 + f_1 - f_4 - f_7 + f_8 + f_{11} + f_{12} \equiv 0.
   \]
Thanks to these two identities, the 14 equations impose only **12**
independent constraints on the 12 free coordinates (fixing $p_0=(0,0)$,
$p_1=(1,0)$). The $14 \times 12$ Jacobian has **exact maximal rank $12$** and the
Gauss–Newton method in arbitrary precision (`Decimal` with 110 digits) converges
quadratically to machine zero at 105+ digits
($10^{-14} \to 10^{-26} \to 10^{-53} \to 10^{-105} \to 10^{-109}$):
```
p0 = ( 0,                                    0                                   )
p1 = ( 1,                                    0                                   )
p2 = ( 1.21359704043972918281662375644540,   2.97054170712119297201666924785179  )
p3 = (-5.97085479208418268588267612568315,   3.29361662663343174215469511297885  )
p4 = ( 0.36201403128098073133513313752683,   0.19580139002382034173632657187007  )
p5 = ( 0.42228087180282095105024731126583,   1.53599893145247013184435103924577  )
p6 = (-2.11533298031085959037680149646462,   1.71846625964751203867343780406158  )
p7 = (-2.11533298031085959037680149646462,  -3.83479545257606763196096869956568  )
```
with comfortable margins (`min_h = 0.0118`, `min_c = 0.0467`), **`A_90 = 0`**,
**`D_T = 56 = n(n-1)` ($T = 0$)** and **`d = 28 = C(8,2)`**.

---

## 3. Infinite families that break $A_{90}(P) \ge \tfrac14 n^2$ (finitely and asymptotically)

### 3.1 Exact reduction of `scaled 4-fold` and adjustment of phase/radii (`PROVEN` + `VERIFIED`)

Let $\Phi_\lambda(S) := S \cup (\lambda i S) \cup (-\lambda^2 S) \cup (-\lambda^3 i S)$
with $|S|=m$, $n=4m$ and $\lambda > 1$. Of the $\binom{4m}{2} = 8m^2 - 2m$ edges:
- The $2m^2 - 2m$ intra-copy edges ($d=0$) and the $2m^2$ edges between opposite
  copies ($|d|=2$) are matched $1$-to-$1$ at $90^\circ$ identically.
- Of the $3m^2$ edges between adjacent copies ($|d|=1$), $2m^2$ are matched
  against the intermediate copy $(1,2)$, leaving exactly $m^2$ excess
  vectors $U_1(a,b) = \lambda i s_b - s_a$ ($0 \le a,b < m$).
- The $m^2$ edges between the extreme copies ($|d|=3$) contribute $m^2$ excess
  vectors $U_3(a,b) = -\lambda^3 i s_b - s_a$ ($0 \le a,b < m$).

Therefore, if $\Phi_\lambda(S)$ has no 3 collinear,
\[
A_{90}\bigl(\Phi_\lambda(S)\bigr) = 4m^2 - 4 M_{\mathrm{red}}(S,\lambda),
\]
where $M_{\mathrm{red}}(S,\lambda)$ is the maximum orthogonal matching among the
$2m^2$ vectors $\{U_1(a,b), U_3(a,b)\}$ (a collision of an excess vector with
an already balanced class changes $|k-k|=0$ to $|(k+1)-k|=1$, without reducing $A_{90}$).

- **Analytic family with phase adjustment (`PROVEN` for every $n = 4m \ge 8$):**
  choosing $\arg(s_{k+1}) - \arg(s_k) = \Delta\phi(\lambda) := \arg(-\lambda^3 i - 1) - \arg(\lambda i - 1) + \pi/2 \pmod\pi$
  (with $\lambda > 1$ such that $\Delta\phi(\lambda)/\pi \notin \mathbb{Q}$) and radii
  $|s_0|,\dots,|s_{m-1}| > 0$ in inductive general position, one guarantees
  `col = 0`, `conc = 0` and $U_1(k+1,k+1) \perp U_3(k,k)$ for $k=0,\dots,m-2$,
  proving for **every $n = 4m \ge 8$**:
  \[
  A_{90}(P) \le 4m^2 - 4(m-1) = \frac{1}{4}n^2 - n + 4 < \frac{1}{4}n^2.
  \]
- **Complete adjustment of the $2m-1$ degrees of freedom of $(S,\lambda)$ (`VERIFIED`):**
  by also optimising the $m-1$ ratios of radii and $\lambda$, one cancels
  $2m-1$ pairs (and $2m$ pairs at $m=3,4$ via an antisymmetric syzygy
  $\mathrm{Re}(s_c/s_0) = -\mathrm{Re}(s_a/s_0)$), obtaining
  $A_{90} = 4(m-1)^2 = \tfrac14 n^2 - 2n + 4$ for $n=20,24$ ($64$ and $100$) and
  $4(m-1)^2 - 4$ for $n=12,16$ ($12$ and $32$). These reductions from free
  parameters are $O(n)$, so $\tfrac{(n-4)^2}{4n^2} \to \tfrac14$.

### 3.2 Multi-window mixture theorem: $A_{90}(P) = \tfrac{7}{32} n^2$ exact for every $n = 16k$ (`PROVEN`)

**Theorem (`PROVEN`).** *For every integer $k \ge 1$ there exists a set $P$ of
$n = 16k$ points in $\mathbb{R}^2$ with no 3 collinear and no 4 concyclic such that*
\[
A_{90}(P) = 56 k^2 = \frac{7}{32}\,n^2 = 0.21875\,n^2,
\qquad D_T(P) = n(n-1), \qquad d(P) = \binom{n}{2}.
\]

*Proof.* Let $T(z) = \lambda i z$. We define two types of windows of
size $4$:
\[
I^{(1)} = \{0,1,2,3\} = E_1 \cup O_1, \qquad
I^{(2)} = \{0,1,4,5\} = E_2 \cup O_2,
\]
with $E_1=\{0,2\}$, $O_1=\{1,3\}$, $E_2=\{0,4\}$, $O_2=\{1,5\}$. We choose
$3k$ seeds $s_1,\dots,s_{3k} \in \mathbb{C}^\times$ with window $I^{(1)}$,
$k$ seeds $t_1,\dots,t_k \in \mathbb{C}^\times$ with window $I^{(2)}$, and
$\lambda > 1$ algebraically independent over the real coordinates of the
$4k$ seeds (with the $8k$ lines through $0$ of directions $\arg(s_a), \arg(is_a), \arg(t_b), \arg(it_b)$ distinct).

1. **No 3 collinear and no 4 concyclic:** each line through $0$ contains at most
   $2$ points of $P$ ($|E_u|=|O_u|=2$). Within each orbit $u \in \{1,2\}$,
   the two points on $L_z$ have signed product $-\lambda^2|z|^2$ (type 1)
   or $+\lambda^4|z|^2$ (type 2), while on $L_{iz} \perp L_z$ they have
   product $-\lambda^4|z|^2$ (type 1) or $+\lambda^6|z|^2$ (type 2); since
   $\lambda > 1$, by the power of the point $0$ no orbit is concyclic. For
   generic seeds and $\lambda$ (outside a finite union of proper algebraic
   hypersurfaces), there are no 3 collinear and no 4 concyclic among distinct
   orbits, and moreover all the distances $|p-q|^2$ are pairwise distinct
   (comparing the maximum degree in $\lambda$ of $|(\lambda i)^{r_1}z_a - (\lambda i)^{r_2}z_b|^2$ with distinct moduli $|z_a|$), hence $d(P)=\binom{n}{2}$ and $T(P)=0$,
   $D_T(P)=n(n-1)$.
2. **Exact count of $A_{90}(P)$:** by genericity of the seeds, the
   directions between unordered pairs of distinct orbits do not collide with each
   other. For a pair of orbits with windows $I_a = E_a \cup O_a$ and
   $I_b = E_b \cup O_b$ ($O_u = E_u + 1$), the even differences satisfy
   $E_b - E_a = O_b - O_a$ (imbalance $0$), while the odd
   differences give $O_b - E_a$ against $E_b - O_a$:
   - **Type 1 $\times$ Type 1:** $O_1 - E_1 = \{-1,1,1,3\}$ against
     $E_1 - O_1 = \{-3,-1,-1,1\}$: $2$ of $4$ coincide ($6/8$ total pairs),
     contributing $2(16 - 12) = 8$ to $A_{90}$ for each of the $\binom{3k}{2}$
     pairs, plus $4$ for each of the $3k$ individual orbits:
     $8\binom{3k}{2} + 12k = 36k^2$.
   - **Type 2 $\times$ Type 2:** $O_2 - E_2 = \{-3,1,1,5\}$ against
     $E_2 - O_2 = \{-5,-1,-1,3\}$: $0$ of $4$ coincide ($4/8$ total pairs),
     contributing $2(16 - 8) = 16$ for each of the $\binom{k}{2}$ pairs, plus
     $8$ for each of the $k$ individual orbits:
     $16\binom{k}{2} + 8k = 8k^2$.
   - **Type 1 $\times$ Type 2:** $O_2 - E_1 = \{-1,1,3,5\}$ against
     $E_2 - O_1 = \{-3,-1,1,3\}$: **$3$ of $4$ coincide** ($\{-1,1,3\}$, that is
     **$7$ of $8$ total pairs among the 16 cross edges**), contributing only
     $2(16 - 14) = 4$ for each of the $(3k)(k) = 3k^2$ cross pairs:
     $4 \cdot 3k^2 = 12k^2$.

Adding the three contributions (the terms linear in $k$ cancel
identically):
\[
A_{90}(P) = (36 + 8 + 12)k^2 = 56k^2 = \frac{56}{256}(16k)^2 = \frac{7}{32}\,n^2. \qquad \square
\]
Verified numerically in `scripts/verify_a90.py` for $k=1,2,3,4$ ($n=16,32,48,64$),
giving exactly $A_{90} = 56, 224, 504, 896$.

---

## 4. Obstruction theorems and the exact wall in Objective 2

### 4.1 Orbit bound by rays and universal SOS optimality of $\tfrac{7}{32}$ (`PROVEN`)

1. **Orbit lemma for similarities at $90^\circ$ (`PROVEN`).** Let $T(z) = \pm \lambda i z + c$
   ($\lambda > 0$) be any direct similarity with rotation by $\pm 90^\circ$, and let
   $z_*$ be its unique fixed point. If $P$ has no 3 collinear and no 4 concyclic:
   - If $\lambda = 1$, every $T$-orbit of $z \ne z_*$ is a square (4 concyclic
     points), hence $|P \cap \{T^r(z)\}| \le 3$.
   - If $\lambda \ne 1$, then $T^2(z) - z_* = -\lambda^2(z - z_*)$, so
     the whole infinite orbit $\{T^r(z) : r \in \mathbb{Z}\}$ lies in the union of
     **two** perpendicular lines $L_1 \cup L_2$ through $z_*$. Since there are no 3
     collinear, $|P \cap L_1| \le 2$ (even indices) and $|P \cap L_2| \le 2$
     (odd indices), hence **every $T$-orbit meets $P$ in at most $4$
     points**.

2. **Universal floor theorem $\tfrac{7}{32}$ for mixtures of coupled windows (`PROVEN`).**
   Consider any generic family $P = \bigsqcup_{a=1}^m \{T^r(s_a) : r \in E_a \cup (E_a+1)\}$
   with $E_a = \{2i_a, 2i_a + 2\Delta_a\}$ ($\Delta_a \in \mathbb{Z}_{\ge 1}$ of
   **arbitrarily large range**, $n = 4m$). For any pair of gaps
   $1 \le x \le y$, the normalised multiset of differences is
   $S(x,y) = \{-x, 0, y-x, y\}$, and its imbalance
   $\mathrm{imb}(x,y) = \sum_{k\in\mathbb{Z}} |S(k)-S(k+1)|$ is exactly:
   - $\mathrm{imb}(1,1) = 4$; $\mathrm{imb}(1,2) = 2$; $\mathrm{imb}(1,y) = 4$ ($y \ge 3$);
   - $\mathrm{imb}(x,x) = 8$ ($x \ge 2$); $\mathrm{imb}(x,x+1) = 6$ ($x \ge 2$);
     $\mathrm{imb}(x,y) = 8$ ($2 \le x, y,\ |x-y| \ge 2$).

   Let $p = (p_1, p_2, p_3, \dots)$ be the frequency distribution of the gaps
   $\Delta_a \ge 1$ ($\sum_{x\ge 1} p_x = 1$), and put $r := \sum_{x \ge 3} p_x = 1 - p_1 - p_2 \ge 0$.
   Using $\sum_{x \ge 2} p_x p_{x+1} \le p_2 r + \tfrac14 r^2$, one obtains for
   every distribution $p$:
   \[
   \begin{aligned}
   \frac{A_{90}(P)}{n^2}
   &= \frac{1}{16} \sum_{x,y \ge 1} \mathrm{imb}(x,y)\,p_x p_y \\
   &\ge \frac14 p_1^2 + \frac14 p_1 p_2 + \frac12 p_1 r + \frac12(p_2+r)^2 - \frac14 p_2 r - \frac{1}{16}r^2 \\
   &= \frac{7}{32} + \frac{1}{2}\Bigl(p_2 - \frac{1}{4}\Bigr)^2 + \frac{1}{2}\,p_2 r + \frac{3}{16}\,r^2
   \ \ge\ \frac{7}{32},
   \end{aligned}
   \]
   with **unique** equality at $p_1 = 3/4,\ p_2 = 1/4,\ r = 0$ (precisely the
   family of §3.2). *(The multi-start numerical search over decoupled
   windows $(E_a, O_a)$ with $O_a \ne E_a + 1$ does not go below $7/32$ either.)*

### 4.2 Real perpendicular bisectors under “no 4 concyclic” and why the wall persists (partial `PROVEN` + `FAILED`)

1. **Exact isosceles defect identity under $r_{p,j} \le 3$ (`PROVEN`).**
   For every integer $r \in \{0,1,2,3\}$ we have $\binom{r}{2} = r - \mathbf{1}_{r \in \{1,2\}}$.
   Since “no 4 concyclic” forces $r_{p,j} \le 3$ for every $p \in P$ and every
   distance $j \le d$, summing over $(p,j)$ gives the exact identity:
   \[
   D_T(P) = n(n-1) - T(P) = \#\bigl\{(p,j) : r_{p,j} \in \{1,2\}\bigr\}.
   \]
   In particular, $D_T(P) = 0$ would force $r_{p,j} \in \{0,3\}$ for every $(p,j)$,
   including the diameter column $a_p = r_{p,d} \in \{0,3\}$, which is impossible because
   in the planar diameter graph $\sum_{a_p>0} a_p = 2m_\Delta \le 2\#\{p:a_p>0\}$
   (moreover $D_T \ge B_{\mathrm{bad}} = N_0 \ge h \ge 3$ because none of the $h$
   edges of the convex hull can bisect a pair of $P$). This **rigorously
   rules out $D_T = 0$** for every $n \ge 3$ under `no 3 col, no 4 conc`, but
   it only gives $D_T \ge \Omega(h)$ (linear in the worst case), not $\Omega(n^2)$.

2. **Where exactly the wall stands (`FAILED`):**
   - **There is still no counterexample with $A_{90}(P) = o(n^2)$:** all the infinite
     families constructed (spirals, `scaled 4-fold`, multi-window mixtures,
     multiscale products `ortho4 + ε·ortho4`) hit a positive quadratic
     floor ($\ge \tfrac{7}{32}n^2 - O(n)$), and the tensor syzygies in
     $\mathrm{Sym}^2(\mathbb{R}^n)$ only save $O(n)$ degrees of freedom against
     $\binom{n}{2} = \Theta(n^2)$ pairs.
   - **Nor was an unconditional proof obtained of $A_{90}(P) \ge c n^2 - O(n)$ or of
     $D_T(P) \ge c n^2 - O(n)$:** passing from the floor $\tfrac{7}{32}$ within the ansatz
     of spiral similarities to an arbitrary set $P$ requires an inverse structure
     theorem (“if $A_{90}(P) = o(n^2)$, then a positive fraction
     of $P$ comes approximately from a conformal/spiral transformation or from
     a lattice invariant under rotation by $90^\circ$, forcing $\Omega(n^2)$ collinear
     triples or concyclic quadruples”). Moreover, to attack the LDC without “no 4
     concyclic” it is still indispensable to control simultaneously $S_r$ and the
     collisions $k_L \ge 2$ (`H8` has $A_{90}=0$ and $D_T=0$, paying its defect in
     $S_r = 88$ and concyclic squares).

---

## 5. Weak points to audit first

1. **Separation between $A_{90}=0$ at $n \in \{4,5,8\}$ and asymptotic behaviour:**
   at $n=8$ and $n=12,16$ the polynomial syzygies drastically reduce $A_{90}/n^2$
   ($0$, $1/12$, $1/8$), and then at $n=20,24$ the search program goes up to $0.1600, 0.1736$.
   It is worth auditing whether for $n=12$ or $n=16$ there are additional free syzygies
   outside the basin of `scaled 4-fold` that allow $A_{90}=0$ at $n=12$, or whether
   it can be proved by the dimension of the variety of rank $2$ in
   $\mathrm{Sym}^2(\mathbb{R}^n)$ that $A_{90}=0$ is impossible for $n \ge n_0$.
2. **General position margins at $n=12,16,20,24$:** although `verify_a90.py`
   certifies all the candidates with `min_h` and `min_c` between $300\times$ and
   $10^5\times$ above the thresholds $10^{-6}$/$10^{-7}$ (and the `Decimal`
   polishing with 100 digits strongly indicates that the perpendicularities are exact
   zeros, not floating-point artefacts), for $n=8$ the solution is given with
   105 decimal digits + symbolic verification of the 2 syzygies, not by an interval
   certificate or a closed minimal polynomial in $\mathbb{Q}[x]$ (unlike $n=5$, which is indeed
   closed exactly in $\mathbb{Z}[\sqrt{5}]^2$).
3. **Scope of the floor $\tfrac{7}{32}$:** the SOS proof of $\tfrac{7}{32}n^2$ covers
   exactly generic mixtures of coupled windows $E_a \cup (E_a+1)$ of a
   single spiral similarity $T(z)=\lambda i z$. The decoupled windows were
   verified numerically up to range $8$ (same minimum $7/32$), but this does **not**
   constitute a lower bound for arbitrary planar configurations outside
   orbits of $T$.
4. **Reproducibility:**
   ```powershell
   cd rust
   cargo build --release --bin min_a90
   .\target\release\min_a90.exe 5 ..\results\min_a90_candidates.json
   cd ..
   python scripts\verify_a90.py
   ```
