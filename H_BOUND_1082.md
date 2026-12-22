# Convex-Hull Upper Bounds for Erdős Problem #1082

**Date:** 2026-12-21  
**Status:** Proven modulo classical theorems of Altman (1963) and Fishburn (1995).  
**Verifier:** [`scripts/verify_h_bound.py`](scripts/verify_h_bound.py) (`ALL H_BOUND_1082 VERIFICATION CHECKS PASSED.`).

## Setup & Notation

Let $P \subset \mathbb{R}^2$ be a set of $n$ points with no three collinear, and let
$$\mathcal{D}(P) = \{|p - q| : p, q \in P,\ p \neq q\}, \qquad d = |\mathcal{D}(P)|.$$
Let $H \subseteq P$ be the set of vertices of the convex hull $\operatorname{conv}(P)$, and write $h = |H|$ and $d(H) = |\mathcal{D}(H)|$.
Since no three points of $P$ are collinear:
- $H$ is the vertex set of a strictly convex $h$-gon,
- every point $c \in P \setminus H$ lies strictly in the **interior** of $\operatorname{conv}(H)$, and
- $\mathcal{D}(H) \subseteq \mathcal{D}(P)$, so $d(H) \le d$.

For any integer $N \ge 3$, let $V_N = \{e^{2\pi i m/N} : 0 \le m < N\} \subset S^1$ be the unit regular $N$-gon, whose distance set is
$$\mathcal{D}(V_N) = \{\ell_1 < \ell_2 < \cdots < \ell_{\lfloor N/2 \rfloor}\}, \qquad \ell_j = 2\sin\!\left(\frac{j\pi}{N}\right).$$

### Classical External Inputs

1. **Altman (1963)** (*On a problem of P. Erdős*, Amer. Math. Monthly 70(2), 148–157; also *Canad. Math. Bull.* 15(3), 1972):  
   Every convex $h$-gon satisfies $d(H) \ge \lfloor h/2 \rfloor$. Moreover, for **odd** $h = 2k + 1$, equality $d(H) = k$ holds **if and only if** $H$ is similar to $V_{2k+1}$.
2. **Fishburn (1995)** (*Convex polygons with few intervertex distances*, Comput. Geom. 5(2), 65–93):  
   For **even** $h = 2k \ge 8$, a convex $h$-gon satisfies $d(H) = k$ **if and only if** $H$ is similar to either $V_{2k}$ or $V_{2k+1} \setminus \{v_0\}$.  
   *(Honesty note: cited from the standard discrete-geometry literature statement — we did not inspect the paywalled Elsevier PDF directly. Verify the exact theorem number/wording before any formal submission.)*

---

## Main Theorem

Let $P \subset \mathbb{R}^2$ have $n$ points with no three collinear, $d = |\mathcal{D}(P)|$, and hull size $h = |H|$.

1. **($h = 2d + 1$ excluded, modulo Altman 1963):** For all $d \ge 1$ and $n \ge 2d + 2$, $h \neq 2d + 1$.
2. **($h = 2d$ excluded, modulo Fishburn 1995):** For all $d \ge 4$ and $n \ge 2d + 1$, $h \neq 2d$.  
   In particular, **for all $d \ge 4$ and $n \ge 2d + 1$, we have $h \le 2d - 1$.**
3. **($h = 2d - 1$ with $d(H) = d - 1$ excluded, modulo Altman 1963):** For all $d \ge 3$ and $n \ge 2d + 1$, we cannot have $(h, d(H)) = (2d - 1, d - 1)$.  
   *(For $n = 2d$, the only such configuration is $P \sim V_{2d-1} \cup \{0\}$, which has $d(P) = d = \lfloor n/2 \rfloor$.)*
4. **($h = 2d - 2$ with $d(H) = d - 1$ excluded, modulo Fishburn 1995):** For all $d \ge 5$ and $n \ge 2d$, we cannot have $(h, d(H)) = (2d - 2, d - 1)$.  
   *(For $n = 2d - 1$, the only such configuration is $P \sim (V_{2d-1} \setminus \{v_0\}) \cup \{0\}$, which has $d(P) = d > \lfloor n/2 \rfloor$.)*

### Corollary for $n = 18$

By Ágoston–Bhowmick (`arXiv:2611.25148v1`), any $18$-point no-3-collinear set satisfies $d \ge \lfloor 18/3 \rfloor + 1 = 7$. (Modulo the non-peer-reviewed preprint `hexagon:2610.00534v3`, $g_{\mathrm{no3}}(7) = 15$ already rules out $d = 7$.)
- If $d = 8$: **$h \le 15$**; if $h = 15$ then **$d(H) = 8$ and $H$ is NOT cyclic** (by the diameter-exclusion circle-count argument in [`LOWER_BOUND_1082.md`](LOWER_BOUND_1082.md) §I.4, corrected to state the cyclic hypothesis); if $h = 14$ then **$d(H) = 8$** (and if $H$ is cyclic, the $\ge 3$ non-center interior points force at least $2$ distinct reflection axes of $H$).
- If $d = 7$ (without assuming `hexagon:2610.00534v3`): **$h \le 13$**, and if $h \in \{12, 13\}$ then **$d(H) = 7$** (and $h = 13$ cannot be cyclic).

---

## Helper Lemma (Single Sinusoid Lemma)

**Lemma S.** For any $t \in (-1, 1)$, any $\alpha \in \mathbb{R}$, and either sign $\sigma \in \{+1, -1\}$, the equation
$$t^2 - 1 = 2t\cos\theta + 2\sigma\cos(\theta + \alpha)$$
has **at most $2$ solutions** $\theta \in (0, \pi)$, and **at most $1$ solution** when $(\sigma, \alpha) = (-1, 0 \bmod 2\pi)$.

*Proof.* Write the right-hand side as $A\cos\theta + B\sin\theta$ with $A = 2t + 2\sigma\cos\alpha$ and $B = -2\sigma\sin\alpha$. Then
$$R^2 = A^2 + B^2 = 4\bigl(t^2 + 2\sigma t\cos\alpha + 1\bigr) \ge 4(1 - |t|)^2 > 0.$$
Hence $A\cos\theta + B\sin\theta = R\cos(\theta - \phi)$ for some $\phi \in \mathbb{R}$ with $R > 0$. As $\theta$ ranges over the open interval $(0, \pi)$, $u = \theta - \phi$ ranges over an open interval of length $\pi$. For any constant $c \in \mathbb{R}$, the distance between the first and third of any three distinct solutions of $\cos u = c$ is at least $2\pi > \pi$ (for $|c| < 1$ consecutive gaps alternate $2\gamma$ and $2\pi - 2\gamma$, summing to $2\pi$; for $|c| = 1$ consecutive gaps are $2\pi$; for $|c| > 1$ there are no solutions). Thus there are at most $2$ solutions in $(0, \pi)$. When $\sigma = -1$ and $\alpha \equiv 0 \pmod{2\pi}$, the equation simplifies to $(t - 1)(t + 1 - 2\cos\theta) = 0$, i.e. $2\cos\theta = t + 1$, which has at most $1$ solution since $\cos$ is strictly decreasing on $(0, \pi)$. $\square$

---

## Helper Lemma (Symmetry-Axis Forcing)

**Lemma A.** Let $H \subseteq V_N \subset S^1$, and let $c \in \mathbb{R}^2$ satisfy $|c| < 1$ and $c \neq 0$. If $H$ is covered by $d$ circles centered at $c$, then at least $|H| - d$ pairs of distinct vertices of $H$ lie on common circles centered at $c$. If $|H| - d \ge 2$, then $c$ lies on a **unique** reflection symmetry axis of $V_N$.

*Proof.* Since $c \neq 0$, each circle centered at $c$ is distinct from $S^1$ and hence intersects $S^1$ in at most $2$ points. If $c_1$ circles hit $1$ vertex of $H$ and $c_2$ hit $2$ vertices, then $c_1 + c_2 \le d$ and $c_1 + 2c_2 = |H|$, giving $c_2 \ge |H| - d$. Every chord between two distinct vertices of $V_N$ has perpendicular bisector passing through $0$ at an angle that is an integer multiple of $\pi/N$ — which is a reflection symmetry axis of $V_N$. All $c_2$ perpendicular bisectors pass through $c \neq 0$, and any two distinct symmetry axes of $V_N$ intersect only at $0$. Since $c_2 \ge 2$ (in fact $c_2 \ge 1$ already suffices to put $c$ on *some* symmetry axis), $c$ lies on a unique reflection axis $L$ of $V_N$. $\square$

---

## Proofs of Parts 1–4

### Part 1: $h = 2d + 1$ ($d \ge 1$, $n \ge 2d + 2$)

Since $d(H) \le d$ and Altman gives $d(H) \ge \lfloor (2d+1)/2 \rfloor = d$, we have $d(H) = d$, $\mathcal{D}(P) = \mathcal{D}(H)$, and (after similarity) $H = V_{2d+1}$. Since $n \ge 2d + 2$, pick any $c \in P \setminus H$ ($|c| < 1$).
- If $c \neq 0$: $H$ must be covered by the $d$ circles centered at $c$ of radii $\ell_1, \dots, \ell_d$, which can hit at most $2d < 2d + 1$ points of $S^1$ — contradiction.
- If $c = 0$: every vertex of $H$ is at distance $1$ from $c$, so $1 \in \mathcal{D}(V_{2d+1})$, i.e. $2\sin(j\pi/(2d+1)) = 1$ for some $j$. This forces $j\pi/(2d+1) = \pi/6 \implies 6j = 2d + 1$, impossible (even $\neq$ odd). $\square$

---

### Part 2: $h = 2d$ ($d \ge 4$, $n \ge 2d + 1$)

Again $d(H) = d$ and $\mathcal{D}(P) = \mathcal{D}(H)$. Since $h = 2d \ge 8$, Fishburn (1995) implies $H$ is similar to either $V_{2d+1} \setminus \{v_0\}$ or $V_{2d}$. Pick $c \in P \setminus H$ ($|c| < 1$).

#### Subcase 2A: $H = V_{2d+1} \setminus \{v_0\}$ ($N = 2d + 1$)
- If $c = 0$: as in Part 1, $1 \in \mathcal{D}(V_{2d+1})$ forces $6j = 2d + 1$, impossible.
- If $c \neq 0$: $|H| - d = d \ge 4$, so by Lemma A, $c$ lies on a unique reflection axis $L$ of $V_{2d+1}$, and every circle hits exactly $2$ vertices of $H$. Thus reflection across $L$ fixes $H$. The unique boundary edge of $H$ of length $\ell_2 > \ell_1$ is $(v_1, v_{2d})$, so reflection across $L$ must preserve this edge, forcing $L = \overline{0 v_0}$. Rotate so $v_0 = 1$ and $c = t \in (-1, 1) \setminus \{0\}$. Set $\theta_k = 2k\pi/N$ for $k = 1, \dots, d$.
  Since $|t - e^{i\theta_k}|^2 = 1 + t^2 - 2t\cos\theta_k$ is strictly monotone in $k$, the $d$ values $\{|t - v_k|\}_{k=1}^d$ must match $\{\ell_1, \dots, \ell_d\}$ monotonically:
  - **$t > 0$:** $|t - v_k|^2 = \ell_k^2 = 2 - 2\cos\theta_k \implies (t - 1)(t + 1 - 2\cos\theta_k) = 0$. Since $t \neq 1$, $t + 1 = 2\cos\theta_k$ for all $k = 1, \dots, d$, contradicting strict monotonicity of $\cos\theta_k$ ($d \ge 2$).
  - **$t < 0$:** $|t - v_k|^2 = \ell_{d+1-k}^2 = 4\sin^2\!\bigl((d+1-k)\pi/N\bigr)$. Subtracting consecutive equations for $k - 1$ and $k$ ($k = 2, \dots, d$) and applying sum-to-product identities yields:
    $$4t\sin\!\frac{(2k-1)\pi}{N}\sin\!\frac{\pi}{N} = -4\sin\!\frac{\pi}{N}\sin\!\frac{(2d+3-2k)\pi}{N} = -4\sin\!\frac{\pi}{N}\sin\!\frac{(2k-2)\pi}{N},$$
    hence
    $$-t = \frac{\sin\bigl((2k-2)\pi/N\bigr)}{\sin\bigl((2k-1)\pi/N\bigr)} \qquad (k = 2, \dots, d).$$
    Since $f(x) = \sin(x)/\sin(x + \pi/N)$ has derivative $\sin(\pi/N)/\sin^2(x + \pi/N) > 0$ on $(0, \pi - \pi/N)$, this is strictly increasing in $k$, contradicting $d \ge 3$.

#### Subcase 2B: $H = V_{2d}$ ($N = 2d$)
- If $c = 0$: collinear with any pair of opposite vertices of $V_{2d}$ — contradiction.
- If $c \neq 0$: by Lemma A, $c$ lies on a unique reflection axis $L$ of $V_{2d}$. If $L$ passes through two opposite vertices $v, -v \in H$, then $v, c, -v$ are collinear — contradiction. Thus $L$ passes through the midpoints of two opposite edges. Rotate so $L = \mathbb{R}$, $c = t \in (0, 1)$, and $V_{2d} = \{e^{\pm i\theta_k} : k = 1, \dots, d\}$ with $\theta_k = (2k-1)\pi/N$.
  Strict monotonicity forces $|t - e^{i\theta_k}|^2 = \ell_k^2 = 4\sin^2(k\pi/N)$ for $k = 1, \dots, d$. Subtracting $k = 1$ from $k = 2$:
  $$4t\sin\!\frac{2\pi}{N}\sin\!\frac{\pi}{N} = 4\sin\!\frac{3\pi}{N}\sin\!\frac{\pi}{N} \implies t = \frac{\sin(3\pi/(2d))}{\sin(\pi/d)}.$$
  For all $d \ge 3$, $0 < \pi/d < 3\pi/(2d) \le \pi/2$, so $\sin(3\pi/(2d)) > \sin(\pi/d)$ and hence $t > 1$, contradicting $|c| = t < 1$. $\square$

*(Remark: for $d \ge 3$ and $k = 2, \dots, d$, the formula generalizes to $t = \sin((2k-1)\pi/(2d))/\sin((k-1)\pi/d) = \cos(\pi/(2d)) + \sin(\pi/(2d))\cot((k-1)\pi/d)$, which is also strictly decreasing.)*

---

### Part 3: $(h, d(H)) = (2d - 1, d - 1)$ ($d \ge 3$, $n \ge 2d + 1$)

By Altman (1963), $H = V_{2d-1}$ ($N = 2d - 1$). Write $\mathcal{D}(P) = \mathcal{D}(V_N) \cup \{\rho\}$ for at most one extra distance $\rho > 0$. Since $n \ge 2d + 1$, $|P \setminus H| \ge 2$, so there exists $c \in P \setminus H$ with $c \neq 0$.

By Lemma A ($|H| - d = d - 1 \ge 2$), $c$ lies on a unique reflection axis $L$ of $V_N$. Rotate so $L = \mathbb{R}$, $v_0 = 1 \in H$, and $c = t \in (-1, 1) \setminus \{0\}$. Set $\theta_k = 2k\pi/N$ for $k = 0, \dots, d - 1$.

The $d$ numbers $\{|t - v_k|\}_{k=0}^{d-1}$ are strictly monotone in $k$ and all lie in $\mathcal{D}(V_N) \cup \{\rho\}$, so they form a monotone bijection onto $\{\ell_1, \dots, \ell_{d-1}, \rho\}$.

- **Case (a): $|t - v_0| = \rho$.** Then $\{|t - v_k|\}_{k=1}^{d-1} = \{\ell_1, \dots, \ell_{d-1}\}$:
  - If $t > 0$: $j(k) = k$ gives $t + 1 = 2\cos\theta_k$ for all $k = 1, \dots, d - 1$ ($\le 1$ solution, impossible for $d \ge 3$).
  - If $t < 0$: $j(k) = d - k$ gives $2\pi j(k)/N = \pi - (\theta_k - \pi/N)$, so $\ell_{j(k)}^2 = 2 + 2\cos(\theta_k - \pi/N)$, yielding $t^2 - 1 = 2t\cos\theta_k + 2\cos(\theta_k - \pi/N)$. By Lemma S, $d - 1 \le 2 \implies d \le 3$.
- **Case (b): $|t - v_0| = \ell_{j_0}$ for some $j_0 \in \{1, \dots, d - 1\}$.** Then $t = 1 - \ell_{j_0}$ is uniquely fixed, and some $k_0 \in \{1, \dots, d - 1\}$ satisfies $|t - v_{k_0}| = \rho$. The remaining $d - 2$ indices $k \in \{1, \dots, d - 1\} \setminus \{k_0\}$ map monotonically onto $\{1, \dots, d - 1\} \setminus \{j_0\}$.
  - If $t > 0$: $j(k) - k$ takes values only in $\{0, -1\}$ (if $k_0 < j_0$), $\{0, +1\}$ (if $k_0 > j_0$), or $\{0\}$ (if $k_0 = j_0$). For each shift $s \in \{-1, 0, +1\}$, $\ell_{k+s}^2 = 2 - 2\cos(\theta_k + 2s\pi/N)$, so $t^2 - 1 = 2t\cos\theta_k - 2\cos(\theta_k + 2s\pi/N)$. By Lemma S, $s = 0$ yields $\le 1$ solution and $s = \pm 1$ yields $\le 2$ solutions. Hence $d - 2 \le 1 + 2 = 3 \implies d \le 5$.
  - If $t < 0$: $s(k) = j(k) + k - d$ takes values only in $\{0, -1\}$, $\{0, +1\}$, or $\{0\}$. For each $s$, $2\pi(d - k + s)/N = \pi - (\theta_k - (2s+1)\pi/N)$, so $t^2 - 1 = 2t\cos\theta_k + 2\cos(\theta_k - (2s+1)\pi/N)$. By Lemma S, each shift yields $\le 2$ solutions, hence $d - 2 \le 4 \implies d \le 6$.

All remaining small values ($d \in \{3, 4, 5, 6\}$) are ruled out exhaustively by `scripts/verify_h_bound.py` (checking all pairs $(j_0, k_0)$ and both signs; minimum observed residual across all $d = 3..12$ is **$0.128168$**). $\square$

---

### Part 4: $(h, d(H)) = (2d - 2, d - 1)$ ($d \ge 5$, $n \ge 2d$)

Since $h = 2d - 2 \ge 8$, Fishburn (1995) implies $H$ is similar to either $V_{2d-1} \setminus \{v_0\}$ or $V_{2d-2}$. Write $\mathcal{D}(P) = \mathcal{D}(H) \cup \{\rho\}$.

#### Subcase 4A: $H = V_{2d-1} \setminus \{v_0\}$ ($N = 2d - 1$)
Since $n \ge 2d$, $|P \setminus H| \ge 2$, so pick $c \in P \setminus H$ with $c \neq 0$. By Lemma A ($|H| - d = d - 2 \ge 3$), $c$ lies on a unique reflection axis $L$ of $V_N$. Rotate so $L = \mathbb{R}$ and $c = t \in (-1, 1) \setminus \{0\}$. Because $H$ misses only **one** vertex of $V_N$, for every $k \in \{0, 1, \dots, d - 1\}$ at least one of $e^{2\pi i k/N}$ and $e^{-2\pi i k/N}$ belongs to $H$, and both lie at distance $|t - e^{2\pi i k/N}|$ from $t$. Thus all $d$ strictly monotone values $\{|t - e^{2\pi i k/N}|\}_{k=0}^{d-1}$ lie in $\mathcal{D}(V_N) \cup \{\rho\}$, reducing identically to **Part 3** (already excluded for all $d \ge 3$).

#### Subcase 4B: $H = V_{2d-2}$ ($N = 2d - 2$)
Since $n \ge 2d - 1$, pick $c \in P \setminus H$. If $c = 0$, $c$ is collinear with opposite vertices of $V_{2d-2}$ (contradiction). So $c \neq 0$. By Lemma A ($|H| - d = d - 2 \ge 3$), $c$ lies on a unique reflection axis $L$ of $V_{2d-2}$. If $L$ passes through two opposite vertices, those vertices and $c$ are collinear (contradiction). Thus $L$ passes through midpoints of two opposite edges. Rotate so $L = \mathbb{R}$, $c = t \in (0, 1)$, and $V_N = \{e^{\pm i\theta_k} : k = 1, \dots, d - 1\}$ with $\theta_k = (2k-1)\pi/N$.

The $d - 1$ strictly increasing values $\{|t - e^{i\theta_k}|\}_{k=1}^{d-1}$ lie in $\mathcal{D}(V_N) \cup \{\rho\}$:
- **Case (a): none equals $\rho$.** Then $|t - e^{i\theta_k}| = \ell_k$ for all $k = 1, \dots, d - 1$. As in Subcase 2B, $k = 1, 2$ give $t = \sin(3\pi/N)/\sin(\pi/(d-1)) > 1$ for all $d \ge 4$ — contradiction.
- **Case (b): one $k_0$ gives $\rho$, one $j_0$ is unused.** The shift $s(k) = j(k) - k$ takes at most $2$ values (a subset of $\{0, -1\}$ or $\{0, +1\}$). Since $2\pi(k+s)/N = \theta_k + (2s+1)\pi/N$, each shift yields $t^2 - 1 = 2t\cos\theta_k - 2\cos(\theta_k + (2s+1)\pi/N)$. By Lemma S, each shift has $\le 2$ solutions in $(0, \pi)$, so $d - 2 \le 4 \implies d \le 6$.

The remaining cases $d \in \{5, 6\}$ are ruled out exhaustively by `scripts/verify_h_bound.py` (minimum observed residual across all $d = 5..12$ is **$0.178644$**). $\square$

---

## Reproducibility

```powershell
python C:\Users\Mauricio\Downloads\mathmining-lab\problems\erdos-1082\scripts\verify_h_bound.py
```

Verified output (2026-12-21):
- `[PASS] Single Sinusoid Lemma amplitude lower bound & root counts.`
- `[PASS] Part 1 (h = 2d+1, d = 1..29).`
- `[PASS] Part 2 (Subcases 2A & 2B, d = 2..29; 2B k=2 gives t > 1 for all d >= 3).`
- `[PASS] Combinatorial shift-set bound (m = 3..14).`
- `[PASS] General sinusoid reduction identities for N = 2d-1 and N = 2d-2 (d = 3..14).`
- `[PASS] Part 3 & 4A finite checks (d = 3..12; min residual = 0.128168).`
- `[PASS] Part 4B finite checks (d = 5..12; min residual = 0.178644).`
- `[PASS] n = 18 corollary arithmetic checks.`
