# A fixed improvement on one third for average pinned distances

For a finite set in the Euclidean plane, a *pin* is a point from which distances are measured. For a finite planar point set $`P`$ and $`x\in P`$, let $`d_P(x)`$ be the number of distinct positive distances from $`x`$ to points of $`P`$.

**Theorem.** There exist absolute constants $`\eta>0`$ and $`n_0`$ such that, whenever $`P`$ has $`n\ge n_0`$ points and no three are collinear,

```math
\sum_{x\in P}d_P(x)>\left(\frac13+\eta\right)n^2 .
```

In particular some point determines more than $`(1/3+\eta)n`$ distinct distances. Erdős posed both conclusions in equations (5) and (3), respectively, on p. 168 of *Some combinatorial and metric problems in geometry* (1987), under the additional hypothesis that no four points are concyclic. The second proof settles his proposed extension allowing arbitrary collinearities while prohibiting four concyclic points. [Original paper, pp. 167–168](https://users.renyi.hu/~p_erdos/1987-27.pdf#page=2) · [Arbitrary-collinearity proof](ARBITRARY-COLLINEARITIES.md) · [Lean theorem](../../lean/Conjectures/ErdosPinnedDistanceTheorem.lean)

A configuration close to the one-third bound would give many triples of points at equal distance from a pin. We first show that in a scaled limit these triples would have a strong probabilistic property. We then use the paraboloid lift to restrict the support of the limit and rule it out.

## From near equality to four pairwise independent points

Suppose the theorem fails. There is a sequence of sets with $`n\to\infty`$ and total pinned count at most $`(1/3+o(1))n^2`$. For every pin and every occurring positive radius, write $`t`$ for the number of points at that distance. Sums over $`t`$ count each pin and each of its radius classes separately. We have $`\sum t=n(n-1)`$. The sum $`\sum t(t-1)`$ counts ordered pairs of distinct base points together with an equidistant pin. At most two pins lie on the perpendicular bisector of any pair. Thus

```math
\sum(t-3)^2
=\sum t(t-1)-5\sum t+9\sum_{x\in P}d_P(x)
\le -3n(n-1)+9\sum_{x\in P}d_P(x)
=o(n^2)
```

Here the final upper bound follows from the assumed bound on the sum of the pinned counts, and the left side is nonnegative. For every positive integer $`t\ne3`$, one has $`t\le4(t-3)^2`$. Therefore all but $`o(n^2)`$ ordered pairs consisting of a pin and another point belong to classes of size three.

Write $`E`$ for the number of ordered pin–base pairs outside classes of size three. We have proved $`E=o(n^2)`$. An ordered good quadruple consists of the pin and an ordering of a whole three-point class. Its count is exactly $`2(n(n-1)-E)`$. A fixed pin and base have at most two ordered completions. Two prescribed bases have at most two possible pins on their perpendicular bisector, and each pin determines the remaining base uniquely. Permuting the bases gives the same bound for every two-coordinate projection. [Finite quadruple counts](../../lean/Conjectures/ErdosPinnedDistanceQuadruples.lean)

Choose a smallest-radius disk $`B`$ that contains at least two thirds of the sites. Such a disk exists. For any specified number of sites the feasible center–radius pairs form a finite union of closed sets. Starting from a disk that contains every site, one can restrict the minimization to bounded centers and radii. The minimum is positive once the disk must contain at least two distinct sites. Translate and dilate so that $`B`$ is the closed unit disk. [Minimizing disks](../../lean/Conjectures/ErdosPinnedDistanceDisks.lean)

Let $`A`$ be the sites outside the concentric disk $`3B`$. If the first base lies in $`A`$, the pin and second base cannot both lie in $`B`$, by the triangle inequality. On every pair event, the deficit of the quadruple count from constant multiplicity two on all $`n^2`$ ordered pairs is at most $`2(n+E)`$. Counting quadruples with first base in $`A`$ by the two possible coordinates outside $`B`$ therefore gives

```math
2n\lvert A\rvert-2(n+E)
\le 4\lvert A\rvert(n-\#(P\cap B)),
\qquad n\lvert A\rvert\le 3(n+E).
```

Keep the sites in $`3B`$ and the quadruples with all four coordinates among those sites. A single deleted site costs at most $`2n`$ quadruples in any specified position. Hence at most $`8n\lvert A\rvert=o(n^2)`$ quadruples are lost. The retained sites number $`n-o(n)`$, and the retained quadruples number $`2n^2-o(n^2)`$. Write $`s_n`$ and $`q_n`$ for the two uniform laws. Every half-unit open disk has $`s_n`$-mass at most $`3/4`$ for sufficiently large $`n`$, by the minimality of $`B`$ and the number of retained sites. [Tail bound](../../lean/Conjectures/ErdosPinnedDistanceConcentration.lean) · [Restriction and normalization](../../lean/Conjectures/ErdosPinnedDistanceWeakNormalize.lean)

Pass to a common weakly convergent subsequence on the closed disk and its fourth power, with limits $`\mu`$ and $`q`$. For every nonnegative bounded continuous pair test, the integral against any two-coordinate marginal of $`q_n`$ is at most $`1+o(1)`$ times the integral against $`s_n\otimes s_n`$. This follows from the multiplicity bound of two and the two retained counts. Products converge weakly, so each limiting pair law is dominated by $`\mu\otimes\mu`$. Both have mass one, giving equality. Equal pin distances persist because the relation is closed. The bound on open half-unit disks passes to $`\mu`$, which therefore has at least two support points. Write $`K`$ for its compact support, and write $`(X,Y_1,Y_2,Y_3)`$ for the coordinates under $`q`$. [Finite laws](../../lean/Conjectures/ErdosPinnedDistanceWeakLaws.lean) · [Weak-limit proof](../../lean/Conjectures/ErdosPinnedDistanceWeakCompact.lean)

## Two support obstructions

Almost surely when $`X\ne Y_1`$, the three bases are distinct. Indeed, $`X=Y_1`$ forces all four coordinates to coincide. Every base–base diagonal event has exactly the same probability as $`X=Y_1`$ since their respective pair laws are identical. This exhausts the probability of each base collision. [Diagonal events](../../lean/Conjectures/ErdosPinnedDistanceLimit.lean)

Suppose $`K`$ is finite. Every point in $`K`$ is an atom. For each distinct $`x,y\in K`$, independence gives positive probability to $`X=x`$ and $`Y_1=y`$. The other two bases then supply at least three distinct points of $`K`$ at distance $`\lVert x-y\rVert`$ from $`x`$. In the diameter graph every endpoint would have degree at least three.

To exclude this, choose a diameter endpoint $`p`$ and translate it to the origin. Let $`R`$ be the diameter and put $`r=R^2`$. If $`p`$ has at least three diameter neighbors, take the two farthest apart among its neighbors, with position vectors $`a,c`$. Choose another neighbor $`b`$. The bounds on the three pairwise distances imply

```math
0\lt a\cdot c\le \min(a\cdot b,c\cdot b),
\qquad \max(a\cdot b,c\cdot b)\lt r.
```

Define $`L=r(a\cdot b)-(a\cdot c)(c\cdot b)`$, $`M=r(c\cdot b)-(a\cdot c)(a\cdot b)`$ and $`D=r^2-(a\cdot c)^2`$. Both $`L`$ and $`M`$ are positive. Expanding in two coordinates gives $`Db=La+Mc`$. Taking the inner product with $`b`$ shows $`D<L+M`$. If $`z`$ is a diameter neighbor of $`b`$, then $`2b\cdot z=\lVert z\rVert^2`$. The diameter bounds from $`a`$ and $`c`$ give $`2a\cdot z\ge\lVert z\rVert^2`$ and $`2c\cdot z\ge\lVert z\rVert^2`$. Consequently $`D\lVert z\rVert^2\ge(L+M)\lVert z\rVert^2`$, forcing $`z=0`$. Thus $`b`$ has only $`p`$ as a diameter neighbor. [Planar diameter lemma](../../lean/Conjectures/ErdosPinnedDistanceDiameter.lean)

Now suppose $`K`$ is infinite and lies on a circle of center $`o`$ together with $`o`$. For a pin $`x\ne o`$ and $`0<\lVert x-y\rVert\ne\lVert x-o\rVert`$, every base must be on the outer circle. A second circle with center $`x`$ meets it in at most two points. The three distinct bases are therefore impossible for such a pin–base pair. The union of the three exceptional conditions is closed. Since the pin–base law is $`\mu\otimes\mu`$, it must contain every pair in $`K\times K`$. Fix $`x\in K`$ distinct from $`o`$. Apart from $`x`$ and $`o`$, all sites would then lie in the intersection of the outer circle and the circle of radius $`\lVert x-o\rVert`$ about $`x`$. This contradicts infinitude. [Circle obstruction](../../lean/Conjectures/ErdosPinnedDistanceGeometry.lean) · [Application to the limiting law](../../lean/Conjectures/ErdosPinnedDistanceLimit.lean)

## The paraboloid lift

Define $`F(y)=(y_1,y_2,\lVert y\rVert^2)`$, its mean $`m`$, and its covariance matrix $`\Sigma`$. This matrix is positive definite. Otherwise a nonzero linear combination of the three coordinates has zero variance. By continuity that combination is constant on $`K`$. If its quadratic coefficient is nonzero, completing the square places $`K`$ on a circle, already excluded. If its quadratic coefficient is zero, $`K`$ lies on a line. A circle around any pin intersects a line in at most two points, contradicting the distinct-base property on the positive-probability event $`X\ne Y_1`$. [Affine span of the lift](../../lean/Conjectures/ErdosPinnedDistanceLiftSpan.lean) · [Covariance and whitening](../../lean/Conjectures/ErdosPinnedDistanceCovariance.lean)

Put $`T=\Sigma^{1/2}`$, $`G=T^{-1}(F-m)`$ and $`a_x=(-2x_1,-2x_2,1)`$. The coordinates of $`G`$ have mean zero and identity covariance. Since $`a_x\cdot F(y)=\lVert y-x\rVert^2-\lVert x\rVert^2`$, the three base lifts have equal projections on the unit vector $`e_x=Ta_x/\lVert Ta_x\rVert`$. The denominator is positive because $`T`$ is invertible. For $`U=(G(Y_1)+G(Y_2)+G(Y_3))/3`$, pairwise independence of the bases gives $`\mathbb E\lVert U\rVert^2=1`$. Their common projection, isotropy, and independence of $`X`$ from $`Y_1`$ give $`\mathbb E(U\cdot e_X)^2=1`$. Subtracting shows that $`U=(U\cdot e_X)e_X`$ almost surely. [Moment and projection identities](../../lean/Conjectures/ErdosPinnedDistanceMoments.lean)

For every $`x\in K`$, the pin and first base have positive probability of lying in any prescribed neighborhood of $`x`$. Equal pin distances then put all four coordinates arbitrarily close to $`x`$ together. The projection identity is closed, so it also holds on the diagonal tuple above $`x`$. Thus $`G(x)`$ is parallel to $`e_x`$, or equivalently $`\Sigma^{-1}(F(x)-m)`$ is parallel to $`a_x`$. This is the normality condition for the lifted paraboloid. [Passage to the support](../../lean/Conjectures/ErdosPinnedDistanceLimit.lean) · [Normality calculation](../../lean/Conjectures/ErdosPinnedDistanceRigidity.lean)

## Classification of the critical set

The normality condition says that both derivatives of $`Q(x)=(F(x)-m)^{\mathsf T}\Sigma^{-1}(F(x)-m)`$ vanish. Its leading term is $`f\lVert x\rVert^4`$ with $`f>0`$, and the cubic term is $`\lVert x\rVert^2`$ times a linear form. Translate to cancel the cubic term. After dividing by the common leading coefficient, the critical equations in the translated coordinates have the form

```math
(s-b)x+my=u,\qquad mx+(s-c)y=v,\qquad s=x^2+y^2.
```

Set $`D(s)=(s-b)(s-c)-m^2`$. Multiplying out the two equations gives $`D(s)x=u(s-c)-mv`$ and $`D(s)y=v(s-b)-mu`$. Hence each candidate $`s`$ is a root of the monic polynomial of degree five

```math
sD(s)^2-(u(s-c)-mv)^2-(v(s-b)-mu)^2.
```

This conclusion also holds when $`D(s)=0`$, since the proof does not divide by it. For a fixed root, if either linear equation has a nonzero coefficient, the solutions lie on both a line and the circle $`x^2+y^2=s`$, so there are at most two. Infinitely many critical points thus require $`m=0`$, $`b=c`$, and $`u=v=0`$. The equations then give $`s=b`$ or $`(x,y)=(0,0)`$. Undoing the translation, $`K`$ is finite or lies on one circle and its center. Both alternatives contradict the support obstructions above. [Polynomial elimination](../../lean/Conjectures/ErdosPinnedDistanceParaboloid.lean) · [Limit contradiction](../../lean/Conjectures/ErdosPinnedDistanceSupport.lean)

The contradiction gives absolute $`\eta>0`$ and $`n_0`$ for the stated strict mean inequality. If every pin saw at most $`(1/3+\eta)n`$ distinct positive distances, summing would contradict that inequality. The same constants therefore give the single-pin conclusion. [Lean theorem for both conclusions](../../lean/Conjectures/ErdosPinnedDistance.lean)
