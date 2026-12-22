// threefold_symmetry.rs — sets of 3M points (centre not in the set) invariant under a
// rotation of order 3, with at most D distinct distances.  Exact integer arithmetic.
// Usage: threefold_symmetry D M [threads] [blocks] [block]
//        (n = 18: threefold_symmetry 8 6; "blocks block" runs one part of the work)
//
// Palette d_1 < ... < d_D of squared distances (padded if there are fewer).  A triangle
// {w, rw, r^2 w} has size S_w = 3|w|^2, its squared side, a palette value.  Two triangles of
// sizes s >= t determine three squared distances a <= b <= c (from a vertex of one to the
// other), with
//     a + b + c = s + t                                 (linear)
//     3(a^2 + b^2 + c^2) = (s + t)^2 + 2 s t            (quadratic)
//     3a <= s,   b < s,   c > t,
// and conj(z) w = (s + t - 3a +- (c - b) sqrt(-3)) / 6, linear in the palette.  So for three
// triangles z, w, v the identity conj(z)w * conj(conj(z)v) = |z|^2 * w conj(v) says that the
// three distances between w and v are given by quadratic forms in the palette.
//
// Stage 1. As in central_symmetry.rs: flats of palettes (cones given by extreme rays) such
//   that the linear relations valid on the flat give every triangle enough partners.
// Stage 2. Every flat is subdivided into simplices; a simplex is discarded when the signs of
//   the linear and quadratic forms on each of its open faces leave no set of M triangles.
//   If something is left, a palette there either satisfies one more linear relation (section
//   of lower dimension) or only those valid on the flat ("generic" part, subdivided further;
//   on lines it is solved exactly).  See N18_SYMMETRY_1082.md for the proofs, including the
//   extra rules: "six points", "regular polygons" and "two nonagons" (the last only for n = 18).
// A surviving flat is printed as UNDECIDED, a configuration as FOUND.

use std::collections::{BTreeMap, BTreeSet, HashSet};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;
use std::time::Instant;

type V<const D: usize> = [i64; D];
type P<const D: usize> = [i128; D]; // palette, homogeneous
type Cone<const D: usize> = Vec<V<D>>; // sorted primitive extreme rays, gap coordinates

fn gcd(a: i128, b: i128) -> i128 {
    let (mut a, mut b) = (a.abs(), b.abs());
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

fn dot<const D: usize>(a: &V<D>, b: &V<D>) -> i64 {
    (0..D).fold(0i64, |s, i| s.checked_add(a[i].checked_mul(b[i]).unwrap()).unwrap())
}

// gap coordinates -> palette
fn pal<const D: usize>(g: &V<D>) -> P<D> {
    let mut o = g.map(|x| x as i128);
    for i in 1..D {
        o[i] += o[i - 1];
    }
    o
}

fn cut<const D: usize>(c: &Cone<D>, vals: &[i64]) -> Cone<D> {
    let sp: Vec<u32> = c.iter().map(|v| (0..D).fold(0, |m, i| m | ((v[i] != 0) as u32) << i)).collect();
    let mut o: Cone<D> = (0..c.len()).filter(|&i| vals[i] == 0).map(|i| c[i]).collect();
    for i in (0..c.len()).filter(|&i| vals[i] > 0) {
        for j in (0..c.len()).filter(|&j| vals[j] < 0) {
            let u = sp[i] | sp[j];
            if (0..c.len()).any(|l| l != i && l != j && sp[l] & !u == 0) {
                continue; // not adjacent
            }
            let mut w = [0i128; D];
            let mut g = 0;
            for t in 0..D {
                w[t] = c[i][t] as i128 * -vals[j] as i128 + c[j][t] as i128 * vals[i] as i128;
                g = gcd(g, w[t]);
            }
            o.push(w.map(|x| i64::try_from(x / g).unwrap()));
        }
    }
    o.sort();
    o.dedup();
    o
}

// projective dimension
fn dim<const D: usize>(c: &[V<D>]) -> usize {
    let mut m: Vec<[i128; D]> = c.iter().map(|r| r.map(|x| x as i128)).collect();
    let mut rk = 0;
    for col in 0..D {
        let Some(p) = (rk..m.len()).find(|&i| m[i][col] != 0) else { continue };
        m.swap(rk, p);
        for i in rk + 1..m.len() {
            let (a, b) = (m[rk][col], m[i][col]);
            if b != 0 {
                for t in 0..D {
                    m[i][t] = m[i][t] * a - m[rk][t] * b;
                }
                let g = m[i].iter().fold(0, |g, x| gcd(g, *x)).max(1);
                m[i] = m[i].map(|x| x / g);
            }
        }
        rk += 1;
    }
    rk - 1
}

// ---------------------------------------------------------------- relations

#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
struct Rel {
    a: usize,
    b: usize,
    c: usize,
    s: usize,
    t: usize, // s >= t
}

impl Rel {
    // how many triangles of the other size it can give, seen from a fixed triangle
    fn weight(&self) -> i32 {
        if self.a == self.b || self.b == self.c { 1 } else { 2 }
    }
    // a + b + c - s - t in gap coordinates
    fn linear<const D: usize>(&self) -> V<D> {
        let mut o = [0i64; D];
        for i in [self.a, self.b, self.c] {
            o[i] += 1;
        }
        o[self.s] -= 1;
        o[self.t] -= 1;
        for i in (0..D - 1).rev() {
            o[i] += o[i + 1];
        }
        o
    }
    // polar form of 3(a^2+b^2+c^2) - (s+t)^2 - 2st
    fn quad<const D: usize>(&self, x: &P<D>, y: &P<D>) -> i128 {
        let (a, b, c, s, t) = (self.a, self.b, self.c, self.s, self.t);
        3 * (x[a] * y[a] + x[b] * y[b] + x[c] * y[c]) - (x[s] + x[t]) * (y[s] + y[t]) - x[s] * y[t] - x[t] * y[s]
    }
}

fn relations(d: usize, s: usize, t: usize) -> Vec<Rel> {
    let (s, t) = (s.max(t), s.min(t));
    let mut v = Vec::new();
    for a in 0..s {
        for b in a..s {
            for c in b.max(t + 1)..d {
                if a != c {
                    v.push(Rel { a, b, c, s, t });
                }
            }
        }
    }
    v
}

struct Req<const D: usize> {
    s: usize,
    t: usize,
    need: i32,
    rel: Vec<(V<D>, Rel)>,
}

// a triangle of size s must see mu[t] triangles of size t (mu[s]-1 if s = t), and conversely
fn requirements<const D: usize>(mu: &[usize]) -> Vec<Req<D>> {
    let r: Vec<usize> = (0..D).filter(|&s| mu[s] > 0).collect();
    let mut o = Vec::new();
    for (x, &t) in r.iter().enumerate() {
        for &s in &r[x..] {
            let need = if s == t { mu[s] - 1 } else { mu[s].max(mu[t]) };
            if need > 0 {
                let rel = relations(D, s, t).into_iter().map(|q| (q.linear(), q)).collect();
                o.push(Req { s, t, need: need as i32, rel });
            }
        }
    }
    o
}

// ---------------------------------------------------------------- stage 1

// can the quadratic relation and 3a <= s hold somewhere in the cone?  (sufficient test for "no")
fn plausible<const D: usize>(p: &[P<D>], q: &Rel) -> bool {
    if p.iter().all(|x| 3 * x[q.a] > x[q.s]) {
        return false;
    }
    let (mut pos, mut neg) = (false, false);
    for i in 0..p.len() {
        for j in i..p.len() {
            let f = q.quad(&p[i], &p[j]);
            pos |= f > 0;
            neg |= f < 0;
        }
    }
    pos == neg
}

fn dfs<const D: usize>(c: Cone<D>, req: &[Req<D>], seen: &mut HashSet<Cone<D>>, leaves: &mut HashSet<Cone<D>>) {
    if !seen.insert(c.clone()) {
        return;
    }
    let p: Vec<P<D>> = c.iter().map(pal).collect();
    let mut best: Option<Vec<Vec<i64>>> = None;
    for q in req {
        let (mut have, mut possible) = (0, 0);
        let mut open = Vec::new();
        for (f, r) in &q.rel {
            let vals: Vec<i64> = c.iter().map(|x| dot(f, x)).collect();
            let (pos, neg) = (vals.iter().any(|x| *x > 0), vals.iter().any(|x| *x < 0));
            if pos != neg || !plausible(&p, r) {
                continue;
            }
            if pos {
                possible += r.weight();
                open.push(vals);
            } else {
                have += r.weight();
            }
        }
        if have >= q.need {
            continue;
        }
        if have + possible < q.need {
            return;
        }
        if best.as_ref().map_or(true, |b| open.len() < b.len()) {
            best = Some(open);
        }
    }
    match best {
        None => {
            leaves.insert(c);
        }
        Some(ch) => {
            for v in ch {
                dfs(cut(&c, &v), req, seen, leaves);
            }
        }
    }
}

// Multiplicities of the sizes.  From a vertex, m triangles on a circle give m-1 distances
// smaller than the side and at least (m-1)/2 larger ones; 3M concyclic points give 3M/2.
fn structures(d: usize, i: usize, left: usize, cur: &mut Vec<usize>, out: &mut Vec<Vec<usize>>) {
    if i == d {
        let m: usize = cur.iter().sum();
        if left == 0 && !(cur.iter().filter(|x| **x > 0).count() == 1 && 3 * m / 2 > d) {
            out.push(cur.clone());
        }
        return;
    }
    for x in 0..=left.min(i + 1).min(1 + 2 * (d - 1 - i)) {
        cur[i] = x;
        structures(d, i + 1, left - x, cur, out);
        cur[i] = 0;
    }
}

// ---------------------------------------------------------------- stage 2

// pulling triangulation of the polytope of rays
fn triangulate<const D: usize>(r: &[V<D>], e: usize, pre: &mut Vec<V<D>>, out: &mut Vec<Vec<V<D>>>) {
    if r.len() == e + 1 {
        out.push(pre.iter().chain(r).cloned().collect());
        return;
    }
    let mut done = HashSet::new();
    for i in (0..D).filter(|&i| r[0][i] != 0) {
        let f: Vec<V<D>> = r.iter().filter(|x| x[i] == 0).cloned().collect();
        if !f.is_empty() && dim(&f) == e - 1 && done.insert(f.clone()) {
            pre.push(r[0]);
            triangulate(&f, e - 1, pre, out);
            pre.pop();
        }
    }
}

// The open faces of a simplex as a bit mask (bit f = face with vertex set f).  A form whose
// coefficients on a face are all >= 0 (or all <= 0), not all zero, does not vanish on that
// open face.  Only faces that contain palettes with all gaps positive are "live".
// With `root` set, the cell is a segment and the only palette considered is a root of that
// irreducible binary quadratic form; then a form vanishes there iff it is proportional to it.
struct Faces {
    q: usize,
    sup: Vec<u32>,
    live: u32,
    root: Option<[i128; 3]>,
}

impl Faces {
    fn new<const D: usize>(t: &[P<D>], root: Option<[i128; 3]>) -> Faces {
        let q = t.len();
        assert!(q <= 5);
        let mut sup = vec![0u32; 1 << q];
        let mut live = 0;
        for f in 1..1usize << q {
            for s in 1..1usize << q {
                if s & f == s {
                    sup[s] |= 1 << f;
                }
            }
            let mut x = [0i128; D];
            for i in (0..q).filter(|i| f >> i & 1 == 1) {
                for k in 0..D {
                    x[k] += t[i][k];
                }
            }
            if x[0] > 0 && (1..D).all(|k| x[k] > x[k - 1]) {
                live |= 1 << f;
            }
        }
        if root.is_some() {
            live = 1 << 3;
        }
        Faces { q, sup, live, root }
    }
    // faces where a linear form has positive / negative coefficients
    fn signs(&self, f: impl Fn(usize) -> i128) -> (u32, u32) {
        let (mut p, mut n) = (0, 0);
        for i in 0..self.q {
            let v = f(i);
            if v > 0 {
                p |= self.sup[1 << i];
            } else if v < 0 {
                n |= self.sup[1 << i];
            }
        }
        (p, n)
    }
    // faces where the form may vanish
    fn linear(&self, f: impl Fn(usize) -> i128) -> u32 {
        if self.root.is_some() {
            return if f(0) == 0 && f(1) == 0 { 1 << 3 } else { 0 };
        }
        let (p, n) = self.signs(f);
        (p & n) | (!p & !n)
    }
    fn quadratic(&self, f: impl Fn(usize, usize) -> i128) -> u32 {
        if let Some(e) = self.root {
            let g = [f(0, 0), 2 * f(0, 1), f(1, 1)];
            let prop = g[0] * e[1] == g[1] * e[0] && g[0] * e[2] == g[2] * e[0] && g[1] * e[2] == g[2] * e[1];
            return if prop { 1 << 3 } else { 0 };
        }
        let (mut p, mut n) = (0, 0);
        for i in 0..self.q {
            for j in i..self.q {
                let v = f(i, j);
                if v > 0 {
                    p |= self.sup[1 << i | 1 << j];
                } else if v < 0 {
                    n |= self.sup[1 << i | 1 << j];
                }
            }
        }
        (p & n) | (!p & !n)
    }
    fn relation<const D: usize>(&self, t: &[P<D>], q: &Rel) -> u32 {
        let mut m = self.live & self.linear(|i| t[i][q.a] + t[i][q.b] + t[i][q.c] - t[i][q.s] - t[i][q.t]);
        if m != 0 {
            let (p, n) = self.signs(|i| t[i][q.s] - 3 * t[i][q.a]);
            m &= p | !n;
        }
        if m != 0 && q.s == q.t && q.a == q.b {
            m &= self.linear(|i| t[i][q.s] - 3 * t[i][q.a]); // z and -z: a = s/3
        }
        if m != 0 {
            m &= self.quadratic(|i, j| q.quad(&t[i], &t[j]));
        }
        m
    }
}

fn bits(m: u32) -> impl Iterator<Item = usize> {
    (1..32).filter(move |f| m >> f & 1 == 1)
}

fn clique(adj: &[u128], cand: u128, need: usize) -> bool {
    if need == 0 {
        return true;
    }
    let mut c = cand;
    while c.count_ones() as usize >= need {
        let i = c.trailing_zeros() as usize;
        c &= c - 1;
        if clique(adj, c & adj[i], need - 1) {
            return true;
        }
    }
    false
}

// floor(10^7 x) for the ratios (distance^2) / (side^2 of the inscribed triangle):
// (2/3)(1 - cos t) with t = 40, 80, 160 degrees and t = 30, 90, 150 degrees
const SCALE: i128 = 10_000_000;
const NONAGON: [i128; 3] = [1_559_703, 5_509_012, 12_931_284];
const DODECAGON: [i128; 3] = [893_163, 6_666_666, 12_440_169];

struct Task {
    mu: Vec<usize>,
    m: usize,
    req: Vec<(usize, usize, i32, Vec<Rel>)>,
}

impl Task {
    fn new<const D: usize>(mu: &[usize], keep: impl Fn(&V<D>, &Rel) -> bool) -> Task {
        let req = requirements::<D>(mu)
            .into_iter()
            .map(|r| (r.s, r.t, r.need, r.rel.iter().filter(|x| keep(&x.0, &x.1)).map(|x| x.1).collect()))
            .collect();
        Task { mu: mu.to_vec(), m: mu.iter().sum(), req }
    }

    // open faces of the cell that may contain the palette of a configuration
    fn survivors<const D: usize>(&self, t: &[P<D>], root: Option<[i128; 3]>) -> u32 {
        let fc = Faces::new(t, root);
        let mut live = fc.live;
        let mut masks: Vec<Vec<u32>> = Vec::new();
        let mut counts: Vec<[i32; 32]> = Vec::new();
        for (_, _, need, rel) in &self.req {
            let v: Vec<u32> = rel.iter().map(|q| fc.relation(t, q)).collect();
            let mut n = [0i32; 32];
            for f in bits(live) {
                n[f] = rel.iter().zip(&v).map(|(q, m)| if m >> f & 1 == 1 { q.weight() } else { 0 }).sum();
                if n[f] < *need {
                    live &= !(1 << f);
                }
            }
            if live == 0 {
                return 0;
            }
            masks.push(v);
            counts.push(n);
        }
        // regular polygon rule: if the relations of a circle to itself have total weight exactly
        // m - 1, every triangle sees the others at the same angles, so they form a regular
        // 3m-gon: one relation of weight 2 for m = 3, plus one of weight 1 for m = 4.  The
        // ratios a/s, b/s, c/s of the relation of weight 2 are then known
        for (((cs, ct, _, rel), v), n) in self.req.iter().zip(&masks).zip(&counts) {
            let ratios = match self.mu[*cs] {
                3 => NONAGON,
                4 => DODECAGON,
                _ => continue,
            };
            if cs != ct || root.is_some() {
                continue;
            }
            for f in bits(live) {
                if n[f] != self.mu[*cs] as i32 - 1 {
                    continue;
                }
                let two: Vec<&Rel> = rel.iter().zip(v).filter(|(q, m)| *m >> f & 1 == 1 && q.weight() == 2).map(|x| x.0).collect();
                let ok = two.len() == 1
                    && [two[0].a, two[0].b, two[0].c].iter().zip(ratios).all(|(&d, r)| {
                        let above = fc.signs(|i| SCALE * t[i][d] - r * t[i][*cs]).0;
                        let below = fc.signs(|i| SCALE * t[i][d] - (r + 1) * t[i][*cs]).1;
                        (above & below) >> f & 1 == 1
                    });
                if !ok {
                    live &= !(1 << f);
                }
            }
        }
        // two nonagons rule (n = 18): circles with 3 + 3 triangles.  If both are regular nonagons,
        // or one is and the other fills all the positions allowed from it (weight 3), then P is
        // invariant under a rotation of order 9 and has at least 9 distances
        if D == 8 && self.m == 6 && root.is_none() && self.mu.iter().filter(|&&x| x == 3).count() == 2 {
            for f in bits(live) {
                let (mut nonagons, mut cross) = (0, 0);
                for ((cs, ct, _, _), n) in self.req.iter().zip(&counts) {
                    if cs != ct {
                        cross = n[f];
                    } else if n[f] == 2 {
                        nonagons += 1;
                    }
                }
                if nonagons == 2 || (nonagons == 1 && cross == 3) {
                    live &= !(1 << f);
                }
            }
        }
        // partners of a triangle z of the largest size
        let top = (0..D).rev().find(|&s| self.mu[s] > 0).unwrap();
        let mut cand: Vec<(usize, Rel, i128, u32)> = Vec::new(); // size, relation, side, faces
        for (r, v) in self.req.iter().zip(&masks) {
            for (q, &mk) in r.3.iter().zip(v) {
                if r.0 == top && mk & live != 0 {
                    cand.push((q.t, *q, 1, mk));
                    if q.weight() == 2 {
                        cand.push((q.t, *q, -1, mk));
                    }
                }
            }
        }
        // six points rule: all points of one representative per triangle closer than sqrt(d_3)
        if self.m >= 6 && root.is_none() {
            let am = cand.iter().map(|c| c.1.a).max().unwrap_or(0);
            if am <= 1 {
                let (p, n) = fc.signs(|i| t[i][2] - 4 * t[i][am]);
                live &= !(p & !n);
            }
        }
        let n = cand.len();
        if live == 0 || n > 128 {
            return live;
        }
        // conj(z) w = (A + B sqrt(-3)) / 6
        let ab = |c: &(usize, Rel, i128, u32), i: usize| {
            let (x, q) = (&t[i], &c.1);
            (x[q.s] + x[q.t] - 3 * x[q.a], c.2 * (x[q.c] - x[q.b]))
        };
        let mut edge = vec![vec![0u32; n]; n];
        for i in 0..n {
            for j in 0..i {
                let (x, y) = (&cand[i], &cand[j]);
                let mut mk = x.3 & y.3 & live;
                for k in 0..3 {
                    // 12 S_z |w - r^k v|^2 = 4 S_z (S_w + S_v) - (quadratic form): some palette value?
                    let mut any = 0;
                    for d in 0..D {
                        if any & mk == mk {
                            break;
                        }
                        any |= fc.quadratic(|u, v| {
                            let f = |u: usize, v: usize| {
                                let ((a, b), (c, e)) = (ab(x, u), ab(y, v));
                                let (re, im) = (a * c + 3 * b * e, a * e - b * c);
                                let r2 = [2 * re, -re - 3 * im, -re + 3 * im][k];
                                12 * t[u][top] * t[v][d] - 4 * t[u][top] * (t[v][x.0] + t[v][y.0]) + r2
                            };
                            f(u, v) + f(v, u)
                        });
                    }
                    mk &= any;
                }
                edge[i][j] = mk;
                edge[j][i] = mk;
            }
        }
        for f in bits(live) {
            let row = |g: &dyn Fn(usize) -> u32| (0..n).fold(0u128, |a, i| a | ((g(i) >> f & 1) as u128) << i);
            let adj: Vec<u128> = (0..n).map(|i| row(&|j| edge[i][j])).collect();
            if !clique(&adj, row(&|i| cand[i].3), self.m - 1) {
                live &= !(1 << f);
            }
        }
        live
    }

    // bisection down to `depth`, or until `cap` cells have been visited
    fn subdivide<const D: usize>(&self, start: Vec<Vec<P<D>>>, depth: usize, cap: usize, cells: &mut usize) -> Vec<Vec<P<D>>> {
        let q = start[0].len();
        let edges: Vec<(usize, usize)> = (0..q).flat_map(|i| (i + 1..q).map(move |j| (i, j))).collect();
        let mut stack: Vec<(Vec<P<D>>, usize)> = start.into_iter().map(|t| (t, 0)).collect();
        let mut left = Vec::new();
        while let Some((t, dp)) = stack.pop() {
            *cells += 1;
            if self.survivors(&t, None) == 0 {
                continue;
            }
            if dp >= depth || *cells > cap {
                left.push(t);
                continue;
            }
            let (i, j) = edges[dp % edges.len()];
            let mut x = t[i];
            for k in 0..D {
                x[k] += t[j][k];
            }
            let g = x.iter().fold(0, |g, y| gcd(g, *y));
            let x = x.map(|y| y / g);
            assert!(x[D - 1] < 1 << 55); // the quadratic forms stay below 2^127
            let (mut a, mut b) = (t.clone(), t);
            a[i] = x;
            b[j] = x;
            stack.push((a, dp + 1));
            stack.push((b, dp + 1));
        }
        left
    }
}

fn holds<const D: usize>(c: &Cone<D>, f: &V<D>) -> bool {
    c.iter().all(|x| dot(f, x) == 0)
}

// Generic part of a line: some quadratic relation between z and its partners is not
// identically zero (else Err), so the palette is one of its roots; each root is tested exactly.
fn exact_line<const D: usize>(c: &Cone<D>, mu: &[usize]) -> Result<Vec<String>, ()> {
    let t: Vec<P<D>> = c.iter().map(pal).collect();
    let bin = |q: &Rel| [q.quad(&t[0], &t[0]), 2 * q.quad(&t[0], &t[1]), q.quad(&t[1], &t[1])];
    let ident = Task::new::<D>(mu, |f, _| holds(c, f));
    let all = Task::new::<D>(mu, |_, _| true);
    if Task::new::<D>(mu, |f, q| holds(c, f) && bin(q) == [0; 3]).survivors(&t, None) != 0 {
        return Err(());
    }
    let mut forms = BTreeSet::new();
    for q in ident.req.iter().flat_map(|r| &r.3) {
        let f = bin(q);
        if let Some(lead) = f.iter().find(|x| **x != 0) {
            let g = gcd(gcd(f[0], f[1]), f[2]) * lead.signum();
            forms.insert(f.map(|x| x / g));
        }
    }
    let mut out = Vec::new();
    for [a, b, e] in forms {
        // a x^2 + b x y + e y^2 = 0 at x t0 + y t1, x, y > 0
        let disc = b * b - 4 * a * e;
        if disc < 0 {
            continue;
        }
        let mut r = (disc as f64).sqrt() as i128;
        while r * r > disc {
            r -= 1;
        }
        while (r + 1) * (r + 1) <= disc {
            r += 1;
        }
        if r * r != disc {
            // irrational: both roots are conjugate, test them together
            if !(a * e > 0 && a * b > 0) && ident.survivors(&t, Some([a, b, e])) != 0 {
                out.push(format!("irrational root of {:?} on the line {:?}", [a, b, e], t));
            }
            continue;
        }
        for (x, y) in [(r - b, 2 * a), (-r - b, 2 * a), (2 * e, r - b), (2 * e, -r - b)] {
            let (x, y) = if y < 0 { (-x, -y) } else { (x, y) };
            if x <= 0 || y <= 0 || a * x * x + b * x * y + e * y * y != 0 {
                continue;
            }
            let p: P<D> = std::array::from_fn(|k| x * t[0][k] + y * t[1][k]);
            let g = p.iter().fold(0, |g, z| gcd(g, *z));
            let p = p.map(|z| z / g);
            if all.survivors(&[p], None) != 0 {
                out.push(format!("palette {:?}", p));
            }
        }
    }
    Ok(out)
}

fn par<T: Sync>(nt: usize, v: &[T], f: impl Fn(&T) + Sync) {
    let next = AtomicUsize::new(0);
    std::thread::scope(|s| {
        for _ in 0..nt {
            s.spawn(|| loop {
                let i = next.fetch_add(1, Ordering::Relaxed);
                if i >= v.len() {
                    break;
                }
                f(&v[i]);
            });
        }
    });
}

fn run<const D: usize>(m: usize, nt: usize, blocks: usize, block: usize) {
    let t0 = Instant::now();
    let mut st = Vec::new();
    structures(D, 0, m, &mut vec![0; D], &mut st);
    let total = st.len();
    let st: Vec<_> = st.into_iter().skip(block).step_by(blocks).collect();
    type Level<const D: usize> = HashSet<(Vec<usize>, Cone<D>)>;
    let flats: Mutex<Vec<Level<D>>> = Mutex::new(vec![HashSet::new(); D]);
    par(nt, &st, |mu| {
        let mut c0: Cone<D> = (0..D).map(|i| std::array::from_fn(|j| (i == j) as i64)).collect();
        c0.sort();
        let (mut seen, mut leaves) = (HashSet::new(), HashSet::new());
        dfs(c0, &requirements::<D>(mu), &mut seen, &mut leaves);
        let mut g = flats.lock().unwrap();
        for c in leaves {
            g[dim(&c)].insert((mu.clone(), c));
        }
    });
    let mut flats = flats.into_inner().unwrap();
    let sizes: Vec<usize> = flats.iter().map(|x| x.len()).collect();
    println!("D={D} M={m} block {block}/{blocks}: {} of {total} multiplicity vectors, flats by dimension {:?}", st.len(), sizes);

    let found: Mutex<BTreeMap<String, BTreeSet<Vec<usize>>>> = Mutex::new(BTreeMap::new());
    let mut undecided = 0;
    let first = [0, 20, 21, 12, 10];
    let second = [0, 0, 45, 48, 40];
    for e in (1..D).rev() {
        let cur: Vec<_> = flats[e].drain().collect();
        if cur.is_empty() {
            continue;
        }
        assert!(e <= 4, "flats of dimension > 4 are not supported");
        let lower: Mutex<Vec<Level<D>>> = Mutex::new(vec![HashSet::new(); D]);
        let stat = Mutex::new([0usize; 4]); // cells, flats left, generic cells, undecided
        par(nt, &cur, |(mu, c)| {
            let mut simplices = Vec::new();
            triangulate(c, e, &mut Vec::new(), &mut simplices);
            let start = simplices.iter().map(|t| t.iter().map(pal).collect()).collect();
            let mut k = [0usize; 4];
            let left = Task::new::<D>(mu, |_, _| true).subdivide(start, first[e], usize::MAX, &mut k[0]);
            if !left.is_empty() {
                k[1] = 1;
                let faces: Vec<Faces> = left.iter().map(|t| Faces::new(t, None)).collect();
                let mut sec = HashSet::new();
                for (f, q) in requirements::<D>(mu).iter().flat_map(|r| &r.rel) {
                    let v: Vec<i64> = c.iter().map(|x| dot(f, x)).collect();
                    let proper = v.iter().any(|x| *x > 0) && v.iter().any(|x| *x < 0);
                    if proper && left.iter().zip(&faces).any(|(t, fc)| fc.relation(t, q) != 0) {
                        sec.insert(cut(c, &v));
                    }
                }
                {
                    let mut g = lower.lock().unwrap();
                    for x in sec {
                        g[dim(&x)].insert((mu.clone(), x));
                    }
                }
                if e == 1 {
                    match exact_line(c, mu) {
                        Ok(v) => {
                            for s in v {
                                found.lock().unwrap().entry(s).or_default().insert(mu.clone());
                            }
                        }
                        Err(()) => k[3] = 1,
                    }
                } else {
                    let u = Task::new::<D>(mu, |f, _| holds(c, f)).subdivide(left, second[e], 200_000, &mut k[2]);
                    k[3] = !u.is_empty() as usize;
                }
                if k[3] > 0 {
                    println!("  UNDECIDED {:?}: {:?}", mu, c.iter().map(pal).collect::<Vec<_>>());
                }
            }
            let mut g = stat.lock().unwrap();
            for i in 0..4 {
                g[i] += k[i];
            }
        });
        let k = stat.into_inner().unwrap();
        undecided += k[3];
        println!("dimension {e}: {} flats, {} cells, {} flats left, {} generic cells, {} undecided", cur.len(), k[0], k[1], k[2], k[3]);
        for (i, s) in lower.into_inner().unwrap().into_iter().enumerate() {
            flats[i].extend(s);
        }
    }
    let pts: Vec<_> = flats[0].drain().collect();
    par(nt, &pts, |(mu, c)| {
        if Task::new::<D>(mu, |_, _| true).survivors(&[pal(&c[0])], None) != 0 {
            found.lock().unwrap().entry(format!("palette {:?}", pal(&c[0]))).or_default().insert(mu.clone());
        }
    });
    println!("dimension 0: {} palettes", pts.len());
    for (s, mu) in found.into_inner().unwrap() {
        println!("  FOUND {s} multiplicities {:?}", mu);
    }
    println!("undecided flats: {undecided}");
    eprintln!("block {block}: time {:.1}s", t0.elapsed().as_secs_f64());
}

fn main() {
    let a: Vec<usize> = std::env::args().skip(1).map(|x| x.parse().expect("integer arguments")).collect();
    assert!(a.len() >= 2, "usage: threefold_symmetry D M [threads] [blocks] [block]");
    let (d, m) = (a[0], a[1]);
    let nt = *a.get(2).unwrap_or(&8);
    let (blocks, block) = (*a.get(3).unwrap_or(&1), *a.get(4).unwrap_or(&0));
    match d {
        3 => run::<3>(m, nt, blocks, block),
        4 => run::<4>(m, nt, blocks, block),
        5 => run::<5>(m, nt, blocks, block),
        6 => run::<6>(m, nt, blocks, block),
        7 => run::<7>(m, nt, blocks, block),
        8 => run::<8>(m, nt, blocks, block),
        _ => panic!("D must be 3..8"),
    }
}
