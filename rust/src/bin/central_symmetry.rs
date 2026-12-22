// central_symmetry.rs — centrally symmetric sets of 2M points (centre not in the set)
// with at most D distinct distances.  All arithmetic is exact (integers).
// Usage: central_symmetry D M [threads] [depth]        (n = 18: central_symmetry 8 9)
//
// Palette d_1 < ... < d_D of squared distances (padded if there are fewer).  A pair {w,-w}
// has size S_w = 4|w|^2, a palette value; d_D is the size of the outermost pair.  With
// a = |w-v|^2, b = |w+v|^2:
//     2(a+b) = S_w + S_v   (linear),        4 w.v = b - a,
// and three vectors of the plane have Gram determinant 0 (a cubic in the palette).
//
// Stage 1. For each choice of multiplicities (m_1..m_D) of the sizes, a pair of size s sees
//   m_t pairs of size t; a solution {a,b} gives at most 2 of them (1 if a = b).  Branch over
//   the linear relations until these counts hold identically: a list of flats (cones of
//   palettes, stored by their extreme rays in gap coordinates) that contains every palette.
// Stage 2. A palette in a flat V satisfies an extra linear relation (then it lies in a
//   section of V, of lower dimension) or not; then only the relations that hold on all of V
//   are available, and "generic" looks for M-1 pairs compatible with the outermost one and
//   with each other, subdividing V and discarding cells by the signs of the cubics
//   (Bernstein coefficients) or by the two-cluster lemma of N18_SYMMETRY_1082.md.
//   Flats of dimension 0 are explicit integer palettes: exact clique search.

use std::collections::{BTreeMap, HashSet};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;
use std::time::Instant;

type V<const D: usize> = [i64; D];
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
fn pal<const D: usize>(g: &V<D>) -> V<D> {
    let mut o = *g;
    for i in 1..D {
        o[i] += o[i - 1];
    }
    o
}

// 2(d_a + d_b) - d_s - d_t as a linear form in gap coordinates
fn rel<const D: usize>(a: usize, b: usize, s: usize, t: usize) -> V<D> {
    let mut o = [0i64; D];
    o[a] += 2;
    o[b] += 2;
    o[s] -= 1;
    o[t] -= 1;
    for i in (0..D - 1).rev() {
        o[i] += o[i + 1];
    }
    o
}

fn signs(v: &[i64]) -> (bool, bool) {
    (v.iter().any(|x| *x > 0), v.iter().any(|x| *x < 0))
}

// Section of a cone by {r = 0}; vals = r on the rays, both signs present (this is exactly
// the condition for the section to contain a palette with all gaps positive).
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

// ---------------------------------------------------------------- stage 1

struct Req<const D: usize> {
    need: i32,
    rel: Vec<(V<D>, i32)>,
}

fn requirement<const D: usize>(s: usize, t: usize, need: usize) -> Req<D> {
    let mut v = Vec::new();
    for a in 0..D {
        for b in a..D {
            v.push((rel(a, b, s, t), if a == b { 1 } else { 2 }));
        }
    }
    Req { need: need as i32, rel: v }
}

fn dfs<const D: usize>(c: Cone<D>, req: &[Req<D>], seen: &mut HashSet<Cone<D>>, leaves: &mut HashSet<Cone<D>>) {
    if !seen.insert(c.clone()) {
        return;
    }
    let mut best: Option<Vec<Vec<i64>>> = None;
    for q in req {
        let (mut have, mut possible) = (0, 0);
        let mut open = Vec::new();
        for (r, w) in &q.rel {
            let vals: Vec<i64> = c.iter().map(|x| dot(r, x)).collect();
            match signs(&vals) {
                (false, false) => have += w,
                (true, true) => {
                    possible += w;
                    open.push(vals);
                }
                _ => {}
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

// multiplicities: m_i <= i (the farther end of the class sees m_i - 1 smaller values), m_D > 0
fn structures(d: usize, i: usize, left: usize, cur: &mut Vec<usize>, out: &mut Vec<Vec<usize>>) {
    if i == d - 1 {
        if left > 0 && left <= d {
            cur[i] = left;
            out.push(cur.clone());
        }
        return;
    }
    for x in 0..=left.min(i + 1) {
        cur[i] = x;
        structures(d, i + 1, left - x, cur, out);
    }
}

// ---------------------------------------------------------------- stage 2

// cliques with `need` vertices inside `cand`; stops when f returns true
fn clique(adj: &[u128], cand: u128, need: usize, cur: &mut Vec<usize>, f: &mut dyn FnMut(&[usize]) -> bool) -> bool {
    if need == 0 {
        return f(cur);
    }
    let mut c = cand;
    while c.count_ones() as usize >= need {
        let i = c.trailing_zeros() as usize;
        c &= c - 1;
        cur.push(i);
        if clique(adj, c & adj[i], need - 1, cur, f) {
            return true;
        }
        cur.pop();
    }
    false
}

fn full(n: usize) -> u128 {
    assert!(n <= 128);
    if n == 128 { !0 } else { (1u128 << n) - 1 }
}

fn isqrt(n: i128) -> i128 {
    let mut r = (n as f64).sqrt() as i128;
    while r * r > n {
        r -= 1;
    }
    while (r + 1) * (r + 1) <= n {
        r += 1;
    }
    r
}

// Explicit palette: all sets of M pairs containing one of size d_D.  A pair is (size, 4z.w >= 0, side).
fn point<const D: usize>(g: &V<D>, m: usize) -> Vec<Vec<(i64, i64, i64)>> {
    let d = pal(g);
    let top = d[D - 1];
    let is = |x: i64| d.binary_search(&x).is_ok();
    let mut cand: Vec<(i64, i64, i64)> = Vec::new();
    let mut dd: Vec<i128> = Vec::new(); // S_z S_w - (4 z.w)^2 = (4 z x w)^2
    for s in d {
        for a in d {
            let b2 = top + s - 2 * a;
            if b2 % 2 != 0 || b2 / 2 < a || b2 / 2 >= top || !is(b2 / 2) {
                continue;
            }
            let h = b2 / 2 - a;
            let q = top as i128 * s as i128 - h as i128 * h as i128;
            if q < 0 {
                continue;
            }
            for side in if h != 0 && q != 0 { vec![1, -1] } else { vec![1] } {
                cand.push((s, h, side));
                dd.push(q);
            }
        }
    }
    let n = cand.len();
    let mut out = Vec::new();
    if n < m - 1 {
        return out;
    }
    let mut adj = vec![0u128; n];
    for i in 0..n {
        for j in 0..i {
            let (x, y) = (cand[i], cand[j]);
            let p = dd[i].checked_mul(dd[j]).unwrap();
            let r = isqrt(p);
            let num = x.1 as i128 * y.1 as i128 + (x.2 * y.2) as i128 * r;
            if r * r != p || num % top as i128 != 0 {
                continue;
            }
            // 4 w.v = b - a,  2(a+b) = S_w + S_v
            let (e, f) = ((x.0 + y.0) as i128, 2 * (num / top as i128));
            let ok = |v: i128| v > 0 && v % 4 == 0 && is((v / 4) as i64);
            if ok(e - f) && ok(e + f) {
                adj[i] |= 1 << j;
                adj[j] |= 1 << i;
            }
        }
    }
    clique(&adj, full(n), m - 1, &mut Vec::new(), &mut |c| {
        out.push(c.iter().map(|&i| cand[i]).collect());
        false
    });
    out
}

fn sections<const D: usize>(c: &Cone<D>, rels: &[V<D>]) -> HashSet<Cone<D>> {
    let mut o = HashSet::new();
    for r in rels {
        let vals: Vec<i64> = c.iter().map(|x| dot(r, x)).collect();
        if signs(&vals) == (true, true) {
            o.insert(cut(c, &vals));
        }
    }
    o
}

// 6 x polar form of the Gram determinant, at three palettes; l = index pairs of 4z.w, 4z.v, 4w.v
fn polar<const D: usize>(v: [&[i128; D]; 3], l: &[[usize; 2]; 3], s: [usize; 3]) -> i128 {
    let g = |k: usize, i: usize| v[k][l[i][1]] - v[k][l[i][0]];
    let mut o = 0;
    for (i, j, k) in [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)] {
        o += v[i][s[0]] * v[j][s[1]] * v[k][s[2]] + 2 * g(i, 0) * g(j, 1) * g(k, 2)
            - v[i][s[0]] * g(j, 2) * g(k, 2)
            - v[i][s[1]] * g(j, 1) * g(k, 1)
            - v[i][s[2]] * g(j, 0) * g(k, 0);
    }
    o
}

#[derive(Default, Clone, Copy)]
struct Count {
    cells: usize,
    lemma: usize,
    left: usize,
}

// Palettes of V that satisfy no linear relation beyond those valid on V; dim V = 1 or 2.
// Returns the cells that could not be discarded.
fn generic<const D: usize>(c: &Cone<D>, m: usize, depth: usize, st: &mut Count) -> Vec<Vec<[i128; D]>> {
    let zero = |r: &V<D>| c.iter().all(|x| dot(r, x) == 0);
    let mut sol = vec![vec![Vec::new(); D]; D];
    for s in 0..D {
        for t in 0..D {
            for a in 0..D {
                for b in a..D {
                    if zero(&rel(a, b, s, t)) {
                        sol[s][t].push((a, b));
                    }
                }
            }
        }
    }
    let mut cand: Vec<(usize, usize, usize, i128)> = Vec::new(); // size, a, b, side
    for s in 0..D {
        for &(a, b) in &sol[D - 1][s] {
            if b < D - 1 {
                cand.push((s, a, b, 1));
                if a != b {
                    cand.push((s, a, b, -1));
                }
            }
        }
    }
    let n = cand.len();
    let mut left = Vec::new();
    if n < m - 1 {
        return left;
    }
    let mut edges = Vec::new();
    for i in 0..n {
        for j in i + 1..n {
            for &(a, b) in &sol[cand[i].0][cand[j].0] {
                edges.push((i, j, a, b));
                if a != b {
                    edges.push((i, j, b, a));
                }
            }
        }
    }
    let amax = cand.iter().map(|x| x.1).max().unwrap();
    let r: Vec<[i128; D]> = c.iter().map(|x| pal(x).map(|y| y as i128)).collect();
    assert!(depth <= 16 && r.iter().all(|x| x[D - 1] < 1 << 20)); // no i128 overflow
    // (vertices, is the vertex a ray of a segment, depth, live edges)
    let mut stack: Vec<(Vec<[i128; D]>, [bool; 3], usize, Vec<usize>)> = Vec::new();
    let all: Vec<usize> = (0..edges.len()).collect();
    if dim(c) == 1 {
        stack.push((r.clone(), [true, true, false], 0, all));
    } else {
        for i in 0..r.len() {
            for j in i + 1..r.len() {
                for k in j + 1..r.len() {
                    if dim(&[c[i], c[j], c[k]]) == 2 {
                        stack.push((vec![r[i], r[j], r[k]], [false; 3], 0, all.clone()));
                    }
                }
            }
        }
    }
    while let Some((t, end, dp, live)) = stack.pop() {
        st.cells += 1;
        // the lemma is proved for 9 pairs and 8 distances only
        if (D, m) == (8, 9) && t.iter().all(|x| 36 * x[amax] < x[D - 1]) {
            st.lemma += 1;
            continue;
        }
        let q = t.len();
        let mut adj = vec![0u128; n];
        let mut keep = Vec::new();
        for &e in &live {
            let (i, j, a, b) = edges[e];
            let (x, y) = (cand[i], cand[j]);
            let l = [[x.1, x.2], [y.1, y.2], [a, b]];
            // can the cubic vanish in the cell?  (an end of the segment is not a palette)
            let (mut p, mut ng, mut z) = (false, false, false);
            // can S_z (4w.v) - (4z.w)(4z.v) have the sign of side * side'?
            let (mut good, mut bad, mut zz) = (false, false, false);
            let g = |k: usize, i: usize| t[k][l[i][1]] - t[k][l[i][0]];
            for u in 0..q {
                for v in u..q {
                    for w in v..q {
                        let f = polar([&t[u], &t[v], &t[w]], &l, [D - 1, x.0, y.0]);
                        p |= f > 0;
                        ng |= f < 0;
                        z |= f == 0 && u == w && !end[u];
                    }
                    let h = t[u][D - 1] * g(v, 2) + t[v][D - 1] * g(u, 2) - g(u, 0) * g(v, 1) - g(v, 0) * g(u, 1);
                    let h = h * x.3 * y.3;
                    good |= h > 0;
                    bad |= h < 0;
                    zz |= h == 0 && u == v && !end[u];
                }
            }
            if (p != ng && !z) || (bad && !good && !zz) {
                continue;
            }
            keep.push(e);
            adj[i] |= 1 << j;
            adj[j] |= 1 << i;
        }
        if !clique(&adj, full(n), m - 1, &mut Vec::new(), &mut |_| true) {
            continue;
        }
        if dp == depth {
            st.left += 1;
            left.push(t);
            continue;
        }
        let mid = |i: usize, j: usize| {
            let mut o = t[i];
            for k in 0..D {
                o[k] += t[j][k];
            }
            o
        };
        if q == 2 {
            stack.push((vec![mid(0, 0), mid(0, 1)], [end[0], false, false], dp + 1, keep.clone()));
            stack.push((vec![mid(0, 1), mid(1, 1)], [false, end[1], false], dp + 1, keep));
        } else {
            for w in [[(0, 0), (0, 1), (0, 2)], [(0, 1), (1, 1), (1, 2)], [(0, 2), (1, 2), (2, 2)], [(0, 1), (1, 2), (0, 2)]] {
                stack.push((w.iter().map(|&(i, j)| mid(i, j)).collect(), [false; 3], dp + 1, keep.clone()));
            }
        }
    }
    left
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

fn run<const D: usize>(m: usize, nt: usize, depth: usize) {
    let t0 = Instant::now();
    let mut st = Vec::new();
    structures(D, 0, m, &mut vec![0; D], &mut st);
    let flats: Mutex<Vec<HashSet<Cone<D>>>> = Mutex::new(vec![HashSet::new(); D]);
    let nodes = AtomicUsize::new(0);
    par(nt, &st, |mu| {
        let r: Vec<usize> = (0..D).filter(|&s| mu[s] > 0).collect();
        let mut req = Vec::new();
        for (x, &s) in r.iter().enumerate() {
            if mu[s] >= 2 {
                req.push(requirement::<D>(s, s, mu[s] - 1));
            }
            for &t in &r[x + 1..] {
                req.push(requirement::<D>(s, t, mu[s].max(mu[t])));
            }
        }
        let mut c0: Cone<D> = (0..D).map(|i| std::array::from_fn(|j| (i == j) as i64)).collect();
        c0.sort();
        let (mut seen, mut leaves) = (HashSet::new(), HashSet::new());
        dfs(c0, &req, &mut seen, &mut leaves);
        nodes.fetch_add(seen.len(), Ordering::Relaxed);
        let mut g = flats.lock().unwrap();
        for c in leaves {
            g[dim(&c)].insert(c);
        }
    });
    let mut flats = flats.into_inner().unwrap();
    let sizes: Vec<usize> = flats.iter().map(|x| x.len()).collect();
    println!("D={D} M={m}: multiplicity vectors {}, nodes {}, flats by dimension {:?}", st.len(), nodes.into_inner(), sizes);

    let mut rels: Vec<V<D>> = Vec::new();
    for a in 0..D {
        for b in a..D {
            for s in 0..D {
                for t in s..D {
                    rels.push(rel(a, b, s, t));
                }
            }
        }
    }
    rels.sort();
    rels.dedup();
    let mut undecided = 0;
    for e in (1..D).rev() {
        let cur: Vec<Cone<D>> = flats[e].drain().collect();
        if cur.is_empty() {
            continue;
        }
        let lower: Mutex<Vec<HashSet<Cone<D>>>> = Mutex::new(vec![HashSet::new(); D]);
        let total = Mutex::new(Count::default());
        par(nt, &cur, |c| {
            let s = sections(c, &rels);
            {
                let mut g = lower.lock().unwrap();
                for x in s {
                    g[dim(&x)].insert(x);
                }
            }
            let mut k = Count::default();
            if e > 2 {
                k.left = 1;
                println!("  UNDECIDED: generic part of a flat of dimension {e}");
            } else {
                let l = generic(c, m, depth, &mut k);
                if !l.is_empty() {
                    let x = &l[0][0];
                    let near: Vec<f64> = x.iter().map(|y| (*y as f64 / x[D - 1] as f64 * 1e5).round() / 1e5).collect();
                    println!("  UNDECIDED: {} cells of dimension {e}, near {:?}", l.len(), near);
                }
            }
            let mut g = total.lock().unwrap();
            g.cells += k.cells;
            g.lemma += k.lemma;
            g.left += k.left;
        });
        let k = total.into_inner().unwrap();
        undecided += k.left;
        println!("dimension {e}: {} flats, {} cells, {} by the two-cluster lemma, {} undecided", cur.len(), k.cells, k.lemma, k.left);
        for (i, s) in lower.into_inner().unwrap().into_iter().enumerate() {
            flats[i].extend(s);
        }
    }
    let pts: Vec<Cone<D>> = flats[0].drain().collect();
    let found = Mutex::new(BTreeMap::new());
    par(nt, &pts, |c| {
        let r = point(&c[0], m);
        if !r.is_empty() {
            found.lock().unwrap().insert(pal(&c[0]), r);
        }
    });
    let found = found.into_inner().unwrap();
    println!("dimension 0: {} palettes, {} with a configuration", pts.len(), found.len());
    for (p, c) in &found {
        println!("  FOUND palette {:?}, {} configuration(s), first (size, 4z.w, side): {:?}", p, c.len(), c[0]);
    }
    println!("undecided cells: {undecided}");
    eprintln!("time {:.1}s", t0.elapsed().as_secs_f64());
}

fn main() {
    let a: Vec<usize> = std::env::args().skip(1).map(|x| x.parse().expect("integer arguments")).collect();
    assert!(a.len() >= 2, "usage: central_symmetry D M [threads] [depth]");
    let (d, m) = (a[0], a[1]);
    let nt = *a.get(2).unwrap_or(&8);
    let depth = *a.get(3).unwrap_or(&12);
    match d {
        3 => run::<3>(m, nt, depth),
        4 => run::<4>(m, nt, depth),
        5 => run::<5>(m, nt, depth),
        6 => run::<6>(m, nt, depth),
        7 => run::<7>(m, nt, depth),
        8 => run::<8>(m, nt, depth),
        9 => run::<9>(m, nt, depth),
        _ => panic!("D must be 3..9"),
    }
}
