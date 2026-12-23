// seed_search.rs - 18 points with at most 8 distances, no symmetry assumed (see N18_GENERAL_1082.md).
// NUMERICAL: double precision and random starts.  Evidence and size estimates, not a proof.
//
//   seed_search gen D NMAX GP STARTS THREADS OUT
//       edge-colour patterns of 4..NMAX (<= 7) points with at most D distances, grown point by point;
//       a pattern is kept if it has a real realization with distinct lengths (GP = 1: no three
//       collinear).  Writes OUT/L{n}.txt: pattern, dimension of the family, GP flag, coordinates.
//       SEED=k in the environment changes the random starts.
//   seed_search ext FILE N D TARGET THREADS
//       extends the rigid N-point seeds of FILE to TARGET points with at most D distances.
//   seed_search flex FILE N D TARGET THREADS [STEP] [STARTS]
//       follows the one-parameter seeds and extends them wherever TARGET points may fit.
use std::collections::{HashMap, HashSet};
use std::hash::{BuildHasherDefault, Hasher};
use std::io::Write;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;
use std::time::Instant;

#[derive(Default)]
pub struct H(u64);
impl Hasher for H {
    fn finish(&self) -> u64 { self.0 }
    fn write(&mut self, _: &[u8]) { unreachable!() }
    fn write_u64(&mut self, x: u64) { let y = x.wrapping_mul(0x9E3779B97F4A7C15); self.0 = y ^ (y >> 29); }
}
type Set = HashSet<u64, BuildHasherDefault<H>>;

pub fn ei(i: usize, j: usize) -> usize { let (i, j) = if i < j { (i, j) } else { (j, i) }; j * (j - 1) / 2 + i }
pub fn ne(n: usize) -> usize { n * (n - 1) / 2 }

// first-appearance relabelling, 3 bits per edge (n <= 7)
fn code(it: impl Iterator<Item = u8>) -> u64 {
    let mut m = [9u8; 10]; let mut k = 0; let mut c = 1u64;
    for x in it { if m[x as usize] == 9 { m[x as usize] = k; k += 1; } c = c << 3 | m[x as usize] as u64; }
    c
}
fn decode(c: u64, n: usize) -> Vec<u8> { let e = ne(n); (0..e).map(|i| (c >> (3 * (e - 1 - i)) & 7) as u8).collect() }
fn perms(n: usize) -> Vec<Vec<usize>> {
    if n == 0 { return vec![vec![]]; }
    let mut o = vec![];
    for p in perms(n - 1) { for i in 0..n { let mut q = p.clone(); q.insert(i, n - 1); o.push(q); } }
    o
}
fn perm_code(p: &[u8], q: &[usize]) -> u64 {
    let n = q.len();
    code((1..n).flat_map(move |j| (0..j).map(move |i| (i, j))).map(|(i, j)| p[ei(q[i], q[j])]))
}

pub struct Rng(pub u64);
impl Rng {
    pub fn f(&mut self) -> f64 { self.0 ^= self.0 << 13; self.0 ^= self.0 >> 7; self.0 ^= self.0 << 17; (self.0 >> 11) as f64 / (1u64 << 53) as f64 }
    fn g(&mut self) -> f64 { (-2.0 * (1.0 - self.f()).ln()).sqrt() * (6.283185307179586 * self.f()).cos() }
}

fn seed() -> u64 { std::env::var("SEED").map_or(88172645463325252, |s| s.parse::<u64>().unwrap() * 0x2545F4914F6CDD1D | 1) }
const M: usize = 16;
// Levenberg-Marquardt for "edges of one colour have equal length"; returns points with sum |e|^2 = #edges
fn lm(n: usize, pat: &[u8], nc: usize, rng: &mut Rng) -> Option<[f64; M]> {
    let d = 2 * n; let e = ne(n);
    let mut x = [0.0; M];
    for i in 0..d { x[i] = rng.g(); }
    let mut edges = [(0usize, 0usize, 0usize); 28];
    let mut cnt = [0.0f64; 8];
    for j in 1..n { for i in 0..j { let k = ei(i, j); edges[k] = (2 * i, 2 * j, pat[k] as usize); cnt[pat[k] as usize] += 1.0; } }
    let norm = |x: &mut [f64; M]| {
        let (mut a, mut b) = (0.0, 0.0);
        for i in 0..n { a += x[2 * i]; b += x[2 * i + 1]; }
        a /= n as f64; b /= n as f64;
        let mut s = 0.0;
        for i in 0..n { x[2 * i] -= a; x[2 * i + 1] -= b; s += x[2 * i].powi(2) + x[2 * i + 1].powi(2); }
        let f = (e as f64 / (s * n as f64)).sqrt();
        for i in 0..d { x[i] *= f; }
    };
    let res = |x: &[f64; M], r: &mut [f64; 28]| -> f64 {
        let mut m = [0.0; 8];
        for k in 0..e { let (i, j, c) = edges[k]; r[k] = (x[i] - x[j]).powi(2) + (x[i + 1] - x[j + 1]).powi(2); m[c] += r[k]; }
        let mut f = 0.0;
        for k in 0..e { let c = edges[k].2; r[k] -= m[c] / cnt[c]; f += r[k] * r[k]; }
        f
    };
    norm(&mut x);
    let mut r = [0.0; 28];
    let mut f = res(&x, &mut r);
    let mut la = 0.1;
    for it in 0..120 {
        if f < 1e-26 { return Some(x); }
        if it == 40 && f > 1e-3 || it == 70 && f > 1e-8 { return None; }
        let mut a = [[0.0f64; M]; M]; let mut g = [0.0f64; M]; let mut bar = [[0.0f64; M]; 8];
        for k in 0..e {
            let (i, j, c) = edges[k];
            let (u, v) = (2.0 * (x[i] - x[j]), 2.0 * (x[i + 1] - x[j + 1]));
            let id = [i, i + 1, j, j + 1]; let va = [u, v, -u, -v];
            for p in 0..4 { g[id[p]] += va[p] * r[k]; bar[c][id[p]] += va[p]; for q in 0..4 { a[id[p]][id[q]] += va[p] * va[q]; } }
        }
        for c in 0..nc { for p in 0..d { let w = bar[c][p] / cnt[c]; if w != 0.0 { for q in 0..=p { a[p][q] -= w * bar[c][q]; } } } }
        for p in 0..d { for q in 0..=p { a[p][q] += x[p] * x[q]; } }
        let mut ok = false;
        for _ in 0..8 {
            let mut l = [[0.0f64; M]; M]; let mut y = [0.0f64; M]; let mut bad = false;
            for p in 0..d {
                for q in 0..=p {
                    let mut s = a[p][q]; if p == q { s += la; }
                    for t in 0..q { s -= l[p][t] * l[q][t]; }
                    if p == q { if s <= 0.0 { bad = true; break; } l[p][p] = s.sqrt(); } else { l[p][q] = s / l[q][q]; }
                }
                if bad { break; }
                let mut s = -g[p]; for t in 0..p { s -= l[p][t] * y[t]; } y[p] = s / l[p][p];
            }
            if !bad {
                for p in (0..d).rev() { let mut s = y[p]; for t in p + 1..d { s -= l[t][p] * y[t]; } y[p] = s / l[p][p]; }
                let mut z = x; for p in 0..d { z[p] += y[p]; }
                norm(&mut z);
                let mut r2 = [0.0; 28]; let f2 = res(&z, &mut r2);
                if f2 < f { x = z; r = r2; f = f2; la = (la * 0.15).max(1e-14); ok = true; break; }
            }
            la = (la * 6.0).max(1e-12);
        }
        if !ok { return if f < 1e-24 { Some(x) } else { None }; }
    }
    None
}

#[derive(Clone)]
pub struct Sol { pub x: Vec<f64>, pub s: Vec<f64>, pub dim: usize, pub gp: bool }

fn dimension(n: usize, pat: &[u8], nc: usize, x: &[f64]) -> usize {
    let d = 2 * n; let mut rows: Vec<Vec<f64>> = vec![];
    let mut first: Vec<Option<Vec<f64>>> = vec![None; nc];
    for j in 1..n { for i in 0..j {
        let mut g = vec![0.0; d];
        let (u, v) = (x[2 * i] - x[2 * j], x[2 * i + 1] - x[2 * j + 1]);
        g[2 * i] = u; g[2 * i + 1] = v; g[2 * j] = -u; g[2 * j + 1] = -v;
        let c = pat[ei(i, j)] as usize;
        match &first[c] { None => first[c] = Some(g), Some(h) => rows.push(g.iter().zip(h).map(|(a, b)| a - b).collect()) }
    } }
    let mut rank = 0;
    loop {
        let (mut b, mut bi) = (1e-5, usize::MAX);
        for (i, r) in rows.iter().enumerate() { let s = r.iter().map(|a| a * a).sum::<f64>().sqrt(); if s > b { b = s; bi = i; } }
        if bi == usize::MAX { break; }
        rank += 1;
        let p: Vec<f64> = rows.swap_remove(bi).iter().map(|a| a / b).collect();
        for r in rows.iter_mut() { let t: f64 = r.iter().zip(&p).map(|(a, b)| a * b).sum(); for (a, b) in r.iter_mut().zip(&p) { *a -= t * b; } }
    }
    d - 4 - rank
}

// real solutions with distinct nonzero lengths (gp: no three collinear)
fn solve(n: usize, pat: &[u8], gp: bool, starts: usize, first_only: bool, rng: &mut Rng) -> Vec<Sol> {
    let nc = *pat.iter().max().unwrap() as usize + 1;
    let mut o: Vec<Sol> = vec![]; let mut last = 0;
    for it in 0..starts {
        if !o.is_empty() && it > 3 * last + 40 { break; }
        let Some(x) = lm(n, pat, nc, rng) else { continue };
        let mut s = vec![0.0; nc];
        for j in 1..n { for i in 0..j { s[pat[ei(i, j)] as usize] = (x[2 * i] - x[2 * j]).powi(2) + (x[2 * i + 1] - x[2 * j + 1]).powi(2); } }
        let mut t = s.clone(); t.sort_by(|a, b| a.partial_cmp(b).unwrap());
        if t[0] < 2e-3 || t.windows(2).any(|w| w[1] - w[0] < 2e-4) { continue; }
        let mut g = true;
        for k in 2..n { for j in 1..k { for i in 0..j {
            let a = (x[2 * j] - x[2 * i]) * (x[2 * k + 1] - x[2 * i + 1]) - (x[2 * j + 1] - x[2 * i + 1]) * (x[2 * k] - x[2 * i]);
            if a.abs() < 2e-4 { g = false; }
        } } }
        if gp && !g { continue; }
        if o.iter().any(|q| q.s.iter().zip(&s).all(|(a, b)| (a - b).abs() < 1e-6)) { continue; }
        let dim = dimension(n, pat, nc, &x[..2 * n]);
        last = it;
        if dim > 0 && o.iter().any(|q| q.dim >= dim && q.gp == g) { continue; }
        o.push(Sol { x: x[..2 * n].to_vec(), s, dim, gp: g });
        if first_only { break; }
    }
    o
}

fn par<T: Send, R: Send>(items: Vec<T>, nt: usize, f: impl Fn(&T, &mut Rng) -> R + Sync) -> Vec<(T, R)> where T: Sync {
    let next = AtomicUsize::new(0); let out = Mutex::new(Vec::new());
    std::thread::scope(|sc| { for t in 0..nt { let (next, out, items, f) = (&next, &out, &items, &f); sc.spawn(move || {
        let mut rng = Rng(seed() ^ (t as u64 + 1) * 0x9E3779B97F4A7C15); let mut loc = vec![];
        loop { let i = next.fetch_add(1, Ordering::Relaxed); if i >= items.len() { break; } loc.push((i, f(&items[i], &mut rng))); }
        out.lock().unwrap().extend(loc);
    }); } });
    let mut v = out.into_inner().unwrap(); v.sort_by_key(|x: &(usize, R)| x.0);
    items.into_iter().zip(v.into_iter().map(|x| x.1)).collect()
}

fn extend(n: usize, parents: &[u64], tables: &HashMap<usize, Set>, dmax: u8, gp: bool, nt: usize) -> Vec<u64> {
    let ps = perms(n);
    let res = par(parents.to_vec(), nt, |&c, _| {
        let mut full = decode(c, n - 1); full.resize(ne(n), 0);
        let k = *full[..ne(n - 1)].iter().max().unwrap() + 1;
        let mut out = HashSet::new();
        rec(n, 0, k, &mut full, tables, dmax, gp, &mut |p| { out.insert(ps.iter().map(|q| perm_code(p, q)).min().unwrap()); });
        out
    });
    let mut all: HashSet<u64> = HashSet::new();
    for (_, s) in res { all.extend(s); }
    let mut v: Vec<u64> = all.into_iter().collect(); v.sort(); v
}
fn rec(n: usize, t: usize, k: u8, p: &mut Vec<u8>, tb: &HashMap<usize, Set>, dmax: u8, gp: bool, f: &mut impl FnMut(&Vec<u8>)) {
    let w = n - 1;
    if t == w {
        for del in 0..n - 1 {
            let idx: Vec<usize> = (0..n).filter(|&i| i != del).collect();
            if n - 1 >= 4 && !tb[&(n - 1)].contains(&perm_code(p, &idx)) { return; }
        }
        f(p); return;
    }
    for c in 0..=k.min(dmax - 1) {
        p[ei(t, w)] = c;
        // two circles meet twice; a bisector holds at most two points (gp)
        if t >= 1 {
            let mut bad = false;
            for a in 0..t {
                let mut same = 0; let ca = p[ei(a, w)];
                for z in 0..w { if z != a && z != t && p[ei(z, a)] == ca && p[ei(z, t)] == c { same += 1; } }
                if same >= 2 { bad = true; break; }
                if gp && ca == c { let mut iso = 0; for z in 0..w { if z != a && z != t && p[ei(z, a)] == p[ei(z, t)] { iso += 1; } } if iso >= 2 { bad = true; break; } }
            }
            if bad { continue; }
        }
        if t + 2 >= 4 && t + 2 < n {
            let mut idx: Vec<usize> = (0..=t).collect(); idx.push(w);
            if !tb[&(t + 2)].contains(&perm_code(p, &idx)) { continue; }
        }
        rec(n, t + 1, k.max(c + 1), p, tb, dmax, gp, f);
    }
}

fn gen(d: u8, nmax: usize, gp: bool, starts: usize, nt: usize, out: &str) {
    std::fs::create_dir_all(out).unwrap();
    let mut tables: HashMap<usize, Set> = HashMap::new();
    let mut parents: Vec<u64> = { // triangles
        let mut v = vec![code([0, 0, 0].into_iter()), code([0, 0, 1].into_iter()), code([0, 1, 2].into_iter())]; v.sort(); v };
    for n in 4..=nmax {
        let t0 = Instant::now();
        let cand = extend(n, &parents, &tables, d, gp, nt);
        let t1 = t0.elapsed().as_secs_f64(); let nc = cand.len(); println!("n={n}: {nc} candidates in {t1:.1}s");
        let res = par(cand, nt, |&c, rng| solve(n, &decode(c, n), gp, starts, false, rng));
        let ps = perms(n);
        let kept: Vec<(u64, Vec<Sol>)> = res.into_iter().filter(|x| !x.1.is_empty()).collect();
        // configurations up to similarity
        let mut cnt: HashMap<(usize, usize), usize> = HashMap::new();
        for (c, so) in &kept {
            let p = decode(*c, n); let k = *p.iter().max().unwrap() as usize + 1;
            let mut aut: Vec<Vec<usize>> = vec![];
            for q in &ps { if perm_code(&p, q) == *c { let mut m = vec![0; k]; for j in 1..n { for i in 0..j { m[p[ei(i, j)] as usize] = p[ei(q[i], q[j])] as usize; } } if !aut.contains(&m) { aut.push(m); } } }
            let mut reps: Vec<&Sol> = vec![];
            for s in so { if s.dim > 0 { *cnt.entry((k, s.dim)).or_default() += 1; continue; }
                if !reps.iter().any(|r| aut.iter().any(|m| (0..k).all(|i| (r.s[m[i]] - s.s[i]).abs() < 1e-6))) { reps.push(s); } }
            *cnt.entry((k, 0)).or_default() += reps.len();
        }
        let mut c: Vec<_> = cnt.into_iter().collect(); c.sort();
        println!("n={n}: candidates {nc} ({t1:.1}s), kept patterns {}, (distances, dim): sets {:?}, {:.1}s", kept.len(), c, t0.elapsed().as_secs_f64());
        let mut f = std::io::BufWriter::new(std::fs::File::create(format!("{out}/L{n}.txt")).unwrap());
        for (c, so) in &kept { for s in so { write!(f, "{c} {} {}", s.dim, s.gp as u8).unwrap(); for v in &s.x { write!(f, " {v:.17e}").unwrap(); } writeln!(f).unwrap(); } }
        parents = kept.iter().map(|x| x.0).collect();
        if n < nmax { let mut t = Set::default(); for c in &parents { let p = decode(*c, n); for q in &ps { t.insert(perm_code(&p, q)); } } tables.insert(n, t); }
    }
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let u = |i: usize| a[i].parse::<usize>().unwrap();
    match a[1].as_str() {
        "gen" => gen(u(2) as u8, u(3), u(4) == 1, u(5), u(6), &a[7]),
        "ext" => ext::run(&a[2..]),
        "flex" => flex::run(&a[2..]),
        _ => panic!(),
    }
}

// Every further point lies on two of the curves: circles about seed points with the old radii,
// perpendicular bisectors of two seed points (up to two points on a symmetry axis can escape).
mod ext {
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};
use std::sync::Mutex;
use std::time::Instant;

const EPS: f64 = 1e-7;
pub type Pt = (f64, f64);
pub fn d2(a: Pt, b: Pt) -> f64 { (a.0 - b.0).powi(2) + (a.1 - b.1).powi(2) }

pub struct Cand { pub p: Pt, pub new: Vec<f64> }

// |p|^2 + a x + b y + c = 0 (k=1) or line (k=0)
pub type Cu = [f64; 4];
pub fn meet(u: &Cu, v: &Cu, f: &mut impl FnMut(Pt)) {
    let (u, v) = if u[0] == 0.0 { (v, u) } else { (u, v) };
    // line: v - u*v0
    let l = [v[1] - u[1] * v[0], v[2] - u[2] * v[0], v[3] - u[3] * v[0]];
    let n = l[0] * l[0] + l[1] * l[1];
    if n < 1e-18 { return; }
    let p0 = (-l[0] * l[2] / n, -l[1] * l[2] / n);
    if u[0] == 0.0 {
        let det = u[1] * l[1] - u[2] * l[0];
        if det.abs() < 1e-12 { return; }
        f(((-u[3] * l[1] + u[2] * l[2]) / det, (-u[1] * l[2] + u[3] * l[0]) / det));
        return;
    }
    let dir = (-l[1], l[0]);
    // |p0 + t dir|^2 + a x + b y + c
    let a = n;
    let b = 2.0 * (p0.0 * dir.0 + p0.1 * dir.1) + u[1] * dir.0 + u[2] * dir.1;
    let c = p0.0 * p0.0 + p0.1 * p0.1 + u[1] * p0.0 + u[2] * p0.1 + u[3];
    let disc = b * b - 4.0 * a * c;
    let sc = b * b + (4.0 * a * c).abs() + 1e-300;
    if disc < -1e-9 * sc { return; }
    let s = disc.max(0.0).sqrt();
    f((p0.0 + (-b + s) / (2.0 * a) * dir.0, p0.1 + (-b + s) / (2.0 * a) * dir.1));
    f((p0.0 + (-b - s) / (2.0 * a) * dir.0, p0.1 + (-b - s) / (2.0 * a) * dir.1));
}

pub fn hs(v: &[f64], x: f64, e: f64) -> bool { v.iter().any(|&y| (x - y).abs() < e) }
pub fn has(v: &[f64], x: f64) -> bool { hs(v, x, EPS) }
fn col(a: Pt, b: Pt, c: Pt) -> bool { ((b.0 - a.0) * (c.1 - a.1) - (b.1 - a.1) * (c.0 - a.0)).abs() < 1e-6 }

struct S<'a> { c: &'a [Cand], dd: Vec<f64>, isnew: Vec<bool>, bad: Vec<Vec<u64>>, w: usize, b: usize, need: usize, nodes: u64, best: usize, bestset: Vec<usize>, limit: u64, eps: f64 }
impl S<'_> {
    fn go(&mut self, ch: &mut Vec<usize>, cand: &[usize], new: &[f64]) {
        self.nodes += 1;
        if ch.len() > self.best { self.best = ch.len(); self.bestset = ch.clone(); }
        if ch.len() >= self.need || self.nodes > self.limit { return; }
        let n = self.c.len();
        for (k, &q) in cand.iter().enumerate() {
            if ch.len() + cand.len() - k < self.need { return; }
            let mut nw = new.to_vec();
            for &x in &self.c[q].new { if !hs(&nw, x, self.eps) { nw.push(x); } }
            for &r in ch.iter() { if self.isnew[q * n + r] { let x = self.dd[q * n + r]; if !hs(&nw, x, self.eps) { nw.push(x); } } }
            if nw.len() > self.b { continue; }
            let nx: Vec<usize> = cand[k + 1..].iter().copied().filter(|&r| {
                if ch.iter().any(|&t| { let m = &self.bad[t * n + q]; m[r / 64] >> (r % 64) & 1 == 1 }) { return false; }
                let mut e = 0; let mut ex = [0.0; 8];
                for &x in self.c[r].new.iter().chain(if self.isnew[q * n + r] { Some(&self.dd[q * n + r]) } else { None }) {
                    if !hs(&nw, x, self.eps) && !hs(&ex[..e], x, self.eps) { ex[e] = x; e += 1; if nw.len() + e > self.b { return false; } }
                }
                true
            }).collect();
            ch.push(q);
            self.go(ch, &nx, &nw);
            ch.pop();
            if self.best >= self.need { return; }
        }
    }
}

pub fn curves(pts: &[Pt], old: &[f64]) -> Vec<Cu> {
    let mut cu: Vec<Cu> = vec![];
    for p in pts { for r in old { cu.push([1.0, -2.0 * p.0, -2.0 * p.1, p.0 * p.0 + p.1 * p.1 - r]); } }
    for i in 0..pts.len() { for j in 0..i {
        let (p, q) = (pts[i], pts[j]);
        cu.push([0.0, 2.0 * (q.0 - p.0), 2.0 * (q.1 - p.1), p.0 * p.0 + p.1 * p.1 - q.0 * q.0 - q.1 * q.1]);
    } }
    cu
}

pub fn extend(pts: &[Pt], dmax: usize, target: usize, limit: u64) -> (usize, usize, u64, Vec<Pt>) {
    let k = pts.len();
    let mut old: Vec<f64> = vec![];
    for i in 0..k { for j in 0..i { let x = d2(pts[i], pts[j]); if !has(&old, x) { old.push(x); } } }
    if old.len() > dmax { return (0, 0, 0, vec![]); }
    let b = dmax - old.len();
    let cu = curves(pts, &old);
    let mut c: Vec<Cand> = vec![];
    let mut seen: std::collections::HashSet<(i64, i64)> = Default::default();
    for i in 0..cu.len() { for j in 0..i {
        meet(&cu[i], &cu[j], &mut |q| {
            let mut new = [0.0; 8]; let mut e = 0;
            for p in pts {
                let x = d2(*p, q);
                if x < 1e-6 || x.is_nan() { return; }
                if !has(&old, x) && !has(&new[..e], x) { if e == b { return; } new[e] = x; e += 1; }
            }
            let key = ((q.0 * 1e5).round() as i64, (q.1 * 1e5).round() as i64);
            for dx in -1..=1 { for dy in -1..=1 { if seen.contains(&(key.0 + dx, key.1 + dy)) { return; } } }
            for i in 0..k { for j in 0..i { if col(pts[i], pts[j], q) { return; } } }
            seen.insert(key);
            c.push(Cand { p: q, new: new[..e].to_vec() });
        });
    } }
    let n = c.len();
    if k + n < target { return (n, k, 0, vec![]); }
    search(pts, &old, c, b, target, limit, EPS)
}

pub fn search(pts: &[Pt], old: &[f64], mut c: Vec<Cand>, b: usize, target: usize, limit: u64, eps: f64) -> (usize, usize, u64, Vec<Pt>) {
    let k = pts.len(); let n = c.len();
    // points usable with few new distances first
    c.sort_by_key(|x| std::cmp::Reverse(x.new.len()));
    let w = n / 64 + 1;
    let mut dd = vec![0.0; n * n]; let mut isnew = vec![false; n * n];
    // adjacency and iterated degree pruning
    let mut adj = vec![vec![false; n]; n];
    for i in 0..n { for j in 0..i {
        let x = d2(c[i].p, c[j].p); let nw = !hs(old, x, eps);
        dd[i * n + j] = x; dd[j * n + i] = x; isnew[i * n + j] = nw; isnew[j * n + i] = nw;
        let mut u = c[i].new.clone();
        for &y in &c[j].new { if !hs(&u, y, eps) { u.push(y); } }
        if nw && !hs(&u, x, eps) { u.push(x); }
        let ok = u.len() <= b && !pts.iter().any(|p| col(*p, c[i].p, c[j].p));
        adj[i][j] = ok; adj[j][i] = ok;
    } }
    let mut alive = vec![true; n];
    loop {
        let mut ch = false;
        for i in 0..n { if alive[i] && (0..n).filter(|&j| alive[j] && adj[i][j]).count() + 1 + k < target { alive[i] = false; ch = true; } }
        if !ch { break; }
    }
    let live: Vec<usize> = (0..n).filter(|&i| alive[i]).collect();
    if live.len() + k < target { return (n, k, 0, vec![]); }
    let mut bad = vec![vec![0u64; w]; n * n];
    for &i in &live { for &j in &live { if i != j { for r in 0..n { if !adj[i][r] || !adj[j][r] || col(c[i].p, c[j].p, c[r].p) { bad[i * n + j][r / 64] |= 1 << (r % 64); } } } } }
    let mut s = S { c: &c, dd, isnew, bad, w, b, need: target - k, nodes: 0, best: 0, bestset: vec![], limit, eps };
    let _ = s.w;
    // first level by hand so that pairs are checked with adj
    let mut order = live.clone();
    while !order.is_empty() && order.len() + k >= target {
        let q = order.remove(0);
        let nx: Vec<usize> = order.iter().copied().filter(|&r| adj[q][r]).collect();
        if nx.len() + 1 + k < target { continue; }
        let nw = c[q].new.clone();
        s.go(&mut vec![q], &nx, &nw);
        if s.best + k >= target || s.nodes > limit { break; }
    }
    let set = s.bestset.iter().map(|&i| c[i].p).collect();
    (n, k + s.best, s.nodes, set)
}

// how many points lie on one circle, and the smallest N for which they are vertices of a regular N-gon
pub fn describe(p: &[Pt]) -> String {
    let n = p.len();
    let (mut best, mut cen) = (0, (0.0, 0.0));
    for t in 0..n - 2 {
        let (a, b, c) = (p[t], p[t + 1], p[t + 2]);
        let (u, v) = ((b.0 - a.0, b.1 - a.1), (c.0 - a.0, c.1 - a.1));
        let (l, m, det) = (u.0 * u.0 + u.1 * u.1, v.0 * v.0 + v.1 * v.1, 2.0 * (u.0 * v.1 - u.1 * v.0));
        let o = (a.0 + (l * v.1 - m * u.1) / det, a.1 + (m * u.0 - l * v.0) / det);
        let r = d2(o, a);
        let k = p.iter().filter(|q| (d2(**q, o) / r - 1.0).abs() < 1e-5).count();
        if k > best { best = k; cen = o; }
    }
    let r = d2(cen, p[0]).max(d2(cen, p[1]));
    let ang: Vec<f64> = p.iter().filter(|q| (d2(**q, cen) / r - 1.0).abs() < 1e-5).map(|q| (q.1 - cen.1).atan2(q.0 - cen.0) / std::f64::consts::TAU).collect();
    let gon = (3..200).find(|&g| ang.iter().all(|x| { let y = (x - ang[0]) * g as f64; (y - y.round()).abs() < 1e-4 }));
    let centre = p.iter().any(|q| d2(*q, cen) < 1e-6 * r);
    format!("{best} on one circle{}{}", gon.map_or(String::new(), |g| format!(", vertices of the regular {g}-gon")), if centre { ", and its centre" } else { "" })
}

pub fn run(a: &[String]) {
    let (file, n, d, target, nt) = (&a[0], a[1].parse::<usize>().unwrap(), a[2].parse::<usize>().unwrap(), a[3].parse::<usize>().unwrap(), a[4].parse::<usize>().unwrap());
    let skip = a.get(5).map_or(0, |x| x.parse().unwrap()); let step = a.get(6).map_or(1, |x| x.parse().unwrap());
    let txt = std::fs::read_to_string(file).unwrap();
    let mut seeds: Vec<(String, Vec<Pt>)> = vec![]; let mut flex = 0;
    for l in txt.lines().skip(skip).step_by(step) {
        let v: Vec<&str> = l.split(' ').collect();
        if v[1] != "0" { flex += 1; continue; }
        let x: Vec<f64> = v[3..].iter().map(|s| s.parse().unwrap()).collect();
        assert_eq!(x.len(), 2 * n);
        seeds.push((v[0].to_string(), (0..n).map(|i| (x[2 * i], x[2 * i + 1])).collect()));
    }
    let t0 = Instant::now();
    let next = AtomicUsize::new(0); let hist = Mutex::new(std::collections::BTreeMap::<usize, usize>::new());
    let (nodes, cmax, csum, over) = (AtomicU64::new(0), AtomicUsize::new(0), AtomicUsize::new(0), AtomicUsize::new(0));
    let limit = 200_000_000;
    std::thread::scope(|sc| { for _ in 0..nt { sc.spawn(|| loop {
        let i = next.fetch_add(1, Ordering::Relaxed); if i >= seeds.len() { break; }
        let (c, best, nd, set) = extend(&seeds[i].1, d, target, limit);
        nodes.fetch_add(nd, Ordering::Relaxed); cmax.fetch_max(c, Ordering::Relaxed); csum.fetch_add(c, Ordering::Relaxed);
        if nd > limit { over.fetch_add(1, Ordering::Relaxed); println!("LIMIT {}", seeds[i].0); }
        *hist.lock().unwrap().entry(best).or_default() += 1;
        if best >= target {
            let all: Vec<Pt> = seeds[i].1.iter().copied().chain(set).collect();
            println!("FOUND {} points from {}: {}", all.len(), seeds[i].0, describe(&all));
        }
    }); } });
    println!("{} rigid seeds ({} flexible skipped), target {target}: largest set seen (below target only a lower bound) {:?}; candidates mean {:.0} max {}; nodes {}; over limit {}; {:.1}s",
        seeds.len(), flex, hist.lock().unwrap(), csum.load(Ordering::Relaxed) as f64 / seeds.len().max(1) as f64, cmax.load(Ordering::Relaxed), nodes.load(Ordering::Relaxed), over.load(Ordering::Relaxed), t0.elapsed().as_secs_f64());
}
}

// Follow the curve of configurations of a one-parameter seed.  At each step the points that see
// the seed with at most D distances, up to a tolerance larger than the step, are collected; only
// if TARGET points fit loosely are the exact positions refined and extended.
mod flex {
use crate::ext::{curves, d2, describe, extend, meet, search, Cand, Pt};
use crate::{decode, ei, Rng};
use std::collections::{BTreeMap, HashSet};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;

// Gauss-Newton data: orthonormalised rows with right-hand sides
fn basis(mut rows: Vec<(Vec<f64>, f64)>, tol: f64) -> Vec<(Vec<f64>, f64)> {
    let mut o: Vec<(Vec<f64>, f64)> = vec![];
    while !rows.is_empty() {
        let (mut b, mut bi) = (tol, usize::MAX);
        for (i, r) in rows.iter().enumerate() { let s = r.0.iter().map(|a| a * a).sum::<f64>().sqrt(); if s > b { b = s; bi = i; } }
        if bi == usize::MAX { break; }
        let (r, h) = rows.swap_remove(bi);
        let p: Vec<f64> = r.iter().map(|a| a / b).collect(); let h = h / b;
        for r in rows.iter_mut() { let t: f64 = r.0.iter().zip(&p).map(|(a, b)| a * b).sum(); for (a, b) in r.0.iter_mut().zip(&p) { *a -= t * b; } r.1 -= t * h; }
        o.push((p, h));
    }
    o
}
fn system(x: &[f64], pat: &[u8], n: usize) -> (Vec<(Vec<f64>, f64)>, f64) {
    let d = 2 * n; let mut first: Vec<Option<(Vec<f64>, f64)>> = vec![None; 10]; let mut rows = vec![]; let mut m: f64 = 0.0;
    for j in 1..n { for i in 0..j {
        let mut g = vec![0.0; d]; let (u, v) = (x[2 * i] - x[2 * j], x[2 * i + 1] - x[2 * j + 1]);
        g[2 * i] = 2.0 * u; g[2 * i + 1] = 2.0 * v; g[2 * j] = -2.0 * u; g[2 * j + 1] = -2.0 * v;
        let f = u * u + v * v; let c = pat[ei(i, j)] as usize;
        match &first[c] { None => first[c] = Some((g, f)), Some((h, f0)) => { m = m.max((f - f0).abs()); rows.push((g.iter().zip(h).map(|(a, b)| a - b).collect(), f0 - f)); } }
    } }
    let (mut a, mut b, mut c, mut e) = (vec![0.0; d], vec![0.0; d], vec![0.0; d], vec![0.0; d]);
    for i in 0..n { a[2 * i] = 1.0; b[2 * i + 1] = 1.0; c[2 * i] = -x[2 * i + 1]; c[2 * i + 1] = x[2 * i]; e[2 * i] = x[2 * i]; e[2 * i + 1] = x[2 * i + 1]; }
    for r in [a, b, c, e] { rows.push((r, 0.0)); }
    (rows, m)
}
fn newton(x: &mut [f64], pat: &[u8], n: usize) -> bool {
    for _ in 0..30 {
        let (rows, m) = system(x, pat, n);
        if m < 1e-13 { return true; }
        let mut dl = vec![0.0; 2 * n];
        for (p, h) in basis(rows, 1e-6) { for (a, b) in dl.iter_mut().zip(&p) { *a += h * b; } }
        let s = dl.iter().map(|a| a * a).sum::<f64>().sqrt(); if !(s < 0.5) { return false; }
        for (a, b) in x.iter_mut().zip(&dl) { *a += b; }
    }
    system(x, pat, n).1 < 1e-11
}
fn pts(x: &[f64]) -> Vec<Pt> { x.chunks(2).map(|c| (c[0], c[1])).collect() }

fn lens(x: &[f64], pat: &[u8], n: usize) -> Vec<f64> {
    let nc = *pat.iter().max().unwrap() as usize + 1; let mut v = vec![0.0; nc];
    for j in 1..n { for i in 0..j { v[pat[ei(i, j)] as usize] = (x[2 * i] - x[2 * j]).powi(2) + (x[2 * i + 1] - x[2 * j + 1]).powi(2); } }
    v
}
// does the configuration really move inside its pattern?
fn flexible(z: &[f64], pat: &[u8], n: usize) -> bool {
    let b = basis(system(z, pat, n).0, 1e-6);
    if b.len() >= 2 * n { return false; }
    let mut rng = Rng(777); let mut t: Vec<f64> = (0..2 * n).map(|_| rng.f() - 0.5).collect();
    for _ in 0..2 { for (p, _) in &b { let s: f64 = t.iter().zip(p).map(|(a, b)| a * b).sum(); for (a, b) in t.iter_mut().zip(p) { *a -= s * b; } } }
    let s = t.iter().map(|a| a * a).sum::<f64>().sqrt(); if s < 1e-9 { return false; }
    let l0 = lens(z, pat, n); let m = l0.iter().cloned().fold(0.0, f64::max);
    for sg in [0.02, -0.02] {
        let mut y: Vec<f64> = z.iter().zip(&t).map(|(a, b)| a + sg * b / s).collect();
        if !newton(&mut y, pat, n) { continue; }
        let l1 = lens(&y, pat, n); let m1 = l1.iter().cloned().fold(0.0, f64::max);
        if l0.iter().zip(&l1).any(|(a, b)| (a / m - b / m1).abs() > 1e-4) { return true; }
    }
    false
}
fn good(s: &[Pt]) -> bool {
    let n = s.len();
    (0..n).all(|i| (0..i).all(|j| d2(s[i], s[j]) > 1e-4 && (0..j).all(|k| ((s[j].0 - s[i].0) * (s[k].1 - s[i].1) - (s[j].1 - s[i].1) * (s[k].0 - s[i].0)).abs() > 1e-6)))
}

pub struct Out { steps: usize, hits: usize, seeds: Vec<Vec<Pt>>, trail: Vec<Vec<f64>>, why: Vec<&'static str>, loose: usize, maxq: usize, known: HashSet<Vec<u8>>, seen: HashSet<Vec<i64>> }
fn unit(v: &[f64]) -> Vec<f64> { let m = v.iter().cloned().fold(0.0, f64::max); v.iter().map(|a| a / m).collect() }
fn trace(x0: &[f64], pat: &[u8], n: usize, dmax: usize, h: f64, target: usize) -> Out {
    let mut o = Out { steps: 0, hits: 0, seeds: vec![pts(x0)], trail: vec![], why: vec![], loose: 0, maxq: 0, known: HashSet::new(), seen: HashSet::new() };
    'dir: for sg in [1.0, -1.0] {
        let mut x = x0.to_vec(); let mut last: Option<Vec<f64>> = None;
        let mut rng = Rng(12345); let mut why = "long";
        for st in 0..30000 {
            let b = basis(system(&x, pat, n).0, 1e-6);
            let mut t: Vec<f64> = match &last { Some(l) => l.clone(), None => (0..2 * n).map(|_| rng.f() - 0.5).collect() };
            for _ in 0..2 { for (p, _) in &b { let s: f64 = t.iter().zip(p).map(|(a, b)| a * b).sum(); for (a, b) in t.iter_mut().zip(p) { *a -= s * b; } } }
            let s = t.iter().map(|a| a * a).sum::<f64>().sqrt(); if s < 1e-3 { why = "tangent"; break; }
            for a in t.iter_mut() { *a *= if last.is_none() { sg } else { 1.0 } / s; }
            o.steps += 1; o.trail.push(unit(&lens(&x, pat, n)));
            scan(&x, pat, n, dmax, 5.0 * h, target, &mut o);
            for (a, b) in x.iter_mut().zip(&t) { *a += h * b; }
            if !newton(&mut x, pat, n) { why = "newton"; break; }
            last = Some(t);
            let l = lens(&x, pat, n); let mx = l.iter().cloned().fold(0.0, f64::max);
            if l.iter().any(|a| *a < 1e-3 * mx) { why = "merge"; break; }
            if st > 20 { let ds: f64 = x.iter().zip(x0).map(|(a, b)| (a - b).powi(2)).sum(); if ds.sqrt() < h { o.why.push("closed"); break 'dir; } }
        }
        o.why.push(why);
    }
    o
}
fn scan(x: &[f64], pat: &[u8], n: usize, dmax: usize, tol: f64, target: usize, o: &mut Out) {
    let mut moving: Vec<Cand> = vec![]; let mut have: HashSet<Vec<u8>> = HashSet::new();
    let sd = pts(x); let old = lens(x, pat, n); let nc = old.len(); let b = dmax - nc;
    let cu = curves(&sd, &old);
    let near = |v: &[f64], y: f64| -> Option<usize> { let mut k = None; let mut be = tol; for (i, &a) in v.iter().enumerate() { let e = (a - y).abs(); if e < be { be = e; k = Some(i); } } k };
    // loose filter: a TARGET-point set near this parameter shows up as a loose clique
    let mut lc: Vec<Cand> = vec![];
    for i in 0..cu.len() { for j in 0..i { meet(&cu[i], &cu[j], &mut |q| {
        let mut new = [0.0; 8]; let mut e = 0;
        for p in &sd { let y = d2(*p, q); if !(y > 1e-3) || y > 1e3 { return; }
            if near(&old, y).is_none() && near(&new[..e], y).is_none() { if e == b { return; } new[e] = y; e += 1; } }
        if lc.iter().any(|c| d2(c.p, q) < tol * tol * 0.25) { return; }
        lc.push(Cand { p: q, new: new[..e].to_vec() });
    }); } }
    o.maxq = o.maxq.max(lc.len());
    if lc.len() + n < target { return; }
    o.hits += 1;
    let (_, best, nd, _) = search(&sd, &old, lc, b, target, 20_000_000, tol);
    if nd > 20_000_000 { println!("LOOSE LIMIT"); }
    if best < target { return; }
    o.loose += 1;
    for i in 0..cu.len() { for j in 0..i { meet(&cu[i], &cu[j], &mut |q| {
        let mut lab = [0u8; 24]; let mut new = [0.0; 8]; let mut e = 0;
        for (k, p) in sd.iter().enumerate() {
            let y = d2(*p, q); if !(y > 1e-3) || y > 1e3 { return; }
            lab[k] = match near(&old, y) { Some(c) => c as u8, None => match near(&new[..e], y) { Some(c) => (nc + c) as u8, None => { if e == b { return; } new[e] = y; e += 1; (nc + e - 1) as u8 } } };
        }
        if o.known.contains(&lab[..n]) { if have.insert(lab[..n].to_vec()) { moving.push(Cand { p: q, new: new[..e].to_vec() }); } return; }
        let mut p8 = pat.to_vec(); p8.extend_from_slice(&lab[..n]);
        let mut z = x.to_vec(); z.push(q.0); z.push(q.1);
        if !newton(&mut z, &p8, n + 1) { return; }
        let mv: f64 = z[..2 * n].iter().zip(x).map(|(a, b)| (a - b).powi(2)).sum(); if mv.sqrt() > 0.3 { return; }
        let l = lens(&z, &p8, n + 1); let u = unit(&l);
        if u.iter().any(|a| *a < 1e-5) { return; }
        let key: Vec<i64> = u.iter().map(|a| (a * 1e5).round() as i64).chain(lab[..n].iter().map(|a| *a as i64)).collect();
        if o.seen.contains(&key) { return; }
        if flexible(&z, &p8, n + 1) { o.known.insert(lab[..n].to_vec()); if have.insert(lab[..n].to_vec()) { moving.push(Cand { p: q, new: new[..e].to_vec() }); } return; }
        o.seen.insert(key);
        let s2 = pts(&z[..2 * n]); if good(&s2) { o.seeds.push(s2); }
    }); } }
    if n + moving.len() >= target {
        let (_, best, _, _) = search(&sd, &old, moving, b, target, 1_000_000, tol);
        if best >= target { if o.loose <= 2 { println!("LOOSE n={n} target {target} pattern {pat:?} lengths {:.4?}", unit(&old)); } o.seeds.push(sd.clone()); }
    }
}

pub fn run(a: &[String]) {
    let p = |i: usize| a[i].parse::<usize>().unwrap();
    let (n, d, target, nt) = (p(1), p(2), p(3), p(4)); let h: f64 = a.get(5).map_or(0.004, |x| x.parse().unwrap());
    let starts = a.get(6).map_or(1500, |x| x.parse().unwrap());
    let txt = std::fs::read_to_string(&a[0]).unwrap();
    let mut fam: Vec<u64> = txt.lines().filter_map(|l| { let v: Vec<&str> = l.split(' ').collect(); if v[1] == "0" { None } else { v[0].parse().ok() } }).collect(); fam.sort(); fam.dedup();
    let next = AtomicUsize::new(0); let t0 = std::time::Instant::now();
    let st = Mutex::new((0usize, 0usize, 0usize, BTreeMap::<usize, usize>::new(), BTreeMap::<&'static str, usize>::new()));
    std::thread::scope(|sc| { for _ in 0..nt { sc.spawn(|| loop {
        let i = next.fetch_add(1, Ordering::Relaxed); if i >= fam.len() { break; }
        let t1 = std::time::Instant::now();
        let pat = decode(fam[i], n); let nc = *pat.iter().max().unwrap() as usize + 1; let mut rng = Rng(99 + i as u64);
        // all branches of the family
        let mut trails: Vec<Vec<Vec<f64>>> = vec![];
        let mut hist = BTreeMap::new(); let (mut steps, mut hits, mut seeds, mut branches) = (0, 0, 0, 0); let mut why = vec![];
        let mut s0 = 0; let (mut mq, mut lo) = (0, 0);
        loop {
            let mut r = None;
            while s0 < starts {
                s0 += 1;
                let Some(y) = crate::lm(n, &pat, nc, &mut rng) else { continue };
                let y = y[..2 * n].to_vec();
                let l = unit(&lens(&y, &pat, n));
                let mut m = l.clone();
                m.sort_by(|a, b| a.partial_cmp(b).unwrap());
                if m[0] < 2e-3 || m.windows(2).any(|w| w[1] - w[0] < 2e-4) || !flexible(&y, &pat, n) { continue; }
                if trails.iter().any(|t| t.iter().any(|v| v.iter().zip(&l).all(|(a, b)| (a - b).abs() < 4.0 * h))) { continue; }
                r = Some(y);
                break;
            }
            let Some(x) = r else { break };
            let o = trace(&x, &pat, n, d, h, target);
            branches += 1;
            for s in &o.seeds { if !good(s) { continue; } let (_, best, nd, set) = extend(s, d, target, 100_000_000); *hist.entry(best).or_insert(0) += 1; seeds += 1;
                if nd > 100_000_000 { println!("LIMIT"); }
                if best >= target { println!("FOUND {best} points from flexible {}: {}", fam[i], describe(&s.iter().copied().chain(set).collect::<Vec<_>>())); } }
            steps += o.steps; hits += o.hits; why.extend(o.why);
            mq = mq.max(o.maxq); lo += o.loose;
            trails.push(o.trail);
        }
        println!("family {} : branches {branches}, loose candidates <= {mq}, loose cliques {lo}, steps {steps}, seeds {seeds}, {:.1}s", fam[i], t1.elapsed().as_secs_f64());
        let mut g = st.lock().unwrap(); g.0 += steps; g.1 += hits; g.2 += seeds; for (k, v) in hist { *g.3.entry(k).or_insert(0) += v; } for w in why { *g.4.entry(w).or_insert(0) += 1; }
    }); } });
    let g = st.lock().unwrap();
    println!("TOTAL {} families: steps {}, loose searches {}, special seeds {}, largest sets {:?}, ends {:?}; {:.1}s", fam.len(), g.0, g.1, g.2, g.3, g.4, t0.elapsed().as_secs_f64());
}
}
