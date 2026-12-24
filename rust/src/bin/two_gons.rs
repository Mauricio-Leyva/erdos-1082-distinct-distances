//! Two regular k-gons with missing vertices (RINGS_1082.md, section 8, periodic subcase alpha = beta = 1).
//!
//! P = A u B, A a subset of the k-gon of radius 1, B a subset of the k-gon of radius rho in (1, 3] turned by c,
//! with A - B a full coset of mu_k. Then the cross distances are the X >= k/2 values of
//! 1 + rho^2 - 2 rho cos(c + 2 pi m / k), and d(P) >= X + |J_A| + |J_B| - T, where J_A, J_B are the gaps present in
//! A and B and T(c, rho) counts the coincidences: inner chords equal to a cross distance, outer chords equal to a
//! cross distance, and inner chords equal to outer chords. If T <= ceil(k/2) - 1, then d(P) >= floor(n/2).
//!
//! The program finds, for every k <= KMAX, the points (c, rho) where two or more coincidence curves meet, and the
//! lines rho = const of the inner-outer coincidences, and evaluates T there (T is largest at such points). Where
//! T > ceil(k/2) - 1 and k <= 22 it checks every pair of gap sets directly. Double precision, tolerance 1e-9.
//!
//! Usage: two_gons KMAX GRID THREADS
use std::f64::consts::PI;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};

const TOL: f64 = 1e-9;

fn wrap(x: f64, p: f64) -> f64 {
    let y = x.rem_euclid(p);
    if y > p - 1e-12 { y - p } else { y }
}

struct K {
    k: usize,
    p: f64,
    s: Vec<f64>, // s[j] = 4 sin^2(pi j / k), j = 1..=k/2 (index 0 unused)
}

impl K {
    fn new(k: usize) -> K {
        let s = (0..=k / 2).map(|j| 4.0 * (PI * j as f64 / k as f64).sin().powi(2)).collect();
        K { k, p: 2.0 * PI / k as f64, s }
    }
    // u for curve (t, j): t = 0 inner chord = cross, t = 1 outer chord = cross
    fn u(&self, t: usize, j: usize, r: f64) -> f64 {
        let v = if t == 0 { self.s[j] } else { r * r * self.s[j] };
        (1.0 + r * r - v) / (2.0 * r)
    }
    fn phi(&self, t: usize, j: usize, sg: f64, r: f64) -> Option<f64> {
        Some(wrap(self.raw(t, j, sg, r)?, self.p))
    }
    /// Unwrapped angle: t = 2 is the pseudo-curve c = 0, t = 3 the pseudo-curve c = pi.
    fn raw(&self, t: usize, j: usize, sg: f64, r: f64) -> Option<f64> {
        if t == 2 { return Some(0.0); }
        if t == 3 { return Some(PI); }
        let u = self.u(t, j, r);
        if u.abs() > 1.0 { return None; }
        Some(sg * u.acos())
    }
    fn on(&self, t: usize, j: usize, c: f64, r: f64) -> bool {
        let u = self.u(t, j, r);
        if u.abs() > 1.0 + 1e-9 { return false; }
        let a = u.clamp(-1.0, 1.0).acos();
        let close = |x: f64| { let y = wrap(x, self.p); y.abs() < 1e-7 || (self.p - y).abs() < 1e-7 };
        // compare values, not angles, to be safe near the ends
        if !(close(c - a) || close(c + a)) { return false; }
        let m = self.cross(c, r);
        let v = if t == 0 { self.s[j] } else { r * r * self.s[j] };
        m.iter().any(|&x| (x - v).abs() < TOL * v.max(1.0))
    }
    fn cross(&self, c: f64, r: f64) -> Vec<f64> {
        (0..self.k).map(|m| 1.0 + r * r - 2.0 * r * (c + self.p * m as f64).cos()).collect()
    }
    fn q(&self, r: f64) -> usize {
        let h = self.k / 2;
        let mut n = 0;
        for i in 1..=h { for j in 1..=h { if (self.s[i] - r * r * self.s[j]).abs() < TOL * self.s[i].max(1.0) { n += 1; } } }
        n
    }
    fn t(&self, c: f64, r: f64) -> usize {
        let h = self.k / 2;
        let mut n = self.q(r);
        for t in 0..2 { for j in 1..=h { if self.on(t, j, c, r) { n += 1; } } }
        n
    }
}

fn distinct(mut v: Vec<f64>) -> Vec<f64> {
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let mut out: Vec<f64> = Vec::new();
    for x in v { if out.last().map_or(true, |&y| x - y > TOL * x.max(1.0)) { out.push(x); } }
    out
}

/// Direct check at (c, rho): every gap set of A and of B, with the largest sets having them.
/// Returns the smallest d - floor(n/2) found (conservative: n uses the largest sizes).
fn refined(kk: &K, c: f64, r: f64, best_size: &[(u32, usize)]) -> i64 {
    let h = kk.k / 2;
    let cross = distinct(kk.cross(c, r));
    let x = cross.len() as i64;
    let in_cross = |v: f64| cross.iter().any(|&y| (y - v).abs() < TOL * v.max(1.0));
    let mut worst = i64::MAX;
    for &(ja, na) in best_size {
        for &(jb, nb) in best_size {
            let mut vals = Vec::new();
            for j in 1..=h {
                if ja >> j & 1 == 1 && !in_cross(kk.s[j]) { vals.push(kk.s[j]); }
                if jb >> j & 1 == 1 && !in_cross(r * r * kk.s[j]) { vals.push(r * r * kk.s[j]); }
            }
            let d = x + distinct(vals).len() as i64;
            worst = worst.min(d - ((na + nb) / 2) as i64);
        }
    }
    worst
}

fn gap_sets(k: usize) -> Vec<(u32, usize)> {
    // largest size of a subset of Z_k containing 0 for each set of gaps (bit j = gap min(j, k - j))
    let mut best: std::collections::HashMap<u32, usize> = std::collections::HashMap::new();
    for mask in 0u32..(1u32 << (k - 1)) {
        let set: Vec<usize> = std::iter::once(0).chain((1..k).filter(|&i| mask >> (i - 1) & 1 == 1)).collect();
        let mut g = 0u32;
        for a in 0..set.len() { for b in a + 1..set.len() { let d = set[b] - set[a]; g |= 1 << d.min(k - d); } }
        let e = best.entry(g).or_insert(0);
        if set.len() > *e { *e = set.len(); }
    }
    best.into_iter().collect()
}

fn run(k: usize, grid: usize) -> String {
    let kk = K::new(k);
    let h = k / 2;
    let need = (k + 1) / 2 - 1; // T <= ceil(k/2) - 1 suffices
    let rho = |i: usize| 1.0 + 2.0 * i as f64 / grid as f64;
    let mut curves: Vec<(usize, usize, f64)> =
        (0..2).flat_map(|t| (1..=h).flat_map(move |j| [1.0, -1.0].into_iter().map(move |sg| (t, j, sg)))).collect();
    let real = curves.len();
    curves.push((2, 0, 1.0));
    curves.push((3, 0, 1.0));
    let tab: Vec<Vec<f64>> = curves.iter()
        .map(|&(t, j, sg)| (0..=grid).map(|i| kk.raw(t, j, sg, rho(i)).unwrap_or(f64::NAN)).collect()).collect();
    let mut pts: Vec<(f64, f64)> = Vec::new();
    let kf = k as f64;
    for a in 0..curves.len() {
        for b in a + 1..curves.len() {
            let (ta, ja, sa) = curves[a];
            let (tb, jb, sb) = curves[b];
            let hf = |r: f64| -> Option<f64> {
                Some((kf * (kk.raw(ta, ja, sa, r)? - kk.raw(tb, jb, sb, r)?) / 2.0).sin())
            };
            let mut prev: Option<f64> = None;
            for i in 1..=grid {
                let (x, y) = (tab[a][i], tab[b][i]);
                let cur = if x.is_nan() || y.is_nan() { None } else { Some((kf * (x - y) / 2.0).sin()) };
                if let (Some(p0), Some(p1)) = (prev, cur) {
                    if p0 == 0.0 || p0 * p1 < 0.0 {
                        let (mut lo, mut hi) = (rho(i - 1), rho(i));
                        for _ in 0..80 {
                            let mid = 0.5 * (lo + hi);
                            match (hf(lo), hf(mid)) {
                                (Some(l), Some(m)) => { if l * m <= 0.0 { hi = mid } else { lo = mid } }
                                _ => break,
                            }
                        }
                        let r = 0.5 * (lo + hi);
                        let c = if a < real { kk.phi(ta, ja, sa, r) } else { kk.phi(tb, jb, sb, r) };
                        if let Some(c) = c { pts.push((c, r)); }
                    }
                }
                prev = cur;
            }
        }
    }
    // inner = outer coincidence lines, and one point on every curve
    for i in 1..=h { for j in 1..=h {
        let r = (kk.s[i] / kk.s[j]).sqrt();
        if r > 1.0 + 1e-12 && r <= 3.0 + 1e-12 {
            pts.push((0.123456789 * kk.p, r));
            for &(t, jj, sg) in &curves[..real] { if let Some(c) = kk.phi(t, jj, sg, r) { pts.push((c, r)); } }
            pts.push((0.0, r));
            pts.push((wrap(PI, kk.p), r));
        }
    } }
    for &(t, j, sg) in &curves[..real] { for f in [0.31, 0.57, 0.83] { let r = 1.0 + 2.0 * f; if let Some(c) = kk.phi(t, j, sg, r) { pts.push((c, r)); } } }
    let mut tmax = 0;
    let mut arg = (0.0, 0.0);
    let mut bad: Vec<(f64, f64, usize)> = Vec::new();
    for &(c, r) in &pts {
        let t = kk.t(c, r);
        if t > tmax { tmax = t; arg = (c, r); }
        if t > need { bad.push((c, r, t)); }
    }
    let mut line = format!("k={k}: {} points, max T = {tmax} at c = {:.6} (in units of 2pi/k: {:.6}), rho = {:.9}; enough: T <= {need}",
        pts.len(), arg.0, arg.0 / kk.p, arg.1);
    if bad.is_empty() { line += "; ALL OK"; return line; }
    if k > 22 { line += &format!("; {} points with T too large, NOT DECIDED", bad.len()); return line; }
    let gs = gap_sets(k);
    let mut worst = i64::MAX;
    for &(c, r, _) in &bad { worst = worst.min(refined(&kk, c, r, &gs)); }
    line += &format!("; {} points with T too large, direct check over {} gap sets: smallest d - floor(n/2) = {worst}{}",
        bad.len(), gs.len(), if worst >= 0 { " OK" } else { " FAILS" });
    line
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let kmax: usize = a[1].parse().unwrap();
    let grid: usize = a[2].parse().unwrap();
    let threads: usize = a[3].parse().unwrap();
    let next = Arc::new(AtomicUsize::new(3));
    let out = Arc::new(Mutex::new(Vec::new()));
    let hs: Vec<_> = (0..threads).map(|_| {
        let (next, out) = (next.clone(), out.clone());
        std::thread::spawn(move || loop {
            let k = next.fetch_add(1, Ordering::SeqCst);
            if k > kmax { break; }
            let l = run(k, grid);
            eprintln!("{l}");
            out.lock().unwrap().push((k, l));
        })
    }).collect();
    for h in hs { h.join().unwrap(); }
    let mut v = out.lock().unwrap().clone();
    v.sort();
    for (_, l) in v { println!("{l}"); }
}
