//! anneal.rs -- continuous off-lattice search for counterexamples to Erdos #1082.
//!
//! For n points and k = floor(n/2)-1 target distances, minimize
//!   F = cluster_loss + collinearity_penalty + min_distance_penalty,
//! where cluster_loss is the relative residual of 1D k-means on the
//! C(n,2) Euclidean pair distances, and the collinearity penalty is a smooth
//! barrier on the normalized triangle area  area2 / max_side^2.
//!
//! Gradient descent with Adam + random kicks, many random/symmetric restarts,
//! multithreaded.  This searches *only* numerically; any near-hit must be
//! reconstructed and verified in exact arithmetic before being believed.
//!
//! Usage: anneal <n> <k> <seconds> <threads> <tag>

use std::env;
use std::f64::consts::PI;
use std::fs;
use std::sync::Mutex;
use std::time::{Duration, Instant};

#[derive(Clone, Copy)]
struct Cfg {
    n: usize,
    k: usize,
    h0: f64,
    wcol: f64,
    dmin: f64,
    wrep: f64,
}

struct Ws {
    n: usize,
    k: usize,
    m: usize,
    pairs: Vec<(u16, u16)>,
    triples: Vec<(u16, u16, u16)>,
    d: Vec<f64>,
    sorted: Vec<f64>,
    assign: Vec<u8>,
    centers: Vec<f64>,
    sums: Vec<f64>,
    cnt: Vec<u32>,
    grad: Vec<f64>,
}

impl Ws {
    fn new(n: usize, k: usize) -> Self {
        let mut pairs = Vec::with_capacity(n * (n - 1) / 2);
        for i in 0..n {
            for j in (i + 1)..n {
                pairs.push((i as u16, j as u16));
            }
        }
        let mut triples = Vec::with_capacity(n * (n - 1) * (n - 2) / 6);
        for i in 0..n {
            for j in (i + 1)..n {
                for l in (j + 1)..n {
                    triples.push((i as u16, j as u16, l as u16));
                }
            }
        }
        let m = pairs.len();
        Ws {
            n,
            k,
            m,
            pairs,
            triples,
            d: vec![0.0; m],
            sorted: vec![0.0; m],
            assign: vec![0; m],
            centers: vec![0.0; k],
            sums: vec![0.0; k],
            cnt: vec![0; k],
            grad: vec![0.0; 2 * n],
        }
    }
}

#[inline]
fn norm_centroid_scale(p: &mut [f64], n: usize) {
    let mut cx = 0.0;
    let mut cy = 0.0;
    for i in 0..n {
        cx += p[2 * i];
        cy += p[2 * i + 1];
    }
    cx /= n as f64;
    cy /= n as f64;
    let mut s = 0.0;
    for i in 0..n {
        p[2 * i] -= cx;
        p[2 * i + 1] -= cy;
        s += p[2 * i] * p[2 * i] + p[2 * i + 1] * p[2 * i + 1];
    }
    let rms = (s / n as f64).sqrt();
    let inv = if rms > 1e-12 { 1.0 / rms } else { 1.0 };
    for v in p.iter_mut() {
        *v *= inv;
    }
}

/// Evaluate objective and fill ws.grad. Returns
/// (Ftotal, Fcl, Fcol, Frep, Q, D_tol, min_h, max_cluster_rel_spread).
fn eval(ws: &mut Ws, p: &[f64], cfg: &Cfg) -> (f64, f64, f64, f64, f64, usize, f64, f64) {
    let n = ws.n;
    let m = ws.m;
    let k = cfg.k;
    // pair distances
    let mut q = 0.0;
    for (e, &(i, j)) in ws.pairs.iter().enumerate() {
        let i = i as usize;
        let j = j as usize;
        let dx = p[2 * i] - p[2 * j];
        let dy = p[2 * i + 1] - p[2 * j + 1];
        let d2 = dx * dx + dy * dy;
        let d = d2.sqrt();
        ws.d[e] = d;
        q += d2;
    }
    // 1D k-means on distances
    ws.sorted.copy_from_slice(&ws.d);
    ws.sorted
        .sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    for c in 0..k {
        let idx = ((2 * c + 1) * m) / (2 * k);
        ws.centers[c] = ws.sorted[idx.min(m - 1)];
    }
    for _iter in 0..8 {
        for s in ws.sums.iter_mut() {
            *s = 0.0;
        }
        for c in ws.cnt.iter_mut() {
            *c = 0;
        }
        for e in 0..m {
            let d = ws.d[e];
            let mut best = 0usize;
            let mut bd = (d - ws.centers[0]).abs();
            for c in 1..k {
                let dd = (d - ws.centers[c]).abs();
                if dd < bd {
                    bd = dd;
                    best = c;
                }
            }
            ws.assign[e] = best as u8;
            ws.sums[best] += d;
            ws.cnt[best] += 1;
        }
        for c in 0..k {
            if ws.cnt[c] > 0 {
                ws.centers[c] = ws.sums[c] / ws.cnt[c] as f64;
            }
        }
    }
    let mut l = 0.0;
    for e in 0..m {
        let r = ws.d[e] - ws.centers[ws.assign[e] as usize];
        l += r * r;
    }
    let fcl = l / (q + 1e-30);

    // cluster count of the sorted distances at relative tolerance 3e-4
    let tol = 3e-4f64;
    let mut d3 = 1usize;
    let mut start = ws.sorted[0];
    let mut last = ws.sorted[0];
    let mut maxrel = 0.0f64;
    for &dv in ws.sorted.iter().skip(1) {
        if dv - last > tol * last.max(1e-12) {
            maxrel = maxrel.max((last - start) / last.max(1e-12));
            d3 += 1;
            start = dv;
        }
        last = dv;
    }
    maxrel = maxrel.max((last - start) / last.max(1e-12));

    // gradient
    for g in ws.grad.iter_mut() {
        *g = 0.0;
    }
    // dL/dp_i = sum_j 2 r (p_i-p_j)/d
    for e in 0..m {
        let (i, j) = ws.pairs[e];
        let i = i as usize;
        let j = j as usize;
        let d = ws.d[e];
        if d < 1e-12 {
            continue;
        }
        let r = d - ws.centers[ws.assign[e] as usize];
        let coef = 2.0 * r / d;
        let dx = p[2 * i] - p[2 * j];
        let dy = p[2 * i + 1] - p[2 * j + 1];
        ws.grad[2 * i] += coef * dx;
        ws.grad[2 * i + 1] += coef * dy;
        ws.grad[2 * j] -= coef * dx;
        ws.grad[2 * j + 1] -= coef * dy;
    }
    // grad Q = 2 sum_{j!=i}(p_i-p_j)
    // centroid is ~0; compute directly per point
    for i in 0..n {
        let mut sx = 0.0;
        let mut sy = 0.0;
        for j in 0..n {
            if i != j {
                sx += p[2 * i] - p[2 * j];
                sy += p[2 * i + 1] - p[2 * j + 1];
            }
        }
        // subtract fcl * gradQ / Q from gradL/Q
        let coef = -fcl * 2.0 / (q + 1e-30);
        ws.grad[2 * i] += coef * sx;
        ws.grad[2 * i + 1] += coef * sy;
    }
    for g in ws.grad.iter_mut() {
        *g /= q + 1e-30;
    }

    // collinearity penalty
    let h0 = cfg.h0;
    let mut fcol = 0.0;
    let mut minh = 1e9f64;
    let invh0 = 1.0 / h0;
    for &(iu, ju, ku) in ws.triples.iter() {
        let i = iu as usize;
        let j = ju as usize;
        let l = ku as usize;
        let rx = p[2 * j] - p[2 * i];
        let ry = p[2 * j + 1] - p[2 * i + 1];
        let sx = p[2 * l] - p[2 * i];
        let sy = p[2 * l + 1] - p[2 * i + 1];
        let tx = p[2 * l] - p[2 * j];
        let ty = p[2 * l + 1] - p[2 * j + 1];
        let lr = rx * rx + ry * ry;
        let ls = sx * sx + sy * sy;
        let lt = tx * tx + ty * ty;
        let (m2, which) = if lr >= ls && lr >= lt {
            (lr, 0)
        } else if ls >= lt {
            (ls, 1)
        } else {
            (lt, 2)
        };
        if m2 < 1e-18 {
            fcol += cfg.wcol;
            continue;
        }
        let a = rx * sy - ry * sx;
        let absa = a.abs();
        let h = absa / m2;
        if h < minh {
            minh = h;
        }
        if h < h0 {
            let z = (h0 - h) * invh0;
            fcol += cfg.wcol * z * z;
            // gradient of h
            let sgn = if a >= 0.0 { 1.0 } else { -1.0 };
            // grad |A|
            let gax_i = sgn * (ry - sy);
            let gay_i = sgn * (sx - rx);
            let gax_j = sgn * sy;
            let gay_j = -sgn * sx;
            let gax_l = -sgn * ry;
            let gay_l = sgn * rx;
            // grad M2
            let (gmx_i, gmy_i, gmx_j, gmy_j, gmx_l, gmy_l) = match which {
                0 => (-2.0 * rx, -2.0 * ry, 2.0 * rx, 2.0 * ry, 0.0, 0.0),
                1 => (-2.0 * sx, -2.0 * sy, 0.0, 0.0, 2.0 * sx, 2.0 * sy),
                _ => (
                    0.0,
                    0.0,
                    -2.0 * tx,
                    -2.0 * ty,
                    2.0 * tx,
                    2.0 * ty,
                ),
            };
            let invm2 = 1.0 / m2;
            let ghx_i = (gax_i - h * gmx_i) * invm2;
            let ghy_i = (gay_i - h * gmy_i) * invm2;
            let ghx_j = (gax_j - h * gmx_j) * invm2;
            let ghy_j = (gay_j - h * gmy_j) * invm2;
            let ghx_l = (gax_l - h * gmx_l) * invm2;
            let ghy_l = (gay_l - h * gmy_l) * invm2;
            // d/dp wcol*((h0-h)/h0)^2 = wcol * 2*(h0-h)/h0^2 * (-grad h)
            let coef = -2.0 * cfg.wcol * (h0 - h) * invh0 * invh0;
            ws.grad[2 * i] += coef * ghx_i;
            ws.grad[2 * i + 1] += coef * ghy_i;
            ws.grad[2 * j] += coef * ghx_j;
            ws.grad[2 * j + 1] += coef * ghy_j;
            ws.grad[2 * l] += coef * ghx_l;
            ws.grad[2 * l + 1] += coef * ghy_l;
        }
    }

    // minimum-distance repulsion
    let dmin = cfg.dmin;
    let mut frep = 0.0;
    if dmin > 0.0 {
        for e in 0..m {
            let d = ws.d[e];
            if d < dmin && d > 1e-12 {
                let z = dmin - d;
                frep += cfg.wrep * z * z;
                let (i, j) = ws.pairs[e];
                let i = i as usize;
                let j = j as usize;
                let dx = p[2 * i] - p[2 * j];
                let dy = p[2 * i + 1] - p[2 * j + 1];
                // d(dmin-d)/dp_i = -(p_i-p_j)/d ; penalty derivative -2 w z r/d
                let coef = -2.0 * cfg.wrep * z / d;
                ws.grad[2 * i] += coef * dx;
                ws.grad[2 * i + 1] += coef * dy;
                ws.grad[2 * j] -= coef * dx;
                ws.grad[2 * j + 1] -= coef * dy;
            }
        }
    }
    (fcl + fcol + frep, fcl, fcol, frep, q, d3, minh, maxrel)
}

struct Rng(u64);
impl Rng {
    fn new(seed: u64) -> Self {
        Rng(seed.wrapping_mul(0x9E3779B97F4A7C15).wrapping_add(1))
    }
    #[inline]
    fn next_u64(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }
    #[inline]
    fn f64(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 * (1.0 / 9007199254740992.0)
    }
    #[inline]
    fn normal(&mut self) -> f64 {
        let u1 = self.f64().max(1e-15);
        let u2 = self.f64();
        (-2.0 * u1.ln()).sqrt() * (2.0 * PI * u2).cos()
    }
    fn range(&mut self, a: usize, b: usize) -> usize {
        a + (self.next_u64() as usize) % (b - a)
    }
}

fn init_positions(rng: &mut Rng, ws: &Ws, cfg: &Cfg, mode: usize) -> Vec<f64> {
    let n = cfg.n;
    let mut p = vec![0.0; 2 * n];
    match mode % 11 {
        0 => {
            for v in p.iter_mut() {
                *v = rng.normal();
            }
        }
        1 => {
            for i in 0..n {
                let r = rng.f64().sqrt();
                let a = 2.0 * PI * rng.f64();
                p[2 * i] = r * a.cos();
                p[2 * i + 1] = r * a.sin();
            }
        }
        2 => {
            // regular n-gon with a little noise
            let noise = if mode == 2 { 0.0 } else { 0.08 };
            for i in 0..n {
                let a = 2.0 * PI * i as f64 / n as f64;
                p[2 * i] = a.cos() + noise * rng.normal();
                p[2 * i + 1] = a.sin() + noise * rng.normal();
            }
        }
        3 | 4 => {
            // 2 or 3 concentric regular rings (random partition of n)
            let rings = if mode == 3 || n < 12 {
                2
            } else if n % 3 == 0 && rng.f64() < 0.4 {
                3
            } else {
                2
            };
            let mut counts = vec![n / rings; rings];
            for i in 0..(n % rings) {
                counts[i] += 1;
            }
            if counts.iter().any(|&c| c < 3) {
                for v in p.iter_mut() {
                    *v = rng.normal();
                }
            } else {
                let mut idx = 0;
                for r in 0..rings {
                    let m = counts[r];
                    let rad = if r == 0 {
                        1.0
                    } else {
                        0.25 + 0.65 * rng.f64()
                    };
                    let phase = 2.0 * PI * rng.f64();
                    for t in 0..m {
                        let a = phase + 2.0 * PI * t as f64 / m as f64;
                        p[2 * idx] = rad * a.cos() + 0.01 * rng.normal();
                        p[2 * idx + 1] = rad * a.sin() + 0.01 * rng.normal();
                        idx += 1;
                    }
                }
            }
        }
        5 => {
            // regular (n-2)-gon + 2 interior points (its palette has floor((n-2)/2) distances)
            if n >= 5 {
                let m = n - 2;
                for i in 0..m {
                    let a = 2.0 * PI * i as f64 / m as f64;
                    p[2 * i] = a.cos() + 0.005 * rng.normal();
                    p[2 * i + 1] = a.sin() + 0.005 * rng.normal();
                }
                for t in 0..2 {
                    let rr = 0.7 * rng.f64().sqrt();
                    let a = 2.0 * PI * rng.f64();
                    p[2 * (m + t)] = rr * a.cos();
                    p[2 * (m + t) + 1] = rr * a.sin();
                }
            } else {
                for v in p.iter_mut() {
                    *v = rng.normal();
                }
            }
        }
        6 => {
            // H2 (19-point triangular-lattice hexagon radius 2), subset / plus extra points, noise.
            let h2: Vec<(i32, i32)> = {
                let mut v = Vec::new();
                for a in -2i32..=2 {
                    for b in -2i32..=2 {
                        if (a + b).abs() <= 2 {
                            v.push((a, b));
                        }
                    }
                }
                // order: center last? sort by norm descending then lex for determinism
                v.sort_by_key(|&(a, b)| (-(a * a + a * b + b * b), a, b));
                v
            };
            let noise = 0.03;
            let s3 = 3.0f64.sqrt() * 0.5;
            for i in 0..n {
                if i < h2.len() {
                    let (a, b) = h2[i];
                    let x = a as f64 + 0.5 * b as f64;
                    let y = s3 * b as f64;
                    p[2 * i] = 0.25 * x + noise * rng.normal();
                    p[2 * i + 1] = 0.25 * y + noise * rng.normal();
                } else {
                    p[2 * i] = 0.8 * rng.normal();
                    p[2 * i + 1] = 0.8 * rng.normal();
                }
            }
        }
        7 => {
            // regular (n-2)-gon + 2 points on random near-center spots (more symmetric seed)
            if n >= 5 {
                let m = n - 2;
                let phase = 2.0 * PI * rng.f64();
                for i in 0..m {
                    let a = phase + 2.0 * PI * i as f64 / m as f64;
                    p[2 * i] = a.cos();
                    p[2 * i + 1] = a.sin();
                }
                for t in 0..2 {
                    let rr = 0.5 + 0.4 * rng.f64();
                    let a = phase + 2.0 * PI * rng.f64();
                    p[2 * (m + t)] = rr * a.cos();
                    p[2 * (m + t) + 1] = rr * a.sin();
                }
            } else {
                for i in 0..n {
                    let a = 2.0 * PI * i as f64 / n as f64;
                    p[2 * i] = a.cos();
                    p[2 * i + 1] = a.sin();
                }
            }
        }
        8 => {
            // regular (n-1)-gon + center, tiny noise
            if n >= 4 {
                let m = n - 1;
                let phase = 2.0 * PI * rng.f64();
                for i in 0..m {
                    let a = phase + 2.0 * PI * i as f64 / m as f64;
                    p[2 * i] = a.cos() + 0.003 * rng.normal();
                    p[2 * i + 1] = a.sin() + 0.003 * rng.normal();
                }
                p[2 * (n - 1)] = 0.003 * rng.normal();
                p[2 * (n - 1) + 1] = 0.003 * rng.normal();
            } else {
                for v in p.iter_mut() {
                    *v = rng.normal();
                }
            }
        }
        9 => {
            // 12-point 8-distance triangular-lattice set + extra random points
            let base: [(i32, i32); 12] = [
                (0, 0), (1, 0), (4, -6), (3, -6), (6, -4), (6, -3),
                (5, -2), (5, -3), (3, -5), (2, -5), (1, -1), (0, -1),
            ];
            let s3 = 3.0f64.sqrt() * 0.5;
            let sc = 0.12;
            for i in 0..n {
                if i < base.len() {
                    let (a, b) = base[i];
                    let x = a as f64 + 0.5 * b as f64;
                    let y = s3 * b as f64;
                    p[2 * i] = sc * x + 0.01 * rng.normal();
                    p[2 * i + 1] = sc * y + 0.01 * rng.normal();
                } else {
                    p[2 * i] = 0.7 * rng.normal();
                    p[2 * i + 1] = 0.7 * rng.normal();
                }
            }
        }
        _ => {
            // 2-3 random clusters around random centers
            let centers = 2 + rng.range(0, 2);
            let mut cs = vec![(0.0, 0.0); centers];
            for c in cs.iter_mut() {
                *c = (rng.normal(), rng.normal());
            }
            for i in 0..n {
                let c = cs[rng.range(0, centers)];
                p[2 * i] = c.0 + 0.35 * rng.normal();
                p[2 * i + 1] = c.1 + 0.35 * rng.normal();
            }
        }
    }
    norm_centroid_scale(&mut p, n);
    p
}

fn diag(p: &[f64], ws: &mut Ws, cfg: &Cfg) -> (usize, f64, f64, f64) {
    // Recompute distances, cluster count at tolerances, min h and max cluster rel spread.
    let n = cfg.n;
    let m = ws.m;
    let mut ds = Vec::with_capacity(m);
    for &(i, j) in ws.pairs.iter() {
        let i = i as usize;
        let j = j as usize;
        let dx = p[2 * i] - p[2 * j];
        let dy = p[2 * i + 1] - p[2 * j + 1];
        ds.push((dx * dx + dy * dy).sqrt());
    }
    ds.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    // number of clusters at tolerance 3e-4 relative (and 1e-6)
    let count_tol = |tol: f64| -> (usize, f64) {
        let mut clusters: Vec<(f64, f64, f64)> = Vec::new(); // min,max,sum? use start,last
        let mut cnt = 0usize;
        let mut start = ds[0];
        let mut last = ds[0];
        let mut maxrel = 0.0f64;
        for &d in ds.iter().skip(1) {
            if d - last > tol * last.max(1e-12) {
                cnt += 1;
                maxrel = maxrel.max((last - start) / last.max(1e-12));
                start = d;
            }
            last = d;
        }
        cnt += 1;
        maxrel = maxrel.max((last - start) / last.max(1e-12));
        (cnt, maxrel)
    };
    let (d3, maxrel3) = count_tol(3e-4);
    let _ = count_tol(1e-6);
    // min h
    let mut minh = 1e9f64;
    for &(iu, ju, ku) in ws.triples.iter() {
        let i = iu as usize;
        let j = ju as usize;
        let l = ku as usize;
        let rx = p[2 * j] - p[2 * i];
        let ry = p[2 * j + 1] - p[2 * i + 1];
        let sx = p[2 * l] - p[2 * i];
        let sy = p[2 * l + 1] - p[2 * i + 1];
        let tx = p[2 * l] - p[2 * j];
        let ty = p[2 * l + 1] - p[2 * j + 1];
        let m2 = (rx * rx + ry * ry)
            .max(sx * sx + sy * sy)
            .max(tx * tx + ty * ty);
        let a = (rx * sy - ry * sx).abs();
        if m2 > 1e-18 {
            minh = minh.min(a / m2);
        }
    }
    (d3, maxrel3, minh, *ds.last().unwrap() - ds[0])
}

#[derive(Clone)]
struct Best {
    f: f64,
    fcl: f64,
    fcol: f64,
    d3: usize,
    maxrel: f64,
    minh: f64,
    p: Vec<f64>,
}

fn hull_size(p: &[f64], n: usize) -> usize {
    let mut pts: Vec<(f64, f64, usize)> = (0..n).map(|i| (p[2 * i], p[2 * i + 1], i)).collect();
    pts.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap().then(a.1.partial_cmp(&b.1).unwrap()));
    let cross = |o: (f64, f64, usize), a: (f64, f64, usize), b: (f64, f64, usize)| -> f64 {
        (a.0 - o.0) * (b.1 - o.1) - (a.1 - o.1) * (b.0 - o.0)
    };
    let mut lower: Vec<(f64, f64, usize)> = Vec::new();
    for &pt in pts.iter() {
        while lower.len() >= 2
            && cross(lower[lower.len() - 2], lower[lower.len() - 1], pt) <= 1e-12
        {
            lower.pop();
        }
        lower.push(pt);
    }
    let mut upper: Vec<(f64, f64, usize)> = Vec::new();
    for &pt in pts.iter().rev() {
        while upper.len() >= 2
            && cross(upper[upper.len() - 2], upper[upper.len() - 1], pt) <= 1e-12
        {
            upper.pop();
        }
        upper.push(pt);
    }
    let mut ids = std::collections::BTreeSet::new();
    for q in lower.iter().chain(upper.iter()) {
        ids.insert(q.2);
    }
    ids.len()
}

fn write_best(path: &str, tag: &str, cfg: &Cfg, b: &Best) {
    let mut s = String::new();
    s.push_str(&format!(
        "# anneal {} n={} k={} F={:.12e} Fcl={:.12e} Fcol={:.12e} D(3e-4)={} maxrel={:.3e} minh={:.3e}\n",
        tag, cfg.n, cfg.k, b.f, b.fcl, b.fcol, b.d3, b.maxrel, b.minh
    ));
    s.push_str("POINTS ");
    for i in 0..cfg.n {
        if i > 0 {
            s.push(' ');
        }
        s.push_str(&format!("{:.17e},{:.17e}", b.p[2 * i], b.p[2 * i + 1]));
    }
    s.push('\n');
    let _ = fs::write(path, s);
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 6 {
        eprintln!("usage: anneal <n> <k> <seconds> <threads> <tag> [h0]");
        std::process::exit(2);
    }
    let n: usize = args[1].parse().unwrap();
    let k: usize = args[2].parse().unwrap();
    let seconds: f64 = args[3].parse().unwrap();
    let threads: usize = args[4].parse().unwrap();
    let tag = args[5].clone();
    let h0: f64 = args
        .get(6)
        .map(|s| s.parse().unwrap())
        .unwrap_or(0.004);
    let wcol: f64 = args
        .get(7)
        .map(|s| s.parse().unwrap())
        .unwrap_or(1.0);
    let cfg = Cfg {
        n,
        k,
        h0,
        wcol,
        dmin: 0.015,
        wrep: 2.0,
    };
    let deadline = Instant::now() + Duration::from_secs_f64(seconds);
    println!(
        "anneal {} n={} k={} threads={} time={}s h0={} wcol={}",
        tag, n, k, threads, seconds, h0, wcol
    );
    let results: Mutex<Vec<(usize, Best, Best, Best, Best, usize)>> = Mutex::new(Vec::new());
    std::thread::scope(|scope| {
        for tid in 0..threads {
            let cfg = cfg;
            let results = &results;
            scope.spawn(move || {
                let mut ws = Ws::new(cfg.n, cfg.k);
                let mut rng = Rng::new(0x1234_5678u64 ^ (tid as u64 + 1) * 7919);
                let mut best_total: Option<Best> = None;
                let mut best_ok: Option<Best> = None;
                let mut best_lowd: Option<Best> = None;
                let mut best_nc: Option<Best> = None;
                let mut restarts = 0usize;
                let mut step_total = 0usize;
                while Instant::now() < deadline {
                    let mode = restarts + tid;
                    let mut p = init_positions(&mut rng, &ws, &cfg, mode);
                    let mut m = vec![0.0; 2 * cfg.n];
                    let mut v = vec![0.0; 2 * cfg.n];
                    let steps = 1400 + 400 * (mode % 3);
                    let lr0 = if mode % 2 == 0 { 0.02 } else { 0.035 };
                    let kicks = 18usize;
                    for step in 0..steps {
                        let (f, fcl, fcol, _frep, _q, d3, minh, maxrel) =
                            eval(&mut ws, &p, &cfg);
                        // Best total objective
                        if best_total.as_ref().map_or(true, |b| f < b.f) {
                            best_total = Some(Best {
                                f,
                                fcl,
                                fcol,
                                d3,
                                maxrel,
                                minh,
                                p: p.clone(),
                            });
                        }
                        // Best candidate with <= k distances (no collinearity penalty active)
                        let ok = d3 <= cfg.k && minh > 1e-4;
                        if ok
                            && best_ok.as_ref().map_or(true, |b| fcl < b.fcl)
                        {
                            best_ok = Some(Best {
                                f,
                                fcl,
                                fcol,
                                d3,
                                maxrel,
                                minh,
                                p: p.clone(),
                            });
                        }
                        // Lowest distance count seen, then smallest residual
                        let lowd_better = match &best_lowd {
                            None => true,
                            Some(b) => d3 < b.d3 || (d3 == b.d3 && fcl < b.fcl),
                        };
                        if lowd_better {
                            best_lowd = Some(Best {
                                f,
                                fcl,
                                fcol,
                                d3,
                                maxrel,
                                minh,
                                p: p.clone(),
                            });
                        }
                        // Best non-convex configuration with no collinearity penalty
                        if fcol < 1e-5
                            && minh > 1e-4
                            && best_nc.as_ref().map_or(true, |b| fcl < b.fcl)
                        {
                            if hull_size(&p, cfg.n) < cfg.n {
                                best_nc = Some(Best {
                                    f,
                                    fcl,
                                    fcol,
                                    d3,
                                    maxrel,
                                    minh,
                                    p: p.clone(),
                                });
                            }
                        }
                        // Adam step
                        let t = step as f64 + 1.0;
                        let beta1 = 0.9f64;
                        let beta2 = 0.999f64;
                        let b1t = 1.0 - beta1.powf(t);
                        let b2t = 1.0 - beta2.powf(t);
                        let lr = lr0 * (0.15 + 0.85 * (1.0 - step as f64 / steps as f64));
                        let mut gnorm = 0.0;
                        for gi in ws.grad.iter() {
                            gnorm += gi * gi;
                        }
                        let gscale = if gnorm > 1e4 { 100.0 / gnorm.sqrt() } else { 1.0 };
                        for idx in 0..(2 * cfg.n) {
                            let g = ws.grad[idx] * gscale;
                            m[idx] = beta1 * m[idx] + (1.0 - beta1) * g;
                            v[idx] = beta2 * v[idx] + (1.0 - beta2) * g * g;
                            let mh = m[idx] / b1t;
                            let vh = v[idx] / b2t;
                            let mut st = lr * mh / (vh.sqrt() + 1e-8);
                            if st > 0.15 {
                                st = 0.15;
                            } else if st < -0.15 {
                                st = -0.15;
                            }
                            p[idx] -= st;
                        }
                        // kick
                        if kicks > 0 && step > 0 && step % (steps / kicks) == 0 {
                            let frac = step as f64 / steps as f64;
                            let amp = 0.03 * (1.0 - frac) + 0.003;
                            for val in p.iter_mut() {
                                *val += amp * rng.normal();
                            }
                            for mm in m.iter_mut() {
                                *mm = 0.0;
                            }
                            for vv in v.iter_mut() {
                                *vv = 0.0;
                            }
                        }
                        norm_centroid_scale(&mut p, cfg.n);
                        step_total += 1;
                    }
                    restarts += 1;
                }
                let bt = best_total.unwrap();
                let bl = best_lowd.unwrap_or_else(|| bt.clone());
                let bo = best_ok.unwrap_or_else(|| bl.clone());
                let bn = best_nc.unwrap_or_else(|| bt.clone());
                let mut res = results.lock().unwrap();
                res.push((tid, bt, bo, bl, bn, restarts));
                let _ = step_total;
            });
        }
    });
    let res = results.into_inner().unwrap();
    let mut best_total: Option<&Best> = None;
    let mut best_ok: Option<&Best> = None;
    let mut best_lowd: Option<&Best> = None;
    let mut best_nc: Option<&Best> = None;
    let mut total_restarts = 0usize;
    for (_, bt, bo, bl, bn, nr) in res.iter() {
        total_restarts += *nr;
        if best_total.map_or(true, |b| bt.f < b.f) {
            best_total = Some(bt);
        }
        if best_ok.map_or(true, |b| bo.fcl < b.fcl) {
            best_ok = Some(bo);
        }
        if best_lowd.map_or(true, |b| {
            bl.d3 < b.d3 || (bl.d3 == b.d3 && bl.fcl < b.fcl)
        }) {
            best_lowd = Some(bl);
        }
        if best_nc.map_or(true, |b| bn.fcl < b.fcl) {
            best_nc = Some(bn);
        }
    }
    let bt = best_total.unwrap();
    let bo = best_ok.unwrap();
    let bl = best_lowd.unwrap();
    let bn = best_nc.unwrap();
    let base = format!("../results/anneal_{}_n{}_k{}", tag, n, k);
    write_best(&format!("{}_best_total.txt", base), &tag, &cfg, bt);
    write_best(&format!("{}_best_ok.txt", base), &tag, &cfg, bo);
    write_best(&format!("{}_best_lowd.txt", base), &tag, &cfg, bl);
    write_best(&format!("{}_best_nc.txt", base), &tag, &cfg, bn);
    println!(
        "BEST_TOTAL n={} k={} F={:.6e} Fcl={:.6e} Fcol={:.6e} D3={} maxrel={:.2e} minh={:.2e} restarts={}",
        n, k, bt.f, bt.fcl, bt.fcol, bt.d3, bt.maxrel, bt.minh, total_restarts
    );
    println!(
        "BEST_LOWD  n={} k={} F={:.6e} Fcl={:.6e} Fcol={:.6e} D3={} maxrel={:.2e} minh={:.2e}",
        n, k, bl.f, bl.fcl, bl.fcol, bl.d3, bl.maxrel, bl.minh
    );
    println!(
        "BEST_OK    n={} k={} F={:.6e} Fcl={:.6e} Fcol={:.6e} D3={} maxrel={:.2e} minh={:.2e}",
        n, k, bo.f, bo.fcl, bo.fcol, bo.d3, bo.maxrel, bo.minh
    );
    println!(
        "BEST_NC    n={} k={} F={:.6e} Fcl={:.6e} Fcol={:.6e} D3={} maxrel={:.2e} minh={:.2e}",
        n, k, bn.f, bn.fcl, bn.fcol, bn.d3, bn.maxrel, bn.minh
    );
    let _ = res;
}
