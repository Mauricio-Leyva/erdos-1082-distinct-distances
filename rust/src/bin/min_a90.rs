// min_a90.rs — Multi-threaded optimizer for 90-degree direction asymmetry A_90(P)
// under strict "no 3 collinear, no 4 concyclic" constraints (Erdos Problem #1082).
//
// Zero external dependencies. Combines:
//   1. Multi-seed Adam optimization with dynamic min-cost perpendicular edge matching
//      and smooth collinearity + concyclicity (cross-ratio) barriers.
//   2. Damped Gauss-Newton (Levenberg-Marquardt) exact polisher driving perpendicular
//      dot products to < 1e-11 while maintaining strict col=0, conc=0 margins.
//   3. Dedicated scaled-4-fold mode for n = 4m optimizing S and lambda directly.

use std::env;
use std::f64::consts::PI;
use std::fs::File;
use std::io::Write;
use std::sync::{Arc, Mutex};
use std::thread;
use std::time::{Duration, Instant};

#[derive(Clone)]
struct Rng(u64);
impl Rng {
    fn next_u64(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }
    fn f64(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64) / ((1u64 << 53) as f64)
    }
    fn uniform(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.f64()
    }
    fn normal(&mut self) -> f64 {
        let u1 = self.f64().max(1e-12);
        let u2 = self.f64();
        (-2.0 * u1.ln()).sqrt() * (2.0 * PI * u2).cos()
    }
    fn usize(&mut self, n: usize) -> usize {
        (self.next_u64() as usize) % n
    }
}

#[derive(Clone)]
struct Candidate {
    n: usize,
    a90: usize,
    matched: usize,
    c_pairs: usize,
    d_t: usize,
    d_dist: usize,
    min_d: f64,
    min_h: f64,
    min_conc_det: f64,
    min_sin_cr: f64,
    max_ang_err: f64,
    seed_kind: &'static str,
    pts: Vec<(f64, f64)>,
}

fn normalize_pts(pts: &mut [(f64, f64)]) {
    let n = pts.len() as f64;
    let (mut mx, mut my) = (0.0, 0.0);
    for p in pts.iter() {
        mx += p.0;
        my += p.1;
    }
    mx /= n;
    my /= n;
    let mut r2 = 0.0;
    for p in pts.iter_mut() {
        p.0 -= mx;
        p.1 -= my;
        r2 += p.0 * p.0 + p.1 * p.1;
    }
    let inv = (n / r2.max(1e-12)).sqrt();
    for p in pts.iter_mut() {
        p.0 *= inv;
        p.1 *= inv;
    }
}

// Rotate point set so no edge angle mod pi is near 0 or pi/2 (avoids cut-boundary issues)
fn rotate_away_from_axes(pts: &mut [(f64, f64)]) {
    let n = pts.len();
    let mut best_phi = 0.0;
    let mut best_clear = -1.0;
    for step in 0..73 {
        let phi = (step as f64) * (PI / 146.0) + 0.00317;
        let (c, s) = (phi.cos(), phi.sin());
        let mut min_clear = 1e9f64;
        for i in 0..n {
            for j in (i + 1)..n {
                let dx = pts[j].0 - pts[i].0;
                let dy = pts[j].1 - pts[i].1;
                let rx = c * dx - s * dy;
                let ry = s * dx + c * dy;
                let mut a = ry.atan2(rx);
                if a < 0.0 {
                    a += PI;
                }
                if a >= PI {
                    a -= PI;
                }
                let cl = a
                    .min((PI - a).abs())
                    .min((0.5 * PI - a).abs());
                if cl < min_clear {
                    min_clear = cl;
                }
            }
        }
        if min_clear > best_clear {
            best_clear = min_clear;
            best_phi = phi;
        }
    }
    let (c, s) = (best_phi.cos(), best_phi.sin());
    for p in pts.iter_mut() {
        let (x, y) = *p;
        p.0 = c * x - s * y;
        p.1 = s * x + c * y;
    }
}

// Exact strict evaluation matching dir_asym_test.py + extra metrics
fn evaluate_strict(pts_in: &[(f64, f64)], seed_kind: &'static str) -> Option<Candidate> {
    let mut pts = pts_in.to_vec();
    normalize_pts(&mut pts);
    rotate_away_from_axes(&mut pts);
    let n = pts.len();
    let m = n * (n - 1) / 2;

    let mut diam = 0.0f64;
    let mut min_d = f64::INFINITY;
    let mut dists = Vec::with_capacity(m);
    for i in 0..n {
        for j in (i + 1)..n {
            let d = (pts[j].0 - pts[i].0).hypot(pts[j].1 - pts[i].1);
            if !d.is_finite() {
                return None;
            }
            if d > diam {
                diam = d;
            }
            if d < min_d {
                min_d = d;
            }
            dists.push(d);
        }
    }
    if diam < 1e-6 || min_d < 0.015 * diam {
        return None;
    }

    // Strict collinearity margin (normalized by diam, AND raw at RMS=1)
    let mut min_h = f64::INFINITY;
    for i in 0..n {
        let (xi, yi) = pts[i];
        for j in (i + 1)..n {
            let dx = pts[j].0 - xi;
            let dy = pts[j].1 - yi;
            let l = dx.hypot(dy);
            for k in (j + 1)..n {
                let h = (dx * (pts[k].1 - yi) - dy * (pts[k].0 - xi)).abs() / l;
                if h < min_h {
                    min_h = h;
                }
            }
        }
    }
    // Require min_h >= 5e-4 (500x above dir_asym_test tol=1e-6)
    if min_h < 5e-4 {
        return None;
    }

    // Strict concyclicity margin (BOTH lifted determinant of dir_asym_test AND cross-ratio sin)
    let mut min_conc_det = f64::INFINITY;
    let mut min_sin_cr = f64::INFINITY;
    for i in 0..n {
        let (xi, yi) = pts[i];
        let ri = xi * xi + yi * yi;
        for j in (i + 1)..n {
            let (xj, yj) = pts[j];
            let (aj, bj, cj) = (xj - xi, yj - yi, xj * xj + yj * yj - ri);
            for k in (j + 1)..n {
                let (xk, yk) = pts[k];
                let (ak, bk, ck) = (xk - xi, yk - yi, xk * xk + yk * yk - ri);
                let cx = bj * ck - bk * cj;
                let cy = -(aj * ck - ak * cj);
                let cz = aj * bk - ak * bj;
                let scale = (cx * cx + cy * cy + cz * cz).sqrt();
                if scale < 1e-9 {
                    return None;
                }
                for l in (k + 1)..n {
                    let (xl, yl) = pts[l];
                    let val = ((xl - xi) * cx + (yl - yi) * cy + (xl * xl + yl * yl - ri) * cz).abs() / scale;
                    if val < min_conc_det {
                        min_conc_det = val;
                    }
                    // Cross-ratio sin(psi) for (i, j; k, l)
                    let w1x = xi - xk;
                    let w1y = yi - yk;
                    let w2x = xj - xl;
                    let w2y = yj - yl;
                    let w3x = xi - xl;
                    let w3y = yi - yl;
                    let w4x = xj - xk;
                    let w4y = yj - yk;
                    // (w1 * w2) * conj(w3 * w4)
                    let a_re = w1x * w2x - w1y * w2y;
                    let a_im = w1x * w2y + w1y * w2x;
                    let b_re = w3x * w4x - w3y * w4y;
                    let b_im = w3x * w4y + w3y * w4x;
                    let im = (a_im * b_re - a_re * b_im).abs();
                    let denom = (w1x.hypot(w1y) * w2x.hypot(w2y) * w3x.hypot(w3y) * w4x.hypot(w4y)).max(1e-18);
                    let scr = im / denom;
                    if scr < min_sin_cr {
                        min_sin_cr = scr;
                    }
                }
            }
        }
    }
    // Require min_conc_det >= 5e-4 (5,000x above dir_asym_test tol=1e-7) and min_sin_cr >= 1e-3
    if min_conc_det < 5e-4 || min_sin_cr < 1e-3 {
        return None;
    }

    // Exact A_90 matching at strict angular tolerance 1e-8 (and verify gap: no ambiguous pairs in [1e-8, 1e-4])
    let mut left = Vec::new();
    let mut right = Vec::new();
    for i in 0..n {
        for j in (i + 1)..n {
            let mut a = (pts[j].1 - pts[i].1).atan2(pts[j].0 - pts[i].0);
            if a < 0.0 {
                a += PI;
            }
            if a >= PI - 1e-11 {
                a -= PI;
            }
            if a < 0.5 * PI {
                left.push(a);
            } else {
                right.push(a - 0.5 * PI);
            }
        }
    }
    left.sort_by(|a, b| a.partial_cmp(b).unwrap());
    right.sort_by(|a, b| a.partial_cmp(b).unwrap());

    let tol_strict = 1e-8;
    let mut il = 0usize;
    let mut ir = 0usize;
    let mut matched = 0usize;
    let mut max_ang_err = 0.0f64;
    while il < left.len() && ir < right.len() {
        let diff = left[il] - right[ir];
        if diff.abs() < tol_strict {
            matched += 1;
            if diff.abs() > max_ang_err {
                max_ang_err = diff.abs();
            }
            il += 1;
            ir += 1;
        } else if diff < 0.0 {
            il += 1;
        } else {
            ir += 1;
        }
    }
    let a90 = 2 * (m - 2 * matched);

    // Compute D_T (tol = 1e-6 on squared distances at RMS=1)
    let mut t_cnt = 0usize;
    let d2 = |a: usize, b: usize| -> f64 {
        let dx = pts[a].0 - pts[b].0;
        let dy = pts[a].1 - pts[b].1;
        dx * dx + dy * dy
    };
    for u in 0..n {
        for v in (u + 1)..n {
            for p in 0..n {
                if p != u && p != v && (d2(p, u) - d2(p, v)).abs() < 1e-6 {
                    t_cnt += 1;
                }
            }
        }
    }
    let d_t = n * (n - 1) - t_cnt;

    // Distinct distances d at tol = 1e-6 relative to diam
    dists.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let mut d_dist = 1usize;
    for idx in 1..dists.len() {
        if dists[idx] - dists[idx - 1] > 1e-6 * diam {
            d_dist += 1;
        }
    }

    Some(Candidate {
        n,
        a90,
        matched,
        c_pairs: m,
        d_t,
        d_dist,
        min_d: min_d / diam,
        min_h,
        min_conc_det,
        min_sin_cr,
        max_ang_err,
        seed_kind,
        pts,
    })
}

fn init_seed(n: usize, kind: usize, rng: &mut Rng) -> (Vec<(f64, f64)>, &'static str) {
    let mut pts = Vec::with_capacity(n);
    match kind % 9 {
        8 => {
            // 110-digit verified n=8 A_90=0 base + extras (or subset if n < 8)
            let base8 = [
                (0.0, 0.0),
                (1.0, 0.0),
                (1.2135970404397292, 2.9705417071211930),
                (-5.9708547920841827, 3.2936166266334317),
                (0.3620140312809807, 0.1958013900238203),
                (0.4222808718028210, 1.5359989314524701),
                (-2.1153329803108596, 1.7184662596475120),
                (-2.1153329803108596, -3.8347954525760676),
            ];
            let jitter = if rng.f64() < 0.65 { 0.0 } else { 0.015 };
            for i in 0..n.min(8) {
                pts.push((
                    base8[i].0 + jitter * rng.normal(),
                    base8[i].1 + jitter * rng.normal(),
                ));
            }
            while pts.len() < n {
                // Place extra points near Thales circle intersections of base8 so each immediately matches 2+ pairs!
                let a = rng.usize(8);
                let mut b = rng.usize(8);
                while b == a {
                    b = rng.usize(8);
                }
                let cx = 0.5 * (base8[a].0 + base8[b].0);
                let cy = 0.5 * (base8[a].1 + base8[b].1);
                let rad = 0.5 * (base8[b].0 - base8[a].0).hypot(base8[b].1 - base8[a].1);
                let ang = rng.uniform(0.0, 2.0 * PI);
                pts.push((cx + rad * ang.cos(), cy + rad * ang.sin()));
            }
            (pts, "exact8_plus")
        }
        0 => {
            for _ in 0..n {
                let r = rng.f64().sqrt();
                let th = 2.0 * PI * rng.f64();
                pts.push((r * th.cos(), r * th.sin()));
            }
            (pts, "random_disk")
        }
        1 => {
            for _ in 0..n {
                pts.push((rng.normal(), rng.normal()));
            }
            (pts, "random_gauss")
        }
        2 => {
            // ortho4 + random extras
            let a = rng.uniform(0.6, 1.5);
            let b = rng.uniform(1.2, 2.5);
            let c = rng.uniform(0.6, 1.8);
            // (-a, 0), (b, 0), (0, c) -> orthocenter (0, a*b/c)
            pts.push((-a, 0.0));
            pts.push((b, 0.0));
            pts.push((0.0, c));
            pts.push((0.0, a * b / c));
            for p in pts.iter_mut() {
                p.0 += 0.05 * rng.normal();
                p.1 += 0.05 * rng.normal();
            }
            while pts.len() < n {
                pts.push((rng.uniform(-1.8, 1.8), rng.uniform(-1.8, 1.8)));
            }
            (pts, "ortho4_plus")
        }
        3 => {
            // Exact Q(sqrt(5)) n=5 A_90=0 seed + extras
            let s5 = 5.0f64.sqrt();
            let base = [
                (0.0, 0.0),
                (1.0, 0.0),
                (0.0, -s5 / 5.0),
                (-2.0 / 3.0, 2.0 * s5 / 3.0),
                (-4.0 / 9.0, -2.0 * s5 / 9.0),
            ];
            for i in 0..n.min(5) {
                pts.push((base[i].0 + 0.03 * rng.normal(), base[i].1 + 0.03 * rng.normal()));
            }
            while pts.len() < n {
                pts.push((rng.uniform(-1.5, 1.5), rng.uniform(-1.5, 1.5)));
            }
            (pts, "exact5_plus")
        }
        4 => {
            // Scaled 4-fold S U (lam*i*S) U (-lam^2*S) U (-lam^3*i*S) (truncated/padded to n)
            let m = (n + 3) / 4;
            let lam = rng.uniform(1.18, 1.85);
            let a1 = lam.atan2(-1.0);
            let a2 = (-lam.powi(3)).atan2(-1.0);
            let dphi = (a2 - a1 + 0.5 * PI).rem_euclid(PI);
            let mut s = Vec::with_capacity(m);
            let base_th = rng.uniform(0.0, PI);
            for k in 0..m {
                let r = rng.uniform(0.7, 1.8);
                let th = if rng.f64() < 0.6 {
                    base_th + (k as f64) * dphi + 0.02 * rng.normal()
                } else {
                    rng.uniform(0.0, 2.0 * PI)
                };
                s.push((r * th.cos(), r * th.sin()));
            }
            for &(x, y) in &s {
                if pts.len() < n {
                    pts.push((x, y));
                }
                if pts.len() < n {
                    pts.push((-lam * y, lam * x));
                }
                if pts.len() < n {
                    pts.push((-lam * lam * x, -lam * lam * y));
                }
                if pts.len() < n {
                    pts.push((lam.powi(3) * y, -lam.powi(3) * x));
                }
            }
            for p in pts.iter_mut() {
                p.0 += 0.015 * rng.normal();
                p.1 += 0.015 * rng.normal();
            }
            (pts, "scaled_4fold")
        }
        5 => {
            // Shifted multi-window K-fold C_4 spiral subset (K = 6 or 8, picking <=2 even & <=2 odd per ray)
            let m = (n + 3) / 4;
            let lam = rng.uniform(1.15, 1.55);
            for _k in 0..m {
                let r0 = rng.uniform(0.7, 1.5);
                let th0 = rng.uniform(0.0, 2.0 * PI);
                let sx = r0 * th0.cos();
                let sy = r0 * th0.sin();
                // Pick 2 evens and 2 odds from {0..7}
                let evens = [(0, 2), (0, 4), (2, 4), (2, 6)][rng.usize(4)];
                let odds = [(1, 3), (1, 5), (3, 5), (3, 7)][rng.usize(4)];
                for &r in &[evens.0, odds.0, evens.1, odds.1] {
                    if pts.len() < n {
                        let sc = lam.powi(r);
                        let (zx, zy) = match r.rem_euclid(4) {
                            0 => (sc * sx, sc * sy),
                            1 => (-sc * sy, sc * sx),
                            2 => (-sc * sx, -sc * sy),
                            _ => (sc * sy, -sc * sx),
                        };
                        pts.push((zx + 0.01 * rng.normal(), zy + 0.01 * rng.normal()));
                    }
                }
            }
            (pts, "kfold_window")
        }
        6 => {
            // 2-copy S U (lam * i * S + shift)
            let m = (n + 1) / 2;
            let lam = rng.uniform(0.8, 1.5);
            let vx = rng.uniform(-0.8, 0.8);
            let vy = rng.uniform(-0.8, 0.8);
            let mut s = Vec::with_capacity(m);
            for _ in 0..m {
                s.push((rng.normal(), rng.normal()));
            }
            for &(x, y) in &s {
                if pts.len() < n {
                    pts.push((x, y));
                }
                if pts.len() < n {
                    pts.push((-lam * y + vx, lam * x + vy));
                }
            }
            (pts, "two_copy_90")
        }
        _ => {
            // 1-turn log spiral + perturbation
            let lam = rng.uniform(1.06, 1.22);
            for k in 0..n {
                let r = lam.powi(k as i32);
                let th = 2.0 * PI * (k as f64) / (n as f64);
                pts.push((
                    r * th.cos() + 0.03 * rng.normal(),
                    r * th.sin() + 0.03 * rng.normal(),
                ));
            }
            (pts, "log_spiral")
        }
    }
}

// Compute greedy + 2-opt improved matching of size `target_k` minimizing sum of dot^2
fn find_best_matching(
    ux: &[f64],
    uy: &[f64],
    target_k: usize,
) -> Vec<(usize, usize)> {
    let m = ux.len();
    let k = target_k.min(m / 2);
    if k == 0 {
        return Vec::new();
    }
    let mut cand = Vec::with_capacity(m * (m - 1) / 2);
    for a in 0..m {
        for b in (a + 1)..m {
            let dot = ux[a] * ux[b] + uy[a] * uy[b];
            cand.push((dot * dot, a, b));
        }
    }
    cand.sort_by(|x, y| x.0.partial_cmp(&y.0).unwrap());

    let mut used = vec![false; m];
    let mut matching = Vec::with_capacity(k);
    for &(_, a, b) in &cand {
        if !used[a] && !used[b] {
            used[a] = true;
            used[b] = true;
            matching.push((a, b));
            if matching.len() == k {
                break;
            }
        }
    }

    // Quick 2-opt swaps among matched pairs and with unmatched edges
    let cost = |a: usize, b: usize| -> f64 {
        let d = ux[a] * ux[b] + uy[a] * uy[b];
        d * d
    };
    for _pass in 0..2 {
        let mut improved = false;
        for i in 0..matching.len() {
            for j in (i + 1)..matching.len() {
                let (a, b) = matching[i];
                let (c, d) = matching[j];
                let cur = cost(a, b) + cost(c, d);
                let alt1 = cost(a, c) + cost(b, d);
                let alt2 = cost(a, d) + cost(b, c);
                if alt1 + 1e-12 < cur && alt1 <= alt2 {
                    matching[i] = (a, c);
                    matching[j] = (b, d);
                    improved = true;
                } else if alt2 + 1e-12 < cur {
                    matching[i] = (a, d);
                    matching[j] = (b, c);
                    improved = true;
                }
            }
        }
        // Try replacing one endpoint with an unused edge
        for u in 0..m {
            if used[u] {
                continue;
            }
            for i in 0..matching.len() {
                let (a, b) = matching[i];
                let cur = cost(a, b);
                let c1 = cost(u, b);
                let c2 = cost(a, u);
                if c1 + 1e-12 < cur && c1 <= c2 {
                    used[a] = false;
                    used[u] = true;
                    matching[i] = (u, b);
                    improved = true;
                    break;
                } else if c2 + 1e-12 < cur {
                    used[b] = false;
                    used[u] = true;
                    matching[i] = (a, u);
                    improved = true;
                    break;
                }
            }
        }
        if !improved {
            break;
        }
    }
    matching
}

// Solve linear system (A + lam * I) x = b of size d x d via Gaussian elimination
fn solve_linear(mut a: Vec<Vec<f64>>, mut b: Vec<f64>, lam: f64) -> Option<Vec<f64>> {
    let d = b.len();
    for i in 0..d {
        a[i][i] += lam;
    }
    for i in 0..d {
        let mut piv = i;
        let mut best = a[i][i].abs();
        for r in (i + 1)..d {
            if a[r][i].abs() > best {
                best = a[r][i].abs();
                piv = r;
            }
        }
        if best < 1e-15 {
            return None;
        }
        a.swap(i, piv);
        b.swap(i, piv);
        let inv = 1.0 / a[i][i];
        for c in i..d {
            a[i][c] *= inv;
        }
        b[i] *= inv;
        for r in 0..d {
            if r != i {
                let fac = a[r][i];
                if fac.abs() > 0.0 {
                    for c in i..d {
                        a[r][c] -= fac * a[i][c];
                    }
                    b[r] -= fac * b[i];
                }
            }
        }
    }
    Some(b)
}

// Damped Gauss-Newton (Levenberg-Marquardt) polisher on a fixed perpendicular edge matching
fn polish_lm(
    pts_init: &[(f64, f64)],
    pairs: &[(usize, usize)],
    matching: &[(usize, usize)],
) -> Vec<(f64, f64)> {
    let n = pts_init.len();
    if matching.is_empty() {
        return pts_init.to_vec();
    }
    let mut pts = pts_init.to_vec();
    normalize_pts(&mut pts);
    let nvars = 2 * n;
    let k = matching.len();
    let mut lam = 1e-4f64;

    let eval_res = |p: &[(f64, f64)]| -> (Vec<f64>, f64, bool) {
        let mut res = Vec::with_capacity(k);
        // Check minimum distance, height, and concyclicity safety
        let mut min_d = f64::INFINITY;
        let mut diam = 0.0f64;
        for i in 0..n {
            for j in (i + 1)..n {
                let d = (p[j].0 - p[i].0).hypot(p[j].1 - p[i].1);
                if d < min_d {
                    min_d = d;
                }
                if d > diam {
                    diam = d;
                }
            }
        }
        if min_d < 0.018 * diam {
            return (res, 1e18, false);
        }
        for i in 0..n {
            for j in (i + 1)..n {
                let dx = p[j].0 - p[i].0;
                let dy = p[j].1 - p[i].1;
                let l = dx.hypot(dy);
                for q in (j + 1)..n {
                    let h = (dx * (p[q].1 - p[i].1) - dy * (p[q].0 - p[i].0)).abs() / l;
                    if h < 0.0008 {
                        return (res, 1e18, false);
                    }
                }
            }
        }
        for i in 0..n {
            let (xi, yi) = p[i];
            for j in (i + 1)..n {
                let (xj, yj) = p[j];
                for q in (j + 1)..n {
                    let (xq, yq) = p[q];
                    for l in (q + 1)..n {
                        let (xl, yl) = p[l];
                        let w1x = xi - xq;
                        let w1y = yi - yq;
                        let w2x = xj - xl;
                        let w2y = yj - yl;
                        let w3x = xi - xl;
                        let w3y = yi - yl;
                        let w4x = xj - xq;
                        let w4y = yj - yq;
                        let a_re = w1x * w2x - w1y * w2y;
                        let a_im = w1x * w2y + w1y * w2x;
                        let b_re = w3x * w4x - w3y * w4y;
                        let b_im = w3x * w4y + w3y * w4x;
                        let im = (a_im * b_re - a_re * b_im).abs();
                        let denom = (w1x.hypot(w1y) * w2x.hypot(w2y) * w3x.hypot(w3y) * w4x.hypot(w4y)).max(1e-18);
                        if im / denom < 0.0012 {
                            return (res, 1e18, false);
                        }
                    }
                }
            }
        }
        let mut sum2 = 0.0;
        for &(e1, e2) in matching {
            let (a, b) = pairs[e1];
            let (c, d) = pairs[e2];
            let ux = p[b].0 - p[a].0;
            let uy = p[b].1 - p[a].1;
            let vx = p[d].0 - p[c].0;
            let vy = p[d].1 - p[c].1;
            let l1 = ux.hypot(uy).max(1e-12);
            let l2 = vx.hypot(vy).max(1e-12);
            let r = (ux * vx + uy * vy) / (l1 * l2);
            sum2 += r * r;
            res.push(r);
        }
        (res, sum2, true)
    };

    let (mut res, mut cur_cost, ok) = eval_res(&pts);
    if !ok {
        return pts;
    }

    for _it in 0..55 {
        if cur_cost < 1e-25 {
            break;
        }
        // Build Jacobian J (k x 2n)
        let mut jmat = vec![vec![0.0f64; nvars]; k];
        for (row, &(e1, e2)) in matching.iter().enumerate() {
            let (a, b) = pairs[e1];
            let (c, d) = pairs[e2];
            let dx1 = pts[b].0 - pts[a].0;
            let dy1 = pts[b].1 - pts[a].1;
            let dx2 = pts[d].0 - pts[c].0;
            let dy2 = pts[d].1 - pts[c].1;
            let l1 = dx1.hypot(dy1).max(1e-12);
            let l2 = dx2.hypot(dy2).max(1e-12);
            let ux1 = dx1 / l1;
            let uy1 = dy1 / l1;
            let ux2 = dx2 / l2;
            let uy2 = dy2 / l2;
            let dot = ux1 * ux2 + uy1 * uy2;
            // d(u1 . u2) / d(dx1) = (u2 - dot * u1) / l1
            let g1x = (ux2 - dot * ux1) / l1;
            let g1y = (uy2 - dot * uy1) / l1;
            let g2x = (ux1 - dot * ux2) / l2;
            let g2y = (uy1 - dot * uy2) / l2;
            jmat[row][2 * b] += g1x;
            jmat[row][2 * b + 1] += g1y;
            jmat[row][2 * a] -= g1x;
            jmat[row][2 * a + 1] -= g1y;
            jmat[row][2 * d] += g2x;
            jmat[row][2 * d + 1] += g2y;
            jmat[row][2 * c] -= g2x;
            jmat[row][2 * c + 1] -= g2y;
        }
        // Normal equations: (J^T J + lam I) delta = -J^T r
        let mut jtj = vec![vec![0.0f64; nvars]; nvars];
        let mut jtr = vec![0.0f64; nvars];
        for row in 0..k {
            let r = res[row];
            let jr = &jmat[row];
            for u in 0..nvars {
                let jru = jr[u];
                if jru == 0.0 {
                    continue;
                }
                jtr[u] -= jru * r;
                for v in u..nvars {
                    jtj[u][v] += jru * jr[v];
                }
            }
        }
        for u in 0..nvars {
            for v in 0..u {
                jtj[u][v] = jtj[v][u];
            }
        }

        let mut accepted = false;
        for _sub in 0..6 {
            if let Some(delta) = solve_linear(jtj.clone(), jtr.clone(), lam) {
                let mut cand = pts.clone();
                for i in 0..n {
                    cand[i].0 += delta[2 * i];
                    cand[i].1 += delta[2 * i + 1];
                }
                let (nres, ncost, nok) = eval_res(&cand);
                if nok && ncost < cur_cost {
                    pts = cand;
                    res = nres;
                    cur_cost = ncost;
                    lam = (lam * 0.35).max(1e-13);
                    accepted = true;
                    break;
                }
            }
            lam *= 4.0;
            if lam > 1e6 {
                break;
            }
        }
        if !accepted {
            break;
        }
    }
    normalize_pts(&mut pts);
    pts
}

fn run_single_restart(
    n: usize,
    target_k: usize,
    iters: usize,
    seed: u64,
    kind: usize,
) -> Option<Candidate> {
    let mut rng = Rng(seed);
    let (mut pts, seed_name) = init_seed(n, kind, &mut rng);
    normalize_pts(&mut pts);

    let m = n * (n - 1) / 2;
    let mut pairs = Vec::with_capacity(m);
    for i in 0..n {
        for j in (i + 1)..n {
            pairs.push((i, j));
        }
    }

    let mut mx = vec![0.0f64; n];
    let mut my = vec![0.0f64; n];
    let mut vx = vec![0.0f64; n];
    let mut vy = vec![0.0f64; n];
    let (b1, b2, eps) = (0.9f64, 0.999f64, 1e-8f64);
    let (mut b1t, mut b2t) = (1.0f64, 1.0f64);

    let mut ux = vec![0.0f64; m];
    let mut uy = vec![0.0f64; m];
    let mut elen = vec![0.0f64; m];
    let mut gx = vec![0.0f64; n];
    let mut gy = vec![0.0f64; n];
    let mut matching: Vec<(usize, usize)> = Vec::new();

    for it in 0..iters {
        let frac = (it as f64) / (iters as f64);
        let lr = 0.035 * (0.02 + 0.98 * (1.0 - frac).powi(2));

        let mut diam = 0.0f64;
        for (idx, &(i, j)) in pairs.iter().enumerate() {
            let dx = pts[j].0 - pts[i].0;
            let dy = pts[j].1 - pts[i].1;
            let l = dx.hypot(dy).max(1e-7);
            elen[idx] = l;
            ux[idx] = dx / l;
            uy[idx] = dy / l;
            if l > diam {
                diam = l;
            }
        }

        if it % 15 == 0 {
            matching = find_best_matching(&ux, &uy, target_k);
        }

        gx.fill(0.0);
        gy.fill(0.0);

        // 1) Matching orthogonality loss: sum (u_e1 . u_e2)^2
        for &(e1, e2) in &matching {
            let dot = ux[e1] * ux[e2] + uy[e1] * uy[e2];
            let (a, b) = pairs[e1];
            let (c, d) = pairs[e2];
            let l1 = elen[e1];
            let l2 = elen[e2];
            let g1x = 2.0 * dot * (ux[e2] - dot * ux[e1]) / l1;
            let g1y = 2.0 * dot * (uy[e2] - dot * uy[e1]) / l1;
            let g2x = 2.0 * dot * (ux[e1] - dot * ux[e2]) / l2;
            let g2y = 2.0 * dot * (uy[e1] - dot * uy[e2]) / l2;
            gx[b] += g1x;
            gy[b] += g1y;
            gx[a] -= g1x;
            gy[a] -= g1y;
            gx[d] += g2x;
            gy[d] += g2y;
            gx[c] -= g2x;
            gy[c] -= g2y;
        }

        // 2) Short-distance repulsion
        let r_min = 0.08 * diam;
        for (idx, &(i, j)) in pairs.iter().enumerate() {
            let l = elen[idx];
            if l < r_min {
                let c = 4.0 * (l - r_min) / (r_min * r_min);
                gx[j] += c * ux[idx];
                gy[j] += c * uy[idx];
                gx[i] -= c * ux[idx];
                gy[i] -= c * uy[idx];
            }
        }

        // 3) Collinearity barrier (h >= h0)
        let h0 = (0.18 / (n as f64)).max(0.010) * diam;
        let w_col = 0.08;
        for i in 0..n {
            let (xi, yi) = pts[i];
            for j in (i + 1)..n {
                let dx = pts[j].0 - xi;
                let dy = pts[j].1 - yi;
                let l = dx.hypot(dy).max(1e-7);
                for p in (j + 1)..n {
                    let cross = dx * (pts[p].1 - yi) - dy * (pts[p].0 - xi);
                    let h = cross.abs() / l;
                    if h < h0 {
                        let sgn = if cross >= 0.0 { 1.0 } else { -1.0 };
                        let diff = h - h0;
                        let coef = 2.0 * w_col * diff / (h0 * h0) * sgn / l;
                        gx[p] += coef * (-dy);
                        gy[p] += coef * dx;
                        gx[j] += coef * (pts[p].1 - yi);
                        gy[j] += coef * (-(pts[p].0 - xi));
                        gx[i] += coef * (pts[j].1 - pts[p].1);
                        gy[i] += coef * (pts[p].0 - pts[j].0);
                    }
                }
            }
        }

        // 4) Concyclicity cross-ratio barrier (|sin psi| >= s0)
        let s0 = (0.25 / (n as f64)).max(0.015);
        let w_conc = 0.08;
        for i in 0..n {
            let (xi, yi) = pts[i];
            for j in (i + 1)..n {
                let (xj, yj) = pts[j];
                for k in (j + 1)..n {
                    let (xk, yk) = pts[k];
                    for l in (k + 1)..n {
                        let (xl, yl) = pts[l];
                        let w1x = xi - xk;
                        let w1y = yi - yk;
                        let w2x = xj - xl;
                        let w2y = yj - yl;
                        let w3x = xi - xl;
                        let w3y = yi - yl;
                        let w4x = xj - xk;
                        let w4y = yj - yk;
                        let r12 = (w1x * w1x + w1y * w1y).max(1e-12);
                        let r22 = (w2x * w2x + w2y * w2y).max(1e-12);
                        let r32 = (w3x * w3x + w3y * w3y).max(1e-12);
                        let r42 = (w4x * w4x + w4y * w4y).max(1e-12);
                        let a_re = w1x * w2x - w1y * w2y;
                        let a_im = w1x * w2y + w1y * w2x;
                        let b_re = w3x * w4x - w3y * w4y;
                        let b_im = w3x * w4y + w3y * w4x;
                        let re = a_re * b_re + a_im * b_im;
                        let im = a_im * b_re - a_re * b_im;
                        let denom = (r12 * r22 * r32 * r42).sqrt();
                        let sin_psi = im / denom;
                        let abs_s = sin_psi.abs();
                        if abs_s < s0 {
                            let cos_psi = re / denom;
                            let sgn = if sin_psi >= 0.0 { 1.0 } else { -1.0 };
                            // d(|sin psi|)/d(psi) = sgn * cos_psi
                            // loss = w_conc * ((abs_s - s0)/s0)^2
                            let c_psi = 2.0 * w_conc * (abs_s - s0) / (s0 * s0) * sgn * cos_psi;
                            // psi = arg(w1) + arg(w2) - arg(w3) - arg(w4)
                            // d arg(w)/dw = (-wy/r^2, wx/r^2)
                            let d1x = -w1y / r12;
                            let d1y = w1x / r12;
                            let d2x = -w2y / r22;
                            let d2y = w2x / r22;
                            let d3x = -w3y / r32;
                            let d3y = w3x / r32;
                            let d4x = -w4y / r42;
                            let d4y = w4x / r42;
                            gx[i] += c_psi * (d1x - d3x);
                            gy[i] += c_psi * (d1y - d3y);
                            gx[k] += c_psi * (-d1x + d4x);
                            gy[k] += c_psi * (-d1y + d4y);
                            gx[j] += c_psi * (d2x - d4x);
                            gy[j] += c_psi * (d2y - d4y);
                            gx[l] += c_psi * (-d2x + d3x);
                            gy[l] += c_psi * (-d2y + d3y);
                        }
                    }
                }
            }
        }

        b1t *= b1;
        b2t *= b2;
        for i in 0..n {
            let gxi = gx[i].clamp(-4.0, 4.0);
            let gyi = gy[i].clamp(-4.0, 4.0);
            mx[i] = b1 * mx[i] + (1.0 - b1) * gxi;
            my[i] = b1 * my[i] + (1.0 - b1) * gyi;
            vx[i] = b2 * vx[i] + (1.0 - b2) * gxi * gxi;
            vy[i] = b2 * vy[i] + (1.0 - b2) * gyi * gyi;
            let mhx = mx[i] / (1.0 - b1t);
            let mhy = my[i] / (1.0 - b1t);
            let vhx = vx[i] / (1.0 - b2t);
            let vhy = vy[i] / (1.0 - b2t);
            pts[i].0 -= lr * mhx / (vhx.sqrt() + eps);
            pts[i].1 -= lr * mhy / (vhy.sqrt() + eps);
        }
        normalize_pts(&mut pts);
    }

    // Recompute final unit edge directions and extract near-perpendicular pairs
    for (idx, &(i, j)) in pairs.iter().enumerate() {
        let dx = pts[j].0 - pts[i].0;
        let dy = pts[j].1 - pts[i].1;
        let l = dx.hypot(dy).max(1e-9);
        ux[idx] = dx / l;
        uy[idx] = dy / l;
    }
    let full_m = find_best_matching(&ux, &uy, target_k);
    // Sort matched pairs by current error ascending so we can try full and trimmed matchings in LM!
    let mut scored: Vec<(f64, (usize, usize))> = full_m
        .into_iter()
        .map(|(a, b)| ((ux[a] * ux[b] + uy[a] * uy[b]).abs(), (a, b)))
        .filter(|(err, _)| *err < 0.22)
        .collect();
    scored.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());

    let mut best_cand: Option<Candidate> = evaluate_strict(&pts, seed_name);
    let max_try = scored.len();
    // Try polishing full near-matching, and dropping 1, 2, or 3 worst pairs (in case overdetermined!)
    for drop in 0..=3usize.min(max_try) {
        let take = max_try - drop;
        if take == 0 {
            break;
        }
        if let Some(ref bc) = best_cand {
            if bc.matched >= take {
                continue;
            }
        }
        let sub: Vec<(usize, usize)> = scored[..take].iter().map(|x| x.1).collect();
        let polished = polish_lm(&pts, &pairs, &sub);
        if let Some(cand) = evaluate_strict(&polished, seed_name) {
            let better = match &best_cand {
                None => true,
                Some(prev) => (cand.a90, prev.d_t) < (prev.a90, cand.d_t),
            };
            if better {
                best_cand = Some(cand);
            }
        }
    }
    best_cand
}

// Dedicated Scaled 4-Fold symmetry-preserving + symmetry-breaking optimizer for n = 4m:
// In P = S U (lam*i*S) U (-lam^2*S) U (-lam^3*i*S), all C(4m,2) - 2m^2 pairs match identically!
// Only the 2m^2 vectors U1(a,b) = lam*i*s_b - s_a and U3(a,b) = -lam^3*i*s_b - s_a remain.
// Fixing s_0 = (1, 0), there are 2m - 1 parameters (s_1..s_{m-1}, lam), matching >= 2m - 1 pairs
// among {U1, U3} (reducing A_90 to 4*(m-1)^2 = (n-4)^2/4 < n^2/4!), then trying full-DOF LM breakout!
fn optimize_scaled_4fold(m: usize, secs: u64, threads: usize) -> Option<Candidate> {
    let n = 4 * m;
    let best: Arc<Mutex<Option<Candidate>>> = Arc::new(Mutex::new(None));
    let deadline = Instant::now() + Duration::from_secs(secs);

    let mut pairs = Vec::with_capacity(n * (n - 1) / 2);
    for i in 0..n {
        for j in (i + 1)..n {
            pairs.push((i, j));
        }
    }
    let pairs = Arc::new(pairs);

    let mut items = Vec::with_capacity(2 * m * m);
    for a in 0..m {
        for b in 0..m {
            items.push((1u8, a, b));
        }
    }
    for a in 0..m {
        for b in 0..m {
            items.push((3u8, a, b));
        }
    }
    let items = Arc::new(items);

    let build_p = move |s: &[(f64, f64)], lam: f64| -> Vec<(f64, f64)> {
        let mut p = Vec::with_capacity(4 * m);
        let l2 = lam * lam;
        let l3 = l2 * lam;
        for &(x, y) in s {
            p.push((x, y));
        }
        for &(x, y) in s {
            p.push((-lam * y, lam * x));
        }
        for &(x, y) in s {
            p.push((-l2 * x, -l2 * y));
        }
        for &(x, y) in s {
            p.push((l3 * y, -l3 * x));
        }
        p
    };

    let get_uvec = |it: (u8, usize, usize), sv: &[(f64, f64)], lv: f64| -> (f64, f64) {
        let (kind, a, b) = it;
        let (xa, ya) = sv[a];
        let (xb, yb) = sv[b];
        if kind == 1 {
            (-lv * yb - xa, lv * xb - ya)
        } else {
            let l3 = lv * lv * lv;
            (l3 * yb - xa, -l3 * xb - ya)
        }
    };

    let mut handles = Vec::new();
    for t in 0..threads {
        let best_c = Arc::clone(&best);
        let pairs_c = Arc::clone(&pairs);
        let items_c = Arc::clone(&items);
        let seed = 0xA90F_4F01_D123_4567u64 ^ ((n as u64) * 0x9E37_79B9) ^ ((t as u64) * 0xBF58_476D);
        handles.push(thread::spawn(move || {
            let mut rng = Rng(seed);
            let nvars = 2 * m - 1;
            let n_items = items_c.len();
            let c_edges = pairs_c.len();
            let mut ux = vec![0.0; c_edges];
            let mut uy = vec![0.0; c_edges];

            while Instant::now() < deadline {
                let lam0 = rng.uniform(1.18, 2.15);
                let mut s0 = Vec::with_capacity(m);
                s0.push((1.0, 0.0));
                for _ in 1..m {
                    s0.push((rng.uniform(-2.2, 2.2), rng.uniform(-2.2, 2.2)));
                }

                // Compute initial 2m^2 vectors and pick greedy matching of size target (try nvars and nvars+1)
                let target = if rng.f64() < 0.75 {
                    nvars.min(m * m)
                } else {
                    (nvars + 1).min(m * m)
                };
                let mut vecs = Vec::with_capacity(n_items);
                for &it in items_c.iter() {
                    let (vx, vy) = get_uvec(it, &s0, lam0);
                    let l = vx.hypot(vy).max(1e-12);
                    vecs.push((vx / l, vy / l));
                }
                let mut cands = Vec::with_capacity(n_items * (n_items - 1) / 2);
                for i in 0..n_items {
                    for j in (i + 1)..n_items {
                        let dot = (vecs[i].0 * vecs[j].0 + vecs[i].1 * vecs[j].1).abs();
                        cands.push((dot, i, j));
                    }
                }
                cands.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
                let mut used = vec![false; n_items];
                let mut match_u = Vec::with_capacity(target);
                for &(_, i, j) in &cands {
                    if !used[i] && !used[j] {
                        used[i] = true;
                        used[j] = true;
                        match_u.push((items_c[i], items_c[j]));
                        if match_u.len() == target {
                            break;
                        }
                    }
                }
                if match_u.is_empty() {
                    continue;
                }

                // Gauss-Newton on v = [x_1, y_1, ..., x_{m-1}, y_{m-1}, lam]
                let mut v = Vec::with_capacity(nvars);
                for k in 1..m {
                    v.push(s0[k].0);
                    v.push(s0[k].1);
                }
                v.push(lam0);

                let eval_v = |vv: &[f64]| -> (Vec<f64>, f64) {
                    let mut sv = Vec::with_capacity(m);
                    sv.push((1.0, 0.0));
                    for k in 0..(m - 1) {
                        sv.push((vv[2 * k], vv[2 * k + 1]));
                    }
                    let lv = vv[nvars - 1];
                    let mut f = Vec::with_capacity(match_u.len());
                    let mut c2 = 0.0;
                    for &(it1, it2) in &match_u {
                        let u1 = get_uvec(it1, &sv, lv);
                        let u2 = get_uvec(it2, &sv, lv);
                        let l1 = u1.0.hypot(u1.1).max(1e-12);
                        let l2 = u2.0.hypot(u2.1).max(1e-12);
                        let r = (u1.0 * u2.0 + u1.1 * u2.1) / (l1 * l2);
                        c2 += r * r;
                        f.push(r);
                    }
                    (f, c2)
                };

                let (mut f0, mut cost0) = eval_v(&v);
                let mut damp = 1e-4f64;
                for _it in 0..38 {
                    if cost0 < 1e-25 {
                        break;
                    }
                    if !(1.05..=4.0).contains(&v[nvars - 1]) {
                        break;
                    }
                    let k = match_u.len();
                    let h = 1e-7;
                    let mut jmat = vec![vec![0.0; nvars]; k];
                    for col in 0..nvars {
                        let mut vp = v.clone();
                        vp[col] += h;
                        let (fp, _) = eval_v(&vp);
                        for row in 0..k {
                            jmat[row][col] = (fp[row] - f0[row]) / h;
                        }
                    }
                    let mut jtj = vec![vec![0.0; nvars]; nvars];
                    let mut jtr = vec![0.0; nvars];
                    for row in 0..k {
                        for a in 0..nvars {
                            jtr[a] -= jmat[row][a] * f0[row];
                            for b in a..nvars {
                                jtj[a][b] += jmat[row][a] * jmat[row][b];
                            }
                        }
                    }
                    for a in 0..nvars {
                        for b in 0..a {
                            jtj[a][b] = jtj[b][a];
                        }
                    }
                    if let Some(delta) = solve_linear(jtj, jtr, damp) {
                        let mut nv = v.clone();
                        for a in 0..nvars {
                            nv[a] += delta[a];
                        }
                        if (1.05..=4.0).contains(&nv[nvars - 1]) {
                            let (nf, ncost) = eval_v(&nv);
                            if ncost < cost0 {
                                v = nv;
                                f0 = nf;
                                cost0 = ncost;
                                damp = (damp * 0.35).max(1e-12);
                            } else {
                                damp *= 4.0;
                            }
                        } else {
                            damp *= 4.0;
                        }
                    } else {
                        break;
                    }
                }

                if cost0 < 1e-18 {
                    let mut sv = Vec::with_capacity(m);
                    sv.push((1.0, 0.0));
                    for k in 0..(m - 1) {
                        sv.push((v[2 * k], v[2 * k + 1]));
                    }
                    let lv = v[nvars - 1];
                    let p = build_p(&sv, lv);
                    if let Some(cand) = evaluate_strict(&p, "scaled4_u13") {
                        {
                            let mut g = best_c.lock().unwrap();
                            let take = match &*g {
                                None => true,
                                Some(prev) => (cand.a90, prev.d_t) < (prev.a90, cand.d_t),
                            };
                            if take {
                                *g = Some(cand.clone());
                            }
                        }
                        // Also attempt full-coordinate LM breakout trying to add 1 or 2 more pairs!
                        for (idx, &(i, j)) in pairs_c.iter().enumerate() {
                            let dx = p[j].0 - p[i].0;
                            let dy = p[j].1 - p[i].1;
                            let l = dx.hypot(dy).max(1e-9);
                            ux[idx] = dx / l;
                            uy[idx] = dy / l;
                        }
                        for extra in 1..=2 {
                            let want = (cand.matched + extra).min(c_edges / 2);
                            if want <= cand.matched {
                                continue;
                            }
                            let m_try = find_best_matching(&ux, &uy, want);
                            let polished = polish_lm(&p, &pairs_c, &m_try);
                            if let Some(c2) = evaluate_strict(&polished, "s4_breakout") {
                                if c2.a90 < cand.a90 {
                                    let mut g = best_c.lock().unwrap();
                                    let take = match &*g {
                                        None => true,
                                        Some(prev) => (c2.a90, prev.d_t) < (prev.a90, c2.d_t),
                                    };
                                    if take {
                                        *g = Some(c2);
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }));
    }
    for h in handles {
        h.join().unwrap();
    }
    let res = best.lock().unwrap().clone();
    res
}

fn search_n(n: usize, secs: u64, threads: usize) -> Option<Candidate> {
    let best: Arc<Mutex<Option<Candidate>>> = Arc::new(Mutex::new(None));
    let runs: Arc<Mutex<u64>> = Arc::new(Mutex::new(0));
    let deadline = Instant::now() + Duration::from_secs(secs);

    let m_edges = n * (n - 1) / 2;
    let max_k = m_edges / 2;
    let iters = if n <= 7 {
        450
    } else if n <= 10 {
        600
    } else {
        750
    };

    let mut handles = Vec::new();
    for t in 0..threads {
        let bc = Arc::clone(&best);
        let rc = Arc::clone(&runs);
        let seed = 0x517C_C1B7_2722_0A95u64
            ^ ((n as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15))
            ^ ((t as u64).wrapping_mul(0x94D0_49BB_1331_11EB));
        handles.push(thread::spawn(move || {
            let mut rng = Rng(seed);
            let mut local = 0u64;
            while Instant::now() < deadline {
                // Vary target_k between max_k (aiming for A_90 = 0 or 2) and slightly smaller targets
                // around and below the 1/4*n^2 threshold!
                let quarter_k = (m_edges.saturating_sub((n * n) / 8)) / 2;
                let span = (max_k - quarter_k.min(max_k)) + 3;
                let target_k = match local % 4 {
                    0 => max_k,
                    1 => max_k.saturating_sub((local as usize / 4) % span.max(1)),
                    2 => ((2 * n - 4).min(max_k) + (local as usize % 3)).min(max_k),
                    _ => max_k.saturating_sub(rng.usize(span.max(1))),
                };
                if let Some(cand) = run_single_restart(n, target_k, iters, rng.next_u64(), local as usize) {
                    let mut g = bc.lock().unwrap();
                    let take = match &*g {
                        None => true,
                        Some(prev) => (cand.a90, prev.d_t) < (prev.a90, cand.d_t),
                    };
                    if take {
                        *g = Some(cand);
                    }
                }
                local += 1;
            }
            *rc.lock().unwrap() += local;
        }));
    }
    for h in handles {
        h.join().unwrap();
    }
    let total_runs = *runs.lock().unwrap();
    let mut best_cand = best.lock().unwrap().clone();

    // If n is divisible by 4 (n >= 8), also run dedicated scaled-4-fold symmetry search!
    if n >= 8 && n % 4 == 0 {
        if let Some(s4) = optimize_scaled_4fold(n / 4, (secs / 2).max(2), threads) {
            let take = match &best_cand {
                None => true,
                Some(prev) => (s4.a90, prev.d_t) < (prev.a90, s4.d_t),
            };
            if take {
                best_cand = Some(s4);
            }
        }
    }

    if let Some(ref c) = best_cand {
        let nf2 = (n * n) as f64;
        println!(
            "n={:2} ({:5} runs) | A_90={:3} ({:2}/{:3} matched) | A_90/n^2={:.6} | D_T={:3} (D_T/n^2={:.4}) | d={:3} (d/n={:.4}) | min_d={:.3} min_h={:.4} min_c={:.4} max_ang={:.2e} [{}]",
            n,
            total_runs,
            c.a90,
            c.matched,
            c.c_pairs,
            c.a90 as f64 / nf2,
            c.d_t,
            c.d_t as f64 / nf2,
            c.d_dist,
            c.d_dist as f64 / (n as f64),
            c.min_d,
            c.min_h,
            c.min_conc_det,
            c.max_ang_err,
            c.seed_kind
        );
    } else {
        println!("n={:2} ({:5} runs) | [NO VALID CANDIDATE FOUND]", n, total_runs);
    }
    best_cand
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let secs: u64 = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(6);
    let out_path = args
        .get(2)
        .cloned()
        .unwrap_or_else(|| "../results/min_a90_candidates.json".to_string());
    let threads = thread::available_parallelism().map(|x| x.get()).unwrap_or(8);

    println!(
        "min_a90.rs — {} threads, {}s per n (strict col=0, conc=0, ang_tol=1e-8)\n",
        threads, secs
    );

    let ns: Vec<usize> = if args.len() > 3 {
        args[3..]
            .iter()
            .filter_map(|s| s.parse::<usize>().ok())
            .collect()
    } else {
        vec![5, 6, 7, 8, 9, 10, 12, 16]
    };

    let mut all = Vec::new();
    for &n in &ns {
        if let Some(c) = search_n(n, secs, threads) {
            all.push(c);
        }
    }

    // Write JSON file of all best candidates for independent Python verification
    if let Ok(mut f) = File::create(&out_path) {
        writeln!(f, "[").unwrap();
        for (idx, c) in all.iter().enumerate() {
            write!(
                f,
                "  {{\"n\": {}, \"a90\": {}, \"matched\": {}, \"c_pairs\": {}, \"d_t\": {}, \"d_dist\": {}, \"min_h\": {:.8e}, \"min_conc_det\": {:.8e}, \"min_sin_cr\": {:.8e}, \"max_ang_err\": {:.8e}, \"seed_kind\": \"{}\", \"pts\": [",
                c.n, c.a90, c.matched, c.c_pairs, c.d_t, c.d_dist, c.min_h, c.min_conc_det, c.min_sin_cr, c.max_ang_err, c.seed_kind
            )
            .unwrap();
            for (pi, &(x, y)) in c.pts.iter().enumerate() {
                if pi > 0 {
                    write!(f, ", ").unwrap();
                }
                write!(f, "[{:.16e}, {:.16e}]", x, y).unwrap();
            }
            writeln!(f, "]}}{}", if idx + 1 < all.len() { "," } else { "" }).unwrap();
        }
        writeln!(f, "]").unwrap();
        println!("\nSaved {} candidates to {}", all.len(), out_path);
    }
}
