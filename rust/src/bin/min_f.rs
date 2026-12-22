// min_f.rs — Fast multi-threaded optimizer for Erdos Problem #1082.
//
// Two complementary modes:
//   Mode 1 (distortion): Fix K distinct distances (e.g. K = floor(n/3)+1 .. floor(n/2))
//       and minimize 1D k-means distortion with exact Adam + collinearity barrier,
//       measuring the closest Euclidean approximation to a K-distance no-3-collinear set.
//   Mode 2 (minF): Fix K = floor(n/2) (and also K = floor(n/2)-1, floor(n/2)+1) and
//       directly minimize smooth defect F_smooth = 2*D_T + S_r + S_a via Adam,
//       to discover H8-like or sub-2n^2 defect sets for n = 8..20!
//
// Zero external dependencies. Compile:
//   rustc -O -C target-cpu=native src\bin\min_f.rs -o min_f.exe

use std::env;
use std::f64::consts::PI;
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
struct CleanResult {
    d: usize,
    f: i64,
    d_t: i64,
    s_r: i64,
    s_a: i64,
    h: usize,
    m_d: usize,
    min_h: f64,
    within: f64,
    between: f64,
    pts: Vec<(f64, f64)>,
}

fn convex_hull_indices(pts: &[(f64, f64)]) -> Vec<usize> {
    let n = pts.len();
    let mut idx: Vec<usize> = (0..n).collect();
    idx.sort_by(|&a, &b| {
        pts[a]
            .0
            .partial_cmp(&pts[b].0)
            .unwrap()
            .then(pts[a].1.partial_cmp(&pts[b].1).unwrap())
    });
    let cross = |o: usize, a: usize, b: usize| -> f64 {
        (pts[a].0 - pts[o].0) * (pts[b].1 - pts[o].1)
            - (pts[a].1 - pts[o].1) * (pts[b].0 - pts[o].0)
    };
    let mut lo = Vec::with_capacity(n);
    for &i in &idx {
        while lo.len() >= 2 && cross(lo[lo.len() - 2], lo[lo.len() - 1], i) <= 1e-11 {
            lo.pop();
        }
        lo.push(i);
    }
    let mut hi = Vec::with_capacity(n);
    for &i in idx.iter().rev() {
        while hi.len() >= 2 && cross(hi[hi.len() - 2], hi[hi.len() - 1], i) <= 1e-11 {
            hi.pop();
        }
        hi.push(i);
    }
    lo.pop();
    hi.pop();
    lo.extend(hi);
    lo
}

fn verify_clean(pts: &[(f64, f64)], tol: f64, min_h_req: f64) -> Option<CleanResult> {
    let n = pts.len();
    let m = n * (n - 1) / 2;
    let mut pair_d = vec![0.0f64; n * n];
    let mut sorted = Vec::with_capacity(m);
    let mut diam = 0.0f64;
    let mut min_d = f64::INFINITY;
    for i in 0..n {
        for j in (i + 1)..n {
            let d = (pts[i].0 - pts[j].0).hypot(pts[i].1 - pts[j].1);
            pair_d[i * n + j] = d;
            pair_d[j * n + i] = d;
            if d > diam {
                diam = d;
            }
            if d < min_d {
                min_d = d;
            }
            sorted.push((d, i, j));
        }
    }
    if diam < 1e-8 || min_d < 0.04 * diam {
        return None;
    }
    let inv_d = 1.0 / diam;
    for s in &mut sorted {
        s.0 *= inv_d;
    }
    sorted.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());

    // Collinearity check
    let mut min_h = f64::INFINITY;
    for i in 0..n {
        for j in (i + 1)..n {
            let l = pair_d[i * n + j];
            let dx = pts[j].0 - pts[i].0;
            let dy = pts[j].1 - pts[i].1;
            let inv_l = 1.0 / l;
            for k in (j + 1)..n {
                let h = (dx * (pts[k].1 - pts[i].1) - dy * (pts[k].0 - pts[i].0)).abs() * inv_l;
                if h < min_h {
                    min_h = h;
                }
            }
        }
    }
    min_h *= inv_d;
    if min_h < min_h_req {
        return None;
    }

    // Cluster check
    let mut cid = vec![0usize; m];
    let mut cmin = vec![sorted[0].0];
    let mut cmax = vec![sorted[0].0];
    let mut cur = 0usize;
    let mut min_between = f64::INFINITY;
    for idx in 1..m {
        let gap = sorted[idx].0 - sorted[idx - 1].0;
        if gap > tol {
            if gap < min_between {
                min_between = gap;
            }
            cur += 1;
            cmin.push(sorted[idx].0);
            cmax.push(sorted[idx].0);
        } else {
            cmax[cur] = sorted[idx].0;
        }
        cid[idx] = cur;
    }
    let d_cnt = cur + 1;
    let max_within = cmin
        .iter()
        .zip(cmax.iter())
        .map(|(a, b)| b - a)
        .fold(0.0f64, f64::max);
    if min_between == f64::INFINITY {
        min_between = 1.0;
    }
    if max_within > 0.5 * tol || min_between < 4.0 * tol {
        return None;
    }

    let mut rows = vec![0i64; n * d_cnt];
    for idx in 0..m {
        let c = cid[idx];
        rows[sorted[idx].1 * d_cnt + c] += 1;
        rows[sorted[idx].2 * d_cnt + c] += 1;
    }
    let mut t_sum = 0i64;
    let mut s_r = 0i64;
    for p in 0..n {
        for j in 0..d_cnt {
            let v = rows[p * d_cnt + j];
            t_sum += v * (v - 1) / 2;
            if j + 1 < d_cnt {
                s_r += (v - 3) * (v - 4);
            }
        }
    }
    let d_t = (n * (n - 1)) as i64 - t_sum;
    let hull = convex_hull_indices(pts);
    let h = hull.len();
    let mut s_a = 0i64;
    let mut m_d2 = 0i64;
    for &p in &hull {
        let a = rows[p * d_cnt + d_cnt - 1];
        s_a += (a - 2) * (a - 3);
        m_d2 += a;
    }
    let f = 2 * d_t + s_a + s_r;
    Some(CleanResult {
        d: d_cnt,
        f,
        d_t,
        s_r,
        s_a,
        h,
        m_d: (m_d2 / 2) as usize,
        min_h,
        within: max_within,
        between: min_between,
        pts: pts.to_vec(),
    })
}

fn init_pts(n: usize, kind: usize, rng: &mut Rng) -> Vec<(f64, f64)> {
    let mut pts = Vec::with_capacity(n);
    match kind % 5 {
        0 => {
            for _ in 0..n {
                let r = rng.f64().sqrt();
                let th = 2.0 * PI * rng.f64();
                pts.push((r * th.cos(), r * th.sin()));
            }
        }
        1 => {
            // 2 concentric rings (Harborth-like!)
            let m1 = n / 2;
            let m2 = n - m1;
            let r2 = 1.15 + 1.0 * rng.f64();
            let phi = if rng.f64() < 0.5 { PI / (m2 as f64) } else { 0.0 };
            for k in 0..m1 {
                let th = 2.0 * PI * (k as f64) / (m1 as f64);
                pts.push((th.cos() + 0.06 * rng.normal(), th.sin() + 0.06 * rng.normal()));
            }
            for k in 0..m2 {
                let th = 2.0 * PI * (k as f64) / (m2 as f64) + phi;
                pts.push((
                    r2 * th.cos() + 0.06 * rng.normal(),
                    r2 * th.sin() + 0.06 * rng.normal(),
                ));
            }
        }
        2 => {
            // Perturbed regular n-gon
            for k in 0..n {
                let th = 2.0 * PI * (k as f64) / (n as f64);
                pts.push((
                    th.cos() + 0.12 * rng.normal(),
                    th.sin() + 0.12 * rng.normal(),
                ));
            }
        }
        3 => {
            // (n-1)-gon + center or (n-2)-gon + 2 inner
            let inner = 1 + rng.usize(3.min(n / 3));
            let m = n - inner;
            for k in 0..m {
                let th = 2.0 * PI * (k as f64) / (m as f64);
                pts.push((
                    th.cos() + 0.08 * rng.normal(),
                    th.sin() + 0.08 * rng.normal(),
                ));
            }
            for j in 0..inner {
                let th = 2.0 * PI * (j as f64) / (inner as f64) + rng.f64();
                let r = if inner == 1 { 0.05 } else { 0.35 + 0.25 * rng.f64() };
                pts.push((r * th.cos() + 0.04 * rng.normal(), r * th.sin() + 0.04 * rng.normal()));
            }
        }
        _ => {
            // 3 rings (n/3 each)
            let m1 = n / 3;
            let m2 = (n - m1) / 2;
            let m3 = n - m1 - m2;
            let r2 = 1.45 + 0.4 * rng.f64();
            let r3 = 2.05 + 0.6 * rng.f64();
            for (cnt, r, ph) in [(m1, 1.0, 0.0), (m2, r2, PI / m2 as f64), (m3, r3, 0.0)] {
                for k in 0..cnt {
                    let th = 2.0 * PI * (k as f64) / (cnt as f64) + ph;
                    pts.push((r * th.cos() + 0.06 * rng.normal(), r * th.sin() + 0.06 * rng.normal()));
                }
            }
        }
    }
    pts
}

// Compute 1D k-means centers (Lloyd's iterations) on sorted distances
fn kmeans_1d(vals: &[f64], k: usize) -> (Vec<f64>, Vec<usize>, f64) {
    let m = vals.len();
    // Quantile initialization
    let mut centers = vec![0.0f64; k];
    for c in 0..k {
        let idx = ((2 * c + 1) * m) / (2 * k);
        centers[c] = vals[idx.min(m - 1)];
    }
    let mut assign = vec![0usize; m];
    for _ in 0..12 {
        let mut sums = vec![0.0f64; k];
        let mut cnts = vec![0usize; k];
        for (i, &v) in vals.iter().enumerate() {
            let mut best = 0usize;
            let mut bd = (v - centers[0]).abs();
            for c in 1..k {
                let d = (v - centers[c]).abs();
                if d < bd {
                    bd = d;
                    best = c;
                }
            }
            assign[i] = best;
            sums[best] += v;
            cnts[best] += 1;
        }
        let mut moved = 0.0f64;
        for c in 0..k {
            if cnts[c] > 0 {
                let nc = sums[c] / (cnts[c] as f64);
                moved = moved.max((nc - centers[c]).abs());
                centers[c] = nc;
            }
        }
        if moved < 1e-10 {
            break;
        }
    }
    let mut cost = 0.0f64;
    for (i, &v) in vals.iter().enumerate() {
        let diff = v - centers[assign[i]];
        cost += diff * diff;
    }
    (centers, assign, cost)
}

// Normalize points to zero mean and RMS radius 1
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
    let inv_rms = (n / r2.max(1e-12)).sqrt();
    for p in pts.iter_mut() {
        p.0 *= inv_rms;
        p.1 *= inv_rms;
    }
}

// One Adam run minimizing k-means(K) distortion + optional soft defect F term + collinearity barrier
fn run_adam(
    n: usize,
    k: usize,
    defect_w: f64,
    iters: usize,
    seed: u64,
    kind: usize,
) -> (f64, f64, Vec<(f64, f64)>) {
    let mut rng = Rng(seed);
    let mut pts = init_pts(n, kind, &mut rng);
    normalize_pts(&mut pts);

    let m_pairs = n * (n - 1) / 2;
    let mut mx = vec![0.0f64; n];
    let mut my = vec![0.0f64; n];
    let mut vx = vec![0.0f64; n];
    let mut vy = vec![0.0f64; n];
    let b1 = 0.9f64;
    let b2 = 0.999f64;
    let eps = 1e-8f64;

    let mut pairs = Vec::with_capacity(m_pairs);
    for i in 0..n {
        for j in (i + 1)..n {
            pairs.push((i, j));
        }
    }

    let mut dists = vec![0.0f64; m_pairs];
    let mut s_idx = vec![0usize; m_pairs];
    let mut sorted_d = vec![0.0f64; m_pairs];
    let mut gx = vec![0.0f64; n];
    let mut gy = vec![0.0f64; n];
    let mut best_distort = f64::INFINITY;
    let mut best_pts = pts.clone();

    let mut b1t = 1.0f64;
    let mut b2t = 1.0f64;

    for it in 0..iters {
        let frac = (it as f64) / (iters as f64);
        let lr = 0.04 * (0.015 + 0.985 * (1.0 - frac).powi(2));

        // Compute pairwise distances
        let mut diam = 0.0f64;
        for (idx, &(i, j)) in pairs.iter().enumerate() {
            let d = (pts[i].0 - pts[j].0).hypot(pts[i].1 - pts[j].1).max(1e-6);
            dists[idx] = d;
            s_idx[idx] = idx;
            if d > diam {
                diam = d;
            }
        }
        s_idx.sort_by(|&a, &b| dists[a].partial_cmp(&dists[b]).unwrap());
        for pos in 0..m_pairs {
            sorted_d[pos] = dists[s_idx[pos]];
        }
        let (centers, assign_sorted, distort) = kmeans_1d(&sorted_d, k);
        let norm_distort = (distort / (m_pairs as f64)).sqrt() / diam.max(1e-6);

        gx.fill(0.0);
        gy.fill(0.0);

        // 1) Gradient of k-means distortion (normalized by diam^2 * m_pairs)
        let w_km = 2.0 / (m_pairs as f64);
        let mut assign = vec![0usize; m_pairs];
        for pos in 0..m_pairs {
            let orig = s_idx[pos];
            let c = assign_sorted[pos];
            assign[orig] = c;
            let (i, j) = pairs[orig];
            let d = dists[orig];
            let diff = d - centers[c];
            let coeff = w_km * diff / d;
            let dx = pts[i].0 - pts[j].0;
            let dy = pts[i].1 - pts[j].1;
            gx[i] += coeff * dx;
            gy[i] += coeff * dy;
            gx[j] -= coeff * dx;
            gy[j] -= coeff * dy;
        }

        // 2) Optional smooth defect term: maximize isosceles triangles & push non-diam degrees to 3
        if defect_w > 0.0 {
            let sig = (0.04 * (1.0 - 0.85 * frac)).max(0.008) * diam;
            let inv_sig2 = 1.0 / (sig * sig);
            // Smooth T = sum_{u<v} sum_{p!=u,v} exp(-(|p-u|-|p-v|)^2 / sig^2)
            // We minimize -2 * T / (n*n)
            let wt = defect_w * 2.0 / ((n * n) as f64);
            // Precompute pairwise matrix
            let mut dmat = vec![0.0f64; n * n];
            for (idx, &(i, j)) in pairs.iter().enumerate() {
                dmat[i * n + j] = dists[idx];
                dmat[j * n + i] = dists[idx];
            }
            for u in 0..n {
                for v in (u + 1)..n {
                    for p in 0..n {
                        if p == u || p == v {
                            continue;
                        }
                        let du = dmat[p * n + u];
                        let dv = dmat[p * n + v];
                        let diff = du - dv;
                        let arg = diff * diff * inv_sig2;
                        if arg > 12.0 {
                            continue;
                        }
                        let e = (-arg).exp();
                        // d(-wt*e)/d(du) = wt * e * 2 * diff * inv_sig2
                        let c_grad = wt * e * 2.0 * diff * inv_sig2;
                        let ux = (pts[p].0 - pts[u].0) / du;
                        let uy = (pts[p].1 - pts[u].1) / du;
                        let vx_ = (pts[p].0 - pts[v].0) / dv;
                        let vy_ = (pts[p].1 - pts[v].1) / dv;
                        gx[p] += c_grad * (ux - vx_);
                        gy[p] += c_grad * (uy - vy_);
                        gx[u] -= c_grad * ux;
                        gy[u] -= c_grad * uy;
                        gx[v] += c_grad * vx_;
                        gy[v] += c_grad * vy_;
                    }
                }
            }
        }

        // 3) Short-distance repulsion so points don't merge (min_d >= 0.08 * diam)
        let r_min = 0.09 * diam;
        for (idx, &(i, j)) in pairs.iter().enumerate() {
            let d = dists[idx];
            if d < r_min {
                let g = 8.0 * (d - r_min) / (d * r_min * r_min);
                let dx = pts[i].0 - pts[j].0;
                let dy = pts[i].1 - pts[j].1;
                gx[i] += g * dx;
                gy[i] += g * dy;
                gx[j] -= g * dx;
                gy[j] -= g * dy;
            }
        }

        // 4) Soft collinearity barrier (height >= 0.015 * diam)
        let h0 = 0.018 * diam;
        let w_col = 0.002;
        for i in 0..n {
            let (xi, yi) = pts[i];
            for j in (i + 1)..n {
                let dx = pts[j].0 - xi;
                let dy = pts[j].1 - yi;
                let l2 = (dx * dx + dy * dy).max(1e-8);
                let l = l2.sqrt();
                for p in (j + 1)..n {
                    let cross = dx * (pts[p].1 - yi) - dy * (pts[p].0 - xi);
                    let h = cross.abs() / l;
                    if h < 4.0 * h0 {
                        let sgn = if cross >= 0.0 { 1.0 } else { -1.0 };
                        // barrier = w_col * (1 - h / (4*h0))^2 -> simpler: w_col * (h0/(h+0.002))^2
                        let denom = h + 0.002 * diam;
                        let coef = -w_col * 2.0 * h0 * h0 / (denom * denom * denom) * sgn / l;
                        // d(cross)/d(p) = (-dy, dx)
                        gx[p] += coef * (-dy);
                        gy[p] += coef * dx;
                        // d(cross)/d(j) = (yp - yi, -(xp - xi))
                        gx[j] += coef * (pts[p].1 - yi);
                        gy[j] += coef * (-(pts[p].0 - xi));
                        // d(cross)/d(i) = (dy - (yp - yi), -dx + (xp - xi)) = (yj - yp, xp - xj)
                        gx[i] += coef * (pts[j].1 - pts[p].1);
                        gy[i] += coef * (pts[p].0 - pts[j].0);
                    }
                }
            }
        }

        // Track best clean-height distortion in last 30% of iterations
        if frac > 0.65 && norm_distort < best_distort {
            let mut min_h = f64::INFINITY;
            for i in 0..n {
                for j in (i + 1)..n {
                    let dx = pts[j].0 - pts[i].0;
                    let dy = pts[j].1 - pts[i].1;
                    let l = dx.hypot(dy).max(1e-8);
                    for p in (j + 1)..n {
                        let h = (dx * (pts[p].1 - pts[i].1) - dy * (pts[p].0 - pts[i].0)).abs() / l;
                        if h < min_h {
                            min_h = h;
                        }
                    }
                }
            }
            if min_h >= 0.006 * diam {
                best_distort = norm_distort;
                best_pts = pts.clone();
            }
        }

        // Adam step + clip
        b1t *= b1;
        b2t *= b2;
        for i in 0..n {
            let gxi = gx[i].clamp(-5.0, 5.0);
            let gyi = gy[i].clamp(-5.0, 5.0);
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

    let final_dist = if best_distort.is_finite() { best_distort } else { 1.0 };
    (final_dist, 0.0, best_pts)
}

fn run_task(n: usize, k: usize, defect_w: f64, secs: u64, threads: usize) {
    let best_dist: Arc<Mutex<(f64, Vec<(f64, f64)>)>> = Arc::new(Mutex::new((f64::INFINITY, vec![])));
    let best_clean_f: Arc<Mutex<Option<CleanResult>>> = Arc::new(Mutex::new(None));
    let runs: Arc<Mutex<u64>> = Arc::new(Mutex::new(0));
    let deadline = Instant::now() + Duration::from_secs(secs);

    let iters = if n <= 12 { 1000 } else if n <= 16 { 1100 } else { 1200 };
    let mut handles = Vec::new();
    for t in 0..threads {
        let bd = Arc::clone(&best_dist);
        let bf = Arc::clone(&best_clean_f);
        let rc = Arc::clone(&runs);
        let seed = 0x517C_C1B7_2722_0A95u64
            ^ ((n as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15))
            ^ ((k as u64).wrapping_mul(0xBF58_476D_1CE4_E5B9))
            ^ ((t as u64).wrapping_mul(0x94D0_49BB_1331_11EB))
            ^ ((defect_w * 1000.0) as u64);
        handles.push(thread::spawn(move || {
            let mut rng = Rng(seed);
            let mut local = 0u64;
            while Instant::now() < deadline {
                let (dist, _, pts) = run_adam(n, k, defect_w, iters, rng.next_u64(), local as usize);
                local += 1;
                {
                    let mut g = bd.lock().unwrap();
                    if dist < g.0 {
                        *g = (dist, pts.clone());
                    }
                }
                // Check clean exact F at tol = 1.5e-3 (or 5e-4 if super crisp)
                if dist < 0.008 {
                    let clean_opt = verify_clean(&pts, 0.0008, 0.006)
                        .or_else(|| verify_clean(&pts, 0.0020, 0.006));
                    if let Some(c) = clean_opt {
                        let mut g = bf.lock().unwrap();
                        let take = match &*g {
                            None => true,
                            Some(p) => (c.f, c.d) < (p.f, p.d),
                        };
                        if take {
                            *g = Some(c);
                        }
                    }
                }
            }
            *rc.lock().unwrap() += local;
        }));
    }
    for h in handles {
        h.join().unwrap();
    }
    let total_runs = *runs.lock().unwrap();
    let (bd, bpts) = best_dist.lock().unwrap().clone();
    let bf = best_clean_f.lock().unwrap();
    let nf = (n * n) as f64;
    if let Some(r) = bf.as_ref() {
        println!(
            "  n={:2} K={:2} w={:.3} ({:4} runs) | best_rms={:.6} | CLEAN d={:2} ({:.3}n) F={:4} ({:.3}n^2) 2DT={:4} ({:.3}n^2) Sr={:4} ({:.3}n^2) Sa={:3} h={:2} mD={:2} min_h={:.4} within={:.5} between={:.5}",
            n, k, defect_w, total_runs, bd,
            r.d, r.d as f64 / n as f64,
            r.f, r.f as f64 / nf,
            2 * r.d_t, (2 * r.d_t) as f64 / nf,
            r.s_r, r.s_r as f64 / nf,
            r.s_a, r.h, r.m_d, r.min_h, r.within, r.between
        );
    } else {
        println!(
            "  n={:2} K={:2} w={:.3} ({:4} runs) | best_rms={:.6} | [no clean cluster hit]",
            n, k, defect_w, total_runs, bd
        );
        if !bpts.is_empty() && bd < 0.015 {
            print!("    near_pts = [");
            for (i, (x, y)) in bpts.iter().enumerate() {
                if i > 0 { print!(", "); }
                print!("({:.5},{:.5})", x, y);
            }
            println!("]");
        }
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let secs: u64 = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(6);
    let mode = args.get(2).map(|s| s.as_str()).unwrap_or("default");
    let threads = thread::available_parallelism().map(|x| x.get()).unwrap_or(8);
    println!("min_f.rs (Adam, mode={}) — {} threads, {}s per (n, K, w)\n", mode, threads, secs);

    if mode == "near" {
        for &(n, k, w) in &[
            (12usize, 5usize, 0.0),
            (14, 6, 0.0),
            (16, 7, 0.0),
            (18, 8, 0.0),
            (16, 8, 0.0),
            (18, 9, 0.0),
            (12, 6, 0.01),
            (16, 8, 0.01),
        ] {
            run_task(n, k, w, secs, threads);
        }
        return;
    }

    // Part 1: Distortion floor vs K for n = 8, 10, 12, 14, 16, 18
    println!("--- Part 1: K-distance distortion floor (w = 0.0) ---");
    for &(n, ref ks) in &[
        (8usize, vec![3usize, 4]),
        (10, vec![4, 5]),
        (12, vec![5, 6]),
        (14, vec![6, 7]),
        (16, vec![7, 8]),
        (18, vec![7, 8, 9]),
    ] {
        for &k in ks {
            run_task(n, k, 0.0, secs, threads);
        }
    }

    // Part 2: Minimize F directly with defect_w > 0 at K = floor(n/2)
    println!("\n--- Part 2: Minimize F with T-bonus (w = 0.002) at K = floor(n/2) ---");
    for &n in &[8usize, 10, 12, 14, 16, 18] {
        run_task(n, n / 2, 0.002, secs, threads);
    }
}
