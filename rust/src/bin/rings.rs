//! rings.rs -- concentric regular polygons (rings) search generated from shared objective code.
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


// ---------------------------------------------------------------------------
// Concentric regular polygon ("rings") search.
// ---------------------------------------------------------------------------

fn gen_partitions(rem: usize, min_part: usize, max_len: usize, cur: &mut Vec<usize>, out: &mut Vec<Vec<usize>>) {
    if rem == 0 {
        out.push(cur.clone());
        return;
    }
    if cur.len() == max_len {
        return;
    }
    for p in min_part..=rem {
        if rem - p == 0 || rem - p >= p {
            cur.push(p);
            gen_partitions(rem - p, p, max_len, cur, out);
            cur.pop();
        }
    }
}

#[derive(Clone)]
struct Task {
    parts: Vec<usize>,
    center: bool,
    vars: usize,
}

fn build_ring_points(parts: &[usize], center: bool, x: &[f64], p: &mut Vec<f64>) {
    p.clear();
    for (a, &m) in parts.iter().enumerate() {
        let (r, ph) = if a == 0 {
            (1.0, 0.0)
        } else {
            (x[2 * (a - 1)], x[2 * (a - 1) + 1])
        };
        for t in 0..m {
            let ang = ph + 2.0 * PI * t as f64 / m as f64;
            p.push(r * ang.cos());
            p.push(r * ang.sin());
        }
    }
    if center {
        p.push(0.0);
        p.push(0.0);
    }
}

/// chain rule: gradient wrt ring variables x = (r_1,phi_1,r_2,phi_2,...)
fn ring_grad(parts: &[usize], x: &[f64], grad_p: &[f64], gx: &mut [f64]) {
    for g in gx.iter_mut() {
        *g = 0.0;
    }
    let mut idx = 0usize;
    for (a, &m) in parts.iter().enumerate() {
        let (r, ph) = if a == 0 {
            (1.0, 0.0)
        } else {
            (x[2 * (a - 1)], x[2 * (a - 1) + 1])
        };
        for t in 0..m {
            let ang = ph + 2.0 * PI * t as f64 / m as f64;
            let c = ang.cos();
            let s = ang.sin();
            let gpx = grad_p[2 * idx];
            let gpy = grad_p[2 * idx + 1];
            if a > 0 {
                gx[2 * (a - 1)] += gpx * c + gpy * s;
                gx[2 * (a - 1) + 1] += r * (-gpx * s + gpy * c);
            }
            idx += 1;
        }
    }
}

#[derive(Clone)]
struct Cand {
    f: f64,
    fcl: f64,
    fcol: f64,
    d3: usize,
    minh: f64,
    maxrel: f64,
    parts: Vec<usize>,
    center: bool,
    x: Vec<f64>,
    p: Vec<f64>,
}

fn write_cand(path: &str, tag: &str, n: usize, k: usize, c: &Cand) {
    let mut s = String::new();
    s.push_str(&format!(
        "# rings {} n={} k={} parts={:?} center={} F={:.12e} Fcl={:.12e} Fcol={:.12e} D(3e-4)={} minh={:.3e} maxrel={:.3e}\n",
        tag, n, k, c.parts, c.center, c.f, c.fcl, c.fcol, c.d3, c.minh, c.maxrel
    ));
    s.push_str("POINTS ");
    for i in 0..n {
        if i > 0 {
            s.push(' ');
        }
        s.push_str(&format!("{:.17e},{:.17e}", c.p[2 * i], c.p[2 * i + 1]));
    }
    s.push('\n');
    let _ = std::fs::write(path, s);
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 6 {
        eprintln!("usage: rings <n> <k> <seconds> <threads> <tag>");
        std::process::exit(2);
    }
    let n: usize = args[1].parse().unwrap();
    let k: usize = args[2].parse().unwrap();
    let seconds: f64 = args[3].parse().unwrap();
    let threads: usize = args[4].parse().unwrap();
    let tag = args[5].clone();
    let cfg = Cfg {
        n,
        k,
        h0: 0.004,
        wcol: 1.0,
        dmin: 0.015,
        wrep: 2.0,
    };
    let deadline = Instant::now() + Duration::from_secs_f64(seconds);

    // Build tasks: partitions of n (no center) and n-1 (with center),
    // parts >=3, at most 4 rings.  With an explicit center, even rings are
    // skipped because they force a collinear triple (center + opposite pair).
    let mut tasks = Vec::new();
    for center in [false, true] {
        if center && n < 4 {
            continue;
        }
        let rem = if center { n - 1 } else { n };
        let mut parts_list = Vec::new();
        let mut cur = Vec::new();
        gen_partitions(rem, 3, 4, &mut cur, &mut parts_list);
        for parts in parts_list {
            if center && parts.iter().any(|&m| m % 2 == 0) {
                continue;
            }
            let r = parts.len();
            let vars = if r >= 2 { 2 * (r - 1) } else { 0 };
            tasks.push(Task { parts, center, vars });
        }
    }
    println!(
        "rings {} n={} k={} tasks={} seconds={} threads={}",
        tag, n, k, tasks.len(), seconds, threads
    );
    let next = std::sync::atomic::AtomicUsize::new(0);
    let results: Mutex<Vec<Cand>> = Mutex::new(Vec::new());
    let tasks_ref = &tasks;
    let next_ref = &next;
    let results_ref = &results;
    std::thread::scope(|scope| {
        for tid in 0..threads {
            scope.spawn(move || {
                let mut local_best: Vec<Option<Cand>> = vec![None; tasks_ref.len()];
                let mut ws = Ws::new(cfg.n, cfg.k);
                let mut rng = Rng::new(0xBEEF_1234u64 ^ ((tid as u64 + 1) * 104729));
                loop {
                    let ti = next_ref.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    if ti >= tasks_ref.len() {
                        break;
                    }
                    let task = &tasks_ref[ti];
                    let mut best: Option<Cand> = None;
                    if task.vars == 0 {
                        let x: Vec<f64> = Vec::new();
                        let mut p = Vec::with_capacity(2 * n);
                        build_ring_points(&task.parts, task.center, &x, &mut p);
                        let (f, fcl, fcol, _fr, _q, d3, minh, maxrel) = eval(&mut ws, &p, &cfg);
                        best = Some(Cand {
                            f, fcl, fcol, d3, minh, maxrel,
                            parts: task.parts.clone(), center: task.center, x, p,
                        });
                    } else {
                        let restarts = 36usize;
                        for rr in 0..restarts {
                            let mut x = vec![0.0; task.vars];
                            for a in 1..task.parts.len() {
                                let r = if rr == 0 {
                                    0.5 + 0.5 * rng.f64()
                                } else if rr == 1 {
                                    1.0
                                } else {
                                    0.15 + 1.6 * rng.f64()
                                };
                                let ph = if rr == 0 {
                                    0.0
                                } else if rr == 1 {
                                    PI / task.parts[a] as f64 * (if a % 2 == 0 { 1.0 } else { 0.0 })
                                } else {
                                    2.0 * PI * rng.f64()
                                };
                                x[2 * (a - 1)] = r;
                                x[2 * (a - 1) + 1] = ph;
                            }
                            let mut m = vec![0.0; task.vars];
                            let mut v = vec![0.0; task.vars];
                            let mut p = Vec::with_capacity(2 * n);
                            let steps = 700usize;
                            let lr0 = 0.03;
                            let mut gx = vec![0.0; task.vars];
                            for step in 0..steps {
                                build_ring_points(&task.parts, task.center, &x, &mut p);
                                let (f, fcl, fcol, _fr, _q, d3, minh, maxrel) =
                                    eval(&mut ws, &p, &cfg);
                                let better = match &best {
                                    None => true,
                                    Some(b) => f < b.f,
                                };
                                if better {
                                    best = Some(Cand {
                                        f, fcl, fcol, d3, minh, maxrel,
                                        parts: task.parts.clone(), center: task.center,
                                        x: x.clone(), p: p.clone(),
                                    });
                                }
                                ring_grad(&task.parts, &x, &ws.grad, &mut gx);
                                let t = step as f64 + 1.0;
                                let b1 = 0.9f64;
                                let b2 = 0.999f64;
                                let b1t = 1.0 - b1.powf(t);
                                let b2t = 1.0 - b2.powf(t);
                                let lr = lr0 * (0.2 + 0.8 * (1.0 - step as f64 / steps as f64));
                                let mut gn = 0.0;
                                for &g in gx.iter() {
                                    gn += g * g;
                                }
                                let gs = if gn > 1e4 { 100.0 / gn.sqrt() } else { 1.0 };
                                for q in 0..task.vars {
                                    let g = gx[q] * gs;
                                    m[q] = b1 * m[q] + (1.0 - b1) * g;
                                    v[q] = b2 * v[q] + (1.0 - b2) * g * g;
                                    let mh = m[q] / b1t;
                                    let vh = v[q] / b2t;
                                    let mut st = lr * mh / (vh.sqrt() + 1e-8);
                                    if st > 0.12 {
                                        st = 0.12;
                                    } else if st < -0.12 {
                                        st = -0.12;
                                    }
                                    x[q] -= st;
                                }
                                for a in 1..task.parts.len() {
                                    let r = &mut x[2 * (a - 1)];
                                    if *r < 0.02 {
                                        *r = 0.02;
                                    } else if *r > 3.0 {
                                        *r = 3.0;
                                    }
                                    let ph = &mut x[2 * (a - 1) + 1];
                                    *ph = ph.rem_euclid(2.0 * PI);
                                }
                                if step > 0 && step % 140 == 0 {
                                    let amp = 0.02 * (1.0 - step as f64 / steps as f64) + 0.002;
                                    for q in 0..task.vars {
                                        x[q] += amp * rng.normal();
                                    }
                                }
                            }
                            if Instant::now() >= deadline && rr >= 4 {
                                break;
                            }
                        }
                    }
                    if let Some(b) = best {
                        local_best[ti] = Some(b);
                    }
                    if Instant::now() >= deadline {
                        // finish current task but then stop
                    }
                }
                let mut out = results_ref.lock().unwrap();
                for b in local_best.into_iter().flatten() {
                    out.push(b);
                }
            });
        }
    });
    let mut res = results.into_inner().unwrap();
    // print per-task compact summary (best F per partition)
    res.sort_by(|a, b| a.f.partial_cmp(&b.f).unwrap_or(std::cmp::Ordering::Equal));
    let mut best_total: Option<Cand> = None;
    let mut best_lowd: Option<Cand> = None;
    let mut best_ok: Option<Cand> = None;
    for c in res.iter() {
        if best_total.as_ref().map_or(true, |b| c.f < b.f) {
            best_total = Some(c.clone());
        }
        let lowd_better = match &best_lowd {
            None => true,
            Some(b) => c.d3 < b.d3 || (c.d3 == b.d3 && c.fcl < b.fcl),
        };
        if lowd_better {
            best_lowd = Some(c.clone());
        }
        if c.d3 <= k && c.minh > 1e-4 {
            if best_ok.as_ref().map_or(true, |b| c.fcl < b.fcl) {
                best_ok = Some(c.clone());
            }
        }
    }
    let show = |label: &str, c: &Cand| {
        println!(
            "{} n={} k={} parts={:?} center={} F={:.6e} Fcl={:.6e} Fcol={:.6e} D3={} maxrel={:.2e} minh={:.2e}",
            label, n, k, c.parts, c.center, c.f, c.fcl, c.fcol, c.d3, c.maxrel, c.minh
        );
    };
    let bt = best_total.unwrap();
    let bl = best_lowd.unwrap();
    let bo = best_ok.clone().unwrap_or_else(|| bl.clone());
    show("BEST_TOTAL", &bt);
    show("BEST_LOWD ", &bl);
    show("BEST_OK   ", &bo);
    let base = format!("../results/rings_{}_n{}_k{}", tag, n, k);
    write_cand(&format!("{}_best_total.txt", base), &tag, n, k, &bt);
    write_cand(&format!("{}_best_lowd.txt", base), &tag, n, k, &bl);
    write_cand(&format!("{}_best_ok.txt", base), &tag, n, k, &bo);
    let mut s = String::new();
    for c in res.iter().take(30) {
        s.push_str(&format!(
            "parts={:?} center={} F={:.6e} Fcl={:.6e} Fcol={:.6e} D3={} minh={:.2e} maxrel={:.2e}\n",
            c.parts, c.center, c.f, c.fcl, c.fcol, c.d3, c.minh, c.maxrel
        ));
    }
    let _ = std::fs::write(format!("{}_top30.txt", base), s);
}
