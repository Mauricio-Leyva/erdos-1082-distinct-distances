// two_orbits.rs — Exhaustive check for Erdos #1082 on unions of TWO C_k-orbits.
//
// P = {zeta^j} U {z zeta^j}, zeta = e^{2 pi i/k}, z = R e^{i phi}, R > 0, R != 1.
// Claim checked: d(P) >= k for every 3 <= k <= K_MAX.  (n = 2k, or 2k+1 with the centre.)
//
// Reduction (see SYMMETRY_THEOREM_1082.md, section 3):
//  * If 2 phi is not a multiple of 2 pi/k, the k cross distances from one point are
//    pairwise different, so d >= k with no computation.
//  * Otherwise phi = 0 or phi = pi/k (mod 2 pi/k) and R is the only parameter.
//    With I = inner chords, O = outer chords, X = cross distances one has
//    |I| = |O| = floor(k/2), |X| >= ceil(k/2), so d <= k-1 forces at least one
//    coincidence between two of the three families.  Each coincidence is a
//    polynomial equation of degree <= 2 in R, hence finitely many candidates R.
//
// Rigor of the floating point step: squared distances are clustered with the
// relative gap TOL = 1e-7, far above the rounding error (about 1e-13).  Clustering
// can only MERGE different distances, so the printed count is a lower bound for the
// true number of distances at the exact candidate R.  Candidates come from quadratic
// formulas; the closest approach of the discriminant to 0 is handled by accepting
// slightly negative discriminants (clamped to 0).
//
// Usage: two_orbits [K_MAX=300] [threads=8]

use std::env;
use std::f64::consts::PI;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;
use std::thread;

const TOL: f64 = 1e-7;

fn count(k: usize, r: f64, half: bool, buf: &mut Vec<f64>) -> usize {
    buf.clear();
    let kf = k as f64;
    for j in 1..=k / 2 {
        let c = 2.0 - 2.0 * (2.0 * PI * j as f64 / kf).cos();
        buf.push(c);
        buf.push(r * r * c);
    }
    let sh = if half { PI / kf } else { 0.0 };
    for j in 0..k {
        buf.push(1.0 + r * r - 2.0 * r * (sh + 2.0 * PI * j as f64 / kf).cos());
    }
    buf.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let mut d = 1;
    for w in buf.windows(2) {
        if w[1] - w[0] > TOL * (1.0 + r * r) {
            d += 1;
        }
    }
    d
}

fn solve(a: f64, b: f64, c: f64, out: &mut Vec<f64>) {
    // a R^2 + b R + c = 0, positive roots
    let s = a.abs().max(b.abs()).max(c.abs());
    if a.abs() < 1e-12 * s {
        if b.abs() > 1e-12 * s {
            out.push(-c / b);
        }
        return;
    }
    let mut disc = b * b - 4.0 * a * c;
    if disc < -1e-10 * s * s {
        return;
    }
    if disc < 0.0 {
        disc = 0.0;
    }
    let q = disc.sqrt();
    out.push((-b + q) / (2.0 * a));
    out.push((-b - q) / (2.0 * a));
}

fn run_k(k: usize) -> (usize, f64, bool, usize) {
    let kf = k as f64;
    let chord: Vec<f64> = (1..=k / 2).map(|j| 2.0 - 2.0 * (2.0 * PI * j as f64 / kf).cos()).collect();
    let mut buf = Vec::with_capacity(3 * k);
    let mut best = (usize::MAX, 0.0, false, 0usize);
    let mut ncand = 0;
    for half in [false, true] {
        let sh = if half { PI / kf } else { 0.0 };
        let cosx: Vec<f64> = (0..k).map(|j| (sh + 2.0 * PI * j as f64 / kf).cos()).collect();
        let mut cand: Vec<f64> = Vec::new();
        for &a in &chord {
            for &b in &chord {
                cand.push((a / b).sqrt()); // I = O : a = R^2 b
            }
            for &c in &cosx {
                solve(1.0, -2.0 * c, 1.0 - a, &mut cand); // X = I
                solve(1.0 - a, -2.0 * c, 1.0, &mut cand); // X = O
            }
        }
        cand.retain(|r| r.is_finite() && *r > 1e-6 && *r < 1e6 && (*r - 1.0).abs() > 1e-9);
        cand.sort_by(|a, b| a.partial_cmp(b).unwrap());
        cand.dedup_by(|a, b| (*a - *b).abs() < 1e-13 * *b);
        ncand += cand.len();
        for &r in &cand {
            let d = count(k, r, half, &mut buf);
            if d < best.0 {
                best = (d, r, half, 0);
            }
        }
    }
    best.3 = ncand;
    best
}

fn main() {
    let a: Vec<String> = env::args().collect();
    let kmax: usize = a.get(1).map(|s| s.parse().unwrap()).unwrap_or(300);
    let nt: usize = a.get(2).map(|s| s.parse().unwrap()).unwrap_or(8);
    let next = AtomicUsize::new(3);
    let res = Mutex::new(Vec::new());
    thread::scope(|s| {
        for _ in 0..nt {
            s.spawn(|| loop {
                let i = next.fetch_add(1, Ordering::SeqCst);
                if i > kmax {
                    break;
                }
                let k = kmax + 3 - i; // big k first, better balance
                let r = run_k(k);
                res.lock().unwrap().push((k, r));
            });
        }
    });
    let mut v = res.into_inner().unwrap();
    v.sort_by_key(|x| x.0);
    let mut worst = isize::MAX;
    let mut fails = 0;
    let mut total = 0;
    for (k, (d, r, half, nc)) in &v {
        let ex = *d as isize - *k as isize;
        total += nc;
        if ex < worst {
            worst = ex;
        }
        if ex < 0 {
            fails += 1;
        }
        if *k <= 24 || ex <= 1 {
            println!("k={k:3} n={:3} min d={d:3}  d-k={ex:3}  R={r:.12} phase={} candidates={nc}", 2 * k, if *half { "pi/k" } else { "0" });
        }
    }
    println!("k=3..{kmax}: candidates={total} min(d-k)={worst} violations={fails}");
}
