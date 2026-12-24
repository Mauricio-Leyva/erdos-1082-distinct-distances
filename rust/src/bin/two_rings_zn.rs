//! Every set on two concentric circles with angles in Z_N (N <= NMAX), any radius ratio (RINGS_1082.md, section 8).
//!
//! A (inner circle, radius 1, contains angle 0) and B (outer circle, radius rho > 1) are subsets of Z_N. The cross
//! distances are the values of cos on G = A - B, so d >= X = |G / +-|. If X >= floor(n/2) the set is not a
//! counterexample and is skipped. Otherwise every rho > 1 at which some chord equals a cross distance or an inner chord
//! equals an outer chord is tried (with the angles fixed, any rho with a coincidence is a root of one of these
//! equations), plus one generic rho, and d is computed. Collinear points are allowed. Double precision.
//!
//! Usage: two_rings_zn NMAX THREADS
use std::f64::consts::PI;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, Mutex};

fn rot(x: u32, s: usize, n: usize) -> u32 {
    let m = if n == 32 { u32::MAX } else { (1u32 << n) - 1 };
    if s == 0 { x } else { ((x << s) | (x >> (n - s))) & m }
}

fn ndist(mut v: Vec<f64>) -> usize {
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    1 + v.windows(2).filter(|w| w[1] - w[0] > 1e-9 * w[1].max(1.0)).count()
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let nmax: usize = a[1].parse().unwrap();
    let threads: u64 = a[2].parse().unwrap();
    for n in 3..=nmax {
        let cosv: Vec<f64> = (0..n).map(|g| (2.0 * PI * g as f64 / n as f64).cos()).collect();
        let s: Vec<f64> = (0..n).map(|d| 4.0 * (PI * d as f64 / n as f64).sin().powi(2)).collect();
        let full = if n == 32 { u32::MAX } else { (1u32 << n) - 1 };
        let next = Arc::new(AtomicU64::new(0));
        let stats = Arc::new(Mutex::new((0u64, 0u64, 0u64, Vec::<String>::new()))); // candidates, extremal, below, examples
        let hs: Vec<_> = (0..threads).map(|_| {
            let (next, stats, cosv, s) = (next.clone(), stats.clone(), cosv.clone(), s.clone());
            std::thread::spawn(move || {
                let mut loc = (0u64, 0u64, 0u64, Vec::<String>::new());
                loop {
                    let am = next.fetch_add(1, Ordering::SeqCst);
                    if am >= 1u64 << (n - 1) { break; }
                    let amask: u32 = 1 | ((am as u32) << 1);
                    let av: Vec<usize> = (0..n).filter(|&i| amask >> i & 1 == 1).collect();
                    for bmask in 1u32..=full {
                        let bv: Vec<usize> = (0..n).filter(|&i| bmask >> i & 1 == 1).collect();
                        let nn = av.len() + bv.len();
                        // -B as a mask, then G = union of its rotations by elements of A
                        let mut negb = 0u32;
                        for &b in &bv { negb |= 1 << ((n - b) % n); }
                        let mut g = 0u32;
                        for &x in &av { g |= rot(negb, x, n); }
                        let gs = g.count_ones() as usize;
                        let selfp = (g & 1) as usize + if n % 2 == 0 { (g >> (n / 2) & 1) as usize } else { 0 };
                        let x = (gs + selfp) / 2;
                        if x >= nn / 2 { continue; }
                        loc.0 += 1;
                        // candidate ratios
                        let mut rhos: Vec<f64> = vec![1.0 + PI / 7.0];
                        let gl: Vec<usize> = (0..n).filter(|&i| g >> i & 1 == 1).collect();
                        let gaps = |v: &Vec<usize>| -> Vec<usize> {
                            let mut m = 0u64;
                            for i in 0..v.len() { for j in i + 1..v.len() { let d = v[j] - v[i]; m |= 1 << d.min(n - d); } }
                            (1..=n / 2).filter(|&d| m >> d & 1 == 1).collect()
                        };
                        let (ga, gb) = (gaps(&av), gaps(&bv));
                        let mut quad = |a2: f64, b1: f64, c0: f64| {
                            if a2.abs() < 1e-14 { if b1.abs() > 1e-14 { rhos.push(-c0 / b1); } return; }
                            let disc = b1 * b1 - 4.0 * a2 * c0;
                            if disc >= 0.0 { for e in [1.0, -1.0] { rhos.push((-b1 + e * disc.sqrt()) / (2.0 * a2)); } }
                        };
                        for &gg in &gl {
                            // inner chord = cross: rho^2 - 2 rho cos + 1 - s = 0 ; outer chord = cross: (1 - s) rho^2 - 2 rho cos + 1 = 0
                            for &d in &ga { quad(1.0, -2.0 * cosv[gg], 1.0 - s[d]); }
                            for &d in &gb { quad(1.0 - s[d], -2.0 * cosv[gg], 1.0); }
                        }
                        for &d in &ga { for &e in &gb { rhos.push((s[d] / s[e]).sqrt()); } }
                        rhos.retain(|&r| r > 1.0 + 1e-9 && r.is_finite());
                        rhos.sort_by(|p, q| p.partial_cmp(q).unwrap());
                        rhos.dedup_by(|p, q| (*p - *q).abs() < 1e-12);
                        let pts: Vec<(f64, f64)> = av.iter().map(|&i| (2.0 * PI * i as f64 / n as f64).sin_cos()).map(|(y, x)| (x, y))
                            .collect();
                        let mut best = usize::MAX;
                        let mut arg = 0.0;
                        for &r in &rhos {
                            let mut all = pts.clone();
                            for &i in &bv { let (y, x) = (2.0 * PI * i as f64 / n as f64).sin_cos(); all.push((r * x, r * y)); }
                            let mut v = Vec::with_capacity(nn * nn / 2);
                            for i in 0..nn { for j in i + 1..nn { v.push((all[i].0 - all[j].0).powi(2) + (all[i].1 - all[j].1).powi(2)); } }
                            let d = ndist(v);
                            if d < best { best = d; arg = r; }
                        }
                        if best == nn / 2 && nn >= 10 { loc.1 += 1; if loc.3.len() < 12 { loc.3.push(format!("  extremal n={nn} d={best}: A={av:?} B={bv:?} rho={arg:.9}")); } }
                        if best < nn / 2 { loc.2 += 1; loc.3.push(format!("  BELOW n={nn} d={best}: A={av:?} B={bv:?} rho={arg:.9}")); }
                    }
                }
                let mut st = stats.lock().unwrap();
                st.0 += loc.0; st.1 += loc.1; st.2 += loc.2; st.3.extend(loc.3);
            })
        }).collect();
        for h in hs { h.join().unwrap(); }
        let st = stats.lock().unwrap();
        println!("N={n}: {} pairs with X < floor(n/2) tried; extremal sets with n >= 10: {}; sets below floor(n/2): {}", st.0, st.1, st.2);
        let mut ex = st.3.clone();
        ex.sort();
        for l in ex.iter().filter(|l| l.contains("BELOW")).chain(ex.iter().filter(|l| l.contains("extremal")).take(6)) { println!("{l}"); }
    }
}
