// three_orbits.rs — Exhaustive check for Erdos #1082 on unions of THREE C_k-orbits.
//
// P = V U z2 V U z3 V (optionally with the centre O), V = {zeta^j}, zeta = e^{2 pi i/k}.
// Claim checked: d(P) >= floor(n/2), n = 3k + eps, for KMIN <= k <= KMAX.
// See SYMMETRY_THEOREM_1082.md, section 4, for the reduction proved by hand:
//
//  * L = floor(n/2) - 1 is the largest number of distances of a counterexample.
//  * WLOG |z2|, |z3| >= 1.  Every sub-pair of orbits has <= L distances, so z2, z3 and
//    (after normalisation) z3/z2 belong to the finite set
//        Z = { z : |z| >= 1, V U zV (U O) has <= L distances }.
//  * Aligned z (z^k real): one parameter R, at least one coincidence -> finite list.
//  * Non-aligned z: X = {|z - zeta^j|} has k different values.  Counting gives at least
//    NEED coincidences, at most T1 of them not involving X, so at least NEED - T1 values
//    of X are chords of V, chords of zV (or radii when O is in P).  Two of them give two
//    circles, one of them with j = 0 -> finite list.  The program asserts
//    NEED - T1 >= 3 (or >= 2 when 4 does not divide k), which avoids the only
//    degenerate (identical) pair of circles.
//
//  * Separation lemma: two different orbits whose union has <= L distances are never
//    within 1e-5 of each other, so numerically coincident orbits are discarded.
//
// Floating point: distances are clustered with TOL = 1e-6 (relative to the squared
// diameter scale).  Clustering can only merge, so counts are LOWER bounds and a violation
// cannot be missed; a reported violation would have to be re-examined exactly.
//
// Usage: three_orbits KMIN KMAX_GENERIC KMAX_ALIGNED [threads] [dump]

use std::collections::HashSet;
use std::env;
use std::f64::consts::PI;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;
use std::thread;

const TOL: f64 = 1e-6;
type P = (f64, f64);

fn n2(z: P) -> f64 {
    z.0 * z.0 + z.1 * z.1
}

struct K {
    k: usize,
    chord: Vec<f64>,
    root: Vec<P>,
}

impl K {
    fn new(k: usize) -> K {
        let kf = k as f64;
        K {
            k,
            chord: (1..=k / 2).map(|j| 2.0 - 2.0 * (2.0 * PI * j as f64 / kf).cos()).collect(),
            root: (0..k).map(|j| ((2.0 * PI * j as f64 / kf).cos(), (2.0 * PI * j as f64 / kf).sin())).collect(),
        }
    }
    // distinct distances (clustered) of the union of the orbits of zs, with centre if eps
    fn count(&self, zs: &[P], eps: bool, buf: &mut Vec<f64>) -> usize {
        buf.clear();
        let mut m = 0.0f64;
        for (i, &z) in zs.iter().enumerate() {
            let r = n2(z);
            m = m.max(r);
            for &c in &self.chord {
                buf.push(r * c);
            }
            if eps {
                buf.push(r);
            }
            for &y in &zs[..i] {
                let s = r + n2(y);
                let (a, b) = (z.0 * y.0 + z.1 * y.1, z.1 * y.0 - z.0 * y.1); // z * conj(y)
                for &u in &self.root {
                    buf.push(s - 2.0 * (a * u.0 + b * u.1));
                }
            }
        }
        cluster(buf, TOL * m)
    }
    // representative with argument in [0, 2 pi/k)
    fn norm(&self, z: P) -> (f64, f64) {
        let step = 2.0 * PI / self.k as f64;
        let mut t = z.1.atan2(z.0).rem_euclid(step);
        if step - t < 1e-7 {
            t = 0.0;
        }
        (n2(z).sqrt(), t)
    }
}

fn cluster(buf: &mut Vec<f64>, tol: f64) -> usize {
    buf.sort_unstable_by(|a, b| a.partial_cmp(b).unwrap());
    1 + buf.windows(2).filter(|w| w[1] - w[0] > tol).count()
}

fn solve(a: f64, b: f64, c: f64) -> Vec<f64> {
    let s = a.abs().max(b.abs()).max(c.abs());
    if a.abs() < 1e-12 * s {
        return if b.abs() > 1e-12 * s { vec![-c / b] } else { vec![] };
    }
    let disc = b * b - 4.0 * a * c;
    if disc < -1e-10 * s * s {
        return vec![];
    }
    let q = disc.max(0.0).sqrt();
    vec![(-b + q) / (2.0 * a), (-b - q) / (2.0 * a)]
}

fn aligned(kk: &K, eps: bool, l: usize) -> Vec<P> {
    let k = kk.k;
    let mut out = Vec::new();
    let mut buf = Vec::new();
    for half in [false, true] {
        let sh = if half { PI / k as f64 } else { 0.0 };
        let mut c: Vec<f64> = vec![1.0];
        let mut ch = kk.chord.clone();
        if eps {
            ch.push(1.0); // the radius behaves like one more "chord" of each orbit
        }
        for &a in &ch {
            for &b in &ch {
                c.push((a / b).sqrt());
            }
            for j in 0..k {
                let co = (sh + 2.0 * PI * j as f64 / k as f64).cos();
                c.extend(solve(1.0, -2.0 * co, 1.0 - a));
                c.extend(solve(1.0 - a, -2.0 * co, 1.0));
            }
        }
        c.retain(|r| r.is_finite() && *r > 1.0 - 1e-9 && *r < 1e7);
        c.sort_by(|a, b| a.partial_cmp(b).unwrap());
        c.dedup_by(|a, b| (*a - *b).abs() < 1e-11 * *b);
        for r in c {
            if !half && (r - 1.0).abs() < 1e-7 {
                continue; // same orbit
            }
            let z = (r * sh.cos(), r * sh.sin());
            if kk.count(&[(1.0, 0.0), z], eps, &mut buf) <= l {
                out.push(z);
            }
        }
    }
    out
}

fn generic(kk: &K, eps: bool, l: usize) -> (Vec<P>, isize) {
    let k = kk.k;
    let h = k / 2;
    let e = if eps { 1 } else { 0 };
    let mut buf: Vec<f64> = Vec::new();
    let mut ch = kk.chord.clone();
    if eps {
        ch.push(1.0);
    }
    // T1 = max number of coincidences among radial families, R != 1
    let mut t1 = 0;
    for &a in &ch {
        for &b in &ch {
            let q = a / b;
            if (q - 1.0).abs() < 1e-9 {
                continue;
            }
            buf.clear();
            for &c in &ch {
                buf.push(c);
                buf.push(q * c);
            }
            let tot = buf.len();
            t1 = t1.max(tot - cluster(&mut buf, 1e-9 * (1.0 + q)));
        }
    }
    let need = (2 * h + k + 2 * e) as isize - l as isize;
    let margin = need - t1 as isize;
    let mut out: Vec<P> = Vec::new();
    // R = 1, non aligned: possible only with the centre and angle +-pi/3
    if eps {
        for s in [1.0, -1.0] {
            let z = ((PI / 3.0).cos(), s * (PI / 3.0).sin());
            if kk.count(&[(1.0, 0.0), z], eps, &mut buf) <= l {
                out.push(z);
            }
        }
    }
    // circles p|z|^2 - 2 u_j.z + q = 0
    let mut pq: Vec<(f64, f64)> = Vec::new();
    for &a in &ch {
        pq.push((1.0, 1.0 - a));
        pq.push((1.0 - a, 1.0));
    }
    // fast filter: number of j with x_j in I1 u I2 (u radii)
    let mut test = |z: P, buf: &mut Vec<f64>| {
        let r = n2(z);
        if !(r > 1.0 - 1e-6 && r < 1e12) {
            return;
        }
        let mut hits = 0isize;
        for (j, &u) in kk.root.iter().enumerate() {
            if hits + ((k - j) as isize) < margin {
                return;
            }
            let x = 1.0 + r - 2.0 * (z.0 * u.0 + z.1 * u.1);
            if x < 1e-10 {
                return; // z is (numerically) in V itself; see the separation lemma in the notes
            }
            let t = 4.0 * TOL * (1.0 + r);
            if near(&kk.chord, x, t) || near(&kk.chord, x / r, t / r) || (eps && ((x - 1.0).abs() < t || (x - r).abs() < t)) {
                hits += 1;
            }
        }
        if hits >= margin && kk.count(&[(1.0, 0.0), z], eps, buf) <= l {
            out.push(z);
        }
    };
    for jj in 1..k {
        let u = kk.root[jj];
        if 2 * jj == k {
            for &(p, q) in &pq {
                for &(p1, q1) in &pq {
                    if (p + p1).abs() < 1e-9 {
                        continue; // identical or empty; covered by another pair since margin >= 3
                    }
                    let s = -(q + q1) / (p + p1);
                    if s < 0.0 {
                        continue;
                    }
                    let x = (p * s + q) / 2.0;
                    let y2 = s - x * x;
                    if y2 < -1e-9 * (1.0 + s) {
                        continue;
                    }
                    let y = y2.max(0.0).sqrt();
                    test((x, y), &mut buf);
                    test((x, -y), &mut buf);
                }
            }
            continue;
        }
        for &(p, q) in &pq {
            for &(p1, q1) in &pq {
                // x = (p s + q)/2 ; u.0 x + u.1 y = (p1 s + q1)/2
                let (x1, x0) = (p / 2.0, q / 2.0);
                let y1 = (p1 / 2.0 - u.0 * x1) / u.1;
                let y0 = (q1 / 2.0 - u.0 * x0) / u.1;
                for s in solve(x1 * x1 + y1 * y1, 2.0 * (x1 * x0 + y1 * y0) - 1.0, x0 * x0 + y0 * y0) {
                    if s > 0.99 {
                        test((x1 * s + x0, y1 * s + y0), &mut buf);
                    }
                }
            }
        }
    }
    (out, margin)
}

fn near(sorted: &[f64], x: f64, t: f64) -> bool {
    let i = sorted.partition_point(|&c| c < x - t);
    i < sorted.len() && sorted[i] <= x + t
}

fn main() {
    let a: Vec<String> = env::args().collect();
    let g = |i: usize, d: usize| a.get(i).map(|s| s.parse().unwrap()).unwrap_or(d);
    let (kmin, kgen, kal, nt) = (g(1, 6), g(2, 60), g(3, 60), g(4, 10));
    let dump = a.get(5).map(|s| s == "dump").unwrap_or(false);
    let mut jobs: Vec<(usize, bool)> = Vec::new();
    for k in kmin..=kal.max(kgen) {
        jobs.push((k, false));
        if k % 2 == 1 {
            jobs.push((k, true)); // for even k the centre does not change floor(n/2)
        }
    }
    jobs.reverse();
    let next = AtomicUsize::new(0);
    let res: Mutex<Vec<(usize, bool, String, bool)>> = Mutex::new(Vec::new());
    thread::scope(|s| {
        for _ in 0..nt {
            s.spawn(|| loop {
                let i = next.fetch_add(1, Ordering::SeqCst);
                if i >= jobs.len() {
                    break;
                }
                let (k, eps) = jobs[i];
                let kk = K::new(k);
                let n = 3 * k + eps as usize;
                let l = n / 2 - 1;
                let zal = if k <= kal { aligned(&kk, eps, l) } else { vec![] };
                let (zgen, margin) = if k <= kgen { generic(&kk, eps, l) } else { (vec![], 99) };
                // normalised, deduplicated Z
                let mut z: Vec<(f64, f64)> = zal.iter().chain(zgen.iter()).map(|&w| kk.norm(w)).collect();
                z.sort_by(|a, b| a.partial_cmp(b).unwrap());
                let mut uz: Vec<(f64, f64)> = Vec::new();
                for w in z {
                    let dup = uz.iter().rev().take_while(|u| w.0 - u.0 < 1e-8 * w.0).any(|u| (u.1 - w.1).abs() < 1e-8);
                    if !dup {
                        uz.push(w);
                    }
                }
                if dump {
                    for w in &uz {
                        eprintln!("Z k={k} eps={} R={:.12} arg={:.12}", eps as u8, w.0, w.1);
                    }
                }
                // double roots leave copies at distance ~1e-8; they are all kept for the test below
                // (harmless) but |Z| is reported without them
                let nz = (0..uz.len())
                    .filter(|&i| !uz[..i].iter().rev().take_while(|u| uz[i].0 - u.0 < 1e-6 * uz[i].0).any(|u| {
                        let t = (u.1 - uz[i].1).abs();
                        t < 1e-6 || (2.0 * PI / k as f64 - t).abs() < 1e-6
                    }))
                    .count();
                let ngen = uz.iter().filter(|w| w.1 > 1e-6 && (w.1 - PI / k as f64).abs() > 1e-6).count();
                let step = 2.0 * PI / k as f64;
                let q = |r: f64, t: f64| ((r.ln() * 1e6).floor() as i64, (t * 1e6).floor() as i64);
                let mut set: HashSet<(i64, i64)> = HashSet::new();
                let mut bloom = vec![0u64; 1 << 18];
                let hb = |x: (i64, i64)| ((x.0.wrapping_mul(0x9E37_79B9_7F4A_7C15u64 as i64) ^ x.1.wrapping_mul(0x2545_F491_4F6C_DD1D)) as u64 >> 40) as usize;
                for w in &uz {
                    let b = q(w.0, w.1);
                    for dx in -1..=1 {
                        for dy in -1..=1 {
                            let x = (b.0 + dx, b.1 + dy);
                            set.insert(x);
                            let y = hb(x);
                            bloom[y >> 6] |= 1 << (y & 63);
                        }
                    }
                }
                let mut buf = Vec::new();
                let mut mind = usize::MAX;
                let mut tested = 0usize;
                let mut viol = String::new();
                let mut real = 0;
                for i in 0..uz.len() {
                    for j in i + 1..uz.len() {
                        let r = uz[j].0 / uz[i].0;
                        let mut t = uz[j].1 - uz[i].1;
                        if t < -1e-9 {
                            t += step;
                        }
                        if t < 0.0 || step - t < 1e-7 {
                            t = 0.0;
                        }
                        if (r - 1.0).abs() < 1e-5 && (t < 1e-5 || step - t < 1e-5) {
                            continue; // same orbit twice (separation lemma)
                        }
                        let x = q(r.max(1.0), t);
                        let y = hb(x);
                        if bloom[y >> 6] >> (y & 63) & 1 == 0 || !set.contains(&x) {
                            continue;
                        }
                        tested += 1;
                        let f = |w: (f64, f64)| (w.0 * w.1.cos(), w.0 * w.1.sin());
                        let d = kk.count(&[(1.0, 0.0), f(uz[i]), f(uz[j])], eps, &mut buf);
                        if d <= l {
                            // list every violation with its number of collinear triples
                            let mut pts: Vec<P> = Vec::new();
                            for z in [(1.0, 0.0), f(uz[i]), f(uz[j])] {
                                for u in &kk.root {
                                    pts.push((z.0 * u.0 - z.1 * u.1, z.0 * u.1 + z.1 * u.0));
                                }
                            }
                            let mut col = 0;
                            for a in 0..pts.len() {
                                for b in 0..a {
                                    for c in 0..b {
                                        let (p, q, r) = (pts[a], pts[b], pts[c]);
                                        if ((q.0 - p.0) * (r.1 - p.1) - (q.1 - p.1) * (r.0 - p.0)).abs() < 1e-7 {
                                            col += 1;
                                        }
                                    }
                                }
                            }
                            viol.push_str(&format!("\n      d={d} <= L={l}: |z2|={:.9} arg={:.9} |z3|={:.9} arg={:.9} collinear triples={col}", uz[i].0, uz[i].1, uz[j].0, uz[j].1));
                            if col == 0 {
                                real += 1;
                            }
                        }
                        if d < mind {
                            mind = d;
                        }
                    }
                }
                // margin 2 is enough when 4 does not divide k (no degenerate pair of circles)
                let bad = real > 0 || margin < 2 || (margin < 3 && k % 4 == 0);
                let ms = if mind == usize::MAX { "-".into() } else { format!("{mind}") };
                let line = format!("k={k:3} eps={} n={n:3} L={l:3} |Z|={:6} non-aligned={ngen:3} margin={margin:3} triples={tested:8} min d={ms:>4} {}", eps as u8, nz, if bad { format!("<== CHECK{viol}") } else { viol });
                res.lock().unwrap().push((k, eps, line, bad));
            });
        }
    });
    let mut v = res.into_inner().unwrap();
    v.sort_by(|a, b| (a.0, a.1).cmp(&(b.0, b.1)));
    let nb = v.iter().filter(|x| x.3).count();
    for x in &v {
        println!("{}", x.2);
    }
    println!("k={kmin}..: generic up to {kgen}, aligned up to {kal}: cases={} counterexamples or unproved cases={nb}", v.len());
}
