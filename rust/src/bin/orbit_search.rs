// orbit_search.rs — Counterexample search for Erdos #1082 among symmetric subsets of
// cyclotomic modules Z[zeta_N].
//
// Universe : all sums of at most W N-th roots of unity, 0 < |z| <= RMAX.
// Symmetry : group G = D_k (or C_k with flag "c"), k | N, acting about the origin.
// Search   : beam search over unions of G-orbits, with no three collinear, keeping the
//            states with the smallest score d - n/2.  A counterexample is d < floor(n/2).
//
// This is a HEURISTIC search (beam): it proves nothing when it finds nothing.
// Distances are compared through a quantised key (1e-7 on squared distances); every
// reported record must be re-verified exactly before being believed.
//
// Usage: orbit_search N k W RMAX BEAM NMAX [d|c] [threads] [Lmax]

use std::collections::{HashMap, HashSet};
use std::env;
use std::f64::consts::PI;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;
use std::thread;
use std::time::Instant;

type P = (f64, f64);

fn key(x: f64) -> i64 {
    (x * 1e7 + 0.3137).floor() as i64
}
fn d2(a: P, b: P) -> f64 {
    (a.0 - b.0) * (a.0 - b.0) + (a.1 - b.1) * (a.1 - b.1)
}
fn col(a: P, b: P, c: P) -> bool {
    ((b.0 - a.0) * (c.1 - a.1) - (b.1 - a.1) * (c.0 - a.0)).abs() < 1e-8
}

struct Orbit {
    pts: Vec<P>,
    inner: Vec<u32>,
}

#[derive(Clone)]
struct State {
    orb: Vec<u16>,
    ids: Vec<u32>, // sorted distance ids
    n: usize,
}

fn merge_count(a: &[u32], extra: &[u32]) -> usize {
    // number of elements of sorted `extra` not in sorted `a`
    let mut c = 0;
    let mut i = 0;
    for &e in extra {
        while i < a.len() && a[i] < e {
            i += 1;
        }
        if i >= a.len() || a[i] != e {
            c += 1;
        }
    }
    c
}

fn main() {
    let a: Vec<String> = env::args().collect();
    let g = |i: usize, d: f64| a.get(i).and_then(|s| s.parse::<f64>().ok()).unwrap_or(d);
    let nn = g(1, 12.0) as usize;
    let k = g(2, 3.0) as usize;
    let w = g(3, 3.0) as usize;
    let rmax = g(4, 2.5);
    let beam = g(5, 3000.0) as usize;
    let nmax = g(6, 40.0) as usize;
    let dih = a.get(7).map(|s| s != "c").unwrap_or(true);
    let nt = g(8, 10.0) as usize;
    let lmax = g(9, 900.0) as usize;
    assert!(nn % k == 0);
    let t0 = Instant::now();

    // universe, weight by weight, so that light points come first
    let roots: Vec<P> = (0..nn).map(|j| (2.0 * PI * j as f64 / nn as f64).sin_cos()).map(|(s, c)| (c, s)).collect();
    let q = |p: P| ((p.0 * 1e6).round() as i64, (p.1 * 1e6).round() as i64);
    let mut seen: HashSet<(i64, i64)> = HashSet::new();
    seen.insert((0, 0));
    let mut layer = vec![(0.0, 0.0)];
    let mut orbits: Vec<Orbit> = Vec::new();
    let mut used: HashSet<(i64, i64)> = HashSet::new();
    let rot = |p: P, j: usize| {
        let (s, c) = (2.0 * PI * j as f64 / k as f64).sin_cos();
        (p.0 * c - p.1 * s, p.0 * s + p.1 * c)
    };
    'outer: for _ in 0..w {
        let mut nl = Vec::new();
        for &p in &layer {
            for &r in &roots {
                let z = (p.0 + r.0, p.1 + r.1);
                if seen.insert(q(z)) {
                    nl.push(z);
                }
            }
        }
        nl.sort_by(|x, y| (x.0 * x.0 + x.1 * x.1).partial_cmp(&(y.0 * y.0 + y.1 * y.1)).unwrap());
        for &z in &nl {
            let m = (z.0 * z.0 + z.1 * z.1).sqrt();
            if m > rmax || m < 1e-6 || used.contains(&q(z)) {
                continue;
            }
            let mut pts: Vec<P> = Vec::new();
            for j in 0..k {
                for refl in 0..(if dih { 2 } else { 1 }) {
                    let b = if refl == 1 { (z.0, -z.1) } else { z };
                    let y = rot(b, j);
                    if !pts.iter().any(|&u| d2(u, y) < 1e-10) {
                        pts.push(y);
                    }
                }
            }
            for &y in &pts {
                // tolerate rounding at cell borders
                for dx in -1..=1 {
                    for dy in -1..=1 {
                        used.insert((q(y).0 + dx, q(y).1 + dy));
                    }
                }
            }
            let mut ok = true;
            'c: for i in 0..pts.len() {
                for j in 0..i {
                    for l in 0..j {
                        if col(pts[i], pts[j], pts[l]) {
                            ok = false;
                            break 'c;
                        }
                    }
                }
            }
            if ok {
                orbits.push(Orbit { pts, inner: vec![] });
                if orbits.len() >= lmax {
                    break 'outer;
                }
            }
        }
        layer = nl;
    }
    let l = orbits.len();
    // distance ids
    let mut idmap: HashMap<i64, u32> = HashMap::new();
    let mut pair: Vec<Vec<Box<[u32]>>> = Vec::with_capacity(l);
    for i in 0..l {
        let mut row = Vec::with_capacity(i + 1);
        for j in 0..=i {
            let r = orbits[i].pts[0];
            // distances between two orbits of the same group: use a rep of the larger one
            let (rp, set) = if orbits[i].pts.len() >= orbits[j].pts.len() { (r, &orbits[j].pts) } else { (orbits[j].pts[0], &orbits[i].pts) };
            let mut v: Vec<u32> = Vec::new();
            for &y in set {
                let x = d2(rp, y);
                if x < 1e-10 {
                    continue;
                }
                let nx = idmap.len() as u32;
                v.push(*idmap.entry(key(x)).or_insert(nx));
            }
            v.sort();
            v.dedup();
            if i == j {
                orbits[i].inner = v.clone();
            }
            row.push(v.into_boxed_slice());
        }
        pair.push(row);
    }
    eprintln!("N={nn} G={}{k} W={w} orbits={l} distances={} t={:.1}s", if dih { "D" } else { "C" }, idmap.len(), t0.elapsed().as_secs_f64());

    let mut best: Vec<(usize, Vec<u16>)> = vec![(usize::MAX, vec![]); nmax + 2];
    let mut cur: Vec<State> = (0..l)
        .map(|i| State { orb: vec![i as u16], ids: orbits[i].inner.clone(), n: orbits[i].pts.len() })
        .collect();
    let mut level = 1;
    while !cur.is_empty() {
        for s in &cur {
            if s.ids.len() < best[s.n].0 {
                best[s.n] = (s.ids.len(), s.orb.clone());
            }
        }
        // extend
        let next = AtomicUsize::new(0);
        let out: Mutex<Vec<(i32, u32, u16)>> = Mutex::new(Vec::new());
        thread::scope(|sc| {
            for _ in 0..nt {
                sc.spawn(|| {
                    let mut loc: Vec<(i32, u32, u16)> = Vec::new();
                    let mut buf: Vec<u32> = Vec::new();
                    loop {
                        let i = next.fetch_add(1, Ordering::Relaxed);
                        if i >= cur.len() {
                            break;
                        }
                        let s = &cur[i];
                        for c in 0..l {
                            if s.orb.contains(&(c as u16)) || s.n + orbits[c].pts.len() > nmax {
                                continue;
                            }
                            buf.clear();
                            buf.extend_from_slice(&orbits[c].inner);
                            for &o in &s.orb {
                                let (x, y) = if (o as usize) < c { (c, o as usize) } else { (o as usize, c) };
                                buf.extend_from_slice(&pair[x][y]);
                            }
                            buf.sort_unstable();
                            buf.dedup();
                            let d = s.ids.len() + merge_count(&s.ids, &buf);
                            let nnw = s.n + orbits[c].pts.len();
                            loc.push((2 * d as i32 - nnw as i32, i as u32, c as u16));
                        }
                        if loc.len() > 40 * beam {
                            loc.select_nth_unstable(8 * beam);
                            loc.truncate(8 * beam);
                        }
                    }
                    out.lock().unwrap().extend(loc);
                });
            }
        });
        let mut ext = out.into_inner().unwrap();
        ext.sort_unstable();
        let mut nxt: Vec<State> = Vec::new();
        let mut dedup: HashSet<Vec<u16>> = HashSet::new();
        for (_, i, c) in ext {
            if nxt.len() >= beam {
                break;
            }
            let s = &cur[i as usize];
            let mut orb = s.orb.clone();
            orb.push(c);
            orb.sort();
            if dedup.contains(&orb) {
                continue;
            }
            // collinearity: triples with >= 1 point of the new orbit; by symmetry fix its rep
            let r = orbits[c as usize].pts[0];
            let mut others: Vec<P> = orbits[c as usize].pts[1..].to_vec();
            for &o in &s.orb {
                others.extend_from_slice(&orbits[o as usize].pts);
            }
            let mut ang: Vec<f64> = others
                .iter()
                .map(|p| {
                    let t = (p.1 - r.1).atan2(p.0 - r.0);
                    let t = if t < 0.0 { t + PI } else { t };
                    if t >= PI - 1e-10 { t - PI } else { t }
                })
                .collect();
            ang.sort_by(|x, y| x.partial_cmp(y).unwrap());
            let bad = ang.windows(2).any(|w| w[1] - w[0] < 1e-9);
            dedup.insert(orb.clone());
            if bad {
                continue;
            }
            let mut ids = s.ids.clone();
            ids.extend_from_slice(&orbits[c as usize].inner);
            for &o in &s.orb {
                let (x, y) = if o < c { (c, o) } else { (o, c) };
                ids.extend_from_slice(&pair[x as usize][y as usize]);
            }
            ids.sort_unstable();
            ids.dedup();
            nxt.push(State { orb, ids, n: s.n + orbits[c as usize].pts.len() });
        }
        cur = nxt;
        level += 1;
        if level > 64 {
            break;
        }
    }
    let mut line = String::new();
    for n in 4..=nmax {
        let (d, orb) = &best[n];
        if *d == usize::MAX {
            continue;
        }
        let ex = *d as i64 - (n / 2) as i64;
        line += &format!(" {n}:{d}({ex:+})");
        if ex <= 0 {
            let reps: Vec<String> = orb.iter().map(|&o| format!("({:.9},{:.9})x{}", orbits[o as usize].pts[0].0, orbits[o as usize].pts[0].1, orbits[o as usize].pts.len())).collect();
            println!("{} N={nn} {}{k} n={n} d={d} floor(n/2)={} reps={}", if ex < 0 { "*** COUNTEREXAMPLE?" } else { "TIE" }, if dih { "D" } else { "C" }, n / 2, reps.join(" "));
        }
    }
    println!("SUMMARY N={nn} {}{k} W={w} L={l}:{line}  [{:.1}s]", if dih { "D" } else { "C" }, t0.elapsed().as_secs_f64());
}
