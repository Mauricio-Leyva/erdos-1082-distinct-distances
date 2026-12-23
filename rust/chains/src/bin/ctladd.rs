// Control of addq: real sets X; for a subset S and a further point q of X the pattern of S + q must be among the results.
// ctladd SIX THREADS ROUNDS
use chain2::{addq, algebra::*, patterns::*, tab::*};
use std::collections::{BTreeMap, BTreeSet, HashSet};
use std::f64::consts::TAU;
type Q = (f64, f64);

fn pat(p: &[Q]) -> Option<(Vec<u8>, usize)> {
    let n = p.len();
    let mut l: Vec<f64> = vec![];
    let mut e = vec![0u8; ne(n)];
    for j in 1..n {
        for i in 0..j {
            let d = (p[i].0 - p[j].0).powi(2) + (p[i].1 - p[j].1).powi(2);
            if d < 1e-6 { return None; }
            let z = l.iter().position(|x| (x - d).abs() < 1e-9);
            if z.is_none() && l.iter().any(|x| (x - d).abs() < 1e-6) { return None; }
            e[ei(i, j)] = z.unwrap_or_else(|| { l.push(d); l.len() - 1 }) as u8;
            if l.len() > 60 { return None; }
        }
    }
    for a in 0..n {
        for b in 0..a {
            for c in 0..b {
                if ((p[a].0 - p[c].0) * (p[b].1 - p[c].1) - (p[a].1 - p[c].1) * (p[b].0 - p[c].0)).abs() < 1e-7 {
                    return None;
                }
            }
        }
    }
    Some((e, l.len()))
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let nt: usize = a[1].parse().unwrap();
    let rounds: usize = a[2].parse().unwrap();
    let mons: Vec<Mon> = (0..=12).map(|k| Mon::new(k.max(1), 5)).collect();
    let (tb, cls, look) = level5(&mons, CM as u8, nt);
    let en: HashSet<u64> = std::fs::read_to_string(&a[0]).unwrap().lines().map(|l| l.split(' ').next().unwrap().parse().unwrap()).collect();
    let mut s = 88172645463325252u64;
    let mut rnd = move || {
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        (s >> 11) as f64 / (1u64 << 53) as f64
    };
    let mut fam: Vec<(String, Vec<Q>)> = vec![];
    let ring = |m: usize, r: f64, t: f64| -> Vec<Q> {
        (0..m).map(|i| { let x = t + TAU * i as f64 / m as f64; (r * x.cos(), r * x.sin()) }).collect()
    };
    for r in 0..rounds {
        // m-gons with one centre: families with one, two and three parameters
        for (m, k) in [(3usize, 3usize), (3, 4), (4, 3), (5, 2), (5, 3), (6, 2), (2, 5), (7, 2)] {
            let mut v = vec![];
            for i in 0..k {
                v.extend(ring(m, if i == 0 { 1.0 } else { 0.4 + 1.2 * rnd() }, if i == 0 { 0.0 } else {
                    TAU * rnd()
                }));
            }
            if r % 2 == 0 && m % 2 == 1 { v.push((0.0, 0.0)); }
            fam.push((format!("{k} rings of {m}"), v));
        }
        // mirror images on two rings
        for m in [3usize, 4, 5, 6] {
            let t = TAU / m as f64 * rnd();
            let x = 0.5 + rnd();
            let mut v = ring(m, 1.0, t);
            v.extend(ring(m, 1.0, -t));
            v.extend(ring(m, x, 0.0));
            fam.push((format!("mirror rings of {m}"), v));
        }
        // triangular and square lattice, regular polygons
        let lat = |h: bool| -> Vec<Q> {
            let mut v = vec![];
            for i in 0..5 {
                for j in 0..5 {
                    v.push(if h { (i as f64 + 0.5 * j as f64, j as f64 * 0.75f64.sqrt()) } else {
                        (i as f64, j as f64)
                    });
                }
            }
            v
        };
        fam.push(("triangular lattice".into(), lat(true)));
        fam.push(("square lattice".into(), lat(false)));
        let m = 9 + r % 12;
        let mut v = ring(m, 1.0, 0.0);
        if m % 2 == 1 { v.push((0.0, 0.0)); }
        fam.push(("polygon".into(), v));
    }
    let mut st: BTreeMap<String, [usize; 3]> = BTreeMap::new();
    let mut good = true;
    for (name, v) in fam {
        for _ in 0..3 {
            // random subset without collinear triples, 8 to 11 points; many draws, to find subsets with at most 10 lengths
            let n = 8 + (rnd() * 3.0) as usize;
            let mut x: Vec<Q> = vec![];
            for _ in 0..3000 {
                x.clear();
                let mut u: Vec<Q> = v.clone();
                while x.len() < n + 1 && !u.is_empty() {
                    let i = (rnd() * u.len() as f64) as usize;
                    let q = u.swap_remove(i);
                    x.push(q);
                    if x.len() > 2 && pat(&x).map_or(true, |z| z.1 > 10) { x.pop(); }
                }
                if x.len() == n + 1 { break; }
            }
            let e = st.entry(name.clone()).or_default();
            if x.len() < n + 1 { e[1] += 1; continue; }
            let Some((p, k)) = pat(&x) else { e[1] += 1; continue };
            let (s, ks) = pat(&x[..n]).unwrap();
            if k > 10 || s.len() != ne(n) || ks < 2 { e[1] += 1; continue; }
            assert!(p[..ne(n)] == s[..]);
            // fewer spare colours keep the search short; new colours are numbered by first appearance among the labels of the new point
            let (w, _) = addq::add_point_q(n, &s, &tb, &|r: &[u8]| en.contains(&canon6(r)), k as u8, &mons, &cls,
                    &look, nt);
            let w: BTreeSet<Vec<u8>> = w.into_iter().collect();
            e[0] += 1;
            if !w.contains(&p) {
                e[2] += 1;
                good = false;
                println!("MISSING {name} {n} {s:?} {p:?}");
            }
        }
    }
    for (k, v) in st { println!("{k}: {} tests, {} skipped, {} missing", v[0], v[1], v[2]); }
    println!("{}", if good { "CONTROL PASSED" } else { "CONTROL FAILED" });
}
