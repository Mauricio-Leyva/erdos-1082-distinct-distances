// Known sets must survive: every 6-subset with at most 7 lengths of a set P3 (at least 9 points, at most 8 lengths) inside a known
// set with N points and at most 11 lengths has to be in the 6-point list, with an enclosure that contains it, and must not be
// excluded by the chain (8,9) < (9,12) < (10,16) < (11,N).      control24 SIX THREADS
use chain2::{algebra::*, extend::*, patterns::*, tab::*};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::f64::consts::TAU;

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let nt: usize = a[1].parse().unwrap();
    let six: HashMap<u64, _> = load(&a[0]).into_iter().map(|s| (s.code, s.zeros)).collect();
    let en: HashSet<u64> = six.keys().copied().collect();
    let phi = (1.0 + 5f64.sqrt()) / 2.0;
    let _ = phi;
    let sets: Vec<(&str, usize, bool)> = vec![("17-gon", 17, false), ("18-gon", 18, false), ("19-gon", 19, false),
            ("15-gon and centre", 15, true), ("17-gon and centre", 17, true), ("16-gon", 16, false)];
    let mut good = true;
    for (name, m, cen) in sets {
        let mut p: Vec<(f64, f64)> = (0..m).map(|i| { let t = i as f64 * TAU / m as f64; (t.cos(), t.sin()) }).collect();
        if cen { p.push((0.0, 0.0)); }
        let n = p.len();
        let mut l: Vec<f64> = vec![];
        let mut e = vec![0u8; ne(n)];
        for j in 1..n {
            for i in 0..j {
                let d = (p[i].0 - p[j].0).powi(2) + (p[i].1 - p[j].1).powi(2);
                e[ei(i, j)] = l.iter().position(|x| (x - d).abs() < 1e-9).unwrap_or_else(|| {
                    l.push(d);
                    l.len() - 1
                }) as u8;
            }
        }
        // 9-subsets with at most 8 lengths; if every 9-subset has them, all 6-subsets count
        let mut cls: BTreeMap<u64, Vec<usize>> = BTreeMap::new();
        let mut add = |s: &[usize]| {
            let r = normal(&e, s);
            if (*r.iter().max().unwrap() as usize) < CM { cls.entry(canon6(&r)).or_insert(s.to_vec()); }
        };
        if l.len() <= 8 { for s in subsets(n, 6) { if s[0] == 0 || cen { add(&s); } } } else {
            for s in subsets(n, 9) {
                if s[0] != 0 && !cen { continue; }
                let r = normal(&e, &s);
                if *r.iter().max().unwrap() < 8 {
                    for t in subsets(9, 6) { add(&t.iter().map(|i| s[*i]).collect::<Vec<_>>()); }
                }
            }
        }
        let ph = [(8, 9), (9, 12), (10, 16), (11, n)];
        let ph: Vec<(usize, usize)> = ph.iter().map(|x| (x.0, x.1.min(n))).collect();
        let r = par(cls.into_iter().collect(), nt, |(c, s)| {
            let Some(z) = six.get(c) else { return "MISSING" };
            let Some(z) = z else { return "soft" };
            let q = perms6().iter().find(|q| perm_code(&normal(&e, s), q) == *c).unwrap();
            let o: Vec<usize> = q.iter().map(|i| s[*i]).collect();
            let r = normal(&e, &o);
            let k = *r.iter().max().unwrap() as usize + 1;
            let mut t = vec![0.0; k];
            for j in 1..6 { for i in 0..j { t[r[ei(i, j)] as usize] = l[e[ei(o[i], o[j])] as usize]; } }
            // enclosures are known up to a factor: compare the ratios with the first length
            let f: Vec<&Vec<_>> = z.iter().filter(|b| (0..k).all(|i| {
                let u = b[i].div(b[0]).unwrap();
                let v = t[i] / t[0];
                u.a - 1e-12 <= v && v <= u.b + 1e-12
            })).collect();
            if f.len() != 1 { return "NO ENCLOSURE"; }
            let full = a.len() < 3;
            let ok = |p: &[u8], n: usize, _: usize| !full || subs_ok(p, n, &en);
            let mut fuel = 2000;
            let mut why = String::new();
            if (1..=4).any(|i| i <= 4 && chain(6, &r, f[0], &ph[4 - i..], &ok, &mut fuel, &mut why)) {
                "EXCLUDED"
            } else { "kept" }
        });
        let mut st: BTreeMap<&str, usize> = BTreeMap::new();
        for x in &r { *st.entry(x.1).or_default() += 1; }
        println!("{name}: {n} points, {} lengths, chain {ph:?}: {st:?}", l.len());
        good &= !st.keys().any(|k| k.chars().all(|c| c.is_uppercase() || c == ' '));
    }
    println!("{}", if good { "CONTROL PASSED" } else { "CONTROL FAILED" });
}
