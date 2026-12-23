// Control of the generator `join`: with the 6-point patterns of a known set as the table, every 9-subset with at most 8 lengths of
// that set must be generated.   ctl9 make | ctl9 check
use chain2::tab::*;
use std::collections::{BTreeMap, BTreeSet};
use std::io::Write;
type S = Vec<(f64, f64)>;

fn gon(n: usize, c: bool) -> S {
    let mut v: S = (0..n).map(|i| { let t = std::f64::consts::TAU * i as f64 / n as f64; (t.cos(), t.sin()) }).collect();
    if c { v.push((0.0, 0.0)); }
    v
}

fn pat(p: &S) -> Vec<u8> {
    let n = p.len();
    let mut l: Vec<f64> = vec![];
    let mut o = vec![];
    for j in 1..n {
        for i in 0..j {
            let d = (p[i].0 - p[j].0).powi(2) + (p[i].1 - p[j].1).powi(2);
            let k = l.iter().position(|x| (x - d).abs() < 1e-9).unwrap_or_else(|| { l.push(d); l.len() - 1 });
            o.push(k as u8);
        }
    }
    o
}

fn main() {
    // sets without collinear triples: polygons, odd polygons with centre, two triangles / hexagons with equal centres
    let ring = |k: usize, r: &[(f64, f64)]| -> S {
        r.iter().flat_map(|(r, a)| (0..k).map(move |i| {
            let t = std::f64::consts::TAU * i as f64 / k as f64 + a;
            (r * t.cos(), r * t.sin())
        })).collect()
    };
    let pent = {
        let phi = (1.0 + 5f64.sqrt()) / 2.0;
        ring(5, &[(1.0, 0.0), (1.0 / phi / phi, std::f64::consts::PI / 5.0)])
    };
    let sets: Vec<(&str, S)> = vec![("17-gon", gon(17, false)), ("16-gon", gon(16, false)),
            ("15-gon + centre", gon(15, true)), ("14-gon", gon(14, false)), ("13-gon + centre", gon(13, true)),
            ("two pentagons", pent)];
    let line = |s: &S, v: &[usize]| v.iter().any(|&a| v.iter().any(|&b| v.iter().any(|&c| a < b && b < c &&
            ((s[b].0 - s[a].0) * (s[c].1 - s[a].1) - (s[b].1 - s[a].1) * (s[c].0 - s[a].0)).abs() < 1e-9)));
    let mut six = BTreeSet::new();
    let mut nine: BTreeMap<Vec<u8>, &str> = BTreeMap::new();
    for (name, s) in &sets {
        let n = s.len();
        let p = pat(s);
        let k = p.iter().collect::<BTreeSet<_>>().len();
        let (mut a, mut b) = (0, 0);
        for m in 0u32..1 << n {
            let c = m.count_ones();
            if c != 6 && c != 9 { continue; }
            let v: Vec<usize> = (0..n).filter(|i| m >> i & 1 == 1).collect();
            if line(s, &v) { continue; }
            let r = chain2::algebra::normal(&p, &v);
            let l = *r.iter().max().unwrap() + 1;
            if c == 6 && l <= 7 { six.insert(canon6(&r)); a += 1; }
            if c == 9 && l <= 8 { nine.insert(canon(&r, 9), name); b += 1; }
        }
        println!("{name}: {n} points, {k} lengths, {a} six-subsets, {b} nine-subsets");
    }
    if std::env::args().nth(1).unwrap() == "make" {
        let mut o = std::fs::File::create("e_ctl.txt").unwrap();
        for c in &six { writeln!(o, "{c} P3soft ").unwrap(); }
        println!("{} patterns on 6 points", six.len());
        return;
    }
    let l: BTreeSet<Vec<u8>> = std::fs::read_to_string("list9.txt").unwrap().lines().map(|l| l.split(' ').map(|x|
            x.parse().unwrap()).collect()).collect();
    let miss: Vec<_> = nine.iter().filter(|x| !l.contains(x.0)).collect();
    println!("{} generated, {} known patterns, {} missing", l.len(), nine.len(), miss.len());
    for (p, s) in miss.iter().take(5) { println!("   {s} {p:?}"); }
    if miss.is_empty() { println!("CONTROL PASSED"); }
}
