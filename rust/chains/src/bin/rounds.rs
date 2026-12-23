// Which 6-point patterns can lie in P3 (9 points, 8 lengths) < P2 (12, 9) < P1 (16, 10) < X (24, 11)?   rounds SIX THREADS OUT
use chain2::{extend::*, interval::I, patterns::*, tab::*};
use std::collections::{BTreeMap, HashSet};
use std::io::Write;
use std::time::Instant;

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let nt: usize = a[1].parse().unwrap();
    let ph = chain2::settle::chain_sets();
    println!("{ph:?}");
    let t0 = Instant::now();
    let six = load(&a[0]);
    let en: HashSet<u64> = six.iter().map(|s| s.code).collect();
    println!("{} patterns, {} rigid", six.len(), six.iter().filter(|s| s.zeros.is_some()).count());
    // first test: 12 points with 9 lengths, 9 points with 8 lengths
    let r = par(six, nt, |s| s.zeros.as_ref().map(|z| z.iter().map(|x| {
        let p = decode(s.code, 6);
        let g2 = x.len() > ph[1].0 || grow(6, &p, x, ph[1].0, ph[1].1) == Some(false);
        (g2, g2 || x.len() > ph[0].0 || grow(6, &p, x, ph[0].0, ph[0].1) == Some(false))
    }).collect::<Vec<_>>()));
    let mut e2 = HashSet::new();
    let mut e3 = HashSet::new();
    let mut left: Vec<(u64, Vec<Vec<I>>)> = vec![];
    let mut soft = vec![];
    for (s, f) in r {
        let Some(f) = f else {
            let k = *decode(s.code, 6).iter().max().unwrap() as usize + 1;
            if k <= ph[1].0 { e2.insert(s.code); }
            if k <= ph[0].0 { e3.insert(s.code); soft.push(s.code); }
            continue
        };
        if f.iter().any(|y| !y.0) { e2.insert(s.code); }
        let z: Vec<Vec<I>> = s.zeros.unwrap().into_iter().zip(&f).filter(|y| !y.1.1).map(|y| y.0).collect();
        if !z.is_empty() { e3.insert(s.code); left.push((s.code, z)); }
    }
    println!("{:.0?} possible in P2: {}  in P3: {} ({} without enclosures)", t0.elapsed(), e2.len(), e3.len(),
            soft.len());
    std::io::stdout().flush().unwrap();
    for round in 1..20 {
        let ok = |p: &[u8], n: usize, l: usize| subs_ok(p, n, match l { 4 => &e3, 3 => &e2, _ => &en });
        let r = par(left, nt, |(c, z)| {
            let p = decode(*c, 6);
            let mut w = String::new();
            let mut fuel = 300 * round * round;
            let k: Vec<bool> = z.iter().map(|x| chain(6, &p, x, &ph, &ok, &mut fuel, &mut w)).collect();
            (k, w)
        });
        let mut st = BTreeMap::new();
        let mut nl = vec![];
        let mut gone = 0;
        for ((c, z), (k, w)) in r {
            let n0 = z.len();
            let z: Vec<Vec<I>> = z.into_iter().zip(&k).filter(|y| !y.1).map(|y| y.0).collect();
            if z.is_empty() { e3.remove(&c); gone += 1; } else {
                *st.entry(w).or_insert(0usize) += 1;
                nl.push((c, z));
                let _ = n0;
            }
        }
        left = nl;
        println!("{:.0?} round {round}: {gone} excluded, {} left {st:?}", t0.elapsed(), left.len());
        std::io::stdout().flush().unwrap();
        if gone == 0 && round > 3 { break; }
    }
    let mut o = std::fs::File::create(&a[2]).unwrap();
    for c in &e2 {
        let z = left.iter().find(|y| y.0 == *c);
        let t = if !e3.contains(c) { "P2" } else if z.is_some() { "P3" } else { "P3soft" };
        let q: Vec<String> = z.iter().flat_map(|y| y.1.iter().flatten()).map(|x| format!("{:x} {:x}", x.a.to_bits(),
                x.b.to_bits())).collect();
        writeln!(o, "{c} {t} {}", q.join(" ")).unwrap();
    }
}
