// Patterns that are not decided: add points one at a time until nothing is left.
// patgrow SIX TABLE THREADS PHASES FILE N     SIX: all 6-point patterns with enclosures; TABLE: those possible in the first set;
// PHASES: number of last sets of the chain (9 of 8, 12 of 9, 16 of 10, 24 of 11) that must contain the points
use chain2::{addq, algebra::*, extend, patterns::*, settle::*, tab::*};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::io::Write;
use std::time::Instant;

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let nt: usize = a[2].parse().unwrap();
    let np: usize = a[3].parse().unwrap();
    let mut n: usize = a[5].parse().unwrap();
    let t0 = Instant::now();
    let ph = chain_sets()[4 - np..].to_vec();
    let (dmax, target) = ph[0];
    let mons: Vec<Mon> = (0..=dmax.max(CM)).map(|k| Mon::new(k.max(1), 5)).collect();
    let (tb, cls, look) = level5(&mons, CM as u8, nt);
    let six: HashMap<u64, Option<Boxes>> = load(&a[0]).into_iter().map(|s| (s.code, s.zeros)).collect();
    let en: HashSet<u64> = six.keys().copied().collect();
    let rd = |f: &str| -> HashSet<u64> {
        std::fs::read_to_string(f).unwrap().lines().map(|l| l.split(' ').next().unwrap().parse().unwrap()).collect()
    };
    let t6 = rd(&a[1]);
    let ok = |p: &[u8], n: usize, l: usize| if l == np { subs_ok(p, n, &t6) } else if l > 1 {
        subs_ok(p, n, &en)
    } else { true };
    let mut cur: BTreeSet<Vec<u8>> = std::fs::read_to_string(&a[4]).unwrap().lines().map(|l| {
        let p: Vec<u8> = l.split(' ').map(|x| x.parse().unwrap()).collect();
        assert_eq!(p.len(), ne(n));
        canon(&p, n)
    }).collect();
    if std::env::var("SHOW").is_ok() {
        std::thread::spawn(move || loop {
            std::thread::sleep(std::time::Duration::from_secs(20));
            let f = |a: usize| (a..a + 12).map(|i| addq::NODES[i].load(std::sync::atomic::Ordering::Relaxed)).collect::<Vec<_>>();
            eprintln!("{:.0?} in {:?}\n    out {:?}", t0.elapsed(), f(0), f(32));
        });
    }
    println!("{} patterns, {n} points, sets of {target} points with {dmax} lengths; {} six-point patterns", cur.len(),
            t6.len());
    while !cur.is_empty() && n < target {
        let sub6 = subsets(n + 1, 6);
        let mut v: BTreeSet<Vec<u8>> = BTreeSet::new();
        for p in cur {
            let (w, cod) = addq::add_point_q(n, &p, &tb, &|r: &[u8]| t6.contains(&canon6(r)), dmax as u8, &mons,
                    &cls, &look, nt);
            let c = w.len();
            let w = par(w, nt, |q| canon(q, n + 1));
            let mut e = BTreeSet::new();
            for (_, q) in w { e.insert(q); }
            let e = {
                let l = e.len();
                v.append(&mut e);
                l
            };
            println!("   {c} ways, {e} up to numbering, codim {cod:?}, for {p:?} {:.0?}", t0.elapsed());
            std::io::stdout().flush().unwrap();
        }
        n += 1;
        println!("{n} points: {} patterns {:.0?}", v.len(), t0.elapsed());
        std::io::stdout().flush().unwrap();
        if std::env::var("COUNT").is_ok() { return; }
        let r = par(v.into_iter().collect(), nt, |p| -> (String, bool) {
            let kn = |r: &[u8]| { let c = canon6(r); six.get(&c).map(|z| (c, z.clone())) };
            let (how, sets) = match geom(n, p, &sub6, &kn) {
                Geom::Sets(v) => ("6 points", v),
                _ => match algebra_sets(&mons, n, p, &cls, &look) {
                    Err(w) => return (format!("open: {w}"), true),
                    Ok(z) => ("algebra", z.into_iter().map(|x| (p.clone(), x)).collect())
                }
            };
            if sets.is_empty() { return (format!("no such set ({how})"), false); }
            let mut fuel = 3000;
            let mut why = String::new();
            for (q, x) in &sets {
                let k = x.len();
                if (0..k).any(|i| (0..i).any(|j| x[i].hits(x[j]))) {
                    return ("open: lengths not separated".into(), true);
                }
                if !extend::chain(n, q, x, &ph, &ok, &mut fuel, &mut why) {
                    return (format!("open: set, {}", why.split(' ').next().unwrap()), true);
                }
            }
            (format!("sets, not in a chain ({how})"), false)
        });
        let mut st: BTreeMap<String, usize> = BTreeMap::new();
        cur = BTreeSet::new();
        let mut o = std::fs::File::create(format!("{}.{n}", a[4])).unwrap();
        for (p, (s, z)) in r {
            *st.entry(s).or_insert(0) += 1;
            if z {
                writeln!(o, "{}", p.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(" ")).unwrap();
                cur.insert(p);
            }
        }
        for (k, v) in st { println!("   {v:8} {k}"); }
        println!("   {:.0?}", t0.elapsed());
        std::io::stdout().flush().unwrap();
    }
    println!("{}", if cur.is_empty() { "ALL DECIDED" } else { "OPEN" });
}
