// Corona tables: which of them are sets, and can those lie in the later sets of the chain?
// tables FILE N SIX THREADS D1 T1 D2 T2 ...
use chain2::{algebra::*, extend::*, interval::I, patterns::*, settle::*, tab::*};
use std::collections::{BTreeMap, HashMap};
use std::io::Write;
use std::time::Instant;

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let n: usize = a[1].parse().unwrap();
    let nt: usize = a[3].parse().unwrap();
    let ph: Vec<(usize, usize)> = a[4..].chunks(2).map(|c| (c[0].parse().unwrap(), c[1].parse().unwrap())).collect();
    let t0 = Instant::now();
    let mut pats = std::collections::BTreeSet::new();
    for l in std::fs::read_to_string(&a[0]).unwrap().lines() {
        let r: Vec<u8> = l.split(' ').map(|x| x.parse().unwrap()).collect();
        assert_eq!(r.len(), ne(n));
        pats.insert(normal(&r, &(0..n).collect::<Vec<_>>()));
    }
    // one representative under the rotations and reflections of the corona
    let pats: std::collections::BTreeSet<Vec<u8>> = pats.iter().map(|p| (0..n).flat_map(|s| [false, true].map(|f|
            (0..n).map(|i| if f { (s + n - i) % n } else { (s + i) % n }).collect::<Vec<_>>())).map(|o| normal(p,
            &o)).min().unwrap()).collect();
    let six: HashMap<u64, Option<Vec<Vec<I>>>> = load(&a[2]).into_iter().map(|s| (s.code, s.zeros)).collect();
    println!("{} patterns on {n} points", pats.len());
    let mons: Vec<Mon> = (0..=9).map(|k| Mon::new(k.max(1), 5)).collect();
    let (_, cls, look) = level5(&mons, CM as u8, nt);
    // 6-point patterns possible in the set that has l sets of the chain left (itself included): E2 for 12 points, all known ones for 16
    let e2: Option<std::collections::HashSet<u64>> = std::env::var("E2").ok().map(|f| std::fs::read_to_string(f).unwrap().lines().map(|l|
            l.split(' ').next().unwrap().parse().unwrap()).collect());
    let en: std::collections::HashSet<u64> = six.keys().copied().collect();
    let any = |p: &[u8], n: usize, l: usize| match l {
        3 | 4 => e2.as_ref().map_or(true, |e| subs_ok(p, n, e)),
        2 => subs_ok(p, n, &en),
        _ => true
    };
    let subs = subsets(n, 6);
    let quick = Quick::new(&mons, &cls);
    let sub5 = subsets(n, 5);
    let kn = |r: &[u8]| { let c = canon6(r); six.get(&c).map(|z| (c, z.clone())) };
    let r = par(pats.into_iter().collect(), nt, |p| -> (String, usize) {
        let mut how = "6 points";
        let sets = match geom(n, p, &subs, &kn) {
            Geom::Sets(v) => v,
            _ => {
                // algebra on 7, 8 or 9 points with at most 9 lengths, fewest lengths first
                how = "algebra";
                let max: usize = std::env::var("TRIES").map_or(25, |x| x.parse().unwrap());
                let mut found = None;
                let mut why = "no start";
                let mut tries;
                if quick.none(n, p, &sub5, &look) { return ("no such set (rank)".into(), 0); }
                let hash = |s: &Vec<usize>| s.iter().fold(7u64, |a, x| (a ^ *x as u64).wrapping_mul(0x9E3779B97F4A7C15).rotate_left(23));
                // the whole pattern first; if that fails, some of its 7, 8 or 9 points
                if n <= 9 {
                    match algebra_sets(&mons, n, p, &cls, &look) {
                        Ok(z) => found = Some(z.into_iter().map(|x| (p.clone(), x)).collect()),
                        Err(w) => why = w
                    }
                }
                if found.is_none() {
                    'm: for kk in [8, 9] {
                        for m in 7..=n.min(9) {
                            let mut l: Vec<Vec<usize>> = subsets(n, m).into_iter().filter(|s| {
                                let k = *normal(p, s).iter().max().unwrap() as usize + 1;
                                if kk == 8 { k <= 8 } else { k == 9 }
                            }).collect();
                            l.sort_by_key(|s| hash(s));
                            let mut seen = std::collections::HashSet::new();
                            tries = 0;
                            for s in l {
                                let q = normal(p, &s);
                                if !seen.insert(canon(&q, m)) { continue; }
                                tries += 1;
                                if tries > max { break; }
                                match algebra_sets(&mons, m, &q, &cls, &look) {
                                    Err(w) => why = w,
                                    Ok(z) => {
                                        let v: Option<Vec<_>> = z.iter().map(|x| complete(n, p, &s, x)).collect();
                                        if let Some(v) = v {
                                            found = Some(v.into_iter().flatten().collect::<Vec<_>>());
                                            break 'm;
                                        }
                                        why = "not completed";
                                    }
                                }
                            }
                        }
                    }
                }
                match found { Some(v) => v, None => return (format!("open: {why}"), 0) }
            }
        };
        let l = sets.len();
        if l == 0 { return (format!("no such set ({how})"), 0); }
        let mut why = String::new();
        let mut fuel = 5000;
        for (q, y) in &sets {
            let k = y.len();
            if (0..k).any(|i| (0..i).any(|j| y[i].hits(y[j]))) {
                return ("open: lengths not separated".into(), l);
            }
            // TOP: the corona was made with the largest length of the first set (not only of one of its subsets)
            let top = if std::env::var("TOP").is_ok() {
                (0..k).max_by(|i, j| y[*i].a.partial_cmp(&y[*j].a).unwrap())
            } else { None };
            if !chain_top(n, q, y, &ph, &any, top, &mut fuel, &mut why) {
                return (format!("OPEN set, {why}"), l);
            }
        }
        (format!("sets, not in a chain ({how})"), l)
    });
    let mut left = std::fs::File::create(format!("{}.open", a[0])).unwrap();
    let mut st: BTreeMap<String, (usize, usize)> = BTreeMap::new();
    for (p, (s, z)) in &r {
        let e = st.entry(s.clone()).or_default();
        e.0 += 1;
        e.1 += z;
        if s.to_lowercase().starts_with("open") {
            writeln!(left, "{}", p.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(" ")).unwrap();
        }
    }
    for (k, v) in st { println!("{:6} patterns, {:4} enclosures  {k}", v.0, v.1); }
    println!("{:.0?}", t0.elapsed());
}
