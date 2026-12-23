// n18_proof: no POINTS points of the plane, no three collinear, determine at most DISTANCES distances.
// The proof is in N18_GENERAL_1082.md; this program does its finite part.
//
// usage: n18_proof POINTS DISTANCES CASE...     (18 8 a b11 b12 b13 b14   or   16 7 a b11 b12)
//        n18_proof control                      known sets must not be excluded
//   a     no set of 7 points with at most 6 distances lies in a set of POINTS points
//   bN    neither do N points in convex position with "opposite" vertices at the largest distance and at most
//         DISTANCES distances (N = 13, 14) or DISTANCES distances of the whole set but 7 of their own (N = 11, 12)
//   --threads T (default 11)   --write PREFIX, --read PREFIX   save or reuse the lists of patterns
//
// Rigour.  Ranks modulo a prime are used only as lower bounds for ranks over Q.  All other algebra is checked over Z in
// 128-bit arithmetic with overflow checks.  Zeros and extensions use interval arithmetic with outward rounding.  Whatever
// is not decided is kept and refined, so a case that ends with "ALL DECIDED" is proved.
mod algebra;
mod extend;
mod interval;
mod patterns;
mod subdivide;
mod zeros;
use algebra::*;
use patterns::*;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::Instant;

type Boxes = Vec<Vec<interval::I>>;

struct Ctx {
    mons: Vec<Mon>,
    tb: HashMap<usize, Set>,
    cls: Vec<Class>,
    look: Look,
    dmax: usize,
    target: usize,
    nt: usize,
    t0: Instant
}

enum Out { Gone(&'static str), Done(usize), Open(&'static str, Boxes) }

// one labelled pattern: no such set, or no extension to target points, or undecided
fn settle(c: &Ctx, n: usize, p: &[u8]) -> Out {
    let (k, g) = gather(&c.mons, n, p, &c.cls, &c.look);
    let m = &c.mons[k];
    match refute(m, n, p, &g) {
        Verdict::Rank => return Out::Gone("rank"),
        Verdict::Cert => return Out::Gone("certificate"),
        Verdict::Keep => {}
    }
    let g = match saturate_fast(m, g, &forms(m, n, p), 4) {
        Err(_) => return Out::Open("not lifted", vec![]),
        Ok(None) => return Out::Gone("saturation"),
        Ok(Some(g)) => g
    };
    let h = hilbert(m, &g, 5);
    if h[5] != h[4] { return Out::Open("flexible", vec![]); }
    let Some(z) = zeros::points(m, &g, n, p).or_else(|| subdivide::subdivide(m, &g, n, p, 1e-6, 300_000)) else {
        return Out::Open("zeros not separated", vec![])
    };
    let mut large = false;
    for b in &z {
        for i in 0..k {
            for j in 0..i { if b[i].hits(b[j]) { return Out::Open("lengths not separated", vec![]); } }
        }
        match extend::grow(n, p, b, c.dmax, c.target) {
            None => return Out::Open("not placed", vec![]),
            Some(r) => large |= r
        }
    }
    if large { Out::Open("extension not excluded", z) } else { Out::Done(z.len()) }
}

fn run(c: &Ctx, n: usize, v: Vec<(usize, Vec<u8>)>) -> Vec<(usize, Vec<u8>, Boxes)> {
    let total = v.len();
    let r = par(v, c.nt, |p| settle(c, n, &p.1));
    let mut st: BTreeMap<String, usize> = BTreeMap::new();
    let (mut sets, mut open) = (0, vec![]);
    for ((i, p), o) in r {
        let k = *p.iter().max().unwrap() + 1;
        *st.entry(match o {
            Out::Gone(s) => format!("no such set ({s})"),
            Out::Done(b) => { sets += b; "finitely many sets, not extendable".into() }
            Out::Open(s, z) => { open.push((i, p, z)); format!("open: {k} distances, {s}") }
        }).or_insert(0) += 1;
    }
    println!("{n} points: {total} patterns, {:.0?}", c.t0.elapsed());
    for (k, v) in &st { println!("   {v:8} {k}"); }
    println!("   {sets} sets enclosed, none in a set of {} points", c.target);
    open
}

// Case a.  seeds: patterns on n0 points, one of which every counterexample in this case contains.
fn case_a(c: &Ctx, n0: usize, seeds: Vec<Vec<u8>>) -> bool {
    assert!(seeds.iter().all(|p| *p == normal(p, &(0..n0).collect::<Vec<_>>())));
    let open = run(c, n0, seeds.into_iter().map(|p| (0, p)).collect());
    if open.is_empty() { println!("ALL DECIDED"); return true; }
    // one more point, seed by seed; with a finite seed only labels that fit its coordinates
    let all = AtomicUsize::new(0);
    let nx = par((0..open.len()).collect(), c.nt, |&i: &usize| {
        let (_, p, z) = &open[i];
        let mut v = add_point(n0, p, &c.tb, c.dmax as u8);
        all.fetch_add(v.len(), Ordering::Relaxed);
        if !z.is_empty() { v.retain(|q| z.iter().any(|b| extend::fits(n0, q, b))); }
        v
    });
    println!("{} ways to add a point, {} compatible with the coordinates of the seed",
            all.load(Ordering::Relaxed), nx.iter().map(|x| x.1.len()).sum::<usize>());
    let mut cur = run(c, n0 + 1, nx.into_iter().flat_map(|(i, v)| v.into_iter().map(move |p| (i, p))).collect());
    // every point of a counterexample outside the seed has one of the labels that are still open for that seed
    let u: Vec<Vec<Vec<u8>>> = (0..open.len()).map(|i| cur.iter().filter(|x| x.0 == i).map(|x| x.1[ne(n0)..].to_vec()).collect()).collect();
    let mut n = n0 + 1;
    let mut pairs: HashSet<(usize, Vec<u8>)> = HashSet::new();
    while !cur.is_empty() && n < n0 + 7 {
        let nx = par(cur, c.nt, |(i, p, z)| {
            let kt = *open[*i].1.iter().max().unwrap() + 1;
            let mut v = add_known(n0, kt, n, p, &u[*i], &c.tb, c.dmax as u8);
            v.retain(|q| (z.is_empty() || z.iter().any(|b| extend::fits(n, q, b))) &&
                    (n == n0 + 1 || (n0..n).all(|a| {
                let mut s: Vec<usize> = (0..n0).collect();
                s.push(a);
                s.push(n);
                pairs.contains(&(*i, normal(q, &s)))
            })));
            v
        });
        // the order of the added points does not matter
        let mut set = BTreeSet::new();
        for ((i, _, _), v) in nx {
            for q in v {
                let mut b: Option<Vec<u8>> = None;
                permute(&mut (n0..=n).collect(), 0, &mut |o| {
                    let mut s: Vec<usize> = (0..n0).collect();
                    s.extend(o);
                    let w = normal(&q, &s);
                    if b.as_ref().map_or(true, |x| w < *x) { b = Some(w); }
                });
                set.insert((i, b.unwrap()));
            }
        }
        n += 1;
        cur = run(c, n, set.into_iter().collect());
        if n == n0 + 2 {
            for (i, p, _) in &cur {
                for s in [[n0, n0 + 1], [n0 + 1, n0]] {
                    let mut q: Vec<usize> = (0..n0).collect();
                    q.extend(s);
                    pairs.insert((*i, normal(p, &q)));
                }
            }
        }
    }
    println!("{}", if cur.is_empty() { "ALL DECIDED" } else { "OPEN" });
    cur.is_empty()
}

fn permute(v: &mut Vec<usize>, i: usize, f: &mut impl FnMut(&Vec<usize>)) {
    if i == v.len() { f(v); return; }
    for j in i..v.len() {
        v.swap(i, j);
        permute(v, i + 1, f);
        v.swap(i, j);
    }
}

// patterns with n points and at most 6 distances that are not refuted
fn level(c: &Ctx, n: usize, below: Vec<u64>) -> Vec<u64> {
    let cand = extend(n, below, &c.tb, 6, c.nt);
    let total = cand.len();
    let r = par(cand, c.nt, |&x| {
        let p = decode(x, n);
        let (k, g) = gather(&c.mons, n, &p, &c.cls, &c.look);
        refute(&c.mons[k], n, &p, &g)
    });
    let (mut a, mut b, mut kept) = (0, 0, vec![]);
    for (x, v) in r { match v { Verdict::Rank => a += 1, Verdict::Cert => b += 1, _ => kept.push(x) } }
    println!("{n} points, at most 6 distances: {total} candidates, {a} refuted by rank, {b} by certificate, {} patterns kept, {:.0?}",
            kept.len(), c.t0.elapsed());
    kept
}

// Case b.  v0..v(nn-1) in convex order with v(i) v(i+half) of the largest length for all i, half = nn / 2 rounded down, and at
// most s distances.  The largest length has rank s, the next one s - 1, and so on.  With g = the cyclic distance of i and j,
// the rank of |vi vj| is s for g = half, and it increases strictly when vj moves to the next vertex away from vi (for even nn
// only up to g = half - 1).  So g <= rank <= g + ex, ex = s - half for odd nn and s - half + 1 for even nn.
// The ranks r[ei(i, j)] of the first n vertices are given; all choices for the next one:
fn next_vertex(nn: usize, s: u8, n: usize, r: &[u8]) -> Vec<Vec<u8>> {
    let gap = |i: usize, j: usize| { let d = i.abs_diff(j); d.min(nn - d) as u8 };
    let half = (nn / 2) as u8;
    let ex = s - half + (nn % 2 == 0) as u8;
    let mut cur = vec![{
        let mut q = r.to_vec();
        q.resize(ne(n + 1), 0);
        q
    }];
    for t in 0..n {
        let g = gap(t, n);
        let mut nx = vec![];
        for q in cur {
            for x in if g == half { s..=s } else { g..=g + ex }
            {
                let mut q = q.clone();
                q[ei(t, n)] = x;
                nx.push(q);
            }
        }
        // compare with the neighbours already present
        nx.retain(|q| {
            let lt = |a: usize, b: usize, c: usize| {
                let (g, h) = (gap(a, b), gap(a, c));
                let (x, y) = (q[ei(a, b)], q[ei(a, c)]);
                g == h || (nn % 2 == 0 && g.max(h) == half) || (g < h) == (x < y) && x != y
            };
            (t == 0 || lt(n, t - 1, t)) && (n + 1 < nn || t == 0 || lt(t, 0, n)) &&
                    (t == n - 1 || lt(t, n - 1, n))
        });
        cur = nx;
    }
    cur
}

fn case_b(c: &Ctx, nn: usize, s: u8) -> bool {
    println!("{nn} points in convex position, opposite vertices at the largest distance, at most {s} distances");
    assert!(s as usize <= c.dmax && c.target > c.dmax);
    let mut cur: Vec<Vec<u8>> = vec![vec![]];
    for n in 1..7 { cur = cur.iter().flat_map(|r| next_vertex(nn, s, n, r)).collect(); }
    let mut n = 7;
    loop {
        // sets of 7 points with at most 6 distances belong to case a; patterns with a subset excluded by the tables are dropped
        let total = cur.len();
        let pats: Vec<Option<Vec<u8>>> = par(cur.clone(), c.nt, |r| {
            let p = normal(r, &(0..n).collect::<Vec<_>>());
            (4..=7).all(|z| subsets(n, z).iter().all(|q| {
                let (cc, col) = relabel(&p, q);
                col.len() > 6 || (z < 7 && c.tb[&z].contains(&cc))
            })).then_some(p)
        }).into_iter().map(|x| x.1).collect();
        println!("{total} rank tables for {n} consecutive vertices");
        let mut uniq: BTreeMap<Vec<u8>, usize> = BTreeMap::new();
        let mut same: Vec<Vec<usize>> = vec![];
        for (i, p) in pats.into_iter().enumerate() {
            if let Some(p) = p {
                let z = *uniq.entry(p).or_insert_with(|| { same.push(vec![]); same.len() - 1 });
                same[z].push(i);
            }
        }
        let open: Vec<usize> = run(c, n, uniq.into_iter().map(|(p, i)| (i, p)).collect()).into_iter().flat_map(|x|
                same[x.0].clone()).collect();
        if open.is_empty() { println!("ALL DECIDED"); return true; }
        if n == nn { println!("OPEN"); return false; }
        cur = open.iter().flat_map(|i| next_vertex(nn, s, n, &cur[*i])).collect();
        n += 1;
    }
}

// Known sets with at most 8 distances: no 7-point subset with at most 6 distances may be refuted or reported as not extendable
// to the size of the set.  Every set is given by orbits (m, radius, turn) of a rotation about the origin.
fn control(c: &mut Ctx) -> bool {
    let phi = (1.0 + 5f64.sqrt()) / 2.0;
    let sets: Vec<(&str, Vec<(usize, f64, f64)>)> = vec![("17-gon", vec![(17, 1.0, 0.0)]),
            ("16-gon", vec![(16, 1.0, 0.0)]), ("15-gon and centre", vec![(15, 1.0, 0.0), (1, 0.0, 0.0)]),
            ("15-gon", vec![(15, 1.0, 0.0)]), ("14-gon", vec![(14, 1.0, 0.0)]), ("13-gon and centre", vec![(13,
            1.0, 0.0), (1, 0.0, 0.0)]), ("12-gon", vec![(12, 1.0, 0.0)]), ("two pentagons", vec![(5, 1.0, 0.0),
            (5, phi, 0.5)]), ("two pentagons, centre", vec![(5, 1.0, 0.0), (5, phi, 0.5), (1, 0.0, 0.0)]),
            ("two squares", vec![(4, 1.0, 0.0), (4, (2.0 + 3f64.sqrt()).sqrt(), 0.5)]),
            ("two triangles", vec![(3, 1.0, 0.0), (3, phi, 0.5), (1, 0.0, 0.0)]), ("two hexagons", vec![(6, 1.0,
            0.0), (6, 3f64.sqrt(), 0.5)])];
    let mut ok = true;
    for (name, o) in sets {
        let p: Vec<(f64, f64)> = o.iter().flat_map(|&(m, r, t)| (0..m).map(move |i| {
            let a = (i as f64 + t) * std::f64::consts::TAU / m as f64;
            (r * a.cos(), r * a.sin())
        })).collect();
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
        let flat = (0..n).any(|k| (0..k).any(|j| (0..j).any(|i| ((p[j].0 - p[i].0) * (p[k].1 - p[i].1) -
                (p[k].0 - p[i].0) * (p[j].1 - p[i].1)).abs() < 1e-9)));
        if flat || l.len() > 8 {
            println!("   {name}: {n} points, {} distances, three collinear: {flat}; not used", l.len());
            continue;
        }
        let s: BTreeSet<Vec<u8>> = subsets(n, 7).iter().map(|q| normal(&e, q)).filter(|p| *p.iter().max().unwrap()
                < 6).collect();
        let missing = s.iter().filter(|p| !c.tb[&7].contains(&code(p.iter().copied()))).count();
        c.target = n;
        c.dmax = 8;
        let r = par(s.iter().cloned().collect(), c.nt, |p| match settle(c, 7, p) {
            Out::Open(..) => 0,
            Out::Done(_) => 1,
            Out::Gone(_) => 2
        });
        let count = |v: i32| r.iter().filter(|x| x.1 == v).count();
        println!("   {name}: {n} points, {} distances, {} labelled 7-point subsets: {} missing in the table, {} refuted, {} not extendable to {n}",
                l.len(), s.len(), missing, count(2), count(1));
        ok &= missing + count(1) + count(2) == 0;
    }
    println!("{}", if ok { "CONTROL PASSED" } else { "CONTROL FAILED" });
    ok
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let text = |s: &str| a.iter().position(|x| x == s).map(|i| a[i + 1].clone());
    let nt = text("--threads").map_or(11, |x| x.parse().unwrap());
    let t0 = Instant::now();
    let mons: Vec<Mon> = (0..=8).map(|k| Mon::new(k.max(1), 5)).collect();
    let (tb, cls, look) = level5(&mons, 6, nt);
    let mut c = Ctx { mons, tb, cls, look, dmax: 8, target: 18, nt, t0 };
    let l5: Vec<u64> = c.cls.iter().map(|x| x.code).collect();
    let read = |n: usize| -> Option<Vec<u64>> {
        let f = format!("{}{n}.txt", text("--read")?);
        println!("{n}-point patterns read from {f}");
        Some(std::fs::read_to_string(f).unwrap().lines().map(|x| x.parse().unwrap()).collect())
    };
    let l6 = read(6).unwrap_or_else(|| level(&c, 6, l5.clone()));
    c.tb.insert(6, all_codes(&l6, 6));
    let l7 = read(7).unwrap_or_else(|| level(&c, 7, l6.clone()));
    c.tb.insert(7, all_codes(&l7, 7));
    if let Some(f) = text("--write") {
        for (n, l) in [(5, &l5), (6, &l6), (7, &l7)] {
            std::fs::write(format!("{f}{n}.txt"), l.iter().map(|x| format!("{x}\n")).collect::<String>()).unwrap();
        }
    }
    if a.first().map_or(false, |x| x == "control") {
        let ok = control(&mut c);
        std::process::exit(if ok { 0 } else { 1 });
    }
    let num = |i: usize| -> usize {
        a.get(i).and_then(|x| x.parse().ok()).expect("usage: n18_proof POINTS DISTANCES CASE...")
    };
    c.target = num(0);
    c.dmax = num(1);
    let mut ok = true;
    for case in a[2..].iter().take_while(|x| !x.starts_with("--")) {
        c.t0 = Instant::now();
        println!("\n== {} points, {} distances: case {case}", c.target, c.dmax);
        ok &= match case.as_str() {
            "a" => case_a(&c, 7, l7.iter().map(|x| decode(*x, 7)).collect()),
            "b11" => case_b(&c, 11, 7),
            "b12" => case_b(&c, 12, 7),
            "b13" => case_b(&c, 13, 8),
            "b14" => case_b(&c, 14, 8),
            _ => panic!("unknown case {case}")
        };
    }
    std::process::exit(if ok { 0 } else { 1 });
}
