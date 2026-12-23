// Six points that are still possible in P3 (9 points, 8 lengths): all ways to add the three other points that pass the incidence
// rules and the table of 6-point patterns; then algebra.     join E6 THREADS STEP [list | DENSITY per mille, for estimates only]
use chain2::{algebra::*, extend, interval::I, patterns::*, proj::*, settle::*, tab::*};
use std::collections::{BTreeSet, HashMap, HashSet};
use std::io::Write;
use std::time::Instant;

// memory of the table look-ups of one thread; seeds with more labels than LARGE are shared by all threads
const CAP: usize = 4_000_000;

thread_local! {
    static MEM: std::cell::RefCell<HashMap<u64,
    bool,
    std::hash::BuildHasherDefault<H>>> = Default::default();
} thread_local! { static ROWS: std::cell::RefCell<Mem> = Default::default(); }

// f(0), ..., f(n - 1) with an empty memory; one thread: without starting it
fn each<R: Send>(n: usize, nt: usize, f: impl Fn(usize) -> R + Sync) -> Vec<R> {
    if nt > 1 { return par((0..n).collect(), nt, |x: &usize| f(*x)).into_iter().map(|x| x.1).collect(); }
    MEM.with(|m| *m.borrow_mut() = Default::default());
    (0..n).map(f).collect()
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let nt: usize = a[1].parse().unwrap();
    let step: usize = a[2].parse().unwrap();
    let list = a.get(3).map_or(false, |x| x == "list");
    let dens: Option<u64> = if list { None } else { a.get(3).map(|x| x.parse().unwrap()) };
    let t0 = Instant::now();
    let dm = chain_sets()[0].0 as u8;
    assert!(chain_sets()[0].1 == 9 && dm <= 8);
    let mons: Vec<Mon> = (0..=8).map(|k| Mon::new(k.max(1), 5)).collect();
    let (tb, cls, look) = level5(&mons, CM as u8, nt);
    let (mut e3, mut e2, mut seeds) = (HashSet::new(), HashSet::new(), vec![]);
    for l in std::fs::read_to_string(&a[0]).unwrap().lines() {
        let mut w = l.trim_end().split(' ');
        let code: u64 = w.next().unwrap().parse().unwrap();
        let t = w.next().unwrap();
        e2.insert(code);
        if t == "P2" { continue; }
        e3.insert(code);
        let f: Vec<f64> = w.map(|x| f64::from_bits(u64::from_str_radix(x, 16).unwrap())).collect();
        let p = decode(code, 6);
        let k = *p.iter().max().unwrap() as usize + 1;
        let z: Boxes = f.chunks(2 * k).map(|b| b.chunks(2).map(|u| I { a: u[0], b: u[1] }).collect()).collect();
        seeds.push((p, z));
    }
    // Every P3 is found from the first of its 6-subsets with at most 7 lengths in this order, so the later ones are enough for the
    // table.  Patterns with few forced subsets have many extensions: they come last, where the table is smallest.
    let kills = |p: &[u8]| -> usize {
        (0..6).map(|d| {
            let mut a = 0u32;
            let mut b = 0u32;
            for j in 1..6 {
                for i in 0..j {
                    let x = 1u32 << p[ei(i, j)];
                    a |= x;
                    if i != d && j != d { b |= x; }
                }
            }
            (a & !b).count_ones() as usize
        }).sum()
    };
    let many = |p: &[u8]| *p.iter().max().unwrap() + 1 >= dm;
    seeds.sort_by_key(|s: &(Vec<u8>, Boxes)| (many(&s.0), usize::MAX - kills(&s.0), code(s.0.iter().copied())));
    let order: HashMap<u64, usize> = seeds.iter().enumerate().map(|(i, s)| (code(s.0.iter().copied()), i)).collect();
    let total = seeds.len();
    let seeds: Vec<_> = seeds.into_iter().enumerate().filter(|s| !many(&s.1.0)).step_by(step).collect();
    let check = std::env::var("CHECK").is_ok();  // compare every answer of `proj` with `Quick::none`
    let large_from: usize = std::env::var("LARGE").map_or(2000, |x| x.parse().unwrap());
    println!("{} seeds, tables {} {}{}", seeds.len(), e3.len(), e2.len(), if dens.is_some() {
        "  ESTIMATE ONLY: random table"
    } else { "" });
    let c = Ctx { mons, tb, cls, look, e3, e2, nt, t0, ph: chain_sets().to_vec() };
    // the codes of all numberings of the table, with the place of the pattern in the order
    let mut full: HashMap<u64, u32, std::hash::BuildHasherDefault<H>> = HashMap::default();
    for (c, v) in par(order.iter().map(|x| (*x.0, *x.1)).collect(), nt, |x| {
        let p = decode(x.0, 6);
        let mut v: Vec<u64> = perms6().iter().map(|q| perm_code(&p, q)).collect();
        v.sort();
        v.dedup();
        v
    }) { for x in v { full.insert(x, c.1 as u32); } }
    println!("{} numbered patterns {:.0?}", full.len(), t0.elapsed());
    let inn = |r: &[u8], from: usize| full.get(&code(r.iter().copied())).map_or(false, |o| *o as usize >= from)
            || dens.map_or(false, |d| (canon6(r).wrapping_mul(0x9E3779B97F4A7C15) >> 20) % 1000000 < d * 1000 *
            (total - from) as u64 / total as u64);
    let quick = Quick::new(&c.mons, &c.cls);
    let sub5 = subsets(9, 5);
    let sub57 = subsets(7, 5);
    let sub58 = subsets(8, 5);
    let sub4 = subsets(6, 4);
    let sub3 = subsets(6, 3);
    let log = std::sync::Mutex::new(std::fs::File::create("found9.txt").unwrap());
    use std::sync::atomic::*;
    let tm: Vec<AtomicU64> = (0..6).map(|_| AtomicU64::new(0)).collect();
    let add = |i: usize, t: Instant| { tm[i].fetch_add(t.elapsed().as_nanos() as u64, Ordering::Relaxed); };
    let prepare = |i: usize| {
        let (from, (p, z)) = &seeds[i];
        let from = *from;
        let t00 = Instant::now();
        let k = *p.iter().max().unwrap() + 1;
        let mut v = add_point_t(6, p, &c.tb, &|r: &[u8]| inn(r, from), dm);
        let all = v.len();
        if !z.is_empty() { v.retain(|q| z.iter().any(|b| extend::fits(6, q, b))); }
        // one more point: the quick rank test on 7 points
        add(4, t00);
        let pj = Proj::new(&quick, &c.look, p, dm as usize);
        ROWS.with(|m| {
            let mut m = m.borrow_mut();
            *m = Default::default();
            v.retain(|q| {
                let kk = *q.iter().max().unwrap() as usize + 1;
                let r = pj.none(kk, q[15..].try_into().unwrap(), &mut m);
                if check { assert_eq!(r, quick.none(7, q, &sub57, &c.look)); }
                !r
            });
        });
        // new lengths of the second point may be numbered differently: at most one new length for k = 7
        let w: Vec<[u8; 6]> = v.iter().map(|q| q[15..].try_into().unwrap()).collect();
        let mut lab: Vec<[u8; 6]> = w.clone();  // all renumberings of new lengths within k..8
        if k + 1 < dm {
            let mut s: BTreeSet<[u8; 6]> = BTreeSet::new();
            for x in &w {
                let nn = x.iter().filter(|c| **c >= k).collect::<BTreeSet<_>>().len();
                for q in perms((dm - k) as usize) {
                    let mut y = *x;
                    for t in &mut y { if *t >= k { *t = k + q[(*t - k) as usize] as u8; } }
                    s.insert(y);
                }
                let _ = nn;
            }
            lab = s.into_iter().collect();
        }
        add(0, t00);
        (w, lab, all)
    };
    // the other two points; nti threads share the work of this seed
    let finish = |i: usize, w: Vec<[u8; 6]>, lab: Vec<[u8; 6]>, all: usize, nti: usize| {
        let (from, (p, z)) = &seeds[i];
        let from = *from;
        let t00 = Instant::now();
        let k = *p.iter().max().unwrap() + 1;
        let t1 = Instant::now();
        let ms: Vec<u32> = sub4.iter().map(|s| {
            let mut m = 0;
            for j in 1..4 { for i in 0..j { m |= 1u32 << p[ei(s[i], s[j])]; } }
            m
        }).collect();
        let info = |v: &[u8; 6]| -> Vec<(u32, u32)> {
            sub4.iter().map(|s| s.iter().fold((0, 0), |a, t| (a.0 | 1 << v[*t], a.1 << 3 | v[*t] as u32))).collect()
        };
        let (iw, il): (Vec<_>, Vec<_>) = (w.iter().map(info).collect(), lab.iter().map(info).collect());
        // nodes: label vectors (for k < 7 all numberings of the new lengths); edges: compatible pairs with the length between them
        let nl = lab.len();
        let _ = &iw;
        let first: Vec<bool> = lab.iter().map(|x| w.contains(x)).collect();
        // points of the seed at each label: from the seed point a, from a new point; seed points equidistant from a and the new point
        let mut bm = [[0u8; 8]; 6];
        for j in 1..6 {
            for i in 0..j {
                let c = p[ei(i, j)] as usize;
                bm[i][c] |= 1 << j;
                bm[j][c] |= 1 << i;
            }
        }
        let nm: Vec<[u8; 8]> = lab.iter().map(|v| {
            let mut m = [0u8; 8];
            for t in 0..6 { m[v[t] as usize] |= 1 << t; }
            m
        }).collect();
        let iso: Vec<u8> = lab.iter().map(|v| {
            let mut m = 0;
            for a in 0..6 {
                if (0..6).filter(|z| *z != a && p[ei(a, *z)] == v[*z]).count() >= 2 { m |= 1 << a; }
            }
            m
        }).collect();
        // pairs of seed points: those equidistant from a new point, those with a seed point equidistant from both
        let same: Vec<u32> = lab.iter().map(|v| {
            let mut m = 0;
            for j in 1..6 { for i in 0..j { if v[i] == v[j] { m |= 1 << ei(i, j); } } }
            m
        }).collect();
        let mut one = 0u32;
        for j in 1..6 {
            for i in 0..j {
                if (0..6).any(|z| z != i && z != j && p[ei(z, i)] == p[ei(z, j)]) { one |= 1 << ei(i, j); }
            }
        }
        let adj: Vec<Vec<(u32, u8)>> = each(nl, nti, |x: usize| MEM.with(|mem| {
            let mut mem = mem.borrow_mut();
            if mem.len() > CAP { mem.clear(); }
            let mut ad = vec![];
            for y in x..nl {
                let (v1, v2) = (&lab[x], &lab[y]);
                if same[x] & same[y] & one != 0 { continue; }
                // q1, q2: at most two points equidistant, at most two with the same pair of labels
                let mut eq = 0;
                let mut bad = false;
                for t in 0..6 {
                    if v1[t] == v2[t] { eq += 1; }
                    if (0..t).filter(|s| v1[*s] == v1[t] && v2[*s] == v2[t]).count() > 1 { bad = true; }
                }
                if bad || eq > 2 { continue; }
                if eq == 2 {
                    let mut u = 63u8;
                    for t in 0..6 { if v1[t] == v2[t] { u &= bm[t][v1[t] as usize]; } }
                    if u != 0 { continue; }
                }
                'e: for e in 0..dm {
                    // the same rules for a seed point a and one of the new points, seen with the other one (all are part of `rules`)
                    let (m1, m2) = (nm[x][e as usize], nm[y][e as usize]);
                    if m1 & iso[y] != 0 || m2 & iso[x] != 0 { continue; }
                    if (0..6).any(|a| (bm[a][v2[a] as usize] & m1).count_ones() > 1 ||
                            (bm[a][v1[a] as usize] & m2).count_ones() > 1) { continue; }
                    let mut need = [0u8; 15];
                    let mut nn = 0;
                    for t in 0..15 {
                        if (ms[t] | il[x][t].0 | il[y][t].0 | 1 << e).count_ones() as usize <= CM {
                            need[nn] = t as u8;
                            nn += 1;
                        }
                    }
                    for &t in &need[..nn] {
                        let key = (t as u64) << 27 | (il[x][t as usize].1 << 15 | il[y][t as usize].1 << 3 | e
                                as u32) as u64;
                        if !*mem.entry(key).or_insert_with(|| {
                            let s = &sub4[t as usize];
                            let mut r = [0u8; 15];
                            for j in 1..4 { for i in 0..j { r[ei(i, j)] = p[ei(s[i], s[j])]; } }
                            for i in 0..4 { r[ei(i, 4)] = v1[s[i]]; r[ei(i, 5)] = v2[s[i]]; }
                            r[ei(4, 5)] = e;
                            inn(&r, from)
                        }) { continue 'e; }
                    }
                    let mut q = p.clone();
                    q.extend(v1);
                    q.extend(v2);
                    q.push(e);
                    if rules(&q, 8) { ad.push((y as u32, e)); }
                }
            }
            ad
        }));
        let pairs: usize = adj.iter().map(|a| a.len()).sum();
        add(1, t1);
        let t2 = Instant::now();
        // three more points
        let ms3: Vec<u32> = sub3.iter().map(|s| 1u32 << p[ei(s[0], s[1])] | 1 << p[ei(s[0], s[2])] | 1 << p[ei(s[1],
                s[2])]).collect();
        let i3: Vec<Vec<(u32, u64)>> = lab.iter().map(|v| sub3.iter().map(|s| s.iter().fold((0, 0), |a, t|
                (a.0 | 1 << v[*t], a.1 << 3 | v[*t] as u64))).collect()).collect();
        // neighbours as bits, for the points that two of the points have in common
        let nw = nl.div_ceil(64);
        let bits: Vec<Vec<u64>> = adj.iter().map(|a| {
            if a.is_empty() { return vec![]; }
            let mut b = vec![0u64; nw];
            for (z, _) in a { b[*z as usize / 64] |= 1 << (z % 64); }
            b
        }).collect();
        // two more points: the test on 8 points, made when the pair is first needed (0 not made, 1 possible, 2 no such set)
        let st: Vec<Vec<AtomicU8>> = adj.iter().map(|a| a.iter().map(|_| AtomicU8::new(0)).collect()).collect();
        let get = |x: usize, i: usize| st[x][i].load(Ordering::Relaxed);
        let pj = Proj::new(&quick, &c.look, p, dm as usize);
        let ones: Vec<Vec<std::sync::OnceLock<_>>> = (0..nl).map(|_| (0..=dm).map(|_| std::sync::OnceLock::new()).collect()).collect();
        ROWS.with(|m| *m.borrow_mut() = Default::default());
        let two = |x: usize, i: usize| -> bool {
            if get(x, i) == 0 {
                let (y, e) = adj[x][i];
                let mut q = p.clone();
                q.extend(&lab[x]);
                q.extend(&lab[y as usize]);
                q.push(e);
                let t = Instant::now();
                let r = ROWS.with(|m| pj.none2(&lab[x], &lab[y as usize], e, &ones[x], &ones[y as usize], &mut m.borrow_mut()));
                add(3, t);
                if check { assert_eq!(r, quick.none(8, &q, &sub58, &c.look)); }
                tm[5].fetch_add(1, Ordering::Relaxed);
                st[x][i].store(if r { 2 } else { 1 }, Ordering::Relaxed);
            }
            get(x, i) == 1
        };
        let trip = each(nl, nti, |x: usize| MEM.with(|mem| {
            let mut mem = mem.borrow_mut();
            if mem.len() > CAP { mem.clear(); }
            let (mut out, mut gen) = (vec![], 0usize);
            let ax = &adj[x];
            for (iy, &(y, e)) in ax.iter().enumerate() {
                let y = y as usize;
                if adj[y].is_empty() { continue; }
                let (bx, by) = (&bits[x], &bits[y]);
                let (mut iz0, mut lo) = (iy, 0);
                'w: for w in y / 64..nw {
                    let mut b = bx[w] & by[w];
                    if w == y / 64 { b &= !0 << (y % 64); }
                    while b != 0 {
                        let z = w * 64 + b.trailing_zeros() as usize;
                        b &= b - 1;
                        if !(first[x] || first[y] || first[z]) { continue; }
                        while (ax[iz0].0 as usize) < z { iz0 += 1; }
                        lo += adj[y][lo..].partition_point(|q| (q.0 as usize) < z);
                        for iz in iz0..ax.len() {
                            let (z1, f) = ax[iz];
                            if z1 as usize != z { break; }
                            if get(x, iy) == 2 { break 'w; }
                            if get(x, iz) == 2 { continue; }
                            'g: for ig in lo..adj[y].len() {
                                let (z2, g) = adj[y][ig];
                                if z2 as usize != z { break; }
                                if get(y, ig) == 2 { continue; }
                                let me = 1u32 << e | 1 << f | 1 << g;
                                for t in 0..20 {
                                    if (ms3[t] | i3[x][t].0 | i3[y][t].0 | i3[z][t].0 | me).count_ones() as
                                            usize <= CM {
                                        let key = (((((t as u64) << 9 | i3[x][t].1) << 9 | i3[y][t].1) << 9 | i3[z][t].1)
                                                << 9) | (e as u64) << 6 | (f as u64) << 3 | g as u64;
                                        if !*mem.entry(key).or_insert_with(|| {
                                            let s = &sub3[t];
                                            let mut r = [0u8; 15];
                                            for j in 1..3 { for i in 0..j { r[ei(i, j)] = p[ei(s[i], s[j])]; } }
                                            for i in 0..3 {
                                                r[ei(i, 3)] = lab[x][s[i]];
                                                r[ei(i, 4)] = lab[y][s[i]];
                                                r[ei(i, 5)] = lab[z][s[i]];
                                            }
                                            r[ei(3, 4)] = e;
                                            r[ei(3, 5)] = f;
                                            r[ei(4, 5)] = g;
                                            inn(&r, from)
                                        }) { continue 'g; }
                                    }
                                }
                                if !two(x, iy) || !two(x, iz) || !two(y, ig) { continue; }
                                let mut q = p.clone();
                                q.extend(&lab[x]);
                                q.extend(&lab[y]);
                                q.push(e);
                                q.extend(&lab[z]);
                                q.push(f);
                                q.push(g);
                                if rules(&q, 9) {
                                    gen += 1;
                                    let r = quick.none(9, &q, &sub5, &c.look);
                                    if !r { out.push(q); }
                                }
                            }
                        }
                    }
                }
            }
            (out, gen)
        }));
        let (mut out, mut gen) = (vec![], 0usize);
        for (o, g) in trip { out.extend(o); gen += g; }
        add(2, t2);
        if t00.elapsed().as_secs() > 60 {
            eprintln!("slow seed {from}: k={k} z={} w={} nl={nl} pairs={pairs} out={} add {:.1?} pair {:.1?} threads {nti} trip {:.1?}",
                    z.len(), w.len(), out.len(), t1 - t00, t2 - t1, t2.elapsed());
        }
        {
            static N: AtomicUsize = AtomicUsize::new(0);
            let z = N.fetch_add(1, Ordering::Relaxed) + 1;
            let mut l = log.lock().unwrap();
            for q in &out {
                writeln!(l, "{from} {}", q.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(" ")).unwrap();
            }
            if z % 500 == 0 {
                println!("   {z} seeds {:.0?}", t0.elapsed());
                std::io::stdout().flush().unwrap();
            }
        }
        (all, w.len(), pairs, out, gen)
    };
    // small seeds in parallel; then the large ones one after the other, all threads on each
    let mut nx = vec![];
    let mut large = vec![];
    for (i, r) in par((0..seeds.len()).collect(), nt, |&i: &usize| {
        let (w, lab, all) = prepare(i);
        if lab.len() <= large_from { Ok(finish(i, w, lab, all, 1)) } else { Err((w, lab, all)) }
    }) { match r { Ok(x) => nx.push((i, x)), Err(x) => large.push((i, x)) } }
    println!("{} large seeds left {:.0?}", large.len(), t0.elapsed());
    std::io::stdout().flush().unwrap();
    for (i, (w, lab, all)) in large { nx.push((i, finish(i, w, lab, all, nt))); }
    let sec = |i: usize| tm[i].load(Ordering::Relaxed) as f64 / 1e9;
    println!("one point {:.0}s, pairs {:.0}s, triples {:.0}s (large seeds: wall time); rank tests with 8 points {:.0}s ({}); one point without the rank test {:.0}s",
            sec(0), sec(1), sec(2), sec(3), tm[5].load(Ordering::Relaxed), sec(4));
    println!("{} ways to add a point, {} allowed; {} pairs, {} patterns with 9 points, {} not excluded at once {:.0?}",
            nx.iter().map(|x| x.1.0).sum::<usize>(), nx.iter().map(|x| x.1.1).sum::<usize>(), nx.iter().map(|x|
            x.1.2).sum::<usize>(), nx.iter().map(|x| x.1.4).sum::<usize>(), nx.iter().map(|x| x.1.3.len()).sum::<usize>(),
            t0.elapsed());
    if dens.is_some() { return; }
    let v: BTreeSet<Vec<u8>> = par(nx.into_iter().flat_map(|x| x.1.3).collect(), nt, |q| canon(q, 9)).into_iter().map(|x|
            x.1).collect();
    println!("{} up to numbering", v.len());
    if list {
        let mut o = std::fs::File::create("list9.txt").unwrap();
        for p in &v {
            writeln!(o, "{}", p.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(" ")).unwrap();
        }
        return;
    }
    let open = run(&c, 9, v);
    let mut o = std::fs::File::create("open9.txt").unwrap();
    for p in open.keys() {
        writeln!(o, "{}", p.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(" ")).unwrap();
    }
    println!("{} {:.0?}", if open.is_empty() { "ALL DECIDED" } else { "OPEN" }, t0.elapsed());
}
