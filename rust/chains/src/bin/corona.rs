// Rank tables of N-coronas with ranks 1..K (N18_GENERAL_1082.md, section 2), written in parallel by a work list of partial tables.
// usage: corona N K MINC THREADS LIMIT_SECONDS   [TABLE]  (MINC: every 6 vertices must show at least MINC ranks; 0 = no test)
use chain2::{patterns::*, tab::canon6};
use std::collections::{HashMap, HashSet};
use std::sync::atomic::*;
use std::sync::Mutex;
use std::time::Instant;

struct S {
    n: usize,
    m: usize,
    kk: i32,
    s: i32,
    ord: Vec<(usize, usize)>,
    minc: usize,
    tab: Option<HashSet<u64>>,
    lim: f64,
    t0: Instant
}

fn gap(n: usize, i: usize, j: usize) -> usize { let d = i.abs_diff(j); d.min(n - d) }
#[derive(Clone)]
struct St { r: Vec<Vec<i32>>, dict: HashMap<[i32; 6], i32>, pos: Vec<[i32; 6]> }

// all checks for the pair number z with value v; None if it fails, else the added dictionary keys
fn put(c: &S, a: usize, d: usize, v: i32, st: &mut St) -> Option<Vec<[i32; 6]>> {
    let n = c.n;
    let g = gap(n, a, d);
    for (x, y) in [(a, d), (d, a)] {
        for y2 in [(y + 1) % n, (y + n - 1) % n] {
            if y2 == x || st.r[x][y2] == 0 { continue; }
            let g2 = gap(n, x, y2);
            if g2 == g || (n % 2 == 0 && g.max(g2) == c.m) { continue; }
            if (g2 < g) != (st.r[x][y2] < v) || st.r[x][y2] == v { return None; }
        }
    }
    st.r[a][d] = v;
    st.r[d][a] = v;
    let mut added: Vec<[i32; 6]> = vec![];
    let mut ok = true;
    'q: for b in a + 1..d {
        for e in b + 1..d {
            let q = [a, b, e, d];
            let r = &st.r;
            let t = [r[a][b], r[b][e], r[e][d], r[d][a], -r[a][e], -r[b][d]];
            let mut vs = vec![];
            for s in 0..4 {
                let f = |i: usize| t[(i + s) % 4];
                let dg = |i: usize| t[4 + (i + s) % 2];
                vs.push([f(0), f(1), f(2), f(3), dg(0), dg(1)]);
                vs.push([f(3), f(2), f(1), f(0), dg(1), dg(0)]);
            }
            for w in &vs {
                for p in &st.pos {
                    let (mut le, mut ge) = (true, true);
                    for i in 0..6 { if w[i] < p[i] { ge = false; } if w[i] > p[i] { le = false; } }
                    if le != ge { ok = false; break 'q; }
                }
            }
            if !st.pos.contains(&vs[0]) { st.pos.push(vs[0]); }
            for i in 0..4 {
                for j in 0..i {
                    let o: Vec<usize> = (0..4).filter(|x| *x != i && *x != j).collect();
                    let (p, s, x, y) = (q[j], q[i], q[o[0]], q[o[1]]);
                    let same = !(j == 0 && i == 2 || j == 1 && i == 3);
                    let (u1, u2, w1, w2) = (r[p][x], r[s][x], r[p][y], r[s][y]);
                    if same && u1 == w1 && u2 == w2 { ok = false; break 'q; }
                    let h = same as i32;
                    let l = r[p][s];
                    let k = [[h, l, u1, u2, w1, w2], [h, l, u2, u1, w2, w1], [h, l, w1, w2, u1, u2],
                            [h, l, w2, w1, u2, u1]].into_iter().min().unwrap();
                    match st.dict.get(&k) {
                        Some(&z) => if z != r[x][y] { ok = false; break 'q; },
                        None => { st.dict.insert(k, r[x][y]); added.push(k); }
                    }
                }
            }
        }
    }
    if let (true, Some(tb), true) = (ok, &c.tab, d - a >= 5) {
        // every 6 vertices with at most 7 ranks must have a pattern of the table
        thread_local!(static MEM: std::cell::RefCell<HashMap<u64, bool>> = Default::default());
        let l = d - a - 1;
        't: for x in 0u32..1 << l {
            if x.count_ones() != 4 { continue; }
            let mut q = vec![a];
            q.extend((0..l).filter(|i| x >> i & 1 == 1).map(|i| a + 1 + i));
            q.push(d);
            let mut p = [0u8; 15];
            let mut seen = 0u32;
            for i in 0..6 {
                for j in 0..i {
                    let v = st.r[q[i]][q[j]] as u8;
                    p[ei(i, j)] = v;
                    seen |= 1 << v;
                }
            }
            if seen.count_ones() > 7 { continue; }
            let k = code(p.iter().copied());
            if !MEM.with(|m| *m.borrow_mut().entry(k).or_insert_with(|| tb.contains(&canon6(&p)))) {
                ok = false;
                break 't;
            }
        }
    }
    if ok && c.minc > 0 && d - a >= 5 {
        let l = d - a - 1;
        'm: for x in 0u32..1 << l {
            if x.count_ones() != 4 { continue; }
            let mut q = vec![a];
            q.extend((0..l).filter(|i| x >> i & 1 == 1).map(|i| a + 1 + i));
            q.push(d);
            let mut seen = 0u32;
            for i in 0..6 { for j in 0..i { seen |= 1 << st.r[q[i]][q[j]]; } }
            if (seen.count_ones() as usize) < c.minc { ok = false; break 'm; }
        }
    }
    if ok { return Some(added); }
    for k in added { st.dict.remove(&k); }
    None
}

fn vals(c: &S, a: usize, d: usize) -> std::ops::RangeInclusive<i32> {
    let g = gap(c.n, a, d);
    if g == c.m { c.kk..=c.kk } else { g as i32..=(g as i32 + c.s).min(c.kk) }
}

fn rec(c: &S, z: usize, stop: usize, st: &mut St, out: &mut Vec<St>, cut: &AtomicBool) {
    if z == stop { out.push(st.clone()); return; }
    if cut.load(Ordering::Relaxed) { return; }
    if c.t0.elapsed().as_secs_f64() > c.lim { cut.store(true, Ordering::Relaxed); return; }
    let (a, d) = c.ord[z];
    for v in vals(c, a, d) {
        let np = st.pos.len();
        if let Some(ks) = put(c, a, d, v, st) {
            rec(c, z + 1, stop, st, out, cut);
            for k in ks { st.dict.remove(&k); }
        }
        st.pos.truncate(np);
        st.r[a][d] = 0;
        st.r[d][a] = 0;
    }
}

// smallest table under the rotations and reflections of the N-gon
fn canon(n: usize, r: &[Vec<i32>]) -> Vec<i32> {
    let mut best: Option<Vec<i32>> = None;
    for s in 0..n {
        for f in [false, true] {
            let g = |i: usize| if f { (s + n - i) % n } else { (s + i) % n };
            let v: Vec<i32> = (1..n).flat_map(|j| (0..j).map(move |i| (i, j))).map(|(i, j)| r[g(i)][g(j)]).collect();
            if best.as_ref().map_or(true, |b| v < *b) { best = Some(v); }
        }
    }
    best.unwrap()
}

fn main() {
    let mut a: Vec<String> = std::env::args().skip(1).collect();
    let tab = if a.len() > 5 {
        Some(std::fs::read_to_string(a.pop().unwrap()).unwrap().lines().map(|l| l.split(' ').next().unwrap().parse().unwrap()).collect::<HashSet<u64>>())
    } else { None };
    let a: Vec<usize> = a.iter().map(|x| x.parse().unwrap()).collect();
    let (n, kk, minc, nt, lim) = (a[0], a[1], a[2], a[3], a[4]);
    let m = n / 2;
    let s = kk as i32 - m as i32 + 1 - (n % 2) as i32;
    let mut ord = vec![];
    for d in 1..n { for a in (0..d).rev() { ord.push((a, d)); } }
    let c = S { n, m, kk: kk as i32, s, ord, minc, tab, lim: lim as f64, t0: Instant::now() };
    let mut st = St { r: vec![vec![0; n]; n], dict: HashMap::new(), pos: vec![] };
    st.r[0][1] = 1;
    st.r[1][0] = 1;
    let cut = AtomicBool::new(false);
    let mut work = vec![];
    let mut lev = 1;
    // widen the list of partial tables until there is enough to share
    work.push(st);
    while lev < c.ord.len() && work.len() < 20000 && !cut.load(Ordering::Relaxed) {
        let mut nw = vec![];
        for w in work.iter_mut() { rec(&c, lev, lev + 1, w, &mut nw, &cut); }
        work = nw;
        lev += 1;
        if work.is_empty() { break; }
    }
    let next = AtomicUsize::new(0);
    let done = AtomicUsize::new(0);
    let res = Mutex::new(std::collections::HashSet::new());
    let raw = AtomicUsize::new(0);
    let tot = work.len();
    let work = Mutex::new(work.into_iter().map(Some).collect::<Vec<_>>());
    std::thread::scope(|sc| for _ in 0..nt {
        sc.spawn(|| loop {
            let i = next.fetch_add(1, Ordering::Relaxed);
            if i >= tot || cut.load(Ordering::Relaxed) { break; }
            let i = (i * 7919) % tot;
            let mut w = work.lock().unwrap()[i].take().unwrap();
            let mut o = vec![];
            rec(&c, lev, c.ord.len(), &mut w, &mut o, &cut);
            raw.fetch_add(o.len(), Ordering::Relaxed);
            let k: Vec<Vec<i32>> = o.iter().map(|t| canon(n, &t.r)).collect();
            res.lock().unwrap().extend(k);
            done.fetch_add(1, Ordering::Relaxed);
        });
    });
    let r = res.into_inner().unwrap();
    println!("N={n} K={kk} s={s} minc={minc}: {} tables, {} up to symmetry; {} of {tot} branches{} {:.1?}", raw.load(Ordering::Relaxed),
            r.len(), done.load(Ordering::Relaxed), if cut.load(Ordering::Relaxed) { " STOPPED" } else { "" }, c.t0.elapsed());
    if !cut.load(Ordering::Relaxed) {
        let mut v: Vec<_> = r.into_iter().collect();
        v.sort();
        let t: String = v.iter().map(|x| x.iter().map(|y| y.to_string()).collect::<Vec<_>>().join(" ") + "\n").collect();
        std::fs::write(format!("corona_{n}_{kk}_{minc}{}.txt", if c.tab.is_some() { "t" } else { "" }), t).unwrap();
    }
}
