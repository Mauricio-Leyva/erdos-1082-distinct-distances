// One more point, with a rank test made while the labels are chosen.
// Base: the pattern on the n old points, with equations g_1, .. (integer polynomials that vanish on every set with the pattern).  Let W be
// the span modulo P of their multiples of degree 3 in the k colours in use, and N a basis of the functionals that vanish on W; a
// form w of degree 3 acts as the vector (<w, v>)_{v in N}.  The equations of the 5-point subsets with the new point are added as
// soon as their labels are known.  When these vectors have rank |N|, all monomials of degree 3 are in the span modulo P, hence
// over Q (the rank modulo P is not larger), every length is 0, and no choice of the other labels gives a set.
use crate::{algebra::*, patterns::*};
use std::collections::HashMap;
use std::sync::{Arc, RwLock};
struct Base { nv: usize, by: Vec<Vec<u32>> }

// by[monomial][v]
type Rows = Option<Vec<Vec<u32>>>;  // None: no such 5 points

struct G<'a> {
    n: usize,
    pat: &'a [u8],
    tb: &'a HashMap<usize,
    Set>,
    t6: &'a (dyn Fn(&[u8]) -> bool + Sync),
    dmax: u8,
    k0: u8,
    subs: &'a [Vec<(Vec<usize>, u32)>],
    four: &'a [Vec<Vec<usize>>],
    base: &'a [Base],
    mons: &'a [Mon],
    cls: &'a [Class],
    look: &'a Look,
    mem: Vec<RwLock<HashMap<u64,
    Arc<Rows>>>>
}

type Mem = Vec<Vec<HashMap<u32, bool>>>;
const P: u64 = PR[0];
pub static NODES: [std::sync::atomic::AtomicUsize; 64] = [const { std::sync::atomic::AtomicUsize::new(0) }; 64];

fn eqs(g: &G, k: u8, p: &[u8], s: &[usize]) -> Rows {
    let b = &g.base[(k - g.k0) as usize];
    let m = &g.mons[k as usize];
    let q = [s[0], s[1], s[2], s[3], g.n];
    let (cc, col) = relabel(p, &q);
    let mut sp = Sp::<P>::new(b.nv);
    let mut gens: Vec<(usize, Vec<(E, i64)>)> = vec![];
    if col.len() > CM {
        let mut r = vec![];
        for j in 1..5 { for t in 0..j { r.push(p[ei(q[t], q[j])]); } }
        gens.extend(cubics(m, 5, &r).into_iter().map(|f| (3, f.t.iter().map(|x| (m.m[3][x.0 as usize], x.1)).collect())));
    } else {
        let (i, mp) = g.look.get(&cc)?;
        let cl = &g.cls[*i as usize];
        let mut to = vec![0u8; cl.k];
        for (t, x) in col.iter().enumerate() { to[mp[t] as usize] = *x; }
        let mk = &g.mons[cl.k];
        for f in &cl.gens {
            if f.d <= 3 {
                gens.push((f.d, f.t.iter().map(|&(i, c)| {
                    let mut e = [0u8; KM];
                    for z in 0..cl.k { e[to[z] as usize] += mk.m[f.d][i as usize][z]; }
                    (e, c)
                }).collect()));
            }
        }
    }
    for (d, f) in gens {
        for u in &m.m[3 - d] {
            let mut w = vec![0u64; b.nv];
            for (e, c) in &f {
                let mut y = *e;
                for t in 0..k as usize { y[t] += u[t]; }
                let l = &b.by[m.ix[3][&y]];
                let c = c.rem_euclid(P as i64) as u64;
                for (x, y) in w.iter_mut().zip(l) { *x = (*x + c * *y as u64) % P; }
            }
            sp.add(w);
            if sp.full() { return Some(sp.rows); }
        }
    }
    Some(sp.rows)
}

fn push(g: &G, k: u8, p: &[u8], t: usize, i: usize, sp: &mut Sp<P>) -> bool {
    let s = &g.four[t][i];
    let mut l = 0u64;
    for x in s { l = l << 4 | p[ei(*x, g.n)] as u64; }
    let key = (k as u64) << 40 | (t as u64) << 32 | (i as u64) << 16 | l;
    let sh = &g.mem[(key.wrapping_mul(0x9E3779B97F4A7C15) >> 56) as usize];
    let r = sh.read().unwrap().get(&key).cloned();
    let r = r.unwrap_or_else(|| {
        let r = Arc::new(eqs(g, k, p, s));
        sh.write().unwrap().insert(key, r.clone());
        r
    });
    let Some(r) = &*r else { return true };
    for w in r { sp.add(w.iter().map(|x| *x as u64).collect()); if sp.full() { return true; } }
    false
}

fn go(g: &G, t: usize, stop: usize, k: u8, p: &mut Vec<u8>, sp: &Sp<P>, mem: &mut Mem, out: &mut Vec<(u8, Vec<u8>)>) {
    let n = g.n;
    if t == stop { if t < n || crate::settle::rules(p, n + 1) { out.push((k, p.clone())); } return; }
    for c in 0..=k.min(g.dmax - 1) {
        p[ei(t, n)] = c;
        let bad = (0..t).any(|a| {
            let ca = p[ei(a, n)];
            let o = (0..n).filter(|&z| z != a && z != t);
            o.clone().filter(|&z| p[ei(z, a)] == ca && p[ei(z, t)] == c).count() >= 2 || ca == c && o.filter(|&z|
                    p[ei(z, a)] == p[ei(z, t)]).count() >= 2
        });
        if bad { continue; }
        let mut fail = false;
        for (i, (s, m)) in g.subs[t].iter().enumerate() {
            let (mut mm, mut key) = (*m, 0u32);
            for x in s {
                let l = p[ei(*x, n)];
                mm |= 1 << l;
                key = key << 4 | l as u32;
            }
            if mm.count_ones() as usize > CM { continue; }
            let good = *mem[t][i].entry(key).or_insert_with(|| {
                let mut q = s.clone();
                q.push(n);
                if q.len() == 6 {
                    let mut r = [0u8; 15];
                    for j in 1..6 { for i in 0..j { r[ei(i, j)] = p[ei(q[i], q[j])]; } }
                    (g.t6)(&r)
                } else { let (cc, _) = relabel(p, &q); g.tb.get(&q.len()).map_or(true, |s| s.contains(&cc)) }
            });
            if !good { fail = true; break; }
        }
        if fail { continue; }
        NODES[t].fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        // a new colour: other monomials, all equations again
        let k2 = if c == k { k + 1 } else { k };
        let Some(s2) = span(g, k2, p, if c == k { 3 } else { t }, t, if c == k { None } else { Some(sp) }) else {
            continue
        };
        NODES[32 + t].fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        go(g, t + 1, stop, k2, p, &s2, mem, out);
    }
}

// the equations of the levels from..=t added to sp; None: full
fn span(g: &G, k: u8, p: &[u8], from: usize, t: usize, sp: Option<&Sp<P>>) -> Option<Sp<P>> {
    let mut s = sp.cloned().unwrap_or_else(|| Sp::new(g.base[(k - g.k0) as usize].nv));
    for u in from..=t { for i in 0..g.four[u].len() { if push(g, k, p, u, i, &mut s) { return None; } } }
    Some(s)
}

// labelled patterns on n + 1 points that extend pat with at most dmax colours and are not excluded by the tables or by the ranks
pub fn add_point_q(n: usize, pat: &[u8], tb: &HashMap<usize, Set>, t6: &(dyn Fn(&[u8]) -> bool + Sync), dmax: u8,
        mons: &[Mon], cls: &[Class], look: &Look, nt: usize) -> (Vec<Vec<u8>>, Vec<usize>) {
    let mut p = pat.to_vec();
    p.resize(ne(n + 1), 0);
    let k = *pat.iter().max().unwrap() + 1;
    assert!(n >= 5 && k <= dmax);
    // subsets of old points by their last member; those with more than CM colours are not in the tables
    let subs: Vec<Vec<(Vec<usize>, u32)>> = (0..n).map(|t| {
        let mut v = vec![];
        for r in 2..=5usize {
            for mut s in subsets(t, r - 1) {
                s.push(t);
                let mut m = 0u32;
                for j in 1..r { for i in 0..j { m |= 1 << pat[ei(s[i], s[j])]; } }
                if m.count_ones() as usize <= CM { v.push((s, m)); }
            }
        }
        v
    }).collect();
    let four: Vec<Vec<Vec<usize>>> = (0..n).map(|t| if t < 3 { vec![] } else {
        subsets(t, 3).into_iter().map(|mut s| { s.push(t); s }).collect()
    }).collect();
    let (_, g0) = gather(mons, n, pat, cls, look);
    let m0 = &mons[k as usize];
    let gens = match saturate_fast(m0, g0.clone(), &forms(m0, n, pat), 4) {
        Err(_) => g0,
        Ok(None) => return (vec![], vec![]),
        Ok(Some(g)) => g
    };
    let base: Vec<Base> = (k..=dmax).map(|k| {
        let m = &mons[k as usize];
        let h: Vec<Poly> = gens.iter().map(|f| Poly {
            d: f.d,
            t: f.t.iter().map(|&(i, c)| (m.ix[f.d][&m0.m[f.d][i as usize]] as u32, c)).collect()
        }).collect();
        let (_, v) = ideal::<P>(m, &h, 3)[3].null();
        Base { nv: v.len(), by: (0..m.n(3)).map(|m| v.iter().map(|x| x[m] as u32).collect()).collect() }
    }).collect();
    if base.iter().any(|b| b.nv == 0) { return (vec![], vec![]); }
    let cod = base.iter().map(|b| b.nv).collect();
    let g = G {
        n,
        pat,
        tb,
        t6,
        dmax,
        k0: k,
        subs: &subs,
        four: &four,
        base: &base,
        mons,
        cls,
        look,
        mem: (0..256).map(|_| Default::default()).collect()
    };
    let new = || -> Mem { g.subs.iter().map(|s| vec![HashMap::new(); s.len()]).collect() };
    let mut top = vec![];
    go(&g, 0, 4, k, &mut p, &Sp::new(base[0].nv), &mut new(), &mut top);
    // threads keep their own tables of 6-point answers
    let r = par(top, nt, |(k, p)| {
        thread_local!(static M: std::cell::RefCell<(Vec<u8>, Mem)> = Default::default());
        M.with(|m| {
            let mut m = m.borrow_mut();
            if m.0 != g.pat { *m = (g.pat.to_vec(), new()); }
            let mut o = vec![];
            if let Some(s) = span(&g, *k, p, 3, 3, None) {
                go(&g, 4, n, *k, &mut p.clone(), &s, &mut m.1, &mut o);
            }
            o.into_iter().map(|x| x.1).collect::<Vec<_>>()
        })
    });
    (r.into_iter().flat_map(|x| x.1).collect(), cod)
}
