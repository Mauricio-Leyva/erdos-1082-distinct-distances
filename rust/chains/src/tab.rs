// Tables of 6-point patterns with at most CM lengths, by canonical code.
use crate::{algebra::CM, interval::I, patterns::*};
use std::collections::HashSet;
use std::sync::OnceLock;

pub fn perms6() -> &'static Vec<Vec<usize>> {
    static P: OnceLock<Vec<Vec<usize>>> = OnceLock::new();
    P.get_or_init(|| perms(6))
}

// edge permutations for the 720 numberings
fn eperm() -> &'static Vec<[u8; 15]> {
    static P: OnceLock<Vec<[u8; 15]>> = OnceLock::new();
    P.get_or_init(|| perms6().iter().map(|q| {
        let mut r = [0u8; 15];
        for j in 1..6 { for i in 0..j { r[ei(i, j)] = ei(q[i], q[j]) as u8; } }
        r
    }).collect())
}

// smallest code over all numberings: the same as the minimum of perm_code, stopping early
pub fn canon6(p: &[u8]) -> u64 {
    let mut best = [255u8; 15];
    for e in eperm() {
        let mut m = [255u8; 16];
        let mut k = 0;
        let mut lt = false;
        let mut cur = best;
        let mut done = true;
        for t in 0..15 {
            let c = p[e[t] as usize] as usize;
            if m[c] == 255 { m[c] = k; k += 1; }
            let v = m[c];
            if !lt { if v > best[t] { done = false; break; } if v < best[t] { lt = true; } }
            cur[t] = v;
        }
        if done && lt { best = cur; }
    }
    best.iter().fold(1u64, |a, x| a << 4 | *x as u64)
}

// Do all 6-subsets of the n points that contain the last point and show at most CM lengths belong to the set?
pub fn subs_ok(p: &[u8], n: usize, t: &HashSet<u64>) -> bool {
    let w = n - 1;
    for m in 0u32..1 << w {
        if m.count_ones() != 5 { continue; }
        let mut q = [0usize; 6];
        let mut z = 0;
        for i in 0..w { if m >> i & 1 == 1 { q[z] = i; z += 1; } }
        q[5] = w;
        let mut r = [0u8; 15];
        let mut s = 0u32;
        for j in 1..6 {
            for i in 0..j {
                let c = p[ei(q[i], q[j])];
                r[ei(i, j)] = c;
                s |= 1 << c;
            }
        }
        if s.count_ones() as usize <= CM && !t.contains(&canon6(&r)) { return false; }
    }
    true
}

pub struct Six { pub code: u64, pub zeros: Option<Vec<Vec<I>>> }

// lines "code rigid count hex..." or "code open reason"
pub fn load(path: &str) -> Vec<Six> {
    std::fs::read_to_string(path).unwrap().lines().map(|l| {
        let w: Vec<&str> = l.split(' ').collect();
        let code: u64 = w[0].parse().unwrap();
        if w[1] != "rigid" { return Six { code, zeros: None }; }
        let k = *decode(code, 6).iter().max().unwrap() as usize + 1;
        let z: usize = w[2].parse().unwrap();
        let f: Vec<f64> = w[3..].iter().map(|x| f64::from_bits(u64::from_str_radix(x, 16).unwrap())).collect();
        assert_eq!(f.len(), 2 * k * z);
        Six {
            code,
            zeros: Some(f.chunks(2 * k).map(|b| b.chunks(2).map(|u| I { a: u[0], b: u[1] }).collect()).collect())
        }
    }).collect()
}

#[test]
fn canon_six() {
    for c in [1152921573899903776u64, 1153220649922409062, 1152922742114497846] {
        let p = decode(c, 6);
        assert_eq!(canon6(&p), perms6().iter().map(|q| perm_code(&p, q)).min().unwrap());
        assert_eq!(canon6(&p), c);
    }
}

fn mix(h: u64, x: u64) -> u64 { (h ^ x).wrapping_mul(0x9E3779B97F4A7C15).rotate_left(29) }

// A numbering-independent form of a pattern: vertices are ordered by an invariant, ties are tried in all orders.
pub fn canon(p: &[u8], n: usize) -> Vec<u8> {
    if n > 9 { return canon_ir(p, n); }
    let mut size = [0u64; 32];
    for c in p { size[*c as usize] += 1; }
    let mut h = vec![0u64; n];
    for _ in 0..3 {
        // colour invariant from its edges, then vertex invariant from its colours
        let mut ch = [0u64; 32];
        for j in 1..n {
            for i in 0..j {
                let c = p[ei(i, j)] as usize;
                ch[c] = ch[c].wrapping_add(mix(17, h[i].wrapping_add(h[j]).wrapping_add(h[i].wrapping_mul(h[j]))));
            }
        }
        h = (0..n).map(|v| {
            let mut l: Vec<u64> = (0..n).filter(|w| *w != v).map(|w| {
                let c = p[ei(v, w)] as usize;
                mix(mix(size[c], ch[c]), h[w])
            }).collect();
            l.sort();
            let mut loc = [0u64; 32];
            for w in 0..n { if w != v { loc[p[ei(v, w)] as usize] += 1; } }
            let mut m: Vec<u64> = loc.to_vec();
            m.sort();
            l.iter().chain(&m).fold(h[v], |a, x| mix(a, *x))
        }).collect();
    }
    let mut o: Vec<usize> = (0..n).collect();
    o.sort_by_key(|v| h[*v]);
    let mut best: Option<Vec<u8>> = None;
    fn go(i: usize, n: usize, o: &mut Vec<usize>, h: &[u64], p: &[u8], b: &mut Option<Vec<u8>>) {
        if i == n {
            let w = crate::algebra::normal(p, o);
            if b.as_ref().map_or(true, |x| w < *x) { *b = Some(w); }
            return;
        }
        let mut j = i;
        while j < n && h[o[j]] == h[o[i]] {
            o.swap(i, j);
            go(i + 1, n, o, h, p, b);
            o.swap(i, j);
            j += 1;
        }
    }
    // the swaps stay inside a class of equal invariants, which is an interval of o
    go(0, n, &mut o, &h, p, &mut best);
    best.unwrap()
}

#[test]
fn canon_any() {
    let p: Vec<u8> = (0..28).map(|i| ((i * i * 7 + i / 3) % 6) as u8).collect();
    let a = canon(&p, 8);
    for q in perms(8).iter().step_by(997) { assert_eq!(canon(&crate::algebra::normal(&p, q), 8), a); }
    let g: Vec<u8> = (1..7).flat_map(|j: usize| (0..j).map(move |i| { let d = j - i; d.min(7 - d) as u8 })).collect();
    let a = canon(&g, 7);
    for q in perms(7).iter().step_by(97) { assert_eq!(canon(&crate::algebra::normal(&g, q), 7), a); }
}

// The same for more points: when vertices are tied, each vertex of the first tied class is marked in turn and the invariants are
// computed again.  The classes and their order do not depend on the numbering, so neither does the smallest result.
fn canon_ir(p: &[u8], n: usize) -> Vec<u8> {
    let mut size = [0u64; 32];
    for c in p { size[*c as usize] += 1; }
    fn refine(p: &[u8], n: usize, size: &[u64; 32], mut h: Vec<u64>) -> Vec<u64> {
        for _ in 0..4 {
            let mut ch = [0u64; 32];
            for j in 1..n {
                for i in 0..j {
                    let c = p[ei(i, j)] as usize;
                    ch[c] = ch[c].wrapping_add(mix(17, h[i].wrapping_add(h[j]).wrapping_add(h[i].wrapping_mul(h[j]))));
                }
            }
            h = (0..n).map(|v| {
                let mut l: Vec<u64> = (0..n).filter(|w| *w != v).map(|w| {
                    let c = p[ei(v, w)] as usize;
                    mix(mix(size[c], ch[c]), h[w])
                }).collect();
                l.sort();
                let mut loc = [0u64; 32];
                for w in 0..n { if w != v { loc[p[ei(v, w)] as usize] += 1; } }
                loc.sort();
                l.iter().chain(&loc).fold(h[v], |a, x| mix(a, *x))
            }).collect();
        }
        h
    }
    fn go(p: &[u8], n: usize, size: &[u64; 32], h: Vec<u64>, b: &mut Option<Vec<u8>>) {
        let mut o: Vec<usize> = (0..n).collect();
        o.sort_by_key(|v| h[*v]);
        let Some(i) = (1..n).find(|i| h[o[*i]] == h[o[*i - 1]]) else {
            let w = crate::algebra::normal(p, &o);
            if b.as_ref().map_or(true, |x| w < *x) { *b = Some(w); }
            return;
        };
        for &v in o.iter().filter(|v| h[**v] == h[o[i]]) {
            let mut g = h.clone();
            g[v] = mix(g[v], 0xABCDEF);
            go(p, n, size, refine(p, n, size, g), b);
        }
    }
    let mut b = None;
    go(p, n, &size, refine(p, n, &size, vec![0; n]), &mut b);
    b.unwrap()
}

#[test]
fn canon_ir_any() {
    // polygons, rings and pseudo-random patterns, renumbered; and the same classes as the plain form on 8 points
    let ring = |n: usize, m: usize| -> Vec<u8> {
        (1..n).flat_map(|j: usize| (0..j).map(move |i| {
            let d = (j - i) % m;
            (d.min(m - d) + if i / m != j / m { 6 } else { 0 }) as u8
        })).collect()
    };
    let mut s = 1234567u64;
    let mut rnd = move |k: usize| {
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        (s >> 20) as usize % k
    };
    for (n, p) in [(13, ring(13, 13)), (12, ring(12, 12)), (12, ring(12, 6)), (10, ring(10, 5)),
            (12, ring(12, 4)), (11, (0..55).map(|i| ((i * i * 7 + i / 3) % 6) as u8).collect())] {
        let a = canon_ir(&p, n);
        for _ in 0..200 {
            let mut q: Vec<usize> = (0..n).collect();
            for i in (1..n).rev() { q.swap(i, rnd(i + 1)); }
            assert_eq!(canon_ir(&crate::algebra::normal(&p, &q), n), a);
        }
    }
    let mut m: std::collections::HashMap<Vec<u8>, Vec<u8>> = Default::default();
    let mut m2 = m.clone();
    for _ in 0..3000 {
        let k = 2 + rnd(2);
        let p: Vec<u8> = {
            let v: Vec<u8> = (0..ne(6)).map(|_| rnd(k) as u8).collect();
            crate::algebra::normal(&v, &(0..6).collect::<Vec<_>>())
        };
        let (a, b) = (canon(&p, 6), canon_ir(&p, 6));
        assert_eq!(*m.entry(a.clone()).or_insert(b.clone()), b);
        assert_eq!(*m2.entry(b).or_insert(a.clone()), a);
    }
}

// All ways to add a point to an n-point pattern with labels below dmax (new labels in order of appearance) that pass the incidence
// rules, the tables tb for up to 5 points and, for 6-subsets with at most CM labels, the table t6.
pub fn add_point_t(n: usize, pat: &[u8], tb: &std::collections::HashMap<usize, Set>, t6: &dyn Fn(&[u8]) -> bool,
        dmax: u8) -> Vec<Vec<u8>> {
    use std::collections::HashMap;
    let mut p = pat.to_vec();
    p.resize(ne(n + 1), 0);
    let k = *pat.iter().max().unwrap() + 1;
    // order of the old points as given; subsets of old points by their last member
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
    let mut mem: Vec<Vec<HashMap<u32, bool>>> = subs.iter().map(|s| vec![HashMap::new(); s.len()]).collect();
    let mut out = vec![];
    struct G<'a> {
        n: usize,
        tb: &'a HashMap<usize,
        Set>,
        t6: &'a dyn Fn(&[u8]) -> bool,
        dmax: u8,
        subs: &'a [Vec<(Vec<usize>, u32)>]
    }
    fn go(g: &G, t: usize, k: u8, p: &mut Vec<u8>, mem: &mut Vec<Vec<HashMap<u32, bool>>>, out: &mut Vec<Vec<u8>>) {
        let n = g.n;
        if t == n { if crate::settle::rules(p, n + 1) { out.push(p.clone()); } return; }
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
                    } else {
                        let (cc, _) = crate::algebra::relabel(p, &q);
                        g.tb.get(&q.len()).map_or(true, |s| s.contains(&cc))
                    }
                });
                if !good { fail = true; break; }
            }
            if fail { continue; }
            go(g, t + 1, k.max(c + 1), p, mem, out);
        }
    }
    go(&G { n, tb, t6, dmax, subs: &subs }, 0, k, &mut p, &mut mem, &mut out);
    out
}
