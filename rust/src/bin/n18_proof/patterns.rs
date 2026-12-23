// Patterns: colourings of the pairs of n points by distance, colours numbered by first appearance in the order
// 01, 02, 12, 03, 13, 23, ...  A code holds 3 bits per pair after a leading 1 (n <= 7, at most 8 colours).
use std::collections::{HashMap, HashSet};
use std::hash::{BuildHasherDefault, Hasher};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;
#[derive(Default)]
pub struct H(u64);

impl Hasher for H {
    fn finish(&self) -> u64 { self.0 }
    fn write(&mut self, _: &[u8]) { unreachable!() }
    fn write_u64(&mut self, x: u64) { let y = x.wrapping_mul(0x9E3779B97F4A7C15); self.0 = y ^ (y >> 29); }
}

pub type Set = HashSet<u64, BuildHasherDefault<H>>;

pub fn ei(i: usize, j: usize) -> usize { let (i, j) = if i < j { (i, j) } else { (j, i) }; j * (j - 1) / 2 + i }
pub fn ne(n: usize) -> usize { n * (n - 1) / 2 }

// first-appearance relabelling, 3 bits per edge (n <= 7)
pub fn code(it: impl Iterator<Item = u8>) -> u64 {
    let mut m = [9u8; 10];
    let mut k = 0;
    let mut c = 1u64;
    for x in it { if m[x as usize] == 9 { m[x as usize] = k; k += 1; } c = c << 3 | m[x as usize] as u64; }
    c
}

pub fn decode(c: u64, n: usize) -> Vec<u8> {
    let e = ne(n);
    (0..e).map(|i| (c >> (3 * (e - 1 - i)) & 7) as u8).collect()
}

pub fn perms(n: usize) -> Vec<Vec<usize>> {
    if n == 0 { return vec![vec![]]; }
    let mut o = vec![];
    for p in perms(n - 1) {
        for i in 0..n {
            let mut q = p.clone();
            q.insert(i, n - 1);
            o.push(q);
        }
    }
    o
}

pub fn perm_code(p: &[u8], q: &[usize]) -> u64 {
    let n = q.len();
    code((1..n).flat_map(move |j| (0..j).map(move |i| (i, j))).map(|(i, j)| p[ei(q[i], q[j])]))
}

// f on all items with nt threads, results in order
pub fn par<T: Send + Sync, R: Send>(items: Vec<T>, nt: usize, f: impl Fn(&T) -> R + Sync) -> Vec<(T, R)> {
    let next = AtomicUsize::new(0);
    let out = Mutex::new(Vec::new());
    std::thread::scope(|sc| {
        for _ in 0..nt {
            sc.spawn(|| {
                let mut loc = vec![];
                loop {
                    let i = next.fetch_add(1, Ordering::Relaxed);
                    if i >= items.len() { break; }
                    loc.push((i, f(&items[i])));
                }
                out.lock().unwrap().extend(loc);
            });
        }
    });
    let mut v = out.into_inner().unwrap();
    v.sort_by_key(|x: &(usize, R)| x.0);
    items.into_iter().zip(v.into_iter().map(|x| x.1)).collect()
}

// codes of all numberings of the given patterns
pub fn all_codes(v: &[u64], n: usize) -> Set {
    let ps = perms(n);
    let mut s = Set::default();
    for c in v { let p = decode(*c, n); for q in &ps { s.insert(perm_code(&p, q)); } }
    s
}

pub fn subsets(n: usize, r: usize) -> Vec<Vec<usize>> {
    (0u32..1 << n).filter(|m| m.count_ones() as usize == r).map(|m| (0..n).filter(|i| m >> i & 1 == 1).collect()).collect()
}

// patterns on n points, one per class, all of whose (n-1)-subsets are in the tables and that obey the incidence rules
pub fn extend(n: usize, parents: Vec<u64>, tables: &HashMap<usize, Set>, dmax: u8, nt: usize) -> Vec<u64> {
    let ps = perms(n);
    let res = par(parents, nt, |&c| {
        let mut full = decode(c, n - 1);
        full.resize(ne(n), 0);
        let k = *full[..ne(n - 1)].iter().max().unwrap() + 1;
        let mut out = HashSet::new();
        rec(n, 0, k, &mut full, tables, dmax, &mut |p| {
            out.insert(ps.iter().map(|q| perm_code(p, q)).min().unwrap());
        });
        out
    });
    let mut all: HashSet<u64> = HashSet::new();
    for (_, s) in res { all.extend(s); }
    let mut v: Vec<u64> = all.into_iter().collect();
    v.sort();
    v
}

fn rec(n: usize, t: usize, k: u8, p: &mut Vec<u8>, tb: &HashMap<usize, Set>, dmax: u8, f: &mut impl FnMut(&Vec<u8>)) {
    let w = n - 1;
    if t == w {
        for del in 0..n - 1 {
            let idx: Vec<usize> = (0..n).filter(|&i| i != del).collect();
            if n - 1 >= 4 && !tb[&(n - 1)].contains(&perm_code(p, &idx)) { return; }
        }
        f(p);
        return;
    }
    for c in 0..=k.min(dmax - 1) {
        p[ei(t, w)] = c;
        // two circles meet twice; a bisector holds at most two points (gp)
        if t >= 1 {
            let mut bad = false;
            for a in 0..t {
                let mut same = 0;
                let ca = p[ei(a, w)];
                for z in 0..w { if z != a && z != t && p[ei(z, a)] == ca && p[ei(z, t)] == c { same += 1; } }
                if same >= 2 { bad = true; break; }
                if ca == c {
                    let mut iso = 0;
                    for z in 0..w { if z != a && z != t && p[ei(z, a)] == p[ei(z, t)] { iso += 1; } }
                    if iso >= 2 { bad = true; break; }
                }
            }
            if bad { continue; }
        }
        if t + 2 >= 4 && t + 2 < n {
            let mut idx: Vec<usize> = (0..=t).collect();
            idx.push(w);
            if !tb[&(t + 2)].contains(&perm_code(p, &idx)) { continue; }
        }
        rec(n, t + 1, k.max(c + 1), p, tb, dmax, f);
    }
}
