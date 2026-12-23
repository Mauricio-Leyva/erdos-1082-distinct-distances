// Exact algebra over Q for homogeneous ideals: ranks modulo primes below 2^28, duals lifted to integers and checked in i128.
use crate::patterns::*;
use std::collections::{BTreeMap, BTreeSet, HashMap};
pub const PR: [u64; 4] = [268435399, 268435367, 268435361, 268435337];
pub type E = [u8; 8];
pub struct Mon { pub k: usize, pub m: Vec<Vec<E>>, pub ix: Vec<HashMap<E, usize>>, pub up: Vec<Vec<Vec<u32>>> }

impl Mon {
    pub fn new(k: usize, dm: usize) -> Mon {
        let (mut m, mut ix) = (vec![], vec![]);
        for d in 0..=dm {
            let mut v = vec![];
            let mut e = [0u8; 8];
            fn go(i: usize, k: usize, left: usize, e: &mut E, v: &mut Vec<E>) {
                if i + 1 == k {
                    e[i] = left as u8;
                    v.push(*e);
                    e[i] = 0;
                    return;
                }
                for a in (0..=left).rev() { e[i] = a as u8; go(i + 1, k, left - a, e, v); }
                e[i] = 0;
            }
            go(0, k, d, &mut e, &mut v);
            ix.push(v.iter().enumerate().map(|(i, x)| (*x, i)).collect::<HashMap<_, _>>());
            m.push(v);
        }
        let up = (0..dm).map(|d| (0..k).map(|a| m[d].iter().map(|x: &E| {
            let mut y = *x;
            y[a] += 1;
            ix[d + 1][&y] as u32
        }).collect()).collect()).collect();
        Mon { k, m, ix, up }
    }
    pub fn n(&self, d: usize) -> usize { self.m[d].len() }
    pub fn at(&self, d: usize, i: usize, e: usize, j: usize) -> usize {
        let mut y = self.m[d][i];
        for t in 0..self.k { y[t] += self.m[e][j][t]; }
        self.ix[d + e][&y]
    }
}

#[derive(Clone, PartialEq, Eq, PartialOrd, Ord, Debug)]
pub struct Poly { pub d: usize, pub t: Vec<(u32, i64)> }

// integer coefficients on the monomials of degree d
fn pw(mut a: u64, mut e: u64, p: u64) -> u64 {
    let mut r = 1;
    a %= p;
    while e > 0 {
        if e & 1 == 1 { r = r * a % p; }
        a = a * a % p;
        e >>= 1;
    }
    r
}

#[derive(Clone)]
pub struct Sp<const P: u64> { pub n: usize, pub rows: Vec<Vec<u32>>, pub piv: Vec<usize>, at: Vec<u32> }

impl<const P: u64> Sp<P> {
    pub fn new(n: usize) -> Self { Sp { n, rows: vec![], piv: vec![], at: vec![u32::MAX; n] } }
    pub fn full(&self) -> bool { self.rows.len() == self.n }
    pub fn add(&mut self, mut v: Vec<u64>) -> bool {
        if self.full() { return false; }
        let mut first = None;
        let mut lazy = 0;
        for j in 0..self.n {
            if v[j] == 0 { continue; }
            v[j] %= P;
            if v[j] == 0 { continue; }
            let r = self.at[j];
            if r == u32::MAX { if first.is_none() { first = Some(j); } continue; }
            let c = P - v[j];
            let row = &self.rows[r as usize];
            for (a, b) in v[j..].iter_mut().zip(&row[j..]) { *a += c * *b as u64; }
            lazy += 1;
            if lazy == 200 { for a in v[j..].iter_mut() { *a %= P; } lazy = 0; }
        }
        match first {
            None => false,
            Some(j) => {
                let c = pw(v[j], P - 2, P);
                self.at[j] = self.rows.len() as u32;
                self.piv.push(j);
                self.rows.push(v.iter().map(|x| (x % P * c % P) as u32).collect());
                true
            }
        }
    }
    // basis of the vectors orthogonal to all rows, one per free column f, equal to 1 at f and 0 at the other free columns
    pub fn null(&self) -> (Vec<usize>, Vec<Vec<u64>>) {
        let free: Vec<usize> = (0..self.n).filter(|j| self.at[*j] == u32::MAX).collect();
        let b = free.iter().map(|&f| {
            let mut v = vec![0u64; self.n];
            v[f] = 1;
            for j in (0..f).rev() {
                if self.at[j] != u32::MAX {
                    let r = &self.rows[self.at[j] as usize];
                    let mut s = 0u64;
                    let mut c = 0;
                    for t in j + 1..=f {
                        if v[t] != 0 {
                            s += r[t] as u64 * v[t];
                            c += 1;
                            if c == 200 { s %= P; c = 0; }
                        }
                    }
                    v[j] = (P - s % P) % P;
                }
            }
            v
        }).collect();
        (free, b)
    }
}

fn modp(c: i64, p: u64) -> u64 { c.rem_euclid(p as i64) as u64 }

// truncated ideal I_0..I_d modulo P
pub fn ideal<const P: u64>(m: &Mon, gens: &[Poly], d: usize) -> Vec<Sp<P>> {
    let mut v: Vec<Sp<P>> = (0..=d).map(|e| Sp::new(m.n(e))).collect();
    for e in 0..=d {
        let (lo, hi) = v.split_at_mut(e);
        let s = &mut hi[0];
        for g in gens {
            if g.d == e {
                let mut w = vec![0u64; s.n];
                for &(i, c) in &g.t { w[i as usize] = modp(c, P); }
                s.add(w);
            }
        }
        if e > 0 {
            for r in &lo[e - 1].rows {
                for a in 0..m.k {
                    if s.full() { break; }
                    let mut w = vec![0u64; s.n];
                    for (i, &c) in r.iter().enumerate() {
                        if c != 0 { w[m.up[e - 1][a][i] as usize] = c as u64; }
                    }
                    s.add(w);
                }
            }
        }
    }
    v
}

fn gcd(a: i128, b: i128) -> i128 {
    let (mut a, mut b) = (a.abs(), b.abs());
    while b != 0 { (a, b) = (b, a % b); }
    a
}

fn ratrec(x: i128, m: i128, b: i128) -> Option<(i128, i128)> {
    if x <= b { return Some((x, 1)); }
    if m - x <= b { return Some((x - m, 1)); }
    let (mut r0, mut r1, mut s0, mut s1) = (m, x, 0i128, 1i128);
    while r1 > b {
        let q = r0 / r1;
        (r0, r1) = (r1, r0 - q * r1);
        (s0, s1) = (s1, s0 - q * s1);
    }
    if s1 == 0 || s1.abs() > b || gcd(r1, s1) != 1 { return None; }
    Some(if s1 < 0 { (-r1, -s1) } else { (r1, s1) })
}

// lift vectors given modulo the first np primes to primitive integer vectors
fn lift(res: &[Vec<Vec<u64>>]) -> Option<Vec<Vec<i128>>> {
    let np = res.len();
    let mut out = vec![];
    let m: i128 = PR[..np].iter().map(|p| *p as i128).product();
    let b = ((m / 2) as f64).sqrt() as i128 - 1;
    for i in 0..res[0].len() {
        let mut q = vec![];
        let mut den = 1i128;
        for j in 0..res[0][i].len() {
            let mut x = res[0][i][j] as i128;
            let mut mm = PR[0] as i128;
            for t in 1..np {
                let p = PR[t];
                let d = (res[t][i][j] as i128 - x).rem_euclid(p as i128) as u64;
                let c = d * pw((mm % p as i128) as u64, p - 2, p) % p;
                x += mm * c as i128;
                mm *= p as i128;
            }
            let r = ratrec(x, m, b)?;
            den = den.checked_mul(r.1 / gcd(den, r.1))?;
            if den > 1 << 100 { return None; }
            q.push(r);
        }
        let mut v = vec![];
        for (a, d) in q { v.push(a.checked_mul(den / d)?); }
        out.push(v);
    }
    Some(out)
}

fn dotp(f: &[i128], it: impl Iterator<Item = (usize, i64)>) -> Option<i128> {
    let mut s = 0i128;
    for (i, c) in it { s = s.checked_add(f[i].checked_mul(c as i128)?)?; }
    Some(s)
}

fn null_at<const P: u64>(m: &Mon, gens: &[Poly], d: usize) -> (Vec<usize>, Vec<Vec<u64>>) {
    ideal::<P>(m, gens, d)[d].null()
}

// exact basis over Q of the functionals on degree d that vanish on the ideal.  Correct because the lifted vectors are
// checked to vanish on every generator times monomial, are independent, and are as many as the rank modulo P allows.
pub fn dual(m: &Mon, gens: &[Poly], d: usize) -> Option<Vec<Vec<i128>>> {
    let (f0, n0) = null_at::<{ PR[0] }>(m, gens, d);
    let mut res = vec![n0];
    for np in 1..=4 {
        if np > 1 {
            let (f, n) = match np {
                2 => null_at::<{ PR[1] }>(m, gens, d),
                3 => null_at::<{ PR[2] }>(m, gens, d),
                _ => null_at::<{ PR[3] }>(m, gens, d)
            };
            if f != f0 { return None; }
            res.push(n);
        }
        if let Some(b) = lift(&res) {
            let ok = b.iter().zip(&f0).all(|(v, f)| v[*f] != 0 && f0.iter().all(|g| g == f || v[*g] == 0) &&
                    gens.iter().filter(|g| g.d <= d).all(|g| (0..m.n(d - g.d)).all(|j| dotp(v, g.t.iter().map(|&(i,
                    c)| (m.at(g.d, i as usize, d - g.d, j), c))) == Some(0))));
            if ok { return Some(b); }
        }
    }
    None
}

fn contract_mod(m: &Mon, f: &[u64], d: usize, l: &Poly, p: u64) -> Vec<u64> {
    (0..m.n(d - l.d)).map(|j| l.t.iter().map(|&(i, c)| f[m.at(l.d, i as usize, d - l.d, j)] * modp(c, p) % p).sum::<u64>()
            % p).collect()
}

// polynomials h of degree d - deg l with l h in the ideal, as verified integer polynomials
fn colon(m: &Mon, dl: &[Vec<i128>], d: usize, l: &Poly) -> Option<Vec<Poly>> {
    let e = d - l.d;
    fn ker<const P: u64>(m: &Mon, dl: &[Vec<i128>], d: usize, l: &Poly) -> (Vec<usize>, Vec<Vec<u64>>) {
        let mut s = Sp::<P>::new(m.n(d - l.d));
        for f in dl {
            let f: Vec<u64> = f.iter().map(|x| x.rem_euclid(P as i128) as u64).collect();
            s.add(contract_mod(m, &f, d, l, P));
        }
        s.null()
    }
    let (f0, n0) = ker::<{ PR[0] }>(m, dl, d, l);
    if n0.is_empty() { return Some(vec![]); }
    let mut res = vec![n0];
    for np in 1..=4 {
        if np > 1 {
            let (f, n) = match np {
                2 => ker::<{ PR[1] }>(m, dl, d, l),
                3 => ker::<{ PR[2] }>(m, dl, d, l),
                _ => ker::<{ PR[3] }>(m, dl, d, l)
            };
            if f != f0 { return None; }
            res.push(n);
        }
        if let Some(b) = lift(&res) {
            let mut o = vec![];
            let mut ok = true;
            'v: for v in &b {
                let g = v.iter().fold(0, |a, x| gcd(a, *x));
                let t: Vec<(u32, i64)> = v.iter().enumerate().filter(|x| *x.1 != 0).map(|(i, x)|
                        (i as u32, (*x / g) as i64)).collect();
                if v.iter().any(|x| (*x / g).abs() > 1 << 62) { ok = false; break; }
                for f in dl {
                    let mut s = 0i128;
                    for &(j, c) in &t {
                        let Some(w) = dotp(f, l.t.iter().map(|&(i, a)| (m.at(l.d, i as usize, e, j as usize), a)))
                                else { ok = false; break 'v };
                        let Some(z) = w.checked_mul(c as i128).and_then(|z| s.checked_add(z)) else {
                            ok = false;
                            break 'v
                        };
                        s = z;
                    }
                    if s != 0 { ok = false; break 'v; }
                }
                o.push(Poly { d: e, t });
            }
            if ok { return Some(o); }
        }
    }
    None
}

// 3x3 minors of the Gram matrix of points 0..n-1 (they vanish exactly for planar sets)
pub fn cubics(m: &Mon, n: usize, p: &[u8]) -> Vec<Poly> {
    let k = m.k;
    let g = |i: usize, j: usize| {
        let mut v = vec![0i64; k];
        v[p[ei(0, i)] as usize] += 1;
        v[p[ei(0, j)] as usize] += 1;
        if i != j { v[p[ei(i, j)] as usize] -= 1; }
        v
    };
    let mut tr = vec![];
    for c in 3..n { for b in 2..c { for a in 1..b { tr.push([a, b, c]); } } }
    let mut out = BTreeSet::new();
    for x in 0..tr.len() {
        for y in 0..=x {
            let mut f = vec![0i64; m.n(3)];
            for (s, q) in [(1, [0, 1, 2]), (1, [1, 2, 0]), (1, [2, 0, 1]), (-1, [0, 2, 1]), (-1, [1, 0, 2]),
                    (-1, [2, 1, 0])] {
                let l: Vec<Vec<i64>> = (0..3).map(|t| g(tr[x][t], tr[y][q[t]])).collect();
                for a in 0..k {
                    if l[0][a] != 0 {
                        for b in 0..k {
                            if l[1][b] != 0 {
                                for c in 0..k {
                                    if l[2][c] != 0 {
                                        let mut e = [0u8; 8];
                                        e[a] += 1;
                                        e[b] += 1;
                                        e[c] += 1;
                                        f[m.ix[3][&e]] += s * l[0][a] * l[1][b] * l[2][c];
                                    }
                                }
                            }
                        }
                    }
                }
            }
            if f.iter().any(|c| *c != 0) {
                out.insert(Poly {
                    d: 3,
                    t: f.iter().enumerate().filter(|x| *x.1 != 0).map(|(i, c)| (i as u32, *c)).collect()
                });
            }
        }
    }
    out.into_iter().collect()
}

// forms that do not vanish on a set of the pattern: lengths, differences of lengths, 16 area^2 of triangles
pub fn forms(m: &Mon, n: usize, p: &[u8]) -> Vec<Poly> {
    let mut o = vec![];
    let x = |a: usize| {
        let mut e = [0u8; 8];
        e[a] = 1;
        m.ix[1][&e] as u32
    };
    for a in 0..m.k { o.push(Poly { d: 1, t: vec![(x(a), 1)] }); }
    for a in 0..m.k { for b in 0..a { o.push(Poly { d: 1, t: vec![(x(a), 1), (x(b), -1)] }); } }
    let mut seen = BTreeSet::new();
    for c in 2..n {
        for b in 1..c {
            for a in 0..b {
                let mut t = [p[ei(a, b)], p[ei(a, c)], p[ei(b, c)]];
                t.sort();
                if t[0] == t[2] || !seen.insert(t) { continue; }
                let mut f: BTreeMap<u32, i64> = BTreeMap::new();
                for i in 0..3 {
                    for j in 0..3 {
                        let mut e = [0u8; 8];
                        e[t[i] as usize] += 1;
                        e[t[j] as usize] += 1;
                        *f.entry(m.ix[2][&e] as u32).or_insert(0) += if i == j { -1 } else { 1 };
                    }
                }
                o.push(Poly { d: 2, t: f.into_iter().filter(|x| x.1 != 0).collect() });
            }
        }
    }
    o
}

// a pattern of 5 points that is not refuted, with saturated equations; Look: labelled pattern -> class and colours
pub struct Class { pub code: u64, pub k: usize, pub gens: Vec<Poly> }
pub type Look = HashMap<u64, (u32, E), std::hash::BuildHasherDefault<H>>;

// equations of a pattern, saturated by the forms; None = no such set
pub fn saturate(m: &Mon, n: usize, p: &[u8], dm: usize) -> Option<Vec<Poly>> {
    saturate_from(m, cubics(m, n, p), &forms(m, n, p), dm).expect("no lift")
}

pub fn saturate_from(m: &Mon, mut gens: Vec<Poly>, fs: &[Poly], dm: usize) -> Result<Option<Vec<Poly>>, ()> {
    const Q: u64 = PR[0];
    'again: loop {
        let id = ideal::<Q>(m, &gens, dm);
        if id.iter().any(|s| s.full()) { return Ok(None); }
        for d in 1..=dm {
            if id[d].rows.is_empty() { continue; }
            let dl = dual(m, &gens, d).ok_or(())?;
            for l in fs {
                if l.d > d { continue; }
                let mut sp = id[d - l.d].clone();
                let mut grew = false;
                for h in colon(m, &dl, d, l).ok_or(())? {
                    if h.d == 0 { return Ok(None); }
                    let mut w = vec![0u64; sp.n];
                    for &(i, c) in &h.t { w[i as usize] = modp(c, Q); }
                    if sp.add(w) { gens.push(h); grew = true; }
                }
                if grew { gens = minimal(m, gens, dm); continue 'again; }
            }
        }
        return Ok(Some(gens));
    }
}

fn minimal(m: &Mon, mut gens: Vec<Poly>, _dm: usize) -> Vec<Poly> {
    gens.sort_by_key(|g| (g.d, g.t.iter().map(|x| x.1.unsigned_abs()).max(), g.t.len()));
    let mut o: Vec<Poly> = vec![];
    for d in 1..=gens.last().map_or(0, |g| g.d) {
        let mut id = ideal::<{ PR[0] }>(m, &o, d);
        for g in gens.iter().filter(|g| g.d == d) {
            let mut w = vec![0u64; m.n(d)];
            for &(i, c) in &g.t { w[i as usize] = modp(c, PR[0]); }
            if id[d].add(w) { o.push(g.clone()); }
        }
    }
    o
}

pub fn level5(mons: &[Mon], dmax: u8, nt: usize) -> (HashMap<usize, Set>, Vec<Class>, Look) {
    let mut tb: HashMap<usize, Set> = HashMap::new();
    let tri = vec![code([0u8, 0, 0].into_iter()), code([0u8, 0, 1].into_iter()), code([0u8, 1, 2].into_iter())];
    let l4: Vec<u64> = extend(4, tri, &tb, dmax, nt).into_iter().filter(|c| decode(*c, 4).iter().any(|x| *x > 0)).collect();
    tb.insert(4, all_codes(&l4, 4));
    let c5 = extend(5, l4, &tb, dmax, nt);
    let nc = c5.len();
    let r = par(c5, nt, |&c| {
        let p = decode(c, 5);
        let k = *p.iter().max().unwrap() as usize + 1;
        (k, saturate(&mons[k], 5, &p, 4))
    });
    let cls: Vec<Class> = r.into_iter().filter_map(|(c, (k, g))| g.map(|gens| Class { code: c, k, gens })).collect();
    println!("5 points, at most 6 distances: {nc} candidates, {} patterns kept", cls.len());
    let l5: Vec<u64> = cls.iter().map(|c| c.code).collect();
    tb.insert(5, all_codes(&l5, 5));
    let mut look: Look = HashMap::default();
    for (i, c) in cls.iter().enumerate() {
        let p = decode(c.code, 5);
        for q in &perms(5) {
            let (cc, col) = relabel(&p, q);
            let mut mp = [9u8; 8];
            for (t, x) in col.iter().enumerate() { mp[t] = *x; }
            look.insert(cc, (i as u32, mp));
        }
    }
    (tb, cls, look)
}

pub fn relabel(p: &[u8], q: &[usize]) -> (u64, Vec<u8>) {
    let mut seen = [9u8; 16];
    let mut col = vec![];
    let mut cc = 1u64;
    for j in 1..q.len() {
        for t in 0..j {
            let x = p[ei(q[t], q[j])];
            if seen[x as usize] == 9 { seen[x as usize] = col.len() as u8; col.push(x); }
            cc = cc << 3 | seen[x as usize] as u64;
        }
    }
    (cc, col)
}

// equations of a pattern: those of its 5-point subsets
pub fn gather(mons: &[Mon], n: usize, p: &[u8], cls: &[Class], look: &Look) -> (usize, Vec<Poly>) {
    let k = *p.iter().max().unwrap() as usize + 1;
    let m = &mons[k];
    let mut o = BTreeSet::new();
    let mut subs = BTreeSet::new();
    for q in subsets(n, 5) {
        let (cc, col) = relabel(p, &q);
        let Some((i, mp)) = (if col.len() > 6 { None } else { look.get(&cc) }) else {
            let mut r = vec![];
            for j in 1..5 { for t in 0..j { r.push(p[ei(q[t], q[j])]); } }
            o.extend(cubics(m, 5, &r));
            continue
        };
        let cl = &cls[*i as usize];
        let mut to = vec![0u8; cl.k];
        for (t, x) in col.iter().enumerate() { to[mp[t] as usize] = *x; }
        if !subs.insert((*i, to.clone())) { continue; }
        let mk = &mons[cl.k];
        for g in &cl.gens {
            let mut t: Vec<(u32, i64)> = g.t.iter().map(|&(i, c)| {
                let mut e = [0u8; 8];
                for z in 0..cl.k { e[to[z] as usize] += mk.m[g.d][i as usize][z]; }
                (m.ix[g.d][&e] as u32, c)
            }).collect();
            t.sort();
            if t[0].1 < 0 { for x in &mut t { x.1 = -x.1; } }
            o.insert(Poly { d: g.d, t });
        }
    }
    (k, o.into_iter().collect())
}

// Rank: every monomial of some degree is in the ideal.  Cert: a product l of forms that do not vanish, times every monomial
// of some degree, is in the ideal.  Both exclude a set with this pattern.  The search for l is modulo a prime, its check exact.
pub enum Verdict { Rank, Cert, Keep }

pub fn refute(m: &Mon, n: usize, p: &[u8], gens: &[Poly]) -> Verdict {
    const Q: u64 = PR[0];
    let dt = 5;
    for d in 2..dt { if ideal::<Q>(m, gens, d)[d].full() { return Verdict::Rank; } }
    let id = ideal::<Q>(m, gens, dt);
    if id[dt].full() { return Verdict::Rank; }
    let h: Vec<usize> = id.iter().map(|s| s.n - s.rows.len()).collect();
    let fs = forms(m, n, p);
    let d0 = (2..=dt).find(|d| h[*d] == h[*d - 1]).unwrap_or(dt);
    'd: for d in d0.max(3)..=dt {
        let (_, mut f) = id[d].null();
        let mut e = d;
        let mut l: Vec<Poly> = vec![];
        while !f.is_empty() {
            let mut best: Option<(usize, usize, Vec<Vec<u64>>)> = None;
            for (i, q) in fs.iter().enumerate() {
                if q.d > e { continue; }
                let mut s = Sp::<Q>::new(m.n(e - q.d));
                let mut keep = vec![];
                for v in &f { let w = contract_mod(m, v, e, q, Q); if s.add(w.clone()) { keep.push(w); } }
                if best.as_ref().map_or(true, |b| keep.len() < b.0) {
                    let z = keep.is_empty();
                    best = Some((keep.len(), i, keep));
                    if z { break; }
                }
            }
            let Some((r, i, g)) = best else { continue 'd };
            if r == f.len() { continue 'd; }
            f = g;
            e -= fs[i].d;
            l.push(fs[i].clone());
        }
        // exact check: every functional that kills the ideal in degree d kills (product of l) * (everything)
        let Some(dl) = dual(m, gens, d) else { continue };
        let mut pr: BTreeMap<E, i64> = BTreeMap::from([([0u8; 8], 1)]);
        for q in &l {
            let mut nx = BTreeMap::new();
            for (a, c) in &pr {
                for &(i, b) in &q.t {
                    let mut y = *a;
                    for t in 0..m.k { y[t] += m.m[q.d][i as usize][t]; }
                    let z = nx.entry(y).or_insert(0i64);
                    *z = c.checked_mul(b).and_then(|x| z.checked_add(x)).unwrap();
                }
            }
            pr = nx;
        }
        let t: Vec<(usize, i64)> = pr.iter().filter(|x| *x.1 != 0).map(|(y, c)| (m.ix[d - e][y], *c)).collect();
        if dl.iter().all(|v| (0..m.n(e)).all(|j| dotp(v, t.iter().map(|&(i, c)| (m.at(d - e, i, e, j), c))) ==
                Some(0))) { return Verdict::Cert; }
    }
    Verdict::Keep
}

// all ways to add a point to a labelled pattern with at most dmax lengths, none of whose subsets is excluded by the tables
pub fn add_point(n: usize, pat: &[u8], tb: &HashMap<usize, Set>, dmax: u8) -> Vec<Vec<u8>> {
    let mut p = pat.to_vec();
    p.resize(ne(n + 1), 0);
    let k = *pat.iter().max().unwrap() + 1;
    let mut out = vec![];
    let subs: Vec<Vec<Vec<usize>>> = (0..n).map(|t| {
        let mut v = vec![];
        for r in 3..=6usize {
            for s in subsets(t, r - 1) {
                let mut s = s;
                s.push(t);
                s.push(n);
                if s.len() <= 7 { v.push(s); }
            }
        }
        v.sort_by_key(|s| s.len());
        v
    }).collect();
    fn go(t: usize, n: usize, k: u8, p: &mut Vec<u8>, tb: &HashMap<usize, Set>, dmax: u8, subs: &[Vec<Vec<usize>>],
            out: &mut Vec<Vec<u8>>) {
        if t == n { out.push(p.clone()); return; }
        for c in 0..=k.min(dmax - 1) {
            p[ei(t, n)] = c;
            let bad = (0..t).any(|a| {
                let ca = p[ei(a, n)];
                let o = (0..n).filter(|&z| z != a && z != t);
                o.clone().filter(|&z| p[ei(z, a)] == ca && p[ei(z, t)] == c).count() >= 2 || ca == c && o.filter(|&z|
                        p[ei(z, a)] == p[ei(z, t)]).count() >= 2
            });
            if bad { continue; }
            if subs[t].iter().any(|q| {
                let (cc, col) = relabel(p, q);
                col.len() <= 6 && tb.get(&q.len()).map_or(false, |s| !s.contains(&cc))
            }) { continue; }
            go(t + 1, n, k.max(c + 1), p, tb, dmax, subs, out);
        }
    }
    go(0, n, k, &mut p, tb, dmax, &subs, &mut out);
    out
}

// the same with fewer exact steps: only forms that lower the rank modulo P are used, in the lowest degree where the count is stable
pub fn saturate_fast(m: &Mon, mut gens: Vec<Poly>, fs: &[Poly], dm: usize) -> Result<Option<Vec<Poly>>, ()> {
    const Q: u64 = PR[0];
    loop {
        let id = ideal::<Q>(m, &gens, dm);
        if id.iter().any(|s| s.full()) { return Ok(None); }
        let h: Vec<usize> = id.iter().map(|s| s.n - s.rows.len()).collect();
        let d0 = (2..=dm).find(|d| h[*d] == h[*d - 1]).unwrap_or(dm);
        let mut found = false;
        for d in d0..=dm {
            let (_, f) = id[d].null();
            let mut best = (0usize, 0usize);
            for (i, l) in fs.iter().enumerate() {
                if l.d > d { continue; }
                let mut s = Sp::<Q>::new(m.n(d - l.d));
                let mut r = 0;
                for v in &f { if s.add(contract_mod(m, v, d, l, Q)) { r += 1; } }
                let gain = h[d - l.d].saturating_sub(r);
                if gain > best.0 { best = (gain, i); }
            }
            if best.0 == 0 { continue; }
            let dl = dual(m, &gens, d).ok_or(())?;
            for q in colon(m, &dl, d, &fs[best.1]).ok_or(())? { if q.d == 0 { return Ok(None); } gens.push(q); }
            gens = minimal(m, gens, dm);
            found = true;
            break;
        }
        if !found { return Ok(Some(gens)); }
    }
}

pub fn hilbert(m: &Mon, gens: &[Poly], d: usize) -> Vec<usize> {
    ideal::<{ PR[0] }>(m, gens, d).iter().map(|s| s.n - s.rows.len()).collect()
}

// Several points outside a labelled seed t (nt points).  u: the label vectors on t that a further point may have, new lengths
// numbered from kt on.  All ways to add a point to p, a pattern on n >= nt points that starts with t.
pub fn add_known(nt: usize, kt: u8, n: usize, p: &[u8], u: &[Vec<u8>], tb: &HashMap<usize, Set>, dmax: u8) ->
        Vec<Vec<u8>> {
    let kp = *p.iter().max().unwrap() + 1;
    let mut out = BTreeSet::new();
    let mut q = p.to_vec();
    q.resize(ne(n + 1), 0);
    let subs: Vec<Vec<Vec<usize>>> = (0..n).map(|t| {
        let mut v = vec![];
        for r in 3..=6usize {
            for s in subsets(t, r - 1) {
                let mut s = s;
                s.push(t);
                s.push(n);
                if s.len() <= 7 { v.push(s); }
            }
        }
        v.sort_by_key(|s| s.len());
        v
    }).collect();
    fn go(t: usize, n: usize, nt: usize, kt: u8, k: u8, w: &[u8], mp: &mut [u8; 8], q: &mut Vec<u8>, tb: &HashMap<usize,
            Set>, dmax: u8, subs: &[Vec<Vec<usize>>], out: &mut BTreeSet<Vec<u8>>) {
        if t == n { out.insert(q.clone()); return; }
        let ch: Vec<u8> = if t < nt {
            let c = w[t];
            if c < kt { vec![c] } else {
                let z = mp[(c - kt) as usize];
                if z != 99 { vec![z] } else { (kt..=k.min(dmax - 1)).filter(|c| !mp.contains(c)).collect() }
            }
        } else { (0..=k.min(dmax - 1)).collect() };
        for c in ch {
            q[ei(t, n)] = c;
            let old = *mp;
            if t < nt && w[t] >= kt { mp[(w[t] - kt) as usize] = c; }
            let bad = (0..t).any(|a| {
                let ca = q[ei(a, n)];
                let o = (0..n).filter(|&z| z != a && z != t);
                o.clone().filter(|&z| q[ei(z, a)] == ca && q[ei(z, t)] == c).count() >= 2 || ca == c && o.filter(|&z|
                        q[ei(z, a)] == q[ei(z, t)]).count() >= 2
            });
            if !bad && !subs[t].iter().any(|s| {
                let (cc, col) = relabel(q, s);
                col.len() <= 6 && tb.get(&s.len()).map_or(false, |x| !x.contains(&cc))
            }) { go(t + 1, n, nt, kt, k.max(c + 1), w, mp, q, tb, dmax, subs, out); }
            *mp = old;
        }
    }
    for w in u { go(0, n, nt, kt, kp, w, &mut [99; 8], &mut q, tb, dmax, &subs, &mut out); }
    out.into_iter().collect()
}

// labels renumbered by first appearance in the given order of the points
pub fn normal(p: &[u8], q: &[usize]) -> Vec<u8> {
    let mut seen = [99u8; 16];
    let mut k = 0;
    let mut o = vec![];
    for j in 1..q.len() {
        for t in 0..j {
            let x = p[ei(q[t], q[j])] as usize;
            if seen[x] == 99 { seen[x] = k; k += 1; }
            o.push(seen[x]);
        }
    }
    o
}
