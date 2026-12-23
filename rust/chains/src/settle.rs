// Deciding patterns: algebra, enclosures, then the chain of sets.
use crate::{algebra::*, extend, interval::I, patterns::*, subdivide, tab::*, zeros};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::io::Write;
use std::time::Instant;
pub type Boxes = Vec<Vec<I>>;

// The chain of sets (number of lengths, number of points) for a set of N points; environment variable N, default 24
pub fn chain_sets() -> [(usize, usize); 4] {
    match std::env::var("N").as_deref() {
        Err(_) | Ok("24") => [(8, 9), (9, 12), (10, 16), (11, 24)],
        Ok("22") => [(7, 9), (8, 12), (9, 16), (10, 22)],
        Ok("20") => [(6, 7), (7, 10), (8, 14), (9, 20)],
        // controls: sets that exist (only the last entry is used)
        Ok("15") => [(6, 7), (6, 7), (6, 7), (7, 15)],
        Ok("14") => [(6, 7), (6, 7), (6, 7), (7, 14)],
        _ => panic!("N")
    }
}

// at most two points at given distances from two points, at most two on a bisector; for every pair
pub fn rules(p: &[u8], n: usize) -> bool {
    for b in 1..n {
        for a in 0..b {
            let mut eq = 0;
            let mut l = [0u16; 16];
            let mut m = 0;
            for z in 0..n {
                if z == a || z == b { continue; }
                let (c, d) = (p[ei(z, a)], p[ei(z, b)]);
                if c == d { eq += 1; if eq > 2 { return false; } }
                let k = (c as u16) << 8 | d as u16;
                if l[..m].iter().filter(|x| **x == k).count() >= 2 { return false; }
                l[m] = k;
                m += 1;
            }
        }
    }
    true
}

pub struct Ctx {
    pub mons: Vec<Mon>,
    pub tb: HashMap<usize,
    Set>,
    pub cls: Vec<Class>,
    pub look: Look,
    pub e3: HashSet<u64>,
    pub e2: HashSet<u64>,
    pub nt: usize,
    pub t0: Instant,
    pub ph: Vec<(usize, usize)>
}

pub fn settle(c: &Ctx, n: usize, p: &[u8]) -> (String, Option<Boxes>) {
    let gone = |s: &str| (s.to_string(), None);
    let (k, g) = gather(&c.mons, n, p, &c.cls, &c.look);
    let m = &c.mons[k];
    match refute(m, n, p, &g) {
        Verdict::Rank => return gone("no such set (rank)"),
        Verdict::Cert => return gone("no such set (certificate)"),
        _ => {}
    }
    let g = match saturate_fast(m, g, &forms(m, n, p), 4) {
        Err(_) => return (format!("open: k={k} not lifted"), Some(vec![])),
        Ok(None) => return gone("no such set (saturation)"),
        Ok(Some(g)) => g
    };
    let h = hilbert(m, &g, 5);
    if h[5] != h[4] { return (format!("open: k={k} flexible"), Some(vec![])); }
    let Some(z) = zeros::points(m, &g, n, p).or_else(|| subdivide::subdivide(m, &g, n, p, 1e-6, 300_000)) else {
        return (format!("open: k={k} zeros not separated"), Some(vec![]))
    };
    if z.is_empty() { return gone("no such set (no real point)"); }
    if z.iter().any(|b| (0..k).any(|i| (0..i).any(|j| b[i].hits(b[j])))) {
        return (format!("open: k={k} lengths not separated"), Some(vec![]));
    }
    let ok = |p: &[u8], n: usize, l: usize| match l {
        4 => subs_ok(p, n, &c.e3),
        3 => subs_ok(p, n, &c.e2),
        _ => true
    };
    let mut why = String::new();
    let mut fuel = 3000;
    let z: Boxes = z.into_iter().filter(|x| !extend::chain(n, p, x, &c.ph, &ok, &mut fuel, &mut why)).collect();
    if z.is_empty() { gone("finitely many sets, not in a chain") } else {
        (format!("open: k={k} chain, {}", why.split(' ').next().unwrap()), Some(z))
    }
}

pub fn run(c: &Ctx, n: usize, v: BTreeSet<Vec<u8>>) -> HashMap<Vec<u8>, Boxes> {
    let tot = v.len();
    let r = par(v.into_iter().collect(), c.nt, |p| settle(c, n, p));
    let mut st: BTreeMap<String, usize> = BTreeMap::new();
    let mut open = HashMap::new();
    for (p, (s, z)) in r { *st.entry(s).or_insert(0) += 1; if let Some(z) = z { open.insert(p, z); } }
    println!("{n} points: {tot} patterns {:.0?}", c.t0.elapsed());
    for (k, v) in st { println!("   {v:8} {k}"); }
    std::io::stdout().flush().unwrap();
    open
}

// All sets with the pattern p whose points o have the lengths x (numbered as in normal(p, o)); None: not completed.
pub fn complete(n: usize, p: &[u8], o: &[usize], x: &[I]) -> Option<Vec<(Vec<u8>, Vec<I>)>> {
    let k = *p.iter().max().unwrap() as usize + 1;
    let c = normal(p, o);
    let mut len = vec![None; k];
    let mut sets = vec![];
    for j in 1..o.len() { for i in 0..j { len[p[ei(o[i], o[j])] as usize] = Some(x[c[ei(i, j)] as usize]); } }
    let mut st = vec![(o.to_vec(), extend::place(o.len(), &c, x)?, len)];
    while let Some((o, pl, len)) = st.pop() {
        if o.len() == n {
            let q = normal(p, &o);
            let mut y = vec![None; k];
            for j in 1..n { for i in 0..j { y[q[ei(i, j)] as usize] = len[p[ei(o[i], o[j])] as usize]; } }
            sets.push((q, y.into_iter().map(|t| t.unwrap()).collect()));
            continue;
        }
        let v = (0..n).filter(|v| !o.contains(v)).max_by_key(|v| o.iter().filter(|w| len[p[ei(*v, **w)] as usize].is_some()).count()).unwrap();
        let lab: Vec<usize> = o.iter().map(|w| p[ei(v, *w)] as usize).collect();
        for (q, l) in extend::attach(&pl, &lab, &len)? {
            let mut o2 = o.clone();
            o2.push(v);
            let mut p2 = pl.clone();
            p2.push(q);
            st.push((o2, p2, l));
        }
    }
    Some(sets)
}

// Sets with the pattern p, from 6 of its points that are known.  `known` gives the enclosures of a canonical 6-point pattern
// (Some(None): possible, but not known).  Unknown: no such 6 points.
pub enum Geom { Unknown, Sets(Vec<(Vec<u8>, Vec<I>)>), Open(&'static str) }

pub fn geom(n: usize, p: &[u8], subs: &[Vec<usize>], known: &dyn Fn(&[u8]) -> Option<(u64, Option<Boxes>)>) ->
        Geom {
    let mut start: Vec<(usize, i32, Vec<usize>, u64, Boxes)> = vec![];
    for s in subs {
        let r = normal(p, s);
        let k = *r.iter().max().unwrap() as usize + 1;
        if k > CM { continue; }
        let Some((c, z)) = known(&r) else { return Geom::Sets(vec![]) };
        if let Some(z) = z { start.push((z.len(), -(k as i32), s.clone(), c, z)); }
    }
    if start.is_empty() { return Geom::Unknown; }
    start.sort_by_key(|s| (s.0, s.1));
    // any start will do; some meet a point with fewer than two known lengths
    's: for (_, _, s, c, z) in start.iter().take(200) {
        let r = normal(p, s);
        let q = perms6().iter().find(|q| perm_code(&r, q) == *c).unwrap();
        let o: Vec<usize> = q.iter().map(|i| s[*i]).collect();
        let mut sets = vec![];
        for x in z { let Some(v) = complete(n, p, &o, x) else { continue 's }; sets.extend(v); }
        return Geom::Sets(sets);
    }
    Geom::Open("not completed")
}

// The sets with a pattern of at most 9 lengths, by algebra on the whole pattern.
pub fn algebra_sets(mons: &[Mon], n: usize, p: &[u8], cls: &[Class], look: &Look) -> Result<Boxes, &'static str> {
    let (k, g) = gather(mons, n, p, cls, look);
    let m = &mons[k];
    // degree 4 first; degree 5 is slow and only needed when this does not settle the pattern
    if let Verdict::Rank | Verdict::Cert = refute_to(m, n, p, &g, 4) { return Ok(vec![]); }
    let last = |w| if let Verdict::Rank | Verdict::Cert = refute(m, n, p, &g) { Ok(vec![]) } else { Err(w) };
    let g = match saturate_fast(m, g.clone(), &forms(m, n, p), 4) {
        Err(_) => return last("not lifted"),
        Ok(None) => return Ok(vec![]),
        Ok(Some(g)) => g
    };
    let h = hilbert(m, &g, 5);
    if h[5] != h[4] { return last("flexible"); }
    zeros::points(m, &g, n, p).or_else(|| subdivide::subdivide(m, &g, n, p, 1e-6, 300_000)).ok_or("zeros")
}

// Quick form of the rank test: do the equations of degree 3 of the 5-point subsets with at most CM lengths, modulo a prime, span all
// cubic forms?  Then every product of three lengths is 0 and there is no such set.  Stops as soon as the rank is full.
pub struct Quick { rows: Vec<Vec<Vec<([u8; 3], u64)>>>, ix: Vec<Vec<u16>> }

impl Quick {
    pub fn new(c_mons: &[Mon], cls: &[Class]) -> Quick {
        const P: u64 = PR[0];
        let tri = |e: &E, k: usize| -> [u8; 3] {
            let mut r = [0u8; 3];
            let mut z = 0;
            for a in 0..k { for _ in 0..e[a] { r[z] = a as u8; z += 1; } }
            r
        };
        // reduced echelon form (few non-zero entries): x_j - sum of b_f[j] x_f over the free columns f
        let rows = cls.iter().map(|c| {
            let m = &c_mons[c.k];
            let id = ideal::<P>(m, &c.gens, 3);
            let (free, b) = id[3].null();
            id[3].piv.iter().map(|&j| {
                let mut r = vec![(tri(&m.m[3][j], c.k), 1u64)];
                for (f, v) in free.iter().zip(&b) {
                    if v[j] != 0 { r.push((tri(&m.m[3][*f], c.k), P - v[j])); }
                }
                r
            }).collect()
        }).collect();
        // number of the monomial x_a x_b x_c, by k and a + 16 b + 256 c in any order
        let ix = (0..=KM).map(|k| {
            let mut v = vec![0u16; 4096];
            let mut n = 0;
            for c in 0..k {
                for b in 0..=c {
                    for a in 0..=b {
                        for (x, y, z) in [(a, b, c), (a, c, b), (b, a, c), (b, c, a), (c, a, b), (c, b, a)] {
                            v[x + 16 * y + 256 * z] = n;
                        }
                        n += 1;
                    }
                }
            }
            v
        }).collect();
        Quick { rows, ix }
    }
    pub fn rows(&self, i: usize) -> &Vec<Vec<([u8; 3], u64)>> { &self.rows[i] }
    pub fn ix(&self, k: usize, a: u8, b: u8, c: u8) -> usize {
        self.ix[k][a as usize + 16 * b as usize + 256 * c as usize] as usize
    }
    // The equations of one 5-point pattern in the ring with k colours, seen through nf (row j: the r coordinates of the monomial j).
    // f gets each of them that is not 0 and may stop with false.  Too many lengths: no equations; None: the pattern is not in the list.
    pub fn five(&self, k: usize, p: &[u8], look: &Look, nf: &[u32], r: usize, f: &mut dyn FnMut(&[u64]) -> bool)
            -> Option<()> {
        const P: u64 = PR[0];
        let (mut mm, mut z) = ([99u8; 16], 0u8);
        let mut to = [0u8; 16];
        let mut cc = 1u64;
        for x in &p[..10] {
            if mm[*x as usize] == 99 {
                mm[*x as usize] = z;
                to[z as usize] = *x;
                z += 1;
            }
            cc = cc << 4 | mm[*x as usize] as u64;
        }
        if z as usize > CM { return Some(()); }
        let (i, mp) = look.get(&cc)?;
        let mut g = [0u8; 16];
        for t in 0..z as usize { g[mp[t] as usize] = to[t]; }
        let mut w = vec![0u64; r];
        for row in &self.rows[*i as usize] {
            w.fill(0);
            for (z, (e, a)) in row.iter().enumerate() {
                let j = self.ix(k, g[e[0] as usize], g[e[1] as usize], g[e[2] as usize]);
                for (x, y) in w.iter_mut().zip(&nf[j * r..j * r + r]) { *x += a * *y as u64; }
                if z % 128 == 127 { for x in &mut w { *x %= P; } }
            }
            let mut any = 0;
            for x in &mut w { *x %= P; any |= *x; }
            if any != 0 && !f(&w) { break; }
        }
        Some(())
    }
    // the span itself, for a pattern in k colours (some may be unused); None: a 5-point subset is not in the list
    pub fn span(&self, k: usize, p: &[u8], sub5: &[Vec<usize>], look: &Look) -> Option<Sp<{ PR[0] }>> {
        let mut s = Sp::new(k * (k + 1) * (k + 2) / 6);
        for q in sub5 {
            let (mut mm, mut z) = ([99u8; 16], 0u8);
            let mut to = [0u8; 16];
            let mut cc = 1u64;
            for j in 1..5 {
                for t in 0..j {
                    let x = p[ei(q[t], q[j])];
                    if mm[x as usize] == 99 {
                        mm[x as usize] = z;
                        to[z as usize] = x;
                        z += 1;
                    }
                    cc = cc << 4 | mm[x as usize] as u64;
                }
            }
            if z as usize > CM { continue; }
            let (i, mp) = look.get(&cc)?;
            let mut g = [0u8; 16];
            for t in 0..z as usize { g[mp[t] as usize] = to[t]; }
            for r in &self.rows[*i as usize] {
                let mut w = vec![0u64; s.n];
                for (e, c) in r { w[self.ix(k, g[e[0] as usize], g[e[1] as usize], g[e[2] as usize])] += c; }
                s.add(w);
            }
        }
        Some(s)
    }
    pub fn none(&self, n: usize, p: &[u8], sub5: &[Vec<usize>], look: &Look) -> bool {
        const P: u64 = PR[0];
        let _ = n;
        let k = *p.iter().max().unwrap() as usize + 1;
        let ix = &self.ix[k];
        let mut s = Sp::<P>::new(k * (k + 1) * (k + 2) / 6);
        for q in sub5 {
            let (mut mm, mut z) = ([99u8; 16], 0u8);
            let mut to = [0u8; 16];
            let mut cc = 1u64;
            for j in 1..5 {
                for t in 0..j {
                    let x = p[ei(q[t], q[j])];
                    if mm[x as usize] == 99 {
                        mm[x as usize] = z;
                        to[z as usize] = x;
                        z += 1;
                    }
                    cc = cc << 4 | mm[x as usize] as u64;
                }
            }
            if z as usize > CM { continue; }
            // a 5-point pattern that is not in the list is excluded by itself
            let Some((i, mp)) = look.get(&cc) else { return true };
            let mut g = [0u8; 16];
            for t in 0..z as usize { g[mp[t] as usize] = to[t]; }
            for r in &self.rows[*i as usize] {
                let mut w = vec![0u64; s.n];
                for (e, c) in r {
                    w[ix[g[e[0] as usize] as usize + 16 * g[e[1] as usize] as usize + 256 * g[e[2] as usize] as
                            usize] as usize] += c;
                }
                s.add(w);
                if s.full() { return true; }
            }
        }
        false
    }
}
