// The rank test of `settle::Quick` for a fixed set of 6 points and one or two more, with the work shared: the equations of the 6 points
// are eliminated once; every other 5-point subset is reduced to the cubic monomials that are left (few), once for its labels.
// The span is the same as in `Quick::none`, so the answers are the same.
use crate::{algebra::*, patterns::*, settle::Quick};
use std::collections::HashMap;
use std::rc::Rc;
use std::sync::OnceLock;
const P: u64 = PR[0];
type S = Sp<P>;
pub type Rows = Option<Vec<Vec<u32>>>;
#[derive(Default)]
pub struct Mem(HashMap<u64, Rc<Rows>>, usize, Vec<Option<([u8; 5], Option<One>)>>, Vec<Option<([u8; 5], Vec<u32>)>>);

// nul: a basis of the vectors orthogonal to all equations so far; rows: independent equations that span them.  Empty nul: full rank.
#[derive(Clone)]
pub struct One { nul: Vec<Vec<u32>>, rows: Vec<Vec<u32>> }

fn dot(v: &[u32], w: &[u32]) -> u64 {
    v.chunks(128).zip(w.chunks(128)).map(|(a, b)| a.iter().zip(b).map(|(x, y)| *x as u64 * *y as u64).sum::<u64>()
            % P).sum::<u64>() % P
}

impl One {
    fn new(c: usize) -> One {
        One {
            nul: (0..c).map(|i| {
                let mut v = vec![0; c];
                v[i] = 1;
                v
            }).collect(),
            rows: vec![]
        }
    }
    // one more equation; false: it follows from the others
    fn cut(&mut self, w: &[u32]) -> bool {
        let dot = |v: &[u32]| dot(v, w);
        let Some((i, d)) = self.nul.iter().enumerate().map(|(i, v)| (i, dot(v))).find(|x| x.1 != 0) else {
            return false
        };
        let u = self.nul.swap_remove(i);
        let c = inv(d);
        for v in &mut self.nul {
            let e = dot(v);
            if e != 0 {
                let f = P - e * c % P;
                for (a, b) in v.iter_mut().zip(&u) { *a = ((*a as u64 + f * *b as u64) % P) as u32; }
            }
        }
        true
    }
}

fn inv(a: u64) -> u64 {
    let (mut r, mut b, mut e) = (1, a % P, P - 2);
    while e > 0 {
        if e & 1 == 1 { r = r * b % P; }
        b = b * b % P;
        e >>= 1;
    }
    r
}

pub struct Proj<'a> {
    q: &'a Quick,
    look: &'a Look,
    p: &'a [u8],
    sub3: Vec<Vec<usize>>,
    sub4: Vec<Vec<usize>>,
    base: Vec<Option<(usize, Vec<u32>)>>
}

const MOST: usize = 12_000_000;  // numbers kept by one thread

impl<'a> Proj<'a> {
    // p: 6 points; ring with k colours for k = 0..=dm
    pub fn new(q: &'a Quick, look: &'a Look, p: &'a [u8], dm: usize) -> Self {
        let k0 = *p.iter().max().unwrap() as usize + 1;
        let sub = subsets(6, 5);
        // for every k: the number of cubic monomials that are left, and every cubic monomial as a combination of them
        let base = (0..=dm).map(|k| if k < k0 { None } else {
            q.span(k, p, &sub, look).map(|s| {
                let (free, b) = s.null();
                (free.len(), (0..s.n).flat_map(|j| b.iter().map(move |v| v[j] as u32)).collect())
            })
        }).collect();
        Proj {
            q,
            look,
            p,
            sub3: subsets(6, 3),
            sub4: {
                let mut v = subsets(6, 4);
                v.sort_by_key(|u| u[3]);
                v
            },
            base
        }
    }
    // the equations of one 5-point subset, reduced
    fn rows(&self, k: usize, five: &[u8]) -> Rows {
        let (c, nf) = self.base[k].as_ref()?;
        let mut s = S::new(*c);
        self.q.five(k, five, self.look, nf, *c, &mut |w| { s.add(w.to_vec()); !s.full() })?;
        Some(s.rows)
    }
    fn get(&self, key: u64, k: usize, five: &dyn Fn() -> [u8; 10], mem: &mut Mem) -> Rc<Rows> {
        if let Some(r) = mem.0.get(&key) { return r.clone(); }
        if mem.1 > MOST { mem.0.clear(); mem.1 = 0; }
        let r = Rc::new(self.rows(k, &five()));
        mem.1 += 8 + r.as_ref().as_ref().map_or(0, |v| v.iter().map(|x| x.len() + 8).sum());
        mem.0.insert(key, r.clone());
        r
    }
    // the 4-subset number t of the 6 points with the new point x
    fn four(&self, k: usize, x: &[u8; 6], t: usize, mem: &mut Mem) -> Rc<Rows> {
        let u = &self.sub4[t];
        let key = u.iter().fold((t as u64) << 4 | k as u64, |a, i| a << 3 | x[*i] as u64) << 1;
        self.get(key, k, &|| {
            let mut f = [0u8; 10];
            for j in 1..4 { for i in 0..j { f[ei(i, j)] = self.p[ei(u[i], u[j])]; } }
            for i in 0..4 { f[ei(i, 4)] = x[u[i]]; }
            f
        }, mem)
    }
    // the subsets without the last point: the same for all points with the same first five labels
    fn first(&self, k: usize, x: &[u8; 6], mem: &mut Mem) -> Option<One> {
        let c = self.base[k].as_ref()?.0;
        if c == 0 { return None; }
        let five: [u8; 5] = x[..5].try_into().unwrap();
        if mem.2.len() <= k { mem.2.resize_with(k + 1, || None); }
        if mem.2[k].as_ref().map_or(true, |p| p.0 != five) {
            let r = self.start(k, x, c, mem);
            mem.2[k] = Some((five, r));
        }
        mem.2[k].as_ref().unwrap().1.clone()
    }
    fn start(&self, k: usize, x: &[u8; 6], c: usize, mem: &mut Mem) -> Option<One> {
        let mut s = S::new(c);
        for t in 0..5 {
            let r = self.four(k, x, t, mem);
            for w in r.as_ref().as_ref()? {
                s.add(w.iter().map(|a| *a as u64).collect());
                if s.full() { return None; }
            }
        }
        Some(One {
            nul: s.null().1.into_iter().map(|v| v.into_iter().map(|a| a as u32).collect()).collect(),
            rows: s.rows
        })
    }
    // the equations with the new point x (labels to the 6 points) and 4 of the 6; None: no such set
    pub fn one(&self, k: usize, x: &[u8; 6], mem: &mut Mem) -> Option<One> {
        let mut s = self.first(k, x, mem)?;
        for t in 5..15 {
            let r = self.four(k, x, t, mem);
            for w in r.as_ref().as_ref()? {
                if s.cut(w) { s.rows.push(w.clone()); if s.nul.is_empty() { return None; } }
            }
        }
        Some(s)
    }
    // the same test, without the equations themselves; made for many points that agree in the first five labels
    pub fn none(&self, k: usize, x: &[u8; 6], mem: &mut Mem) -> bool {
        let five: [u8; 5] = x[..5].try_into().unwrap();
        if mem.3.len() <= k { mem.3.resize_with(k + 1, || None); }
        if mem.3[k].as_ref().map_or(true, |p| p.0 != five) {
            let Some(s) = self.first(k, x, mem) else { mem.3[k] = Some((five, vec![])); return true };
            // the monomials in the coordinates that are left
            let (c, nf) = self.base[k].as_ref().unwrap();
            let nul = &s.nul;
            mem.3[k] = Some((five, nf.chunks(*c).flat_map(|m| nul.iter().map(move |v| dot(m, v) as u32)).collect()));
        }
        let nf = &mem.3[k].as_ref().unwrap().1;
        if nf.is_empty() { return true; }
        let r = nf.len() / (k * (k + 1) * (k + 2) / 6);
        let mut s = One::new(r);
        let mut u32s = vec![0u32; r];
        for u in &self.sub4[5..] {
            let mut f = [0u8; 10];
            for j in 1..4 { for i in 0..j { f[ei(i, j)] = self.p[ei(u[i], u[j])]; } }
            for i in 0..4 { f[ei(i, 4)] = x[u[i]]; }
            if self.q.five(k, &f, self.look, nf, r, &mut |w| {
                for (a, b) in u32s.iter_mut().zip(w) { *a = *b as u32; }
                s.cut(&u32s);
                !s.nul.is_empty()
            }).is_none() || s.nul.is_empty() { return true; }
        }
        false
    }
    // two points x, y at distance e; one[k]: results of `one`, made when needed.  true: no such set
    pub fn none2(&self, x: &[u8; 6], y: &[u8; 6], e: u8, ox: &[OnceLock<Option<One>>], oy: &[OnceLock<Option<One>>],
            mem: &mut Mem) -> bool {
        let k = 1 + *self.p.iter().chain(x).chain(y).max().unwrap().max(&e) as usize;
        if ox[k].get().is_none() { let r = self.one(k, x, mem); let _ = ox[k].set(r); }
        if oy[k].get().is_none() { let r = self.one(k, y, mem); let _ = oy[k].set(r); }
        let (Some(a), Some(b)) = (ox[k].get().unwrap(), oy[k].get().unwrap()) else { return true };
        let (a, b) = if a.nul.len() <= b.nul.len() { (a, b) } else { (b, a) };
        let mut s = One { nul: a.nul.clone(), rows: vec![] };
        for w in &b.rows { if s.cut(w) && s.nul.is_empty() { return true; } }
        for (t, u) in self.sub3.iter().enumerate() {
            let key = (u.iter().fold(u.iter().fold((t as u64) << 4 | k as u64, |a, i| a << 3 | x[*i] as u64), |a,
                    i| a << 3 | y[*i] as u64) << 3 | e as u64) << 1 | 1;
            let r = self.get(key, k, &|| {
                let mut f = [0u8; 10];
                for j in 1..3 { for i in 0..j { f[ei(i, j)] = self.p[ei(u[i], u[j])]; } }
                for i in 0..3 { f[ei(i, 3)] = x[u[i]]; f[ei(i, 4)] = y[u[i]]; }
                f[ei(3, 4)] = e;
                f
            }, mem);
            let Some(r) = r.as_ref() else { return true };
            for w in r { if s.cut(w) && s.nul.is_empty() { return true; } }
        }
        false
    }
}
