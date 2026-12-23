// Usage: spread_sets <seconds> <seed> <threads>. See NEIGHBOURS_1082.md, section 5.3.
// Annealing search for sets of 40 to 160 points with few distances, no three collinear, and few points on every circle.
// Sets are unions of orbits of a rotation group of order g (g = 1: no symmetry) inside a lattice or a cyclotomic palette.
use std::collections::{BTreeMap, HashMap};
use std::f64::consts::PI;
type P = (f64, f64);
struct R(u64);
impl R {
    fn n(&mut self) -> u64 { self.0 ^= self.0 << 13; self.0 ^= self.0 >> 7; self.0 ^= self.0 << 17; self.0 }
    fn b(&mut self, m: usize) -> usize { ((self.n() >> 11) % m as u64) as usize }
    fn f(&mut self) -> f64 { (self.n() >> 11) as f64 / (1u64 << 53) as f64 }
}
struct Pal { name: String, g: usize, p: Vec<P>, orb: Vec<Vec<usize>>, ring: Vec<usize>, d: Vec<u32>, l: Vec<u32>, nd: usize, nl: usize }
fn d2(a: P, b: P) -> f64 { (a.0 - b.0).powi(2) + (a.1 - b.1).powi(2) }

fn palette(r: &mut R, maxp: usize) -> Option<Pal> {
    // base ring Z[zeta_m], symmetry g dividing the rotations of the palette
    let m = [3usize, 3, 4, 5, 7, 8, 9, 5, 12, 7, 11, 13, 15, 16, 20, 24][r.b(16)];
    let full = if m % 2 == 1 { 2 * m } else { m };
    let gs: Vec<usize> = (1..=full).filter(|g| full % g == 0).collect();
    let g = gs[r.b(gs.len())];
    let z = |k: usize, q: usize| { let t = 2.0 * PI * k as f64 / q as f64; (t.cos(), t.sin()) };
    let shift = if g > 1 && g < 4 && m < 5 && r.b(2) == 0 { let a = z(0, 1); let b = z(1, if m == 3 { 6 } else { 4 }); if g == 3 { ((a.0 + b.0) / 3.0, (a.1 + b.1) / 3.0) } else { (0.5, 0.0) } } else { (0.0, 0.0) };
    let mut cand: Vec<P> = vec![];
    if m == 3 || m == 4 {
        let b = z(1, if m == 3 { 6 } else { 4 });
        for i in -30i32..31 { for j in -30i32..31 { cand.push((i as f64 + b.0 * j as f64 - shift.0, b.1 * j as f64 - shift.1)); } }
    } else {
        // sums of at most 4 roots of unity, a random subset of the orbits
        let base: Vec<P> = (0..full).map(|k| z(k, full)).collect();
        for a in 0..full { cand.push(base[a]); for b in 0..=a { cand.push((base[a].0 + base[b].0, base[a].1 + base[b].1)); } }
        for _ in 0..1500 { let t = 3 + r.b(2); let mut s = (0.0, 0.0); for _ in 0..t { let w = base[r.b(full)]; s.0 += w.0; s.1 += w.1; } cand.push(s); }
    }
    let big = 1.0 + 3.0 * r.f();
    if m > 4 { cand.retain(|a| a.0.hypot(a.1) < big); }
    cand.sort_by(|a, b| d2(*a, (0.0, 0.0)).partial_cmp(&d2(*b, (0.0, 0.0))).unwrap());
    let key = |a: P| ((a.0 * 1e6).round() as i64, (a.1 * 1e6).round() as i64);
    let (mut seen, mut p, mut orb): (HashMap<(i64, i64), usize>, Vec<P>, Vec<Vec<usize>>) = (HashMap::new(), vec![], vec![]);
    let keep = if m > 4 && r.b(2) == 0 { 0.5 } else { 1.0 };
    for a in cand {
        if a.0.hypot(a.1) < 1e-6 || seen.contains_key(&key(a)) { continue; }
        if p.len() + g > maxp { break; }
        let o: Vec<P> = (0..g).map(|k| { let w = z(k, g); (a.0 * w.0 - a.1 * w.1, a.0 * w.1 + a.1 * w.0) }).collect();
        let take = r.f() < keep; let mut ids = vec![];
        for q in o { seen.insert(key(q), 0); if take { ids.push(p.len()); p.push(q); } }
        if take { orb.push(ids); }
    }
    let n = p.len(); if n < 60 { return None; }
    let mut v: Vec<(f64, u32, u32)> = Vec::with_capacity(n * n / 2);
    for i in 0..n { for j in 0..i { v.push((d2(p[i], p[j]), i as u32, j as u32)); } }
    v.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
    if v[0].0 < 1e-6 { return None; }
    let (mut d, mut id) = (vec![0u32; n * n], 0u32);
    for t in 0..v.len() { if t > 0 && v[t].0 - v[t - 1].0 > 1e-8 { id += 1; } let (i, j) = (v[t].1 as usize, v[t].2 as usize); d[i * n + j] = id; d[j * n + i] = id; }
    let (mut l, mut nl) = (vec![0u32; n * n], 1u32);
    for i in 0..n { for j in 0..i { if l[i * n + j] == 0 {
        let (ux, uy) = (p[i].0 - p[j].0, p[i].1 - p[j].1);
        let on: Vec<usize> = (0..n).filter(|&k| k == i || k == j || (ux * (p[k].1 - p[j].1) - uy * (p[k].0 - p[j].0)).abs() < 1e-7).collect();
        for &a in &on { for &b in &on { if a != b { l[a * n + b] = nl; } } }
        nl += 1;
    } } }
    let mut rr: Vec<f64> = vec![]; let mut ring = vec![];
    for o in &orb { let q = d2(p[o[0]], (0.0, 0.0)); let k = rr.iter().position(|x| (x - q).abs() < 1e-7).unwrap_or_else(|| { rr.push(q); rr.len() - 1 }); ring.push(k); }
    Some(Pal { name: format!("m={m} g={g}{}", if shift.0 != 0.0 { " shifted" } else { "" }), g, p, orb, ring, d, l, nd: id as usize + 1, nl: nl as usize })
}
// (largest circle, isosceles triangles, mean number of distances from a point)
fn shape(pl: &Pal, s: &[usize]) -> (usize, usize, f64) {
    let (n, m) = (s.len(), pl.p.len());
    let mut best = 0;
    for a in 0..n { let mut h: HashMap<(i64, i64), Vec<(P, usize)>> = HashMap::new(); // circles through a: inverses are lines; count by centre, per second point
        for b in 0..a { h.clear(); for c in 0..n { if c == a || c == b { continue; }
            let (p, q, t) = (pl.p[s[a]], pl.p[s[b]], pl.p[s[c]]);
            let (x, y, z, w) = (q.0 - p.0, q.1 - p.1, t.0 - p.0, t.1 - p.1); let e = 2.0 * (x * w - y * z);
            let (u, v) = (x * x + y * y, z * z + w * w); let o = ((w * u - y * v) / e, (x * v - z * u) / e);
            let k = ((o.0 * 1e3).floor() as i64, (o.1 * 1e3).floor() as i64); let mut hit = false;
            'f: for i in -1..=1 { for j in -1..=1 { if let Some(g) = h.get_mut(&(k.0 + i, k.1 + j)) { for f in g.iter_mut() { if d2(f.0, o) < 1e-10 { f.1 += 1; best = best.max(f.1 + 2); hit = true; break 'f; } } } } }
            if !hit { h.entry(k).or_default().push((o, 1)); best = best.max(3); }
        } if a > 12 && b > 12 && pl.g == 1 { break; } }
        if pl.g > 1 && a >= 40 { break; }
    }
    let (mut t, mut sd) = (0, 0); let mut c: HashMap<u32, usize> = HashMap::new();
    for &x in s { c.clear(); for &y in s { if x != y { let e = c.entry(pl.d[x * m + y]).or_default(); t += *e; *e += 1; } } sd += c.len(); }
    (best, t, sd as f64 / n as f64)
}
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let (secs, seed, th): (f64, u64, u64) = (a[1].parse().unwrap(), a[2].parse().unwrap(), a[3].parse().unwrap());
    const DIV: [usize; 4] = [4, 6, 9, 14]; // at most n/DIV points on a circle around the centre
    let hs: Vec<_> = (0..th).map(|t| std::thread::spawn(move || {
        let mut r = R((seed * 1000 + t + 1).wrapping_mul(0x9E3779B97F4A7C15)); for _ in 0..10 { r.n(); }
        let mut best: BTreeMap<(usize, usize), (f64, String)> = BTreeMap::new();
        let (t0, mut runs) = (std::time::Instant::now(), 0u64);
        while t0.elapsed().as_secs_f64() < secs {
            let maxp = 150 + r.b(300);
            let pl = match palette(&mut r, maxp) { Some(x) => x, None => continue };
            let (m, no) = (pl.p.len(), pl.orb.len());
            let mut sl = vec![0u32; pl.nl]; let mut ck = 0u32;
            for _ in 0..6 {
                let di = r.b(4); let j = (40 + r.b(121)).div_ceil(pl.g); let n = j * pl.g;
                if n > 165 || j + 1 > no || pl.g * DIV[di] > n { continue; }
                let cap = n / DIV[di] / pl.g;
                let mut cnt = vec![0i32; pl.nd]; let mut rc = vec![0usize; no]; let mut s: Vec<usize> = vec![]; let mut pts: Vec<usize> = vec![];
                // is orbit o compatible with the orbits s without position skip?
                let mut ok = |s: &Vec<usize>, rc: &Vec<usize>, o: usize, skip: usize| -> bool {
                    let less = if skip < s.len() && pl.ring[s[skip]] == pl.ring[o] { 1 } else { 0 };
                    if rc[pl.ring[o]] - less >= cap { return false; }
                    ck += 1; let x = pl.orb[o][0];
                    for &y in &pl.orb[o][1..] { let q = pl.l[x * m + y] as usize; if sl[q] == ck { return false; } sl[q] = ck; }
                    for (i, &u) in s.iter().enumerate() { if u == o { return false; } if i == skip { continue; } for &y in &pl.orb[u] { let q = pl.l[x * m + y] as usize; if sl[q] == ck { return false; } sl[q] = ck; } }
                    true
                };
                for _ in 0..4000 { if s.len() == j { break; } let o = r.b(no); if ok(&s, &rc, o, usize::MAX) { s.push(o); rc[pl.ring[o]] += 1; } }
                if s.len() < j { continue; }
                runs += 1;
                // adds (sign 1) or removes (sign -1) the distances of orbit o to the others and to itself; returns the change of the potential
                let upd = |cnt: &mut Vec<i32>, s: &Vec<usize>, o: usize, skip: usize, sg: i32, w: f64| -> f64 {
                    let x = pl.orb[o][0]; let mut e = 0.0;
                    let f = |c: i32| c as f64 / (c as f64 + w);
                    for y in pl.orb[o][1..].iter().chain(s.iter().enumerate().filter(|(i, _)| *i != skip).flat_map(|(_, &u)| pl.orb[u].iter())) {
                        let c = &mut cnt[pl.d[x * m + y] as usize]; e -= f(*c); *c += sg; e += f(*c);
                    }
                    e
                };
                for i in 0..j { let o = s[i]; let h: Vec<usize> = s[..i].to_vec(); upd(&mut cnt, &h, o, usize::MAX, 1, 1.0); }
                let kk = |cnt: &Vec<i32>| cnt.iter().filter(|&&c| c > 0).count();
                let mut top = (kk(&cnt), s.clone());
                let it = 60000;
                for q in 0..it {
                    let z = 1.0 - q as f64 / it as f64; let (w, temp) = (0.3 + 4.0 * z, 0.05 + 1.2 * z);
                    let (i, o) = (r.b(j), r.b(no));
                    if !ok(&s, &rc, o, i) { continue; }
                    let old = s[i];
                    let e = upd(&mut cnt, &s, old, i, -1, w) + upd(&mut cnt, &s, o, i, 1, w);
                    if e <= 0.0 || r.f() < (-e / temp).exp() { rc[pl.ring[old]] -= 1; rc[pl.ring[o]] += 1; s[i] = o; if q > it / 2 { let k = kk(&cnt); if k < top.0 { top = (k, s.clone()); } } }
                    else { upd(&mut cnt, &s, o, i, -1, w); upd(&mut cnt, &s, old, i, 1, w); }
                }
                let bin = if n < 60 { 40 } else if n < 90 { 60 } else if n < 125 { 90 } else { 125 };
                let v = top.0 as f64 / n as f64; let b = best.entry((DIV[di], bin)).or_insert((f64::MAX, String::new()));
                if v < b.0 {
                    pts.clear(); for &o in &top.1 { pts.extend(&pl.orb[o]); }
                    let (c, t, sd) = shape(&pl, &pts);
                    if c * DIV[di] > n + DIV[di] { continue; } // another circle is too rich
                    *b = (v, format!("n={n} k={} k/n={v:.2} circle={c} T/(n(n+2)/2)={:.2} mean D/n={:.2} {} rings={}", top.0, 2.0 * t as f64 / (n * (n + 2)) as f64, sd / n as f64, pl.name, rc.iter().filter(|&&x| x > 0).count()));
                }
            }
        }
        (best, runs)
    })).collect();
    let mut best: BTreeMap<(usize, usize), (f64, String)> = BTreeMap::new(); let mut runs = 0;
    for h in hs { let (b, q) = h.join().unwrap(); runs += q; for (k, v) in b { let e = best.entry(k).or_insert((f64::MAX, String::new())); if v.0 < e.0 { *e = v; } } }
    println!("runs {runs}");
    for ((c, b), v) in &best { println!("circles <= n/{c}, n from {b}: {}", v.1); }
}
