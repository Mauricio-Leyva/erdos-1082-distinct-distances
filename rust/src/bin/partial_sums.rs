// Usage: partial_sums <seconds> <seed> <threads> [1 nmin nmax]. See SINGLE_POINT_1082.md, section 4.
// Local search for sets with no three collinear points that maximize, over j, the sum of e_d - v_d over the j largest
// distances d (e_d pairs at distance d, v_d points with some other point at distance d).
// excess = twice that maximum minus n. A positive value would refute Conjecture 4.
use std::collections::BTreeMap;
use std::f64::consts::PI;
type P = (f64, f64);
struct R(u64);
impl R {
    fn n(&mut self) -> u64 { self.0 ^= self.0 << 13; self.0 ^= self.0 >> 7; self.0 ^= self.0 << 17; self.0 }
    fn b(&mut self, m: usize) -> usize { ((self.n() >> 11) % m as u64) as usize }
    fn f(&mut self) -> f64 { (self.n() >> 11) as f64 / (1u64 << 53) as f64 }
}
struct Pal { name: String, p: Vec<P>, d: Vec<u16>, l: Vec<u16>, c: Vec<u32>, nd: usize, nl: usize, nc: usize }

fn d2(a: P, b: P) -> f64 { (a.0 - b.0).powi(2) + (a.1 - b.1).powi(2) }
fn circle(a: P, b: P, c: P) -> Option<(P, f64)> {
    let (x, y, z, w) = (b.0 - a.0, b.1 - a.1, c.0 - a.0, c.1 - a.1);
    let e = 2.0 * (x * w - y * z);
    if e.abs() < 1e-8 { return None; }
    let (s, t) = (x * x + y * y, z * z + w * w);
    let (u, v) = ((w * s - y * t) / e, (x * t - z * s) / e);
    Some(((a.0 + u, a.1 + v), u * u + v * v))
}
fn build(name: String, raw: Vec<P>, cap: usize) -> Pal {
    let mut p: Vec<P> = vec![];
    for x in raw { if p.len() < cap && !p.iter().any(|y| d2(x, *y) < 1e-12) { p.push(x); } }
    let m = p.len();
    let mut v = vec![];
    for i in 0..m { for j in 0..i { v.push((d2(p[i], p[j]), i, j)); } }
    v.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
    let (mut d, mut id) = (vec![0u16; m * m], 0usize);
    for t in 0..v.len() {
        if t > 0 && v[t].0 - v[t - 1].0 > 1e-8 { id += 1; }
        d[v[t].1 * m + v[t].2] = id as u16; d[v[t].2 * m + v[t].1] = id as u16;
    }
    let (mut l, mut nl) = (vec![0u16; m * m], 1usize);
    for i in 0..m { for j in 0..i { if l[i * m + j] == 0 {
        let on: Vec<usize> = (0..m).filter(|&k| k == i || k == j || ((p[i].0 - p[j].0) * (p[k].1 - p[j].1) - (p[i].1 - p[j].1) * (p[k].0 - p[j].0)).abs() < 1e-8).collect();
        for &a in &on { for &b in &on { if a != b { l[a * m + b] = nl as u16; } } }
        nl += 1;
    } } }
    let (c, nc) = (vec![0u32; 0], 1u32);
    Pal { name, p, d, l, c, nd: id + 1, nl, nc: nc as usize }
}
fn palette(r: &mut R) -> Pal {
    const CAP: usize = 170;
    let h = 3f64.sqrt() / 2.0;
    if r.b(4) == 0 {
        let (a, b, name) = if r.b(2) == 0 { (0.5, h, "tri") } else { (0.0, 1.0, "sq") };
        let o = [(0.0, 0.0), (0.5, 0.0), (0.5, h / 3.0), (0.5, 0.5)][r.b(4)];
        let mut v: Vec<P> = vec![];
        for i in -9i32..10 { for j in -9i32..10 { v.push((i as f64 + a * j as f64 - o.0, b * j as f64 - o.1)); } }
        v.sort_by(|a, b| d2(*a, (0.0, 0.0)).partial_cmp(&d2(*b, (0.0, 0.0))).unwrap());
        return build(format!("{name}{:?}", o), v, CAP);
    }
    // a few rings with m-fold symmetry: radii of sums of two or three roots of unity, plus the axis points
    // that are at the same distance from vertices of two different rings
    let m = 3 + r.b(19);
    let ring = |rad: f64, ph: f64| (0..m).map(move |i| { let t = 2.0 * PI * i as f64 / m as f64 + ph; (rad * t.cos(), rad * t.sin()) });
    let mut v: Vec<P> = ring(1.0, 0.0).collect();
    if r.b(3) == 0 { v.push((0.0, 0.0)); }
    let mut name = format!("rings m={m}:");
    for _ in 0..(CAP / m).min(3 + r.b(5)) {
        let (rad, ph) = match r.b(6) {
            4 | 5 => { let j = r.b(2 * m); let c = (PI * j as f64 / m as f64).cos(); let a = 1 + r.b(m / 2); let x = 2.0 - 2.0 * (2.0 * PI * a as f64 / m as f64).cos(); let e = c * c - 1.0 + x; if e < 0.0 { continue; } let base = v[r.b(v.len())]; let q = base.0.hypot(base.1); (q * (c + if r.b(2) == 0 { e.sqrt() } else { -e.sqrt() }), base.1.atan2(base.0) + PI * (j % 2) as f64 / m as f64) }
            0 => { let q = [m, 2 * m, 12][r.b(3)]; (2.0 * (PI * r.b(q) as f64 / q as f64).cos(), PI / m as f64 * r.b(2) as f64) }
            1 => { let mut s = (0.0, 0.0); for _ in 0..3 { let t = 2.0 * PI * r.b(m) as f64 / m as f64; s.0 += t.cos(); s.1 += t.sin(); } (s.0.hypot(s.1), s.1.atan2(s.0)) }
            2 => { // a point on the axis with |x - v_a| = |v_b - v_c|
                let g = 2.0 * (PI * (1 + r.b(m - 1)) as f64 / m as f64).sin();
                let t = 2.0 * PI * r.b(m) as f64 / m as f64 + PI / m as f64 * r.b(2) as f64;
                let e = g * g - t.sin().powi(2);
                if e < 0.0 { continue; }
                (t.cos() + if r.b(2) == 0 { e.sqrt() } else { -e.sqrt() }, if (t * m as f64 / PI).round() as i64 % 2 == 0 { 0.0 } else { PI / m as f64 })
            }
            _ => { // outer or inner apex equidistant from the centre ring: intersection of two bisectors between rings
                let w = v[r.b(v.len())]; let z = v[r.b(v.len())]; let u = v[r.b(v.len())];
                match circle(w, z, u) { Some((o, q)) if q < 9.0 => (o.0.hypot(o.1), o.1.atan2(o.0)), _ => continue }
            }
        };
        if rad.abs() < 1e-6 || rad.abs() > 3.0 { continue; }
        name += &format!(" ({rad:.4},{ph:.4})");
        v.extend(ring(rad, ph));
    }
    build(name, v, CAP)
}
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let (secs, seed, th): (f64, u64, u64) = (a[1].parse().unwrap(), a[2].parse().unwrap(), a[3].parse().unwrap());
    let only: Option<(usize, usize, usize)> = if a.len() > 6 { Some((a[4].parse().unwrap(), a[5].parse().unwrap(), a[6].parse().unwrap())) } else { None };
    const CAPS: [usize; 4] = [1, 2, 3, 4]; // at most max(4, n/CAP) points on one circle
    let hs: Vec<_> = (0..th).map(|t| std::thread::spawn(move || {
        let mut r = R((seed * 1000 + t + 1).wrapping_mul(0x9E3779B97F4A7C15));
        for _ in 0..10 { r.n(); }
        let mut best: BTreeMap<(usize, usize), (i32, String)> = BTreeMap::new();
        let (t0, mut runs) = (std::time::Instant::now(), 0u64);
        while t0.elapsed().as_secs_f64() < secs {
            let pl = palette(&mut r); let m = pl.p.len();
            let (mut sl, mut sd, mut sc) = (vec![0u32; pl.nl], vec![0u32; pl.nd], vec![0u32; pl.nc]);
            let mut cc = vec![0usize; pl.nc]; let mut ev = vec![0i32; pl.nd];
            let (mut k1, mut k2) = (0u32, 0u32);
            for _ in 0..24 {
                let (ci, n) = match only { Some((c, x, y)) => (c - 1, x + r.b(y - x + 1)), None => (0, 6 + r.b(43)) };
                if n + 2 > m { continue; }
                let lim = (n / CAPS[ci]).max(4);
                let mut ok = |s: &Vec<usize>, x: usize, skip: usize| -> bool {
                    k1 += 1;
                    for (i, &y) in s.iter().enumerate() { if i == skip { continue; } if y == x { return false; } let q = pl.l[x * m + y] as usize; if sl[q] == k1 { return false; } sl[q] = k1; }
                    if ci > 0 { // points on the circles through x: t points give C(t-1,2) pairs
                        for (i, &y) in s.iter().enumerate() { if i == skip { continue; } for (j, &z) in s[..i].iter().enumerate() { if j == skip { continue; }
                            let q = pl.c[(x * m + y) * m + z] as usize; if q == 0 { continue; }
                            if sc[q] != k1 { sc[q] = k1; cc[q] = 0; } cc[q] += 1; if cc[q] > (lim - 1) * (lim - 2) / 2 { return false; } } }
                    }
                    true
                };
                let mut iso = |s: &Vec<usize>| -> i32 { // max over j of the sum of 2(e_d - v_d) over the j largest distances
                    for q in ev.iter_mut() { *q = 0; }
                    for &x in s { k2 += 1; for &y in s { if x != y { let q = pl.d[x * m + y] as usize; ev[q] += 1; if sd[q] != k2 { sd[q] = k2; ev[q] -= 2; } } } }
                    let (mut t, mut b) = (0, i32::MIN);
                    for q in ev.iter().rev() { t += q; if t > b { b = t; } }
                    b
                };
                let mut s: Vec<usize> = vec![];
                for _ in 0..3000 { if s.len() == n { break; } let x = r.b(m); if ok(&s, x, usize::MAX) { s.push(x); } }
                if s.len() < n { continue; }
                runs += 1;
                let mut v = iso(&s); let mut bs = (v, s.clone());
                let it = 6000;
                for t in 0..it {
                    let temp = 3.0 * (1.0 - t as f64 / it as f64) + 0.05;
                    let (i, x) = (r.b(n), r.b(m));
                    if !ok(&s, x, i) { continue; }
                    let o = s[i]; s[i] = x; let w = iso(&s);
                    if w >= v || r.f() < ((w - v) as f64 / temp).exp() { v = w; if v > bs.0 { bs = (v, s.clone()); } } else { s[i] = o; }
                }
                let e = bs.0 - n as i32;
                let b = best.entry((CAPS[ci], n)).or_insert((i32::MIN, String::new()));
                if e > b.0 {
                    let s = &bs.1;
                    let mut prof: BTreeMap<u16, i32> = BTreeMap::new(); for &x in s { let mut q: Vec<u16> = s.iter().filter(|&&y| y != x).map(|&y| pl.d[x * m + y]).collect(); q.sort(); for z in &q { *prof.entry(*z).or_default() += 1; } q.dedup(); for z in q { *prof.entry(z).or_default() -= 2; } } let prof: Vec<i32> = prof.values().rev().map(|x| x / 2).collect(); let see: Vec<usize> = s.iter().map(|&x| { let mut q: Vec<u16> = s.iter().filter(|&&y| y != x).map(|&y| pl.d[x * m + y]).collect(); q.sort(); q.dedup(); q.len() }).collect();
                    *b = (e, format!("e-v from the largest: {:?} max={} min={} | {} | {:?}", prof, see.iter().max().unwrap(), see.iter().min().unwrap(), pl.name, s.iter().map(|&i| ((pl.p[i].0 * 1e5).round() / 1e5, (pl.p[i].1 * 1e5).round() / 1e5)).collect::<Vec<_>>()));
                }
            }
        }
        (best, runs)
    })).collect();
    let mut best: BTreeMap<(usize, usize), (i32, String)> = BTreeMap::new(); let mut runs = 0;
    for h in hs { let (b, q) = h.join().unwrap(); runs += q; for (k, v) in b { let e = best.entry(k).or_insert((i32::MIN, String::new())); if v.0 > e.0 { *e = v; } } }
    println!("runs {runs}");
    for c in CAPS {
        println!("circle cap max(4,n/{c}); excess = max_j 2 sum over the j largest (e-v) - n, by n:");
        println!("  {}", best.iter().filter(|(k, _)| k.0 == c).map(|(k, v)| format!("{}:{}", k.1, v.0)).collect::<Vec<_>>().join(" "));
    }
    for (k, v) in &best { if v.0 >= 0 || only.is_some() { println!("cap {} n={} excess {} {}", k.0, k.1, v.0, v.1); } }
}
