// Usage: mirror_pairs <seconds> <seed> <threads> [cap nmin nmax]. See NEIGHBOURS_1082.md, section 5.
// Local search for sets with no three collinear points and as many isosceles triangles as possible.
// N2 - N0 = (isosceles triangles, counted by apex) - C(n,2), so Lemma 3 fails to give Q1 exactly when
// excess = isosceles - n(n+2)/2 >= 0. A cap on the points per circle keeps the search away from polygons.
use std::collections::{BTreeMap, HashMap};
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
    // circle ids; keys are rounded, with the eight neighbouring cells looked up to avoid splitting a circle
    let (mut c, mut nc) = (vec![0u32; m * m * m], 1u32);
    let mut h: HashMap<(i64, i64), Vec<(P, f64, u32)>> = HashMap::new();
    for i in 0..m { for j in 0..i { for k in 0..j { if let Some((o, r)) = circle(p[i], p[j], p[k]) {
        if r > 1e4 { continue; }
        let (a, b) = ((o.0 * 1e3).floor() as i64, (o.1 * 1e3).floor() as i64);
        let mut f = 0;
        'o: for x in -1..=1 { for y in -1..=1 { if let Some(q) = h.get(&(a + x, b + y)) { for z in q {
            if d2(z.0, o) < 1e-12 * (1.0 + r) && (z.1 - r).abs() < 1e-6 * (1.0 + r) { f = z.2; break 'o; }
        } } } }
        if f == 0 { f = nc; nc += 1; h.entry((a, b)).or_default().push((o, r, f)); }
        for (a, b, e) in [(i, j, k), (i, k, j), (j, i, k), (j, k, i), (k, i, j), (k, j, i)] { c[(a * m + b) * m + e] = f; }
    } } } }
    Pal { name, p, d, l, c, nd: id + 1, nl, nc: nc as usize }
}
fn palette(r: &mut R) -> Pal {
    const CAP: usize = 110;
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
        let (rad, ph) = match r.b(4) {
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
            let (mut cd, mut cc) = (vec![0i32; pl.nd], vec![0usize; pl.nc]);
            let (mut k1, mut k2) = (0u32, 0u32);
            for _ in 0..24 {
                let (ci, n) = match only { Some((c, x, y)) => (c - 1, x + r.b(y - x + 1)), None => (r.b(4), 8 + r.b(35)) };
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
                let mut iso = |s: &Vec<usize>| -> i32 {
                    let mut t = 0;
                    for &x in s { k2 += 1; for &y in s { if x != y { let q = pl.d[x * m + y] as usize; if sd[q] != k2 { sd[q] = k2; cd[q] = 0; } t += cd[q]; cd[q] += 1; } } }
                    t
                };
                let mut s: Vec<usize> = vec![];
                for _ in 0..3000 { if s.len() == n { break; } let x = r.b(m); if ok(&s, x, usize::MAX) { s.push(x); } }
                if s.len() < n { continue; }
                runs += 1;
                let mut v = iso(&s); let mut bs = (v, s.clone());
                let it = 5000;
                for t in 0..it {
                    let temp = 6.0 * (1.0 - t as f64 / it as f64) + 0.05;
                    let (i, x) = (r.b(n), r.b(m));
                    if !ok(&s, x, i) { continue; }
                    let o = s[i]; s[i] = x; let w = iso(&s);
                    if w >= v || r.f() < ((w - v) as f64 / temp).exp() { v = w; if v > bs.0 { bs = (v, s.clone()); } } else { s[i] = o; }
                }
                let e = bs.0 - (n * (n + 2) / 2) as i32;
                let b = best.entry((CAPS[ci], n)).or_insert((i32::MIN, String::new()));
                if e > b.0 {
                    let s = &bs.1;
                    let mut ds: Vec<u16> = vec![]; let mut circ: HashMap<u32, usize> = HashMap::new(); let mut axes: HashMap<(usize, usize), usize> = HashMap::new(); let mut nn = [0usize; 3];
                    for i in 0..n { for j in 0..i {
                        ds.push(pl.d[s[i] * m + s[j]]);
                        let on: Vec<usize> = (0..n).filter(|&q| q != i && q != j && pl.d[s[q] * m + s[i]] == pl.d[s[q] * m + s[j]]).collect();
                        nn[on.len()] += 1; if on.len() == 2 { *axes.entry((on[0], on[1])).or_default() += 1; }
                        for q in 0..j { let c = pl.c[(s[i] * m + s[j]) * m + s[q]]; if c > 0 { *circ.entry(c).or_default() += 1; } }
                    } }
                    ds.sort(); ds.dedup();
                    let ct = circ.values().max().copied().unwrap_or(0); let mut q = 3; while q * (q - 1) * (q - 2) / 6 < ct { q += 1; }
                    *b = (e, format!("k={} N0={} N2={} circle={} axes={} heaviest={} | {} | {:?}", ds.len(), nn[0], nn[2], q, axes.len(), axes.values().max().unwrap_or(&0), pl.name,
                        s.iter().map(|&i| ((pl.p[i].0 * 1e5).round() / 1e5, (pl.p[i].1 * 1e5).round() / 1e5)).collect::<Vec<_>>()));
                }
            }
        }
        (best, runs)
    })).collect();
    let mut best: BTreeMap<(usize, usize), (i32, String)> = BTreeMap::new(); let mut runs = 0;
    for h in hs { let (b, q) = h.join().unwrap(); runs += q; for (k, v) in b { let e = best.entry(k).or_insert((i32::MIN, String::new())); if v.0 > e.0 { *e = v; } } }
    println!("runs {runs}");
    for c in CAPS {
        println!("circle cap max(4,n/{c}); excess = isosceles - n(n+2)/2, by n:");
        println!("  {}", best.iter().filter(|(k, _)| k.0 == c).map(|(k, v)| format!("{}:{}", k.1, v.0)).collect::<Vec<_>>().join(" "));
    }
    for (k, v) in &best { if v.0 >= 0 || k.1 % 7 == 0 || only.is_some() { println!("cap {} n={} excess {} {}", k.0, k.1, v.0, v.1); } }
}
