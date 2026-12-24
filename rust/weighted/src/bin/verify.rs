//! Checks certificates with interval arithmetic (independent of `optimize`: only the file format is shared).
//! usage: verify <file> <goal margin, or n=N to aim at all sets with at least N points> <threads> [file for violating points]
//! For each certificate it proves W >= w0 on all pairs and O >= o0 on all labels, for both ends of the
//! tau interval, and prints margin = w0 + kappa*o0 - 3 - alpha, the constant R and the threshold for n.
use std::f64::consts::PI;
use std::sync::atomic::{AtomicUsize, Ordering::SeqCst};
use weighted::*;

#[derive(Clone, Copy, Debug)]
struct I { a: f64, b: f64 }
fn dn(x: f64) -> f64 { x - x.abs() * 2.3e-16 - 1e-300 }
fn up(x: f64) -> f64 { x + x.abs() * 2.3e-16 + 1e-300 }
fn i(a: f64, b: f64) -> I { I { a, b } }
fn p(a: f64) -> I { I { a, b: a } }
impl std::ops::Add for I { type Output = I; #[inline(always)] fn add(self, o: I) -> I { i(dn(self.a + o.a), up(self.b + o.b)) } }
impl std::ops::Sub for I { type Output = I; #[inline(always)] fn sub(self, o: I) -> I { i(dn(self.a - o.b), up(self.b - o.a)) } }
impl std::ops::Neg for I { type Output = I; #[inline(always)] fn neg(self) -> I { i(-self.b, -self.a) } }
impl std::ops::Mul for I { type Output = I; #[inline(always)] fn mul(self, o: I) -> I {
    let (x, y, z, w) = (self.a * o.a, self.a * o.b, self.b * o.a, self.b * o.b);
    i(dn(x.min(y).min(z.min(w))), up(x.max(y).max(z.max(w)))) } }
impl I {
    #[inline(always)] fn s(self, c: f64) -> I { if c >= 0.0 { i(dn(self.a * c), up(self.b * c)) } else { i(dn(self.b * c), up(self.a * c)) } }
    fn mag(self) -> f64 { self.a.abs().max(self.b.abs()) }
    fn hull(self, o: I) -> I { i(self.a.min(o.a), self.b.max(o.b)) }
    fn div_pos(self, o: I) -> I { self * i(dn(1.0 / o.b), up(1.0 / o.a)) }   // o > 0
}
/// cosine of an interval contained in [0, 8 pi]
fn cosi(x: I) -> I {
    let (c, d) = (x.a.cos(), x.b.cos()); let e = 4e-16;
    let (mut lo, mut hi) = (c.min(d) - e, c.max(d) + e);
    let k0 = ((x.a / PI) - 1e-12).ceil() as i64; let k1 = ((x.b / PI) + 1e-12).floor() as i64;
    for k in k0..=k1 { if k % 2 == 0 { hi = 1.0; } else { lo = -1.0; } }
    i(lo.max(-1.0), hi.min(1.0))
}
fn sini(x: I) -> I { let e = 4e-16; let (c, d) = (x.a.sin(), x.b.sin()); // x inside [0, pi]
    let hi = if x.a <= PI / 2.0 && x.b >= PI / 2.0 { 1.0 } else { (c.max(d) + e).min(1.0) }; i((c.min(d) - e).max(0.0), hi) }

/// Covers the few operations that are not rounded outwards: the products F F^T, the slopes of the hat
/// functions, the factor m/pi and the multiples of the centre angle (relative errors below 1e-14 on numbers below 1e3).
const SLACK: f64 = 1e-9;

struct Pre { c: Cert, off: [usize; 11], g: Vec<f64> }
/// quantities depending on phi in cell k
struct H { k: usize, x: I, z: I, s: I, r: I, dr: I }
fn node(k: usize, m: usize) -> f64 { PI * k as f64 / m as f64 }
fn height(ph: I, k: usize, m: usize) -> H {
    let f = m as f64 / PI; let x = i((dn(ph.a * f) - k as f64 - 1e-14).max(0.0), (up(ph.b * f) - k as f64 + 1e-14).min(1.0));
    // near the pole tan is replaced by a safe value on each side
    let r = i(((ph.a.min(PI - 1e-3) / 2.0).tan() * (1.0 - 1e-14)).max(0.0), if ph.b >= PI - 1e-9 { f64::INFINITY } else { (ph.b / 2.0).tan() * (1.0 + 1e-14) });
    let dr = i(0.5 * (1.0 + r.a * r.a) * (1.0 - 1e-15), 0.5 * (1.0 + r.b * r.b) * (1.0 + 1e-15));
    H { k, x, z: -cosi(ph), s: sini(ph), r, dr }
}
fn lin(a: f64, b: f64, x: I) -> I { // value at fraction x of the segment from a to b
    let l = |t: f64| a + (b - a) * t; let (c, d) = (l(x.a), l(x.b)); let e = 1e-15 * (a.abs() + b.abs()); i(c.min(d) - e, c.max(d) + e) }

/// Lower bounds for W on a box, for both ends of tau; also the best direction to split.
fn bound(q: &Pre, b: [I; 3], k: usize, kk: usize) -> (f64, usize) {
    let c = &q.c; let (nz, l, al, kap, o) = (c.nz(), c.l, c.alpha, c.kappa, &q.off); let v = &c.v; let mf = c.m as f64 / PI;
    let mid = [0, 1, 2].map(|j| (b[j].a + b[j].b) / 2.0); let hw = [0, 1, 2].map(|j| up((b[j].b - b[j].a) / 2.0) + 1e-15);
    let (h, hh) = (height(b[0], k, c.m), height(b[1], kk, c.m));
    // r^2 = (rho-rho')^2 + 2 rho rho' (1 - cos theta)
    let rng = |h: &H, hh: &H, ct: I| -> (I, I) { let gap = (h.r.a - hh.r.b).max(hh.r.a - h.r.b).max(0.0); let far = (h.r.b - hh.r.a).max(hh.r.b - h.r.a);
        let lo = gap * gap + 2.0 * h.r.a * hh.r.a * (1.0 - ct.b).max(0.0);
        let hi = if h.r.b.is_infinite() || hh.r.b.is_infinite() { f64::INFINITY } else { far * far + 2.0 * h.r.b * hh.r.b * (1.0 - ct.a) };
        let r = i((lo * (1.0 - 1e-14)).sqrt() * (1.0 - 1e-15), (hi * (1.0 + 1e-14)).sqrt() * (1.0 + 1e-15));
        let f = |r: f64| if r.is_infinite() { 1.0 } else { (r / R0).atan() * 2.0 / PI };
        (r, i((f(r.a) - 1e-15).max(0.0), (f(r.b) + 1e-15).min(1.0))) };
    let val = |o: usize, h: &H, e: usize, y: I| { let w = &v[o + e * nz + h.k..]; let (p0, p1) = (lin(w[0], w[1], h.x), lin(w[nz], w[nz + 1], h.x)); p0 * (p(1.0) - y) + p1 * y };
    let one = |o: usize, h: &H| lin(v[o + h.k], v[o + h.k + 1], h.x);
    let g = |qq: usize, a: usize, bb: usize| q.g[(qq * nz + a) * nz + bb];
    let bil = |qq: usize, h: &H, hh: &H| { let u = lin(g(qq, h.k, hh.k), g(qq, h.k + 1, hh.k), h.x); let w = lin(g(qq, h.k, hh.k + 1), g(qq, h.k + 1, hh.k + 1), h.x); u * (p(1.0) - hh.x) + w * hh.x };
    // part of W that does not involve u (without tau), at the centre
    let (mh, mhh) = (height(p(mid[0]), k, c.m), height(p(mid[1]), kk, c.m)); let mct = cosi(p(mid[2]));
    let mut rest = (one(o[3], &mhh) * mh.z + one(o[3], &mh) * mhh.z + one(o[4], &mhh) * mh.z * mh.z + one(o[4], &mh) * mhh.z * mhh.z + (one(o[5], &mhh) * mh.s + one(o[5], &mh) * mhh.s) * mct
        + (one(o[6], &mh) + one(o[6], &mhh)).s(kap)).s(0.5);
    for qq in 0..Q { rest = rest + bil(qq, &mh, &mhh) * cosi(p(mid[2] * qq as f64)); }
    let l2m = (one(o[4], &mh) + one(o[4], &mhh)).s(0.5);
    let at = |e: usize, y: I| val(o[0], &mh, e, y) + val(o[0], &mhh, e, y) + (val(o[1], &mh, e, y) * mhh.z + val(o[1], &mhh, e, y) * mh.z + (val(o[2], &mh, e, y) * mhh.s + val(o[2], &mhh, e, y) * mh.s) * mct).s(al);
    let lf = l as f64; let cell = |u: f64| ((u * lf) as usize).min(l - 1);
    let ct = cosi(b[2]); let st = sini(b[2]); let (r, u) = rng(&h, &hh, ct); let (e0, e1) = (cell(u.a), cell(u.b));
    // derivatives of the part without u
    let sl = |o: usize, h: &H| p((v[o + h.k + 1] - v[o + h.k]) * mf);
    let dphi = |h: &H, hh: &H, first: bool| { // d(rest)/d(phi of h), without tau
        let mut d = (one(o[3], hh) * h.s + sl(o[3], h) * hh.z + (one(o[4], hh) * h.z * h.s).s(2.0) + sl(o[4], h) * hh.z * hh.z + (sl(o[5], h) * hh.s - one(o[5], hh) * h.z) * ct + sl(o[6], h).s(kap)).s(0.5);
        for qq in 0..Q { let (a, bb) = if first { (lin(g(qq, h.k + 1, hh.k), g(qq, h.k + 1, hh.k + 1), hh.x), lin(g(qq, h.k, hh.k), g(qq, h.k, hh.k + 1), hh.x)) } else { (lin(g(qq, hh.k, h.k + 1), g(qq, hh.k + 1, h.k + 1), hh.x), lin(g(qq, hh.k, h.k), g(qq, hh.k + 1, h.k), hh.x)) };
            d = d + (a - bb).s(mf) * cosi(b[2].s(qq as f64)); } d };
    let (r0, r1) = (dphi(&h, &hh, true), dphi(&hh, &h, false));
    let mut r2 = -((one(o[5], &hh) * h.s + one(o[5], &h) * hh.s) * st).s(0.5);
    for qq in 1..Q { let x = b[2].s(qq as f64); // sin(q theta) = cos(q theta - pi/2) = cos(q theta + 3 pi/2)
        r2 = r2 - bil(qq, &h, &hh).s(qq as f64) * cosi(i(x.a + 1.5 * PI - 1e-14, x.b + 1.5 * PI + 1e-14)); }
    let zero = i(f64::MAX, f64::MIN); let mut tot = [zero; 3]; let mut fix = [zero; 3];
    let finite = r.b.is_finite() && r.b < 1e6;
    let ur = i(2.0 / PI * R0 / (R0 * R0 + r.b * r.b) * (1.0 - 1e-14), 2.0 / PI * R0 / (R0 * R0 + r.a * r.a) * (1.0 + 1e-14));
    let unit = i(-1.0, 1.0); let clip = |x: I| i(x.a.max(-1.0), x.b.min(1.0));
    let (d0, d1, d2) = if finite {
        if r.a > 1e-9 { (clip((h.r - hh.r * ct).div_pos(r)) * ur * h.dr, clip((hh.r - h.r * ct).div_pos(r)) * ur * hh.dr, { let w = (h.r * hh.r * st).div_pos(r); let mx = h.r.b.min(hh.r.b); i(w.a.max(0.0), w.b.min(mx * (1.0 + 1e-14))) * ur }) }
        else { (unit * ur * h.dr, unit * ur * hh.dr, i(0.0, h.r.b.min(hh.r.b)) * ur) } } else { (p(0.0), p(0.0), p(0.0)) };
    let mut low = f64::MAX; // minimum over the range of u of W at the centre, with u free
    for e in e0..=e1 {
        let y = i((u.a * lf - e as f64 - 1e-13).max(0.0).min(1.0), (u.b * lf - e as f64 + 1e-13).min(1.0));
        let du = |o: usize, h: &H| { let w = &v[o + e * nz + h.k..]; lin(w[nz] - w[0], w[nz + 1] - w[1], h.x).s(lf) };
        let dp = |o: usize, h: &H| { let w = &v[o + e * nz + h.k..]; lin(w[1] - w[0], w[nz + 1] - w[nz], y).s(mf) };
        let vv = |o: usize, h: &H| val(o, h, e, y);
        let (c1, c2) = (vv(o[2], &h), vv(o[2], &hh));
        let f0 = dp(o[0], &h) + (dp(o[1], &h) * hh.z + vv(o[1], &hh) * h.s + (dp(o[2], &h) * hh.s - c2 * h.z) * ct).s(al) - r0;
        let f1 = dp(o[0], &hh) + (dp(o[1], &hh) * h.z + vv(o[1], &h) * hh.s + (dp(o[2], &hh) * h.s - c1 * hh.z) * ct).s(al) - r1;
        let f2 = -((c1 * hh.s + c2 * h.s) * st).s(al) - r2;
        fix = [fix[0].hull(f0), fix[1].hull(f1), fix[2].hull(f2)];
        if finite { let w = du(o[0], &h) + du(o[0], &hh) + (du(o[1], &h) * hh.z + du(o[1], &hh) * h.z + (du(o[2], &h) * hh.s + du(o[2], &hh) * h.s) * ct).s(al);
            tot = [tot[0].hull(f0 + w * d0), tot[1].hull(f1 + w * d1), tot[2].hull(f2 + w * d2)]; }
        low = low.min(at(e, p(y.a)).a).min(at(e, p(y.b)).a);
    }
    let sh = [sl(o[4], &h).s(0.5), sl(o[4], &hh).s(0.5)];
    let mut best = (f64::MIN, 0);
    let slack = |d: &[I; 3], t: f64| { let e = [up(hw[0] * (d[0] + sh[0].s(t)).mag()), up(hw[1] * (d[1] + sh[1].s(t)).mag()), up(hw[2] * d[2].mag())]; let j = if e[0] >= e[1] && e[0] >= e[2] { 0 } else if e[1] >= e[2] { 1 } else { 2 }; (up(e[0] + e[1] + e[2]) * (1.0 + 1e-15), j) };
    let both = |base: I, d: &[I; 3]| { let mut w = (f64::MAX, 0); for t in c.tau { let (s, j) = slack(d, t); let x = dn((base - rest + l2m.s(t)).a - s); if x < w.0 { w = (x, j); } } w };
    let f = both(p(low), &fix); if f.0 > best.0 { best = f; if u.b - u.a > 0.2 / lf && !finite { best.1 = if hw[0] >= hw[1] && hw[0] >= hw[2] { 0 } else if hw[1] >= hw[2] { 1 } else { 2 }; } }
    if finite { let (_, um) = rng(&mh, &mhh, mct); let mut m0 = zero; for e in cell(um.a)..=cell(um.b) { let y = i((um.a * lf - e as f64 - 1e-13).max(0.0).min(1.0), (um.b * lf - e as f64 + 1e-13).min(1.0)); m0 = m0.hull(at(e, y)); }
        let f = both(m0, &tot); if f.0 > best.0 { best = f; } }
    best
}

/// lower bound of O on all labels (u-nodes are enough: O is concave in u between nodes) and upper bound R
fn labels(q: &Pre) -> (f64, f64) {
    let c = &q.c; let (nz, o, v) = (c.nz(), &q.off, &c.v); let (mut o0, mut rr) = (f64::MAX, f64::MIN); let sub = 4000;
    for k in 0..c.m { for j in 0..sub {
        let (a, b) = (node(k, c.m) + PI / c.m as f64 * j as f64 / sub as f64, node(k, c.m) + PI / c.m as f64 * (j + 1) as f64 / sub as f64);
        let h = height(i(a.max(0.0), b.min(PI)), k, c.m); let h = H { x: i((h.x.a - 1e-12).max(0.0), (h.x.b + 1e-12).min(1.0)), ..h };
        let one = |o: usize| lin(v[o + k], v[o + k + 1], h.x); let nu = one(o[6]); let z2 = h.z * h.z; let z2 = i(z2.a.max(0.0), z2.b);
        for u in 0..c.nu() { let f = |o: usize| lin(v[o + u * nz + k], v[o + u * nz + k + 1], h.x); let (x, y, w) = (f(o[0]), f(o[1]), f(o[2]));
            assert!(x.b < 20.0); let q0 = (0..24).map(|j| up(2.0 * x.b * j as f64) - (j * j) as f64).fold(0.0, f64::max);
            for t in c.tau { let e = nu - p(up(q0)) - p(up((y.mag() * y.mag() + w.mag() * w.mag()) * c.alpha) * (1.0 + 1e-15)) + h.z.s(v[o[7] + u]) + (z2 - p(t)).s(v[o[8] + u]); o0 = o0.min(e.a); } }
        let mut s = one(o[3]) * h.z + one(o[5]) * h.s; for qq in 0..Q { let g = |a: usize, b: usize| q.g[(qq * nz + k + a) * nz + k + b]; let y = lin(g(0, 0), g(1, 0), h.x) * (p(1.0) - h.x) + lin(g(0, 1), g(1, 1), h.x) * h.x; s = s + y; }
        for t in c.tau { rr = rr.max((s + one(o[4]) * (z2 - p(t))).b); }
    }}
    (o0, rr)
}

fn main() {
    let a: Vec<String> = std::env::args().collect(); let auto = a[2].strip_prefix("n=").map(|x| x.parse::<f64>().unwrap()); let mut goal: f64 = if auto.is_some() { 1.0 } else { a[2].parse().unwrap() }; let thr: usize = a[3].parse().unwrap();
    let dump = a.get(4); let mut pts = String::new();
    let txt = std::fs::read_to_string(&a[1]).unwrap(); let ls: Vec<&str> = txt.lines().collect(); let mut all = true; let mut nmax = 0f64; let (mut pinned, mut nuzero) = (true, true);
    assert!(goal.is_finite() && ls.len() >= 2 && ls.len() % 2 == 0, "empty or incomplete file"); let (mut start, mut end) = (f64::MAX, None::<(f64, f64)>);
    for w in ls.chunks(2) {
        let t0 = std::time::Instant::now(); let c = Cert::read(w[0], w[1]); assert!(c.alpha >= 0.0 && c.alpha <= 1.0 && c.kappa > 0.0 && c.kappa < 1.0);
        assert!(c.v.iter().all(|x| x.abs() < 1e3), "a coefficient is not finite or too large"); // false also for NaN
        assert!(c.tau[0] < c.tau[1] && end.map_or(true, |(t, k)| t == c.tau[0] && k == c.kappa), "intervals not consecutive or different kappa");
        start = start.min(c.tau[0]); end = Some((c.tau[1], c.kappa));
        { let o = c.off(); pinned &= c.v[o[7]..o[9]].iter().all(|x| *x == 0.0); nuzero &= c.v[o[6]..o[7]].iter().all(|x| *x == 0.0); }
        let q = Pre { off: c.off(), g: c.gram(), c }; let c = &q.c; let (o0, rr) = labels(&q);
        let o0 = o0 - SLACK; let rr = rr + SLACK;
        if let Some(n) = auto { goal = ((rr - 2.0 * c.alpha) / (n - 1.5)).max(1e-4); } // enough for all sets with at least n points
        let w0 = goal + 3.0 + c.alpha - c.kappa * o0 + 2.0 * SLACK; // W >= w0 is what has to be shown
        // start boxes: phi cells (phi >= phi') times 8 intervals of theta
        let mut jobs = vec![]; for k in 0..c.m { for kk in 0..=k { for t in 0..8 { jobs.push((k, kk, t)); } } }
        let next = AtomicUsize::new(0); let cnt = AtomicUsize::new(0); let bad = std::sync::Mutex::new((0usize, f64::MAX, [0.0; 3], Vec::<[f64; 3]>::new()));
        std::thread::scope(|s| { for _ in 0..thr { s.spawn(|| loop {
            let n = next.fetch_add(1, SeqCst); if n >= jobs.len() { break; } let (k, kk, t) = jobs[n]; let m = c.m;
            let mut st = vec![([i(node(k, m), if k + 1 == m { PI } else { node(k + 1, m) }), i(node(kk, m), if kk + 1 == m { PI } else { node(kk + 1, m) }), i(PI * t as f64 / 8.0, PI * (t + 1) as f64 / 8.0)], 0)]; let mut loc = 0;
            while let Some((b, d)) = st.pop() {
                loc += 1;
                if k == kk && b[0].b < b[1].a { continue; } // symmetric to another box
                let (lb, j) = bound(&q, b, k, kk); if lb >= w0 { continue; }
                if dump.is_some() && d >= 9 { // only looks for points that violate the goal, one per box, and gives up on small boxes
                    let x = [0, 1, 2].map(|j| (b[j].a + b[j].b) / 2.0); let v = bound(&q, x.map(p), k, kk).0;
                    if v < w0 || d >= 22 { let mut g = bad.lock().unwrap(); g.0 += 1; if v < w0 { g.3.push(x); if v - w0 < g.1 { g.1 = v - w0; g.2 = x; } } continue; } }
                if d >= 60 { let mut g = bad.lock().unwrap(); g.0 += 1; if lb - w0 < g.1 { g.1 = lb - w0; g.2 = [b[0].a, b[1].a, b[2].a]; } if g.0 > 1000 { break; } continue; }
                let x = (b[j].a + b[j].b) / 2.0; let (mut e, mut f) = (b, b); e[j].b = x; f[j].a = x; st.push((e, d + 1)); st.push((f, d + 1));
            }
            cnt.fetch_add(loc, SeqCst);
        }); } });
        let g = bad.lock().unwrap(); let ok = g.0 == 0; all &= ok; let n0 = 1.0 + (rr - 2.0 * c.alpha) / goal; if ok { nmax = nmax.max(n0); }
        { let mut v = g.3.clone(); v.sort_by(|x, y| x.partial_cmp(y).unwrap()); let step = v.len() / 1500 + 1; pts += &v.iter().step_by(step).map(|x| format!("{:.6} {:.6} {:.6} ", x[0], x[1], x[2])).collect::<String>(); pts += "\n"; }
        println!("kappa {} alpha {} tau [{},{}] goal {} : {}  boxes {:.1e}  w0 {:.9} o0 {:.9} R {:.4}  n > {:.1}  {:.1}s {}", c.kappa, c.alpha, c.tau[0], c.tau[1], goal, if ok { "OK" } else { "NOT PROVED" }, cnt.load(SeqCst) as f64, w0 - SLACK, o0, rr, n0, t0.elapsed().as_secs_f64(), if ok { String::new() } else { format!("open {} worst {:.4} at {:?}", g.0, g.1, g.2) });
    }
    if let Some(f) = dump { std::fs::write(f, pts).unwrap(); }
    println!("{}", if !all { "SOME NOT PROVED".to_string() } else if start == 0.0 && end.unwrap().0 == 1.0 && goal > 0.0 { format!("ALL OK: the intervals cover [0,1]; {} {}(n-1) {} for every n {}", if pinned && nuzero { "on average, a point sees more than" } else if pinned { "some point sees more than" } else { "more than" }, end.unwrap().1, if pinned { "distances to the others," } else { "distances" }, if nmax < 3.0 { ">= 3".to_string() } else { format!("> {nmax:.1}") }) } else { format!("OK only for tau in [{},{}]", start, end.unwrap().0) });
    if !all { std::process::exit(1); }
}
