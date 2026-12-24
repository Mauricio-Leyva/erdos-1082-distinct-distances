//! Looks for certificates by maximising a smoothed margin with L-BFGS. Not part of the proof:
//! whatever it writes is checked by `verify`.
//! usage: optimize new <kappa> <l> <m> <samples per phi cell> <samples theta> <seconds> <out> <threads> alpha,tau0,tau1 ...
//!        optimize fix <file> <points> <samples per phi cell> <samples theta> <seconds> <threads> <goal>
//!        optimize tune <file> <out> <kappa> <n> <l> <m> <samples per phi cell> <samples theta> <seconds> <threads> [points]
//! With the environment variable PINNED set, the multipliers e, e' are kept equal to 0 (bound for one point).
//! With NUZERO set as well, nu is kept equal to 0 (bound for the average number of distances seen from a point).
//! `tune` starts from the certificates of a file, changes kappa and the grid, and aims at all sets with at least n points (n = 3: all sets);
//! `fix` improves the certificates of a file, adding the violating points found by `verify`.
use std::f64::consts::PI;
use std::time::Instant;
use weighted::*;

struct Prob { c: Cert, off: [usize; 11], smp: Vec<S>, np: usize, nt: usize, ph: Vec<(usize, f64, f64, f64)>, cq: Vec<f64>, oz: Vec<(usize, f64, f64)>, rho: f64, pinned: bool, nuzero: bool }
struct S { i: u16, j: u16, t: u32, u: u16, fu: f32 }

const PEN: f64 = 5.0;

impl Prob {
    fn new(kappa: f64, alpha: f64, tau: [f64; 2], l: usize, m: usize, np: usize, nt: usize, extra: &[f64], rho: f64) -> Prob {
        let c = Cert { kappa, alpha, tau, l, m, v: vec![] };
        // sample heights: midpoints and the pole phi = pi; (cell, fraction, z, s)
        let mut hs: Vec<f64> = (0..=np * m).map(|i| PI * i as f64 / (np * m) as f64).collect(); let np = hs.len();
        let hgt = |p: f64| { let x = p / PI * m as f64; let k = (x as usize).min(m - 1); (k, x - k as f64, -p.cos(), p.sin().abs()) };
        let mut smp = vec![]; let mut cq = vec![];
        let mut add = |i: usize, j: usize, u: f64, th: f64| { let x = u * l as f64; let k = (x as usize).min(l - 1);
            smp.push(S { i: i as u16, j: j as u16, t: smp.len() as u32, u: k as u16, fu: (x - k as f64) as f32 }); cq.extend((0..Q).map(|q| (q as f64 * th).cos())); };
        for i in 0..np { for j in 0..=i {
            if i == np - 1 { for t in 0..=nt { add(i, j, 1.0, PI * t as f64 / nt as f64); } if j == i { for t in 0..4 * l { add(i, j, t as f64 / (4 * l) as f64, 0.0); } } continue; }
            let (a, b) = ((hs[i] / 2.0).tan(), (hs[j] / 2.0).tan());
            for t in 0..=nt { let th = PI * t as f64 / nt as f64; let r = (a * a + b * b - 2.0 * a * b * th.cos()).max(0.0).sqrt(); add(i, j, (r / R0).atan() * 2.0 / PI, th); }
            // the same pair, equally spaced in u (this reaches the small angles)
            let f = |r: f64| (r / R0).atan() * 2.0 / PI; let (u0, u1) = (f((a - b).abs()), f(a + b)); let k0 = (u0 * 2.0 * l as f64).ceil() as usize; let k1 = (u1 * 2.0 * l as f64).floor() as usize;
            for k in k0..=k1 { let u = k as f64 / (2 * l) as f64; let r = R0 * (u * PI / 2.0).tan(); let c = (a * a + b * b - r * r) / (2.0 * a * b); if a * b > 0.0 && c.abs() <= 1.0 { add(i, j, u, c.acos()); } }
        }}
        for e in extra.chunks(3) { let n = hs.len(); hs.push(e[0]); hs.push(e[1]); let (a, b) = ((e[0] / 2.0).tan(), (e[1] / 2.0).tan());
            let r = ((a - b) * (a - b) + 2.0 * a * b * (1.0 - e[2].cos())).sqrt(); add(n, n + 1, if r.is_finite() { (r / R0).atan() * 2.0 / PI } else { 1.0 }, e[2]); }
        let ph: Vec<_> = hs.iter().map(|&p| hgt(p)).collect(); let np = hs.len();
        let off = c.off();
        let oz = (0..=4 * m).map(|i| { let p = PI * i as f64 / (4 * m) as f64; let k = (i / 4).min(m - 1); (k, i as f64 / 4.0 - k as f64, -p.cos()) }).collect();
        Prob { c, off, smp, np, nt, ph, cq, oz, rho, pinned: std::env::var("PINNED").is_ok(), nuzero: std::env::var("NUZERO").is_ok() }
    }
    /// returns the margin (smoothed with temperature t, or exact on the samples if t = 0) and the gradient
    fn eval(&self, v: &[f64], t: f64, g: &mut [f64]) -> f64 {
        let (nz, al, kap, o) = (self.c.nz(), self.c.alpha, self.c.kappa, &self.off);
        let hard = t == 0.0;
        g.iter_mut().for_each(|x| *x = 0.0);
        let f = &v[o[9]..];
        // PSD part at the sample heights: rows H_q[i][k] = sum_a N_a(phi_i) F_q[a][k]
        let mut h = vec![0.0; Q * self.np * nz];
        for q in 0..Q { for i in 0..self.np { let (k, w, _, _) = self.ph[i]; for b in 0..nz {
            h[(q * self.np + i) * nz + b] = (1.0 - w) * f[(q * nz + k) * nz + b] + w * f[(q * nz + k + 1) * nz + b]; }}}
        let ev = |o: usize, i: usize| { let (k, w, _, _) = self.ph[i]; v[o + k] * (1.0 - w) + v[o + k + 1] * w };
        let hv: Vec<[f64; 4]> = (0..self.np).map(|i| [ev(o[3], i), ev(o[4], i), ev(o[5], i), ev(o[6], i)]).collect();
        let mut w = vec![0.0; self.smp.len()];
        let mut base = [0.0; Q + 3];
        let (mut li, mut lj) = (usize::MAX, usize::MAX);
        let get = |o: usize, u: usize, fu: f64, i: usize| { let (k, w, _, _) = self.ph[i]; let p = o + u * nz + k;
            (1.0 - fu) * ((1.0 - w) * v[p] + w * v[p + 1]) + fu * ((1.0 - w) * v[p + nz] + w * v[p + nz + 1]) };
        for (n, s) in self.smp.iter().enumerate() {
            let (i, j, u, fu) = (s.i as usize, s.j as usize, s.u as usize, s.fu as f64);
            let ((_, _, zi, si), (_, _, zj, sj)) = (self.ph[i], self.ph[j]);
            if i != li || j != lj { li = i; lj = j;
                for q in 0..Q { base[q] = (0..nz).map(|b| h[(q * self.np + i) * nz + b] * h[(q * self.np + j) * nz + b]).sum(); }
                base[Q] = (hv[j][0] * zi + hv[i][0] * zj) / 2.0 + (hv[j][1] * zi * zi + hv[i][1] * zj * zj) / 2.0 + kap * (hv[i][3] + hv[j][3]) / 2.0;
                base[Q + 1] = (hv[j][2] * si + hv[i][2] * sj) / 2.0; base[Q + 2] = (hv[i][1] + hv[j][1]) / 2.0; }
            let ct = &self.cq[s.t as usize * Q..];
            let mut x = get(o[0], u, fu, i) + get(o[0], u, fu, j)
                + al * (get(o[1], u, fu, i) * zj + get(o[1], u, fu, j) * zi + (get(o[2], u, fu, i) * sj + get(o[2], u, fu, j) * si) * ct[1]);
            x -= base[Q] + base[Q + 1] * ct[1]; for q in 0..Q { x -= base[q] * ct[q]; }
            w[n] = x;
        }
        // two ends of the tau interval
        let ta = self.c.tau;
        let l2 = |s: &S| (hv[s.i as usize][1] + hv[s.j as usize][1]) / 2.0;
        let mut wm = f64::MAX;
        for (n, s) in self.smp.iter().enumerate() { let e = l2(s); wm = wm.min(w[n] + (ta[0] * e).min(ta[1] * e)); }
        let nu = self.c.nu();
        // label constraints at u-nodes and sample heights
        let mut oo = vec![0.0; nu * self.oz.len()]; let mut qq = vec![(0.0, 0.0); oo.len()];
        for a in 0..nu { for (b, &(k, fz, z)) in self.oz.iter().enumerate() {
            let gt = |o: usize| v[o + a * nz + k] * (1.0 - fz) + v[o + a * nz + k + 1] * fz;
            let (x, y1, y2) = (gt(o[0]), gt(o[1]), gt(o[2]));
            let (q0, dq) = if hard { ((0..14).map(|j| 2.0 * x * j as f64 - (j * j) as f64).fold(0.0, f64::max), 0.0) } else {
                let c0 = x.round().max(0.0).min(13.0); let m0 = 2.0 * x * c0 - c0 * c0; let (mut zz, mut dd) = (0.0, 0.0);
                for j in 0..14 { let j = j as f64; let e = ((2.0 * x * j - j * j - m0) / t).exp(); zz += e; dd += e * 2.0 * j; }
                (m0 + t * zz.ln(), dd / zz) };
            qq[a * self.oz.len() + b] = (dq, z);
            oo[a * self.oz.len() + b] = -q0 - al * (y1 * y1 + y2 * y2) + v[o[7] + a] * z + v[o[8] + a] * z * z + v[o[6] + k] * (1.0 - fz) + v[o[6] + k + 1] * fz;
        }}
        let mut om = f64::MAX;
        for a in 0..nu { let e = -v[o[8] + a]; for b in 0..self.oz.len() { om = om.min(oo[a * self.oz.len() + b] + (ta[0] * e).min(ta[1] * e)); } }
        // largest diagonal term R at the sample heights; it costs rho = 1/(n-1)
        let rr: Vec<[f64; 2]> = (0..self.np).map(|i| { let (_, _, z, s) = self.ph[i]; let x = hv[i][0] * z + hv[i][1] * z * z + hv[i][2] * s + (0..Q).map(|q| h[(q * self.np + i) * nz..(q * self.np + i + 1) * nz].iter().map(|x| x * x).sum::<f64>()).sum::<f64>();
            [x - ta[0] * hv[i][1], x - ta[1] * hv[i][1]] }).collect();
        let rm = rr.iter().map(|x| x[0].max(x[1])).fold(f64::MIN, f64::max); let rho = self.rho;
        if hard { return wm + kap * om - 3.0 - al - if rho >= 0.5 { PEN * (rm - 2.0 * al + 0.03).max(0.0).powi(2) } else { rho * (rm - 2.0 * al) }; }
        // For each end of the interval the margin is min W + kappa min O; both ends share one softmin
        let mut z1 = 0.0; let mut pw = vec![[0.0; 2]; w.len()];
        for (n, s) in self.smp.iter().enumerate() { let e = l2(s); let mult = if s.i == s.j { 1.0 } else { 2.0 };
            for c in 0..2 { let y = (w[n] + ta[c] * e - wm) / t; if y < 34.0 { let p = mult * (-y).exp(); pw[n][c] = p; z1 += p; } } }
        let mut z2 = 0.0; let mut po = vec![[0.0; 2]; oo.len()];
        for a in 0..nu { for b in 0..self.oz.len() { let n = a * self.oz.len() + b; for c in 0..2 { let y = (oo[n] - ta[c] * v[o[8] + a] - om) / t; if y < 34.0 { let p = (-y).exp(); po[n][c] = p; z2 += p; } } } }
        let mut z3 = 0.0; let mut pr = vec![[0.0; 2]; self.np]; if rho > 0.0 { for i in 0..self.np { for c in 0..2 { let y = (rm - rr[i][c]) / t; if y < 34.0 { pr[i][c] = (-y).exp(); z3 += pr[i][c]; } } } } else { z3 = 1.0; }
        let val = wm - t * z1.ln() + kap * (om - t * z2.ln())  - 3.0 - al;
        // n = 3 means all n: then only R <= 2 alpha is needed
        let sr = rm + t * z3.ln() - 2.0 * al; let ex = (sr + 0.03).max(0.0); let (val, rho) = if rho >= 0.5 { (val - PEN * ex * ex, 2.0 * PEN * ex) } else { (val - rho * sr, rho) };
        // gradient
        let mut gh = vec![[0.0; 4]; self.np]; let mut gm = vec![0.0; Q * self.np * nz]; let mut acc = [0.0; Q];
        let (mut li, mut lj) = (usize::MAX, usize::MAX);
        let mut flush = |i: usize, j: usize, acc: &mut [f64; Q]| { if i == usize::MAX { return; } for q in 0..Q { let a = acc[q]; if a != 0.0 { for b in 0..nz {
            let (x, y) = (h[(q * self.np + i) * nz + b], h[(q * self.np + j) * nz + b]); gm[(q * self.np + i) * nz + b] -= a * y; gm[(q * self.np + j) * nz + b] -= a * x; } } acc[q] = 0.0; } };
        for (n, s) in self.smp.iter().enumerate() {
            let p = (pw[n][0] + pw[n][1]) / z1; if p == 0.0 { continue; }
            let pt = (pw[n][0] * ta[0] + pw[n][1] * ta[1]) / z1;
            let (i, j, u, fu) = (s.i as usize, s.j as usize, s.u as usize, s.fu as f64);
            if i != li || j != lj { flush(li, lj, &mut acc); li = i; lj = j; }
            let ((_, _, zi, si), (_, _, zj, sj)) = (self.ph[i], self.ph[j]);
            let ct = &self.cq[s.t as usize * Q..]; for q in 0..Q { acc[q] += p * ct[q]; }
            let mut add = |o: usize, i: usize, x: f64| { let (k, w, _, _) = self.ph[i]; let q = o + u * nz + k;
                g[q] += x * (1.0 - fu) * (1.0 - w); g[q + 1] += x * (1.0 - fu) * w; g[q + nz] += x * fu * (1.0 - w); g[q + nz + 1] += x * fu * w; };
            add(o[0], i, p); add(o[0], j, p); add(o[1], i, p * al * zj); add(o[1], j, p * al * zi); add(o[2], i, p * al * sj * ct[1]); add(o[2], j, p * al * si * ct[1]);
            gh[j][0] -= p * zi / 2.0; gh[i][0] -= p * zj / 2.0; gh[j][1] -= (p * zi * zi - pt) / 2.0; gh[i][1] -= (p * zj * zj - pt) / 2.0;
            gh[j][2] -= p * si * ct[1] / 2.0; gh[i][2] -= p * sj * ct[1] / 2.0; gh[i][3] -= p * kap / 2.0; gh[j][3] -= p * kap / 2.0;
        }
        flush(li, lj, &mut acc);
        if rho > 0.0 { for i in 0..self.np { let p = -rho * (pr[i][0] + pr[i][1]) / z3; if p == 0.0 { continue; } let pt = -rho * (pr[i][0] * ta[0] + pr[i][1] * ta[1]) / z3; let (_, _, z, s) = self.ph[i];
            gh[i][0] += p * z; gh[i][1] += p * z * z - pt; gh[i][2] += p * s; for q in 0..Q { for b in 0..nz { let e = (q * self.np + i) * nz + b; gm[e] += 2.0 * p * h[e]; } } } }
        for i in 0..self.np { let (k, w, _, _) = self.ph[i]; for c in 0..4 { g[o[3 + c] + k] += gh[i][c] * (1.0 - w); g[o[3 + c] + k + 1] += gh[i][c] * w; }
            for q in 0..Q { for b in 0..nz { let x = gm[(q * self.np + i) * nz + b]; g[o[9] + (q * nz + k) * nz + b] += x * (1.0 - w); g[o[9] + (q * nz + k + 1) * nz + b] += x * w; } } }
        for a in 0..nu { for (b, &(k, fz, z)) in self.oz.iter().enumerate() { let n = a * self.oz.len() + b;
            let p = kap * (po[n][0] + po[n][1]) / z2; if p == 0.0 { continue; } let pt = kap * (po[n][0] * ta[0] + po[n][1] * ta[1]) / z2;
            let mut ad = |o: usize, x: f64| { g[o] += x * (1.0 - fz); g[o + 1] += x * fz; };
            let gt = |o: usize| v[o + a * nz + k] * (1.0 - fz) + v[o + a * nz + k + 1] * fz;
            ad(o[0] + a * nz + k, -p * qq[n].0); ad(o[1] + a * nz + k, -2.0 * al * p * gt(o[1])); ad(o[2] + a * nz + k, -2.0 * al * p * gt(o[2])); ad(o[6] + k, p);
            g[o[7] + a] += p * z; g[o[8] + a] += p * z * z - pt; } }
        if self.pinned { g[o[7]..o[9]].iter_mut().for_each(|x| *x = 0.0); }
        if self.nuzero { g[o[6]..o[7]].iter_mut().for_each(|x| *x = 0.0); } // nu stays 0 (bound for the average) // the multipliers e, e' stay as they are (zero)
        val
    }
}

fn dot(a: &[f64], b: &[f64]) -> f64 { a.iter().zip(b).map(|(x, y)| x * y).sum() }

fn solve(p: &mut Prob, secs: f64, start: Option<Vec<f64>>, temps: &[f64]) -> (f64, Vec<f64>, usize) {
    let n = Cert::len(p.c.l, p.c.m);
    let mut x = start.unwrap_or_else(|| { let mut x = vec![0.0; n]; let mut s = 88172645463325252u64;
        for i in 0..p.off[1] { x[i] = 2.6; } for i in p.off[9]..n { s ^= s << 13; s ^= s >> 7; s ^= s << 17; x[i] = 0.2 * ((s >> 11) as f64 / 2f64.powi(53) - 0.5); } x });
    let t0 = Instant::now(); let mut g = vec![0.0; n]; let mut best = (f64::MIN, x.clone()); let mut its = 0;
    for (k, &t) in temps.iter().enumerate() {
        let lim = secs * (k + 1) as f64 / temps.len() as f64;
        let mut f = p.eval(&x, t, &mut g); let mut mem: Vec<(Vec<f64>, Vec<f64>, f64)> = vec![]; let mut stall = 0;
        while t0.elapsed().as_secs_f64() < lim {
            its += 1;
            // ascent direction d = H g
            let mut d = g.clone(); let mut al = vec![0.0; mem.len()];
            for (i, (s, y, r)) in mem.iter().enumerate().rev() { al[i] = r * dot(s, &d); for q in 0..n { d[q] -= al[i] * y[q]; } }
            if let Some((s, y, _)) = mem.last() { let c = dot(s, y) / dot(y, y); d.iter_mut().for_each(|q| *q *= c); } else { let c = 0.1 / dot(&d, &d).sqrt(); d.iter_mut().for_each(|q| *q *= c); }
            for (i, (s, y, r)) in mem.iter().enumerate() { let b = r * dot(y, &d); for q in 0..n { d[q] += s[q] * (al[i] - b); } }
            let gd = dot(&g, &d); if gd <= 0.0 { mem.clear(); stall += 1; if stall > 3 { break; } continue; }
            let (mut lo, mut hi, mut a) = (0.0, f64::INFINITY, 1.0); let mut g2 = vec![0.0; n]; let mut ok = false; let mut x2 = x.clone(); let mut f2 = f;
            for _ in 0..25 {
                for q in 0..n { x2[q] = x[q] + a * d[q]; } f2 = p.eval(&x2, t, &mut g2);
                if !(f2 >= f + 1e-4 * a * gd) { hi = a; } else if dot(&g2, &d) > 0.9 * gd { lo = a; } else { ok = true; break; }
                a = if hi.is_finite() { (lo + hi) / 2.0 } else { 2.0 * a };
            }
            if !ok && !(f2 > f) { mem.clear(); stall += 1; if stall > 3 { break; } continue; }
            let s: Vec<f64> = (0..n).map(|q| x2[q] - x[q]).collect(); let y: Vec<f64> = (0..n).map(|q| g[q] - g2[q]).collect(); let sy = dot(&s, &y);
            if sy > 1e-14 { mem.push((s, y, 1.0 / sy)); if mem.len() > 25 { mem.remove(0); } }
            if f2 - f < 1e-9 { stall += 1; if stall > 20 { break; } } else { stall = 0; }
            x.copy_from_slice(&x2); g.copy_from_slice(&g2); f = f2;
        }
        let h = p.eval(&x, 0.0, &mut g); if h > best.0 { best = (h, x.clone()); }
    }
    (best.0, best.1, its)
}

fn main() {
    let a: Vec<String> = std::env::args().collect(); let f = |i: usize| a[i].parse::<f64>().unwrap();
    for rho in [0.05, 0.5] { // gradient test on a small instance
        let mut p = Prob::new(0.36, 0.7, [0.1, 0.12], 6, 4, 2, 7, &[1.0, 1.1, 0.2, 2.0, 0.5, 1.0], rho); p.pinned = false; p.nuzero = false; let n = Cert::len(6, 4); let mut s = 1234567u64;
        let x: Vec<f64> = (0..n).map(|i| { s ^= s << 13; s ^= s >> 7; s ^= s << 17; (if i < p.off[1] { 2.5 } else { 0.0 }) + (s % 1000) as f64 / 2000.0 - 0.25 }).collect();
        let mut g = vec![0.0; n]; let mut e = vec![0.0; n]; p.eval(&x, 0.5, &mut g); let mut worst = 0f64;
        for i in 0..n { let (mut y, mut z) = (x.clone(), x.clone()); y[i] += 1e-5; z[i] -= 1e-5; let d = (p.eval(&y, 0.5, &mut e) - p.eval(&z, 0.5, &mut e)) / 2e-5; worst = worst.max((d - g[i]).abs()); }
        assert!(worst < 1e-6, "gradient error {worst}"); }
    let next = std::sync::atomic::AtomicUsize::new(0);
    let run = |jobs: Vec<(Cert, Vec<f64>)>, np: usize, nt: usize, secs: f64, thr: usize, fresh: bool, rho: f64| -> Vec<Cert> {
        let out = std::sync::Mutex::new(jobs.iter().map(|j| j.0.clone()).collect::<Vec<_>>());
        std::thread::scope(|s| { for _ in 0..thr { s.spawn(|| loop {
            let i = next.fetch_add(1, std::sync::atomic::Ordering::SeqCst); if i >= jobs.len() { break; } let (c, e) = &jobs[i]; if !fresh && e.is_empty() { continue; }
            let mut p = Prob::new(c.kappa, c.alpha, c.tau, c.l, c.m, np, nt, e, rho);
            let (b, x, it) = if fresh { solve(&mut p, secs, None, &[0.3, 0.1, 0.03, 0.01, 0.004]) } else { solve(&mut p, secs, Some(c.v.clone()), &[0.01, 0.004, 0.002]) };
            println!("alpha {:.2} tau [{:.4},{:.4}] margin on {} samples: {:.4}  ({} iterations)", c.alpha, c.tau[0], c.tau[1], p.smp.len(), b, it); assert!(p.np + p.nt > 0);
            out.lock().unwrap()[i].v = x;
        }); } }); out.into_inner().unwrap() };
    let (res, file) = if a[1] == "new" {
        let jobs = a[10..].iter().map(|s| { let j: Vec<f64> = s.split(',').map(|x| x.parse().unwrap()).collect(); (Cert { kappa: f(2), alpha: j[0], tau: [j[1], j[2]], l: f(3) as usize, m: f(4) as usize, v: vec![] }, vec![]) }).collect();
        (run(jobs, f(5) as usize, f(6) as usize, f(7), f(9) as usize, true, 0.0), a[8].clone())
    } else if a[1] == "tune" {
        let t = std::fs::read_to_string(&a[2]).unwrap(); let w: Vec<&str> = t.lines().collect(); let pts = a.get(12).map(|p| std::fs::read_to_string(p).unwrap()); let pts: Vec<&str> = pts.as_deref().map_or(vec![], |p| p.lines().collect());
        let jobs = w.chunks(2).enumerate().map(|(i, w)| { let mut c = Cert::read(w[0], w[1]).regrid(f(6) as usize, f(7) as usize); c.kappa = f(4); if std::env::var("PINNED").is_ok() { let o = c.off(); c.v[o[7]..o[9]].iter_mut().for_each(|x| *x = 0.0); } if std::env::var("NUZERO").is_ok() { let o = c.off(); c.v[o[6]..o[7]].iter_mut().for_each(|x| *x = 0.0); }
            (c, pts.get(i).map_or(vec![0.5, 0.4, 0.3], |e| e.split_whitespace().map(|x| x.parse().unwrap()).collect())) }).collect();
        (run(jobs, f(8) as usize, f(9) as usize, f(10), f(11) as usize, false, 1.0 / (f(5) - 1.0)), a[3].clone())
    } else {
        let t = std::fs::read_to_string(&a[2]).unwrap(); let l: Vec<&str> = t.lines().collect(); let e = std::fs::read_to_string(&a[3]).unwrap();
        let jobs = l.chunks(2).zip(e.lines()).map(|(w, e)| (Cert::read(w[0], w[1]), e.split_whitespace().map(|x| x.parse().unwrap()).collect())).collect();
        (run(jobs, f(4) as usize, f(5) as usize, f(6), f(7) as usize, false, 0.0), a[2].clone())
    };
    std::fs::write(file, res.iter().map(|c| c.write()).collect::<String>()).unwrap();
}
