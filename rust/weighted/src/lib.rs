//! Certificates for the weighted isosceles count (see WEIGHTED_1082.md).
//!
//! Points of the plane are written as (rho, theta), with phi = 2 atan(rho) in [0, pi) and height
//! z = -cos(phi) on the unit sphere. Distances r are written as u = (2/pi) atan(r / R0) in [0, 1).
//! All functions of a certificate are piecewise linear on uniform grids in u and in phi.

pub const R0: f64 = 1.3;
pub const Q: usize = 8; // Fourier modes of the positive semidefinite part

#[derive(Clone)]
pub struct Cert {
    pub kappa: f64,
    pub alpha: f64,
    pub tau: [f64; 2],
    pub l: usize,          // intervals in u
    pub m: usize,          // intervals in phi
    pub v: Vec<f64>,       // all coefficients, in the order of `off`
}

impl Cert {
    pub fn nz(&self) -> usize { self.m + 1 }
    pub fn nu(&self) -> usize { self.l + 1 }
    /// offsets: A, B, C (nu*nz each), l1, l2, l3, nu (nz each), e1, e2 (nu each), factors (Q*nz*nz)
    pub fn off(&self) -> [usize; 11] {
        let (a, z, u) = (self.nu() * self.nz(), self.nz(), self.nu());
        let s = [a, a, a, z, z, z, z, u, u, Q * z * z];
        let mut o = [0; 11];
        for i in 0..10 { o[i + 1] = o[i] + s[i]; }
        o
    }
    pub fn len(l: usize, m: usize) -> usize { 3 * (l + 1) * (m + 1) + 4 * (m + 1) + 2 * (l + 1) + Q * (m + 1) * (m + 1) }
    /// Gram matrices G_q = F_q F_q^T, row-major, one after the other
    pub fn gram(&self) -> Vec<f64> {
        let z = self.nz();
        let f = &self.v[self.off()[9]..];
        let mut g = vec![0.0; Q * z * z];
        for q in 0..Q { for i in 0..z { for j in 0..z {
            g[(q * z + i) * z + j] = (0..z).map(|k| f[(q * z + i) * z + k] * f[(q * z + j) * z + k]).sum();
        }}}
        g
    }
    /// the same functions on another grid (exact if the new grid refines the old one)
    pub fn regrid(&self, l: usize, m: usize) -> Cert {
        if l == self.l && m == self.m { return self.clone(); }
        let pos = |i: usize, n: usize, old: usize| { let x = i as f64 / n as f64 * old as f64; let k = (x as usize).min(old - 1); (k, x - k as f64) };
        let (o, z) = (self.off(), self.nz()); let mut v = vec![];
        let row = |a: usize| -> Vec<f64> { (0..=m).map(|i| { let (k, w) = pos(i, m, self.m); self.v[a + k] * (1.0 - w) + self.v[a + k + 1] * w }).collect() };
        for t in 0..3 { for i in 0..=l { let (k, w) = pos(i, l, self.l); let (p, q) = (row(o[t] + k * z), row(o[t] + (k + 1) * z)); v.extend(p.iter().zip(&q).map(|(x, y)| x * (1.0 - w) + y * w)); } }
        for t in 3..7 { v.extend(row(o[t])); }
        for t in 7..9 { for i in 0..=l { let (k, w) = pos(i, l, self.l); v.push(self.v[o[t] + k] * (1.0 - w) + self.v[o[t] + k + 1] * w); } }
        for q in 0..Q { for i in 0..=m { let (k, w) = pos(i, m, self.m); for b in 0..=m { v.push(if b < z { let e = o[9] + (q * z + k) * z + b; self.v[e] * (1.0 - w) + self.v[e + z] * w } else { 0.001 * ((i * 7 + b * 3 + q) % 11) as f64 - 0.005 }); } } }
        Cert { l, m, v, ..self.clone() }
    }
    pub fn write(&self) -> String {
        let mut s = format!("{} {} {} {} {} {}\n", self.kappa, self.alpha, self.tau[0], self.tau[1], self.l, self.m);
        for x in &self.v { s += &format!("{:.7} ", x); }
        s + "\n"
    }
    pub fn read(a: &str, b: &str) -> Cert {
        let h: Vec<f64> = a.split_whitespace().map(|x| x.parse().unwrap()).collect();
        let c = Cert { kappa: h[0], alpha: h[1], tau: [h[2], h[3]], l: h[4] as usize, m: h[5] as usize,
            v: b.split_whitespace().map(|x| x.parse().unwrap()).collect() };
        assert_eq!(c.v.len(), Cert::len(c.l, c.m));
        c
    }
}
