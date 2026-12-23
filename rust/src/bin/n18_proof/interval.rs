// interval arithmetic with outward rounding
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct I { pub a: f64, pub b: f64 }
pub fn dn(x: f64) -> f64 { x.next_down() }
pub fn up(x: f64) -> f64 { x.next_up() }
pub fn iv(x: f64) -> I { I { a: x, b: x } }

impl std::ops::Add for I {
    type Output = I;
    fn add(self, o: I) -> I { I { a: dn(self.a + o.a), b: up(self.b + o.b) } }
}

impl std::ops::Sub for I {
    type Output = I;
    fn sub(self, o: I) -> I { I { a: dn(self.a - o.b), b: up(self.b - o.a) } }
}

impl std::ops::Neg for I { type Output = I; fn neg(self) -> I { I { a: -self.b, b: -self.a } } }

impl std::ops::Mul for I {
    type Output = I;
    fn mul(self, o: I) -> I {
        let (p, q, r, s) = (self.a * o.a, self.a * o.b, self.b * o.a, self.b * o.b);
        I { a: dn(p.min(q).min(r.min(s))), b: up(p.max(q).max(r.max(s))) }
    }
}

impl I {
    pub fn w(self) -> f64 { self.b - self.a }
    pub fn mid(self) -> f64 { 0.5 * (self.a + self.b) }
    pub fn has0(self) -> bool { self.a <= 0.0 && self.b >= 0.0 }
    pub fn meet(self, o: I) -> Option<I> {
        let r = I { a: self.a.max(o.a), b: self.b.min(o.b) };
        if r.a <= r.b { Some(r) } else { None }
    }
    pub fn hits(self, o: I) -> bool { self.a <= o.b && o.a <= self.b }
    pub fn sq(self) -> I {
        let m = self.a.abs().max(self.b.abs());
        I {
            a: if self.has0() { 0.0 } else { dn(self.a.abs().min(self.b.abs()).powi(2)).max(0.0) },
            b: up(m * m)
        }
    }
    pub fn sqrt(self) -> I { I { a: dn(self.a.max(0.0).sqrt()).max(0.0), b: up(self.b.max(0.0).sqrt()) } }
    // None if the divisor contains 0
    pub fn div(self, o: I) -> Option<I> {
        if o.has0() { return None; }
        let (p, q, r, s) = (self.a / o.a, self.a / o.b, self.b / o.a, self.b / o.b);
        Some(I { a: dn(p.min(q).min(r.min(s))), b: up(p.max(q).max(r.max(s))) })
    }
}
