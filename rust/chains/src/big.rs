// signed integers of 1024 bits, two's complement; overflow is excluded by the size checks of the callers (see bits())
pub const W: usize = 16;
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct Big(pub [u64; W]);

impl Big {
    pub const ZERO: Big = Big([0; W]);
    pub fn from(x: i128) -> Big {
        let mut r = [if x < 0 { u64::MAX } else { 0 }; W];
        r[0] = x as u64;
        r[1] = (x >> 64) as u64;
        Big(r)
    }
    pub fn neg(self) -> bool { self.0[W - 1] >> 63 == 1 }
    pub fn is0(&self) -> bool { self.0.iter().all(|x| *x == 0) }
    pub fn add(self, o: Big) -> Big {
        let mut r = [0; W];
        let mut c = 0u128;
        for i in 0..W {
            let s = self.0[i] as u128 + o.0[i] as u128 + c;
            r[i] = s as u64;
            c = s >> 64;
        }
        Big(r)
    }
    pub fn minus(self) -> Big {
        let mut r = [0; W];
        let mut c = 1u128;
        for i in 0..W {
            let s = !self.0[i] as u128 + c;
            r[i] = s as u64;
            c = s >> 64;
        }
        Big(r)
    }
    pub fn sub(self, o: Big) -> Big { self.add(o.minus()) }
    pub fn abs(self) -> Big { if self.neg() { self.minus() } else { self } }
    // bits of |x|
    pub fn bits(&self) -> u32 {
        let a = self.abs();
        for i in (0..W).rev() { if a.0[i] != 0 { return i as u32 * 64 + 64 - a.0[i].leading_zeros(); } }
        0
    }
    pub fn mul_small(self, m: i64) -> Big {
        assert!(self.bits() + 64 < 1023);
        let (n, a) = (self.neg() ^ (m < 0), self.abs());
        let u = m.unsigned_abs() as u128;
        let mut r = [0; W];
        let mut c = 0u128;
        for i in 0..W {
            let s = a.0[i] as u128 * u + c;
            r[i] = s as u64;
            c = s >> 64;
        }
        let r = Big(r);
        if n { r.minus() } else { r }
    }
    pub fn mul(self, o: Big) -> Big {
        assert!(self.bits() + o.bits() < 1023);
        let n = self.neg() ^ o.neg();
        let (a, b) = (self.abs(), o.abs());
        let mut r = [0u64; W];
        for i in 0..W {
            if a.0[i] == 0 { continue; }
            let mut c = 0u128;
            for j in 0..W - i {
                let s = a.0[i] as u128 * b.0[j] as u128 + r[i + j] as u128 + c;
                r[i + j] = s as u64;
                c = s >> 64;
            }
        }
        let r = Big(r);
        if n { r.minus() } else { r }
    }
    pub fn lt(&self, o: &Big) -> bool { self.sub(*o).neg() }
    pub fn shl(self, k: u32) -> Big {
        let (q, s) = ((k / 64) as usize, k % 64);
        let mut r = [0; W];
        for i in (q..W).rev() {
            r[i] = self.0[i - q] << s | if s > 0 && i > q { self.0[i - q - 1] >> (64 - s) } else { 0 };
        }
        Big(r)
    }
    pub fn shr1(self) -> Big {
        let mut r = [0; W];
        for i in 0..W { r[i] = self.0[i] >> 1 | if i + 1 < W { self.0[i + 1] << 63 } else { 0 }; }
        Big(r)
    }
    // non-negative operands
    pub fn divrem(self, d: Big) -> (Big, Big) {
        let (mut r, mut q) = (self, Big::ZERO);
        let (a, b) = (self.bits(), d.bits());
        if a < b { return (q, r); }
        let mut t = d.shl(a - b);
        for k in (0..=a - b).rev() {
            if !r.lt(&t) { r = r.sub(t); q.0[(k / 64) as usize] |= 1 << (k % 64); }
            t = t.shr1();
        }
        (q, r)
    }
    pub fn rem(&self, p: u64) -> u64 {
        let a = self.abs();
        let mut c = 0u128;
        for i in (0..W).rev() { c = (c << 64 | a.0[i] as u128) % p as u128; }
        let c = c as u64;
        if self.neg() && c > 0 { p - c } else { c }
    }
    pub fn to_i128(&self) -> Option<i128> {
        if self.bits() < 126 { Some((self.0[1] as i128) << 64 | self.0[0] as i128) } else { None }
    }
    // lower and upper bound
    pub fn f64(&self) -> (f64, f64) {
        let a = self.abs();
        let mut x = 0.0f64;
        for i in (0..W).rev() { x = x * 18446744073709551616.0 + a.0[i] as f64; }
        let (l, h) = (x * (1.0 - 1e-14), x * (1.0 + 1e-14));
        if self.neg() { (-h, -l) } else { (l, h) }
    }
}

pub fn gcd(a: Big, b: Big) -> Big {
    let (mut a, mut b) = (a.abs(), b.abs());
    while !b.is0() {
        let r = a.divrem(b).1;
        a = b;
        b = r;
    }
    a
}

#[test]
fn t() {
    let a = Big::from(-123456789012345678901234567890123456);
    let b = Big::from(98765432109876543210987);
    let c = a.mul(b);
    assert_eq!(c.abs().divrem(b).0, a.abs());
    assert!(c.abs().add(Big::from(5)).divrem(b).1 == Big::from(5));
    assert_eq!(a.add(b).sub(b), a);
    assert_eq!(a.rem(268435399) as i128, (-123456789012345678901234567890123456i128).rem_euclid(268435399));
    let d = c.mul(c);
    assert_eq!(d.divrem(c.abs()).0, c.abs());
    assert_eq!(gcd(c, b), b);
    assert!((c.f64().0 / (-123456789012345678901234567890123456f64 * 98765432109876543210987f64) - 1.0).abs() <
            1e-12);
    assert_eq!(a.mul_small(-7), Big::from(-123456789012345678901234567890123456 * -7));
    assert_eq!(a.to_i128(), Some(-123456789012345678901234567890123456));
    assert_eq!(b.shl(70).shr1(), b.shl(69));
}
