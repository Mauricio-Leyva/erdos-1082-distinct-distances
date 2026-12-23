// All zeros of a homogeneous ideal with finitely many zeros, from the exact dual space in one degree.
// If x is a zero, c U_a = x_a w for every a, where c are the coordinates of the evaluation at x in the dual basis and
// U_a are its contractions with x_a.  With l = sum r_a x_a, u = sum s_a x_a and approximate eigenvectors V and W = (V U_l)^-1,
// y = c V^-1 satisfies y (P - t Q) = 0 for P = V U_u W, Q = V U_l W, t = u(x) / l(x).  P is nearly diagonal and Q nearly the
// identity; looking at the largest entry of y encloses t, then y, then every x_a / l(x).  No solution can be missed.
use crate::algebra::*;
use crate::interval::*;
use crate::patterns::ei;
type C = (f64, f64);
#[derive(Clone, Copy)]
struct Z { r: I, i: I }
fn cm(a: C, b: C) -> C { (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0) }
fn cs(a: C, b: C) -> C { (a.0 - b.0, a.1 - b.1) }
fn ca(a: C) -> f64 { a.0.hypot(a.1) }

fn cd(a: C, b: C) -> C {
    let n = b.0 * b.0 + b.1 * b.1;
    ((a.0 * b.0 + a.1 * b.1) / n, (a.1 * b.0 - a.0 * b.1) / n)
}

fn zc(a: C) -> Z { Z { r: iv(a.0), i: iv(a.1) } }
fn zm(a: Z, b: Z) -> Z { Z { r: a.r * b.r - a.i * b.i, i: a.r * b.i + a.i * b.r } }
fn za(a: Z, b: Z) -> Z { Z { r: a.r + b.r, i: a.i + b.i } }
fn zabs(a: Z) -> f64 { up((a.r.sq() + a.i.sq()).sqrt().b) }

fn inv(a: &[Vec<C>]) -> Option<Vec<Vec<C>>> {
    let n = a.len();
    let mut m: Vec<Vec<C>> = a.iter().enumerate().map(|(i, r)| {
        let mut r = r.clone();
        r.extend((0..n).map(|j| ((i == j) as u8 as f64, 0.0)));
        r
    }).collect();
    for j in 0..n {
        let p = (j..n).max_by(|a, b| ca(m[*a][j]).partial_cmp(&ca(m[*b][j])).unwrap())?;
        if !(ca(m[p][j]) > 1e-13) { return None; }
        m.swap(j, p);
        let d = m[j][j];
        for t in 0..2 * n { m[j][t] = cd(m[j][t], d); }
        for i in 0..n {
            if i != j {
                let s = m[i][j];
                if s != (0.0, 0.0) { for t in 0..2 * n { let q = cm(s, m[j][t]); m[i][t] = cs(m[i][t], q); } }
            }
        }
    }
    Some(m.into_iter().map(|r| r[n..].to_vec()).collect())
}

// eigenvalues by shifted QR on the Hessenberg form
fn eigenvalues(a: &[Vec<C>]) -> Option<Vec<C>> {
    let n = a.len();
    let mut h = a.to_vec();
    for k in 0..n.saturating_sub(2) {
        let p = (k + 1..n).max_by(|a, b| ca(h[*a][k]).partial_cmp(&ca(h[*b][k])).unwrap())?;
        if ca(h[p][k]) < 1e-300 { continue; }
        h.swap(p, k + 1);
        for r in h.iter_mut() { r.swap(p, k + 1); }
        for i in k + 2..n {
            let s = cd(h[i][k], h[k + 1][k]);
            if s == (0.0, 0.0) { continue; }
            for j in 0..n { let q = cm(s, h[k + 1][j]); h[i][j] = cs(h[i][j], q); }
            for j in 0..n {
                let q = cm(s, h[j][i]);
                h[j][k + 1].0 += q.0;
                h[j][k + 1].1 += q.1;
            }
        }
    }
    let mut e = vec![];
    let mut m = n;
    let mut it = 0;
    while m > 0 {
        let mut l = m - 1;
        while l > 0 {
            if ca(h[l][l - 1]) < 1e-16 * (ca(h[l][l]) + ca(h[l - 1][l - 1])) {
                h[l][l - 1] = (0.0, 0.0);
                break;
            }
            l -= 1;
        }
        if l == m - 1 {
            e.push(h[m - 1][m - 1]);
            m -= 1;
            it = 0;
            continue;
        }
        it += 1;
        if it > 300 { return None; }
        let (p, q, r, s) = (h[m - 2][m - 2], h[m - 2][m - 1], h[m - 1][m - 2], h[m - 1][m - 1]);
        let tr = (0.5 * (p.0 - s.0), 0.5 * (p.1 - s.1));
        let b = cm(q, r);
        let d2 = { let t = cm(tr, tr); (t.0 + b.0, t.1 + b.1) };
        let m_ = ca(d2);
        let sq = {
            let x = ((m_ + d2.0) * 0.5).max(0.0).sqrt();
            let y = ((m_ - d2.0) * 0.5).max(0.0).sqrt();
            (x, if d2.1 < 0.0 { -y } else { y })
        };
        let (d1, d3) = ((tr.0 + sq.0, tr.1 + sq.1), (tr.0 - sq.0, tr.1 - sq.1));
        let w = if ca(d1) > ca(d3) { d1 } else { d3 };
        let mut mu = if ca(w) > 0.0 { cs(s, cd(b, w)) } else { s };
        if it % 11 == 10 { mu.0 += ca(h[m - 1][m - 2]); }
        let mut rot = vec![];
        for i in l..m { h[i][i] = cs(h[i][i], mu); }
        for i in l..m - 1 {
            let (x, y) = (h[i][i], h[i + 1][i]);
            let nn = ca(x).hypot(ca(y));
            if nn == 0.0 { rot.push(((1.0, 0.0), (0.0, 0.0))); continue; }
            let (c, s) = ((x.0 / nn, -x.1 / nn), (y.0 / nn, -y.1 / nn));  // row rotation [c s; -s* c*]
            for j in i..m {
                let (u, v) = (h[i][j], h[i + 1][j]);
                let (a1, a2) = (cm(c, u), cm(s, v));
                h[i][j] = (a1.0 + a2.0, a1.1 + a2.1);
                let (b1, b2) = (cm((s.0, -s.1), u), cm((c.0, -c.1), v));
                h[i + 1][j] = cs(b2, b1);
            }
            rot.push((c, s));
        }
        for (t, (c, s)) in rot.into_iter().enumerate() {
            let i = l + t;
            for r in h.iter_mut().take((i + 2).min(m)).skip(l) {
                let (u, v) = (r[i], r[i + 1]);
                let (a1, a2) = (cm(u, (c.0, -c.1)), cm(v, (s.0, -s.1)));
                let (b1, b2) = (cm(u, s), cm(v, c));
                r[i] = (a1.0 + a2.0, a1.1 + a2.1);
                r[i + 1] = cs(b2, b1);
            }
        }
        for i in l..m { h[i][i].0 += mu.0; h[i][i].1 += mu.1; }
    }
    Some(e)
}

// boxes (scaled so that the largest length is about 1) that contain every real zero with all coordinates positive and all triangles real
pub fn points(m: &Mon, gens: &[Poly], n: usize, pat: &[u8]) -> Option<Vec<Vec<I>>> {
    let k = m.k;
    let id = ideal::<{ PR[0] }>(m, gens, 5);
    let h: Vec<usize> = id.iter().map(|s| s.n - s.rows.len()).collect();
    if h[5] == 0 { return Some(vec![]); }
    let d = (1..=5).find(|d| h[*d] == h[*d - 1] && h[*d] == h[5])?;
    let hh = h[d];
    let f = dual(m, gens, d)?;
    let nc = m.n(d - 1);
    let conv = |x: i128, s: f64| -> I {
        let y = x as f64;
        if x.unsigned_abs() < 1 << 53 { iv(y) * iv(s) } else { I { a: dn(y), b: up(y) } * iv(s) }
    };
    let sc: Vec<f64> = f.iter().map(|r| {
        let q = r.iter().map(|x| x.unsigned_abs()).max().unwrap() as f64;
        2f64.powi(-(q.log2().ceil() as i32))
    }).collect();
    let u: Vec<Vec<Vec<I>>> = (0..k).map(|a| (0..hh).map(|i| (0..nc).map(|j| conv(f[i][m.up[d - 1][a][j] as
            usize], sc[i])).collect()).collect()).collect();
    for tr in 0..4u32 {
        let co = |a: usize, s: u32| 1.0 + ((a as u32 * 37 + 11 * s + 5) * (2 * s + 3) % 17) as f64 / 16.0;
        let comb = |s: u32| -> Vec<Vec<I>> {
            (0..hh).map(|i| (0..nc).map(|j| (0..k).fold(iv(0.0), |t, a| t + iv(co(a, s)) * u[a][i][j])).collect()).collect()
        };
        let (ul, uu) = (comb(2 * tr), comb(2 * tr + 1));
        // columns: elimination with full pivoting
        let mut w: Vec<Vec<f64>> = ul.iter().map(|r| r.iter().map(|x| x.mid()).collect()).collect();
        let mut cols = vec![];
        let mut left: Vec<usize> = (0..hh).collect();
        let mut bad = false;
        for _ in 0..hh {
            let mut b = (0.0, 0, 0);
            for (q, &i) in left.iter().enumerate() {
                for j in 0..nc { if w[i][j].abs() > b.0 { b = (w[i][j].abs(), q, j); } }
            }
            if b.0 < 1e-11 { bad = true; break; }
            let i = left.swap_remove(b.1);
            cols.push(b.2);
            let pr = w[i].clone();
            for &t in &left { let s = w[t][b.2] / pr[b.2]; for j in 0..nc { w[t][j] -= s * pr[j]; } }
        }
        if bad { continue; }
        let pick = |x: &Vec<Vec<I>>| -> Vec<Vec<I>> {
            x.iter().map(|r| cols.iter().map(|&j| r[j]).collect()).collect()
        };
        let (ul, uu) = (pick(&ul), pick(&uu));
        let ua: Vec<Vec<Vec<I>>> = u.iter().map(|x| pick(x)).collect();
        let cf = |x: &Vec<Vec<I>>| -> Vec<Vec<C>> {
            x.iter().map(|r| r.iter().map(|y| (y.mid(), 0.0)).collect()).collect()
        };
        let (fl, fu) = (cf(&ul), cf(&uu));
        let Some(li) = inv(&fl) else { continue };
        let mulc = |a: &Vec<Vec<C>>, b: &Vec<Vec<C>>| -> Vec<Vec<C>> {
            a.iter().map(|r| (0..hh).map(|j| (0..hh).fold((0.0, 0.0), |s, t| {
                let q = cm(r[t], b[t][j]);
                (s.0 + q.0, s.1 + q.1)
            })).collect()).collect()
        };
        let nn = mulc(&fu, &li);
        let Some(ev) = eigenvalues(&nn) else { continue };
        // left eigenvectors by inverse iteration
        let mut v: Vec<Vec<C>> = vec![];
        let mut ok = true;
        for (q, e) in ev.iter().enumerate() {
            let mut a = nn.clone();
            let sh = (e.0 + 1e-10 * (1.0 + ca(*e)), e.1 + 0.7e-10);
            for i in 0..hh { a[i][i] = cs(a[i][i], sh); }
            let Some(ai) = inv(&a) else { ok = false; break };
            let mut y: Vec<C> = (0..hh).map(|i| (1.0 + 0.1 * ((i * 7 + q) % 5) as f64, 0.0)).collect();
            for _ in 0..3 {
                y = (0..hh).map(|j| (0..hh).fold((0.0, 0.0), |s, t| {
                    let q = cm(y[t], ai[t][j]);
                    (s.0 + q.0, s.1 + q.1)
                })).collect();
                let mx = y.iter().cloned().max_by(|a, b| ca(*a).partial_cmp(&ca(*b)).unwrap()).unwrap();
                y = y.iter().map(|z| cd(*z, mx)).collect();
            }
            v.push(y);
        }
        if !ok || v.iter().flatten().any(|z| !z.0.is_finite() || !z.1.is_finite()) { continue; }
        let Some(wi) = inv(&mulc(&v, &fl)) else { continue };
        let tri = |x: &Vec<Vec<I>>| -> Vec<Vec<Z>> {
            let r: Vec<Vec<Z>> = x.iter().map(|r| (0..hh).map(|j| (0..hh).fold(zc((0.0, 0.0)), |s, t| za(s, zm(Z {
                r: r[t],
                i: iv(0.0)
            }, zc(wi[t][j]))))).collect()).collect();
            v.iter().map(|y| (0..hh).map(|j| (0..hh).fold(zc((0.0, 0.0)), |s, t| za(s, zm(zc(y[t]), r[t][j])))).collect()).collect()
        };
        let (p, q) = (tri(&uu), tri(&ul));
        let pa: Vec<Vec<Vec<Z>>> = ua.iter().map(|x| tri(x)).collect();
        let mut out = vec![];
        'i: for i in 0..hh {
            // |t| <= T from the largest entry i of y: |t| (|Qii| - sum |Qji|) <= sum |Pji|
            let low = |z: Z| dn((z.r.sq() + z.i.sq()).sqrt().a).max(0.0);
            let so = |a: &Vec<Vec<Z>>, c: usize| (0..hh).filter(|j| *j != c).fold(0.0, |s, j| up(s + zabs(a[j][c])));
            let den = dn(low(q[i][i]) - so(&q, i));
            if !(den >= 0.5) { ok = false; break; }
            let tm = up(up(so(&p, i) + zabs(p[i][i])) / den);
            let r = up(up(so(&p, i) + up(tm * so(&q, i))) / dn(low(q[i][i])));  // |t - Pii / Qii| <= r
            let mid = cd((p[i][i].r.mid(), p[i][i].i.mid()), (q[i][i].r.mid(), q[i][i].i.mid()));
            let t = {
                let e = up(r + 1e-14 * (1.0 + tm));
                let chk = za(zm(q[i][i], zc(mid)), Z { r: -p[i][i].r, i: -p[i][i].i });
                let e = up(e + up(zabs(chk) / dn(low(q[i][i]))));
                Z { r: I { a: dn(mid.0 - e), b: up(mid.0 + e) }, i: I { a: dn(mid.1 - e), b: up(mid.1 + e) } }
            };
            let mut dl = vec![0.0; hh];
            for j in 0..hh {
                if j == i { continue; }
                let g = za(p[j][j], zm(Z { r: -t.r, i: -t.i }, q[j][j]));
                let off = (0..hh).filter(|l| *l != j).fold(0.0, |s, l| up(s + zabs(za(p[l][j], zm(Z {
                    r: -t.r,
                    i: -t.i
                }, q[l][j])))));
                let gl = low(g);
                if !(gl > 0.0) { ok = false; break 'i; }
                dl[j] = up(off / gl);
                if !(dl[j] < 1e-3) { ok = false; break 'i; }
            }
            // y = e_i + small: x_a / l(x) = [y Pa]_i / [y Q]_i
            let row = |a: &Vec<Vec<Z>>| {
                let e = (0..hh).filter(|j| *j != i).fold(0.0, |s, j| up(s + up(dl[j] * zabs(a[j][i]))));
                let c = I { a: -e, b: e };
                za(a[i][i], Z { r: c, i: c })
            };
            let dq = row(&q);
            let nq = dq.r.sq() + dq.i.sq();
            let mut x = vec![];
            for a in 0..k {
                let z = zm(row(&pa[a]), Z { r: dq.r, i: -dq.i });
                let (Some(re), Some(im)) = (z.r.div(nq), z.i.div(nq)) else { ok = false; break 'i };
                if !im.has0() || re.b <= 0.0 { continue 'i; }
                x.push(re);
            }
            let mx = x.iter().map(|y| y.mid()).fold(0.0, f64::max);
            let x: Vec<I> = x.into_iter().map(|y| y * iv(1.0 / mx)).collect();
            for c in 2..n {
                for b in 1..c {
                    for a in 0..b {
                        let (p, q, r) = (x[pat[ei(a, b)] as usize], x[pat[ei(a, c)] as usize], x[pat[ei(b, c)]
                                as usize]);
                        let s = iv(2.0) * (p * q + q * r + r * p) - p.sq() - q.sq() - r.sq();
                        if s.b < 0.0 { continue 'i; }
                    }
                }
            }
            if x.iter().any(|y| !(y.w() <= 1e-6)) { ok = false; break; }
            out.push(x);
        }
        if ok { return Some(out); }
    }
    None
}
