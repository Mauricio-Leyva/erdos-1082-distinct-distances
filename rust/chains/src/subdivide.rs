// the same task as zeros.rs by interval subdivision; slower, used when the eigenvalues are too close
use crate::algebra::*;
use crate::interval::*;
struct F { t: Vec<(E, f64)>, g: Vec<Vec<(E, f64)>> }

fn eval(t: &[(E, f64)], x: &[I]) -> I {
    let mut s = iv(0.0);
    for (e, c) in t {
        let mut p = iv(*c);
        for (v, &n) in e.iter().enumerate().take(x.len()) {
            match n {
                0 => {}
                1 => p = p * x[v],
                2 => p = p * x[v].sq(),
                _ => { for _ in 0..n { p = p * x[v]; } }
            }
        }
        s = s + p;
    }
    s
}

fn evalf(t: &[(E, f64)], x: &[f64]) -> f64 {
    t.iter().map(|(e, c)| c * (0..x.len()).map(|v| x[v].powi(e[v] as i32)).product::<f64>()).sum()
}

// every real zero with all coordinates >= 0, scaled so that its largest coordinate is 1, lies in one of the boxes
pub fn subdivide(m: &Mon, gens: &[Poly], n: usize, pat: &[u8], tiny: f64, limit: usize) -> Option<Vec<Vec<I>>> {
    let k = m.k;
    let mut gens: Vec<Poly> = gens.to_vec();
    gens.sort_by_key(|g| (g.t.len(), g.d));
    let fs: Vec<F> = gens.iter().map(|g| {
        let t: Vec<(E, f64)> = g.t.iter().map(|&(i, c)| {
            assert!(c.abs() < 1 << 50);
            (m.m[g.d][i as usize], c as f64)
        }).collect();
        let d = (0..k).map(|v| t.iter().filter(|x| x.0[v] > 0).map(|(e, c)| {
            let mut y = *e;
            y[v] -= 1;
            (y, c * e[v] as f64)
        }).collect()).collect();
        F { t, g: d }
    }).collect();
    let mut tri = std::collections::BTreeSet::new();
    for c in 2..n {
        for b in 1..c {
            for a in 0..b {
                let mut t = [pat[crate::patterns::ei(a, b)] as usize, pat[crate::patterns::ei(a, c)] as usize,
                        pat[crate::patterns::ei(b, c)] as usize];
                t.sort();
                tri.insert(t);
            }
        }
    }
    let mut boxes: Vec<Vec<I>> = vec![];
    let mut steps = 0;
    for face in 0..k {
        let vars: Vec<usize> = (0..k).filter(|v| *v != face).collect();
        let nv = vars.len();
        let mut b0 = vec![I { a: 0.0, b: 1.0 }; k];
        b0[face] = iv(1.0);
        let mut st = vec![b0];
        'box_: while let Some(mut x) = st.pop() {
            steps += 1;
            if steps > limit { return None; }
            loop {
                let w0: f64 = x.iter().map(|v| v.w()).fold(0.0, f64::max);
                let s0: f64 = x.iter().map(|v| v.w()).sum();
                for t in &tri {
                    let (a, b, c) = (x[t[0]].sqrt(), x[t[1]].sqrt(), x[t[2]].sqrt());
                    if a.a > up(b.b + c.b) || b.a > up(a.b + c.b) || c.a > up(a.b + b.b) { continue 'box_; }
                }
                // solve each equation for each variable in which it is linear
                for f in &fs {
                    if !eval(&f.t, &x).has0() { continue 'box_; }
                    for &v in &vars {
                        if f.t.iter().any(|t| t.0[v] > 1) || f.g[v].is_empty() { continue; }
                        let c = eval(&f.g[v], &x);
                        if c.has0() { continue; }
                        let mut r = iv(0.0);
                        for t in &f.t { if t.0[v] == 0 { r = r + eval(std::slice::from_ref(t), &x); } }
                        match (-r).div(c).unwrap().meet(x[v]) { None => continue 'box_, Some(y) => x[v] = y }
                    }
                }
                if x.iter().map(|v| v.w()).fold(0.0, f64::max) <= 2.0 {
                    // Newton step with an approximate inverse of the best conditioned square subsystem
                    let c: Vec<f64> = x.iter().map(|v| v.mid()).collect();
                    let ci: Vec<I> = c.iter().map(|v| iv(*v)).collect();
                    let mut a: Vec<(usize, Vec<f64>)> = fs.iter().enumerate().map(|(i, f)|
                            (i, vars.iter().map(|v| evalf(&f.g[*v], &c)).collect::<Vec<f64>>())).map(|(i, r)| {
                        let s = r.iter().map(|q| q * q).sum::<f64>().sqrt().max(1e-300);
                        let mut r: Vec<f64> = r.iter().map(|q| q / s).collect();
                        r.push(s);
                        (i, r)
                    }).collect();
                    let mut order = vec![];
                    let mut used = vec![false; nv];
                    let mut good = true;
                    for _ in 0..nv {
                        let mut b = (1e-7, 0, 0);
                        for i in 0..a.len() {
                            if order.iter().any(|o: &(usize, usize)| o.0 == i) { continue; }
                            for j in 0..nv {
                                if !used[j] && a[i].1[j].abs() > b.0 { b = (a[i].1[j].abs(), i, j); }
                            }
                        }
                        if b.0 <= 1e-7 { good = false; break; }
                        let (p, q) = (b.1, b.2);
                        used[q] = true;
                        order.push((p, q));
                        let pr = a[p].1.clone();
                        for i in 0..a.len() {
                            if order.iter().all(|o| o.0 != i) {
                                let s = a[i].1[q] / pr[q];
                                for j in 0..nv { a[i].1[j] -= s * pr[j]; }
                            }
                        }
                    }
                    if good {
                        let rows: Vec<usize> = order.iter().map(|o| a[o.0].0).collect();
                        let mut mt: Vec<Vec<f64>> = rows.iter().enumerate().map(|(i, r)| {
                            let mut v: Vec<f64> = vars.iter().map(|v| evalf(&fs[*r].g[*v], &c)).collect();
                            v.extend((0..nv).map(|j| (i == j) as u8 as f64));
                            v
                        }).collect();
                        for j in 0..nv {
                            let p = (j..nv).max_by(|a, b| mt[*a][j].abs().partial_cmp(&mt[*b][j].abs()).unwrap()).unwrap();
                            mt.swap(j, p);
                            let d = mt[j][j];
                            if d.abs() < 1e-12 { good = false; break; }
                            for t in 0..2 * nv { mt[j][t] /= d; }
                            for i in 0..nv {
                                if i != j {
                                    let s = mt[i][j];
                                    if s != 0.0 { for t in 0..2 * nv { mt[i][t] -= s * mt[j][t]; } }
                                }
                            }
                        }
                        if good {
                            let fc: Vec<I> = rows.iter().map(|r| eval(&fs[*r].t, &ci)).collect();
                            let jb: Vec<Vec<I>> = rows.iter().map(|r| vars.iter().map(|v| eval(&fs[*r].g[*v], &x)).collect()).collect();
                            for i in 0..nv {
                                let mut s = iv(0.0);
                                for t in 0..nv { s = s - iv(mt[i][nv + t]) * fc[t]; }
                                let mut dg = iv(0.0);
                                for j in 0..nv {
                                    let mut e = iv(0.0);
                                    for t in 0..nv { e = e + iv(mt[i][nv + t]) * jb[t][j]; }
                                    if i == j { dg = e; } else { s = s - e * (x[vars[j]] - ci[vars[j]]); }
                                }
                                if let Some(q) = s.div(dg) {
                                    match (ci[vars[i]] + q).meet(x[vars[i]]) {
                                        None => continue 'box_,
                                        Some(y) => x[vars[i]] = y
                                    }
                                }
                            }
                        }
                    }
                }
                let w: f64 = x.iter().map(|v| v.w()).fold(0.0, f64::max);
                let s: f64 = x.iter().map(|v| v.w()).sum();
                if w < 1e-13 || (w < tiny && s > 0.7 * s0) {
                    if fs.iter().any(|f| !eval(&f.t, &x).has0()) { continue 'box_; }
                    // merge with a touching box
                    let mut y = x;
                    let mut i = 0;
                    while i < boxes.len() {
                        if boxes[i].iter().zip(&y).all(|(p, q)| p.a <= q.b + 1e-12 && q.a <= p.b + 1e-12) {
                            let o = boxes.swap_remove(i);
                            for (p, q) in y.iter_mut().zip(&o) { *p = I { a: p.a.min(q.a), b: p.b.max(q.b) }; }
                            i = 0;
                        } else { i += 1; }
                    }
                    boxes.push(y);
                    continue 'box_;
                }
                if s > 0.7 * s0 || w0 == 0.0 { break; }
            }
            let v = *vars.iter().max_by(|a, b| x[**a].w().partial_cmp(&x[**b].w()).unwrap()).unwrap();
            let c = x[v].mid();
            let mut y = x.clone();
            y[v].a = c;
            x[v].b = c;
            st.push(x);
            st.push(y);
        }
    }
    Some(boxes)
}
