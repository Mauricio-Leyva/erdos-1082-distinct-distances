// All points that can be added to a set known up to intervals, and the search for large extensions (N18_GENERAL_1082.md, 4).
use crate::interval::*;
use crate::patterns::ei;
pub type V = (I, I);
fn sub(p: V, q: V) -> V { (p.0 - q.0, p.1 - q.1) }
fn add(p: V, q: V) -> V { (p.0 + q.0, p.1 + q.1) }
fn mul(s: I, p: V) -> V { (s * p.0, s * p.1) }
fn dot(p: V, q: V) -> I { p.0 * q.0 + p.1 * q.1 }
fn perp(p: V) -> V { (-p.1, p.0) }
pub fn d2(p: V, q: V) -> I { let d = sub(p, q); d.0.sq() + d.1.sq() }
fn hits(p: V, q: V) -> bool { p.0.hits(q.0) && p.1.hits(q.1) }
fn hull(p: I, q: I) -> I { I { a: p.a.min(q.a), b: p.b.max(q.b) } }

// coordinates from the lengths x[colour]; the frame is the triangle of largest area
pub fn place(n: usize, pat: &[u8], x: &[I]) -> Option<Vec<V>> {
    let c = |i: usize, j: usize| if i == j { iv(0.0) } else { x[pat[ei(i, j)] as usize] };
    let mut b = (0.0, 0, 0, 0);
    for k in 2..n {
        for j in 1..k {
            for i in 0..j {
                let (p, q, r) = (c(i, j).mid(), c(i, k).mid(), c(j, k).mid());
                let s = 2.0 * (p * q + q * r + r * p) - p * p - q * q - r * r;
                if s > b.0 { b = (s, i, j, k); }
            }
        }
    }
    let (_, i, j, k) = b;
    if b.0 == 0.0 { return None; }
    let l = c(i, j).sqrt();
    let two = iv(2.0);
    let xx = |t: usize| (c(i, t) + c(i, j) - c(j, t)).div(two * l);
    let ax = xx(k)?;
    let ay = (c(i, k) - ax.sq()).sqrt();
    if ay.a <= 0.0 { return None; }
    (0..n).map(|t| {
        if t == i { return Some((iv(0.0), iv(0.0))); }
        if t == j { return Some((l, iv(0.0))); }
        if t == k { return Some((ax, ay)); }
        let u = xx(t)?;
        Some((u, (c(i, t) + c(i, k) - c(k, t) - two * u * ax).div(two * ay)?))
    }).collect()
}

fn stab(v: &mut Vec<I>) -> usize {
    v.sort_by(|p, q| p.b.partial_cmp(&q.b).unwrap());
    let (mut n, mut e) = (0, f64::NEG_INFINITY);
    for i in v.iter() { if i.a > e { n += 1; e = i.b; } }
    n
}

// The points q outside the seed that see it with at most b lengths not in x, as clusters of boxes.  x starts with the lengths
// of the seed; further known lengths of the set may follow.
pub struct Cands { pub p: Vec<V>, pub cl: Vec<V>, ax: usize, gap: f64, least: f64 }
fn dm(u: V) -> f64 { up(8.0 * up(u.0.w().powi(2) + u.1.w().powi(2))) }

fn news(p: &[V], x: &[I], u: V) -> Vec<I> {
    p.iter().map(|&t| d2(u, t)).filter(|d| !x.iter().any(|y| y.hits(*d))).collect()
}

// top: the colour of the largest length of the set, if it is one of the known ones; no point is farther away than that
pub fn cands(n: usize, pat: &[u8], x: &[I], b: usize, top: Option<usize>) -> Option<Cands> {
    let k = x.len();
    if n < b + 2 || x.iter().any(|y| !(y.a > 0.0)) { return None; }
    let p = place(n, pat, x)?;
    let col = |i: usize, j: usize| pat[ei(i, j)] as usize;
    let mut q: Vec<V> = vec![];
    let mut ax = 0;
    let mut push = |s: [Option<V>; 2], known: Vec<usize>| {
        if known.len() >= 2 { return; }
        let mut s = s;
        if let [Some(u), Some(v)] = s { if hits(u, v) { s = [Some((hull(u.0, v.0), hull(u.1, v.1))), None]; } }
        if let [i] = known[..] {
            let h: Vec<usize> = (0..2).filter(|t| s[*t].map_or(false, |u| hits(u, p[i]))).collect();
            if h.len() == 1 && s[0].is_some() && s[1].is_some() { s[h[0]] = None; }
        }
        for u in s.into_iter().flatten() { q.push(u); }
    };
    for j in 0..n {
        for i in 0..j {
            let v = sub(p[j], p[i]);
            let d = x[col(i, j)];
            let w = perp(v);
            for a in 0..k {
                for c in 0..k {
                    // |q - pi|^2 = xa, |q - pj|^2 = xc
                    let u = (x[a] - x[c] + d).div(iv(2.0) * d)?;
                    let h = x[a].div(d)? - u.sq();
                    if h.b < 0.0 { continue; }
                    let h = h.sqrt();
                    let m = add(p[i], mul(u, v));
                    push([Some(add(m, mul(h, w))), Some(sub(m, mul(h, w)))], (0..n).filter(|&t| t != i && t != j
                            && col(i, t) == a && col(j, t) == c).collect());
                }
            }
            let m = mul(iv(0.5), add(p[i], p[j]));
            for c in 0..n {
                for a in 0..k {
                    // on the bisector of pi, pj and |q - pc|^2 = xa
                    let e = sub(m, p[c]);
                    let bb = dot(w, e);
                    let ds = bb.sq() - d * (dot(e, e) - x[a]);
                    if ds.b < 0.0 { continue; }
                    let r = ds.sqrt();
                    let f = |s: I| s.div(d).map(|t| add(m, mul(t, w)));
                    push([f(r - bb), f(-r - bb)], (0..n).filter(|&t| t != c && t != i && t != j && col(c, t) ==
                            a && col(i, t) == col(j, t)).collect());
                }
            }
            for c in 0..i {
                // circumcentre
                if (0..n).any(|t| t != i && t != j && t != c && col(t, i) == col(t, j) && col(t, i) == col(t, c)) {
                    continue;
                }
                let e = sub(p[c], p[i]);
                let det = iv(2.0) * (v.0 * e.1 - v.1 * e.0);
                let (l1, l2) = (dot(v, v), dot(e, e));
                push([Some(add(p[i], ((l1 * e.1 - l2 * v.1).div(det)?, (l2 * v.0 - l1 * e.0).div(det)?))), None],
                        vec![]);
            }
        }
    }
    if n <= 2 * b {
        // A point q with n new lengths, none of them three times: at least n - b >= 2 disjoint pairs of seed points have q on
        // their bisectors.  Two different bisectors give q; otherwise all these pairs have one common axis.
        let pairs: Vec<(usize, usize)> = (0..n).flat_map(|j| (0..j).map(move |i| (i, j))).collect();
        // necessary for a common axis: exchanging i, j and s, t is an isometry
        let swap = |(i, j): (usize, usize), (s, t): (usize, usize)| ![i, j].contains(&s) && ![i, j].contains(&t)
                && col(i, s) == col(j, t) && col(i, t) == col(j, s);
        let mid = |(i, j): (usize, usize)| mul(iv(0.5), add(p[i], p[j]));
        for (z, &(s, t)) in pairs.iter().enumerate() {
            for &(i, j) in &pairs[..z] {
                if [s, t].contains(&i) || [s, t].contains(&j) { continue; }
                let (v, w) = (sub(p[j], p[i]), sub(p[t], p[s]));
                // both bisectors pass through a seed point: they are equal, or meet only there
                if (0..n).any(|o| ![i, j, s, t].contains(&o) && col(o, i) == col(o, j) && col(o, s) == col(o, t)) {
                    continue;
                }
                let e = (dot(p[j], p[j]) - dot(p[i], p[i])) * iv(0.5);
                let f = (dot(p[t], p[t]) - dot(p[s], p[s])) * iv(0.5);
                let det = v.0 * w.1 - v.1 * w.0;
                match ((e * w.1 - f * v.1).div(det), (f * v.0 - e * w.0).div(det)) {
                    (Some(a), Some(c)) => push([Some((a, c)), None], vec![]),
                    // The isometry is a reflection (one common axis) or a half turn about the midpoint of pi pj, and
                    // that point is collinear with pi and pj.
                    _ => if !swap((i, j), (s, t)) { return None; }
                }
            }
        }
        // An axis carries at most two points.  Two axes are identified only if the isometry is surely a reflection.
        let mut axes: Vec<(usize, usize)> = vec![];
        for &e in &pairs {
            if 1 + pairs.iter().filter(|f| swap(e, **f)).count() < n - b { continue; }
            if axes.iter().any(|&f| swap(e, f) && !hits(mid(e), mid(f))) { continue; }
            axes.push(e);
            let on = (0..n).filter(|&o| o != e.0 && o != e.1 && col(o, e.0) == col(o, e.1)).count();
            ax += 2usize.saturating_sub(on);
        }
    }
    // keep the points that see the seed with at most b new lengths; merge the ones that cannot be told apart
    let mut cl: Vec<V> = vec![];
    for u in q {
        if stab(&mut news(&p, x, u)) > b { continue; }
        if let Some(t) = top { if p.iter().any(|&s| d2(u, s).a > x[t].b) { continue; } }
        let mut u = u;
        let mut i = 0;
        while i < cl.len() {
            if hits(cl[i], u) {
                let o = cl.swap_remove(i);
                u = (hull(o.0, u.0), hull(o.1, u.1));
                i = 0;
            } else { i += 1; }
        }
        cl.push(u);
    }
    // old lengths are separated by at least gap.  A box u is sharp if its distances to the seed (skip excepted) are known
    // to less than gap / 2 and all lengths in play are longer than twice the diameter of the box.
    let mut o = x.to_vec();
    o.sort_by(|p, q| p.a.partial_cmp(&q.a).unwrap());
    let gap = o.windows(2).map(|w| dn(w[1].a - w[0].b)).fold(f64::INFINITY, f64::min);
    let least = o[0].a;
    let sharp = |u: V, skip: usize| least > dm(u) && (0..n).all(|t| t == skip || {
        let d = d2(u, p[t]);
        d.a > dm(u) && 2.01 * d.w() < gap
    });
    // A cluster around a seed point pt contains no other point q of the set: |q pt| is a new length; q shares its length to at
    // most one pj with pt (two circles meet in pt and its mirror image, which is farther away); its lengths to the other
    // n - 2 points are new and close to those of pt, and none occurs three times (q would be the circumcentre pt).
    // So n - 2 <= 2 (b - 1).
    let mut c2 = vec![];
    for u in cl {
        match (0..n).find(|&t| hits(u, p[t])) {
            None => c2.push(u),
            Some(t) => {
                let h = (hull(u.0, p[t].0), hull(u.1, p[t].1));
                let far = (0..n).all(|i| i == t || (0..i).all(|j| j == t || {
                    let (e, f) = (sub(p[i], p[j]), sub(p[t], p[j]));
                    (e.0 * f.1 - e.1 * f.0).sq().a > up(dm(h) * d2(p[i], p[j]).b)
                }));
                if !((b == 0 || n - 2 > 2 * (b - 1)) && sharp(h, t) && far) { c2.push(u); }
            }
        }
    }
    Some(Cands { p, cl: c2, ax, gap, least })
}

// Can the seed, known up to intervals, lie in a set of target points with at most dmax distances and no three collinear?
// Some(false): certainly not.  Some(true): not excluded.  None: the seed is not known well enough.
pub fn grow(n: usize, pat: &[u8], x: &[I], dmax: usize, target: usize) -> Option<bool> {
    grow_near(n, pat, x, dmax, target, 0, None)
}

// The same for sets that have at least `near` further lengths which box distances cannot tell from the ones in x.  They are not
// among the lengths counted as new when every cluster holds one point.
pub fn grow_near(n: usize, pat: &[u8], x: &[I], dmax: usize, target: usize, near: usize, top: Option<usize>) ->
        Option<bool> {
    let lim = top.map_or(f64::INFINITY, |t| x[t].b);
    let b = dmax.checked_sub(x.len())?;
    let Cands { p, cl, ax, gap, least } = cands(n, pat, x, b, top)?;
    if n + ax >= target { return Some(true); }
    let need = target - n - ax;
    // at most one point in every cluster
    let c: Vec<(V, Vec<I>)> = cl.iter().map(|u| (*u, news(&p, x, *u))).collect();
    if b < near { return Some(false); }
    // widest box distance; a length in a box distance that meets the old length y is at most this far from y
    let mut wide = 0.0f64;
    for (i, &u) in cl.iter().enumerate() {
        for &t in &p { wide = wide.max(d2(u, t).w()); }
        for &w in &cl[..i] { wide = wide.max(d2(u, w).w()); }
    }
    let near_old = |d: I| {
        let e = I { a: dn(d.a - 1.01 * wide), b: up(d.b + 1.01 * wide) };
        x.iter().any(|y| y.hits(e))
    };
    let far_news = |v: &[I]| -> Vec<I> { v.iter().filter(|d| !near_old(**d)).copied().collect() };
    let wx: Vec<I> = x.iter().map(|y| I { a: dn(y.a - 1.01 * wide), b: up(y.b + 1.01 * wide) }).collect();
    if near == 0 { if clique(&c, &vec![1; c.len()], x, b, need, lim) { return Some(true); } } else {
        // count only lengths that are farther than that from every old one
        let cs: Vec<(V, Vec<I>)> = c.iter().map(|y| (y.0, far_news(&y.1))).collect();
        if clique(&cs, &vec![1; cs.len()], &wx, b - near, need, lim) { return Some(true); }
    }
    // Two points q, q' in one cluster u.  Let t >= 1 be the number of lengths inside clusters.  They are new, and shorter than
    // all other lengths if the boxes are small enough:
    let big = cl.iter().map(|u| dm(*u)).fold(0.0, f64::max);
    let far = |d: I| d.a > big && 2.01 * d.w() < gap;
    let clear = least > big && (0..cl.len()).all(|i| p.iter().all(|&t| far(d2(cl[i], t))) && (0..i).all(|j| far(d2(cl[i],
            cl[j]))));
    // With b = 0 no length can be new, so least > big is enough: every cluster holds one point.
    if b == 0 && least > big { return Some(false); }
    if !clear { return Some(!cl.is_empty()); }
    // All but at most two points r of the set satisfy |qr| != |q'r|; both values lie in the box distance d(u, r), which meets at
    // most one old length, so one of them is new.  For the seed, leave out two points and collect the distances from u in
    // disjoint groups: a group that meets an old length costs at least one new length, any other group two.
    // near: the groups that meet an old length y.  Some distance d(u, r) in the group meets y, and the new length v in it is
    // at most wide away from y, so every box distance that contains v is within wide of y: near_old holds for it.
    struct G { near: usize, cost: usize, at: Vec<I>, out: usize }
    let groups = |u: V| -> Vec<G> {
        let ds: Vec<I> = p.iter().map(|&t| d2(u, t)).collect();
        let mut o: Vec<G> = vec![];
        for i in 0..n {
            for j in 0..i {
                let mut v: Vec<I> = (0..n).filter(|t| *t != i && *t != j).map(|t| ds[t]).collect();
                v.sort_by(|p, q| p.a.partial_cmp(&q.a).unwrap());
                let mut g: Vec<I> = vec![];
                for d in v { match g.last_mut() { Some(l) if l.hits(d) => *l = hull(*l, d), _ => g.push(d) } }
                if o.iter().any(|y| y.at == g) { continue; }
                let near = g.iter().filter(|d| x.iter().any(|y| y.hits(**d))).count();
                let out = ds.iter().filter(|d| !g.iter().any(|l| l.hits(**d))).count();
                o.push(G { near, cost: 2 * g.len() - near, at: g, out });
            }
        }
        o
    };
    let gr: Vec<Vec<G>> = cl.iter().map(|&u| groups(u)).collect();
    let least_cost: Vec<usize> = gr.iter().map(|g| g.iter().map(|y| y.cost).min().unwrap()).collect();
    for t in 1..=b {
        // at most 2t + 1 points of a cluster: 2t + 2 <= 18 points without collinear triples have more than t distances
        if t > 8 { return Some(true); }
        let wt = |i: usize| if least_cost[i] + t <= b { 2 * t + 1 } else { 1 };
        for u in 0..cl.len() {
            for g in &gr[u] {
                if g.cost + t > b { continue; }
                // new lengths that are neither inside clusters nor near an old one: at most bt.  If all new lengths are accounted
                // for, every point but the two exceptions is seen from u within one of the groups.
                let bt = b - t - g.near;
                let last = b - t == g.cost;
                let sel: Vec<usize> = (0..cl.len()).filter(|&i| stab(&mut far_news(&c[i].1)) <= bt &&
                        (i == u || !last || { let d = d2(cl[u], cl[i]); g.at.iter().any(|l| l.hits(d)) })).collect();
                let ex = if last { 2 - g.out } else { 0 };
                if ex >= need { return Some(true); }
                let cs: Vec<(V, Vec<I>)> = sel.iter().map(|i| (c[*i].0, far_news(&c[*i].1))).collect();
                let ws: Vec<usize> = sel.iter().map(|&i| wt(i)).collect();
                if clique(&cs, &ws, &wx, bt, need - ex, lim) { return Some(true); }
            }
        }
    }
    Some(false)
}

// Are there candidates of total weight >= need that use at most b new lengths in total?  The answer is true also when the search
// is given up after STEPS steps.
const STEPS: usize = 300_000;

// Two candidates farther apart than lim (squared) exclude each other.
fn clique(c: &[(V, Vec<I>)], wt: &[usize], x: &[I], b: usize, need: usize, lim: f64) -> bool {
    let m = c.len();
    let tot: usize = wt.iter().sum();
    if tot < need { return false; }
    let d: Vec<Vec<Option<I>>> = (0..m).map(|i| (0..m).map(|j| {
        let d = d2(c[i].0, c[j].0);
        if x.iter().any(|y| y.hits(d)) { None } else { Some(d) }
    }).collect()).collect();
    let ok: Vec<Vec<bool>> = (0..m).map(|i| (0..m).map(|j| i != j && d2(c[i].0, c[j].0).a <= lim && {
        let mut v = c[i].1.clone();
        v.extend(&c[j].1);
        v.extend(d[i][j]);
        stab(&mut v) <= b
    }).collect()).collect();
    struct S<'a> {
        c: &'a [(V, Vec<I>)],
        wt: &'a [usize],
        d: Vec<Vec<Option<I>>>,
        ok: Vec<Vec<bool>>,
        b: usize,
        need: usize
    }
    fn go(s: &S, cand: Vec<usize>, cur: &mut Vec<usize>, cw: usize, used: Vec<I>, steps: &mut usize) -> bool {
        if cw >= s.need || *steps == 0 { return true; }
        *steps -= 1;
        let mut left: usize = cand.iter().map(|i| s.wt[*i]).sum();
        for (i, &u) in cand.iter().enumerate() {
            if cw + left < s.need { return false; }
            left -= s.wt[u];
            let mut v = used.clone();
            v.extend(&s.c[u].1);
            for &w in cur.iter() { v.extend(s.d[u][w]); }
            if stab(&mut v) > s.b { continue; }
            let nx = cand[i + 1..].iter().copied().filter(|w| s.ok[u][*w]).collect();
            cur.push(u);
            let r = go(s, nx, cur, cw + s.wt[u], v, steps);
            cur.pop();
            if r { return true; }
        }
        false
    }
    let s = S { c, wt, d, ok, b, need };
    go(&s, (0..m).collect(), &mut vec![], 0, vec![], &mut { STEPS })
}

// can the last point of pat (n + 1 points) be added to the seed given by the first n points and x?  false only if it cannot
pub fn fits(n: usize, pat: &[u8], x: &[I]) -> bool {
    let k = x.len();
    let Some(p) = place(n, pat, x) else { return true };
    let l: Vec<usize> = (0..n).map(|t| pat[ei(t, n)] as usize).collect();
    let check = |q: V| -> bool {
        let d: Vec<I> = p.iter().map(|&t| d2(q, t)).collect();
        (0..n).all(|t| if l[t] < k { d[t].hits(x[l[t]]) } else {
            (0..t).all(|s| l[s] != l[t] || d[s].hits(d[t]))
        })
    };
    let two = |s: [Option<V>; 2]| s.into_iter().flatten().any(|q| check(q));
    let old: Vec<usize> = (0..n).filter(|t| l[*t] < k).collect();
    for (a, &j) in old.iter().enumerate() {
        for &i in &old[..a] {
            let v = sub(p[j], p[i]);
            let d = x[pat[ei(i, j)] as usize];
            let Some(u) = (x[l[i]] - x[l[j]] + d).div(iv(2.0) * d) else { continue };
            let Some(h) = x[l[i]].div(d) else { continue };
            let h = h - u.sq();
            if h.b < 0.0 { return false; }
            let h = h.sqrt();
            let m = add(p[i], mul(u, v));
            let w = perp(v);
            return two([Some(add(m, mul(h, w))), Some(sub(m, mul(h, w)))]);
        }
    }
    let eq: Vec<(usize, usize)> = (0..n).flat_map(|j| (0..j).map(move |i| (i, j))).filter(|&(i, j)| l[i] >= k &&
            l[i] == l[j]).collect();
    if let (Some(&c), Some(&(i, j))) = (old.first(), eq.first()) {
        let v = sub(p[j], p[i]);
        let w = perp(v);
        let d = x[pat[ei(i, j)] as usize];
        let m = mul(iv(0.5), add(p[i], p[j]));
        let e = sub(m, p[c]);
        let bb = dot(w, e);
        let ds = bb.sq() - d * (dot(e, e) - x[l[c]]);
        if ds.b < 0.0 { return false; }
        let r = ds.sqrt();
        let f = |s: I| s.div(d).map(|t| add(m, mul(t, w)));
        // d may contain 0 only for a useless enclosure: nothing is excluded then
        let (y, z) = (f(r - bb), f(-r - bb));
        if y.is_none() || z.is_none() { return true; }
        return two([y, z]);
    }
    for (a, &(i, j)) in eq.iter().enumerate() {
        for &(s, t) in &eq[..a] {
            let (v, w) = (sub(p[j], p[i]), sub(p[t], p[s]));
            let det = v.0 * w.1 - v.1 * w.0;
            let h = iv(0.5);
            let (e, f) = ((dot(p[j], p[j]) - dot(p[i], p[i])) * h, (dot(p[t], p[t]) - dot(p[s], p[s])) * h);
            if let (Some(a), Some(b)) = ((e * w.1 - f * v.1).div(det), (f * v.0 - e * w.0).div(det)) {
                return check((a, b));
            }
        }
    }
    true
}

// Can the seed be the start of a chain of sets with at most ph[i].0 lengths and at least ph[i].1 points, each containing the one
// before?  Branches on the lengths y with which the first set sees the seed, and on points q that see it with known lengths only.
// true: certainly not.
// ok(pattern, n, sets left): false if some 6 points including the last one have a pattern that the first set cannot contain.
pub fn chain(n: usize, pat: &[u8], x: &[I], ph: &[(usize, usize)], ok: &dyn Fn(&[u8], usize, usize) -> bool,
        fuel: &mut usize, why: &mut String) -> bool { chain_top(n, pat, x, ph, ok, None, fuel, why) }

// top: colour of the largest length of the first set, if known
pub fn chain_top(n: usize, pat: &[u8], x: &[I], ph: &[(usize, usize)], ok: &dyn Fn(&[u8], usize, usize) -> bool,
        top: Option<usize>, fuel: &mut usize, why: &mut String) -> bool {
    if ph.is_empty() { *why = format!("SET n={n} k={}", x.len()); return false; }
    if *fuel == 0 { *why = "fuel".into(); return false; }
    *fuel -= 1;
    for (z, &(d, t)) in ph.iter().enumerate() {
        let top = if z == 0 { top } else { None };
        if d < x.len() { return true; }
        let b = d - x.len();
        if n < t && b + 2 <= n && 2 * b < n && grow_near(n, pat, x, d, t, 0, top) == Some(false) {
            return true;
        }
    }
    let (d, t) = ph[0];
    let b = d - x.len();
    if n >= t { return chain(n, pat, x, &ph[1..], ok, fuel, why); }
    if n < b + 2 || 2 * b >= n { *why = format!("budget n={n} b={b}"); return false; }
    // Three cases.  (C) some point of the first set sees the seed with a new length that lies in a box distance meeting an old
    // one; all sets of the chain then have a length that is never counted as new.
    if b > 0 && !ph.iter().enumerate().any(|(z, &(d, t))| n < t && n >= d - x.len() + 2 && grow_near(n, pat, x,
            d, t, 1, if z == 0 { top } else { None }) == Some(false)) { *why = "near".into(); return false; }
    // (B) some point sees the seed with a new length in a box distance that meets no old one: the list ys below.
    // (A) all points see the seed with known lengths only.
    let Some(c) = cands(n, pat, x, b, top) else { *why = "cands".into(); return false };
    let ns: Vec<Vec<I>> = c.cl.iter().map(|u| news(&c.p, x, *u)).collect();
    // Points that see the seed with known lengths only.  Every box distance meets one known length, so the point is the only one of
    // its cluster and its lengths to the seed are known exactly.
    let mut full: Vec<(V, Vec<I>)> = vec![];
    let mut lab: Vec<Vec<u8>> = vec![];
    for (u, _) in c.cl.iter().zip(&ns).filter(|y| y.1.is_empty()) {
        let mut l = vec![];
        for q in &c.p {
            let e = d2(*u, *q);
            let h: Vec<usize> = (0..x.len()).filter(|i| x[*i].hits(e)).collect();
            if h.len() > 1 { *why = "two old lengths".into(); return false; }
            l.push(h[0] as u8);
        }
        full.push((*u, vec![]));
        lab.push(l);
    }
    if clique(&full, &vec![1; full.len()], x, b, t - n, top.map_or(f64::INFINITY, |t| x[t].b)) {
        // either the later sets are impossible already, or one of the first full.len() - (t - n) + 1 of these points is in the set
        if !(x.len() + n > ph[ph.len() - 1].0 && ph.len() > 1 && chain(n, pat, x, &ph[1..], ok, fuel, why)) {
            for i in 0..=full.len() - (t - n) {
                let mut q = pat.to_vec();
                q.extend(&lab[i]);
                if !ok(&q, n + 1, ph.len()) { continue; }
                if !chain_top(n + 1, &q, x, ph, ok, top, fuel, why) { return false; }
            }
        }
    }
    if b == 0 { return true; }
    let mut ys: Vec<I> = ns.into_iter().flatten().collect();
    ys.sort_by(|p, q| p.a.partial_cmp(&q.a).unwrap());
    let mut m: Vec<I> = vec![];
    for y in ys { match m.last_mut() { Some(l) if l.hits(y) => *l = hull(*l, y), _ => m.push(y) } }
    for y in m {
        if top.map_or(false, |t| y.a > x[t].b) { continue; }
        if x.iter().any(|z| z.hits(y)) { *why = "length near an old one".into(); return false; }
        let mut z = x.to_vec();
        z.push(y);
        if !chain_top(n, pat, &z, ph, ok, top, fuel, why) { return false; }
    }
    true
}

// Complete a placed set by the point with the given labels; len[c] = known lengths.  All positions that fit, with the lengths found.
// Two labels must be known; otherwise None.
pub fn attach(p: &[V], lab: &[usize], len: &[Option<I>]) -> Option<Vec<(V, Vec<Option<I>>)>> {
    let kn: Vec<usize> = (0..p.len()).filter(|t| len[lab[*t]].is_some()).collect();
    // the pair of circles that meet at the largest angle
    let mut best: Option<(f64, usize, usize)> = None;
    for (z, &j) in kn.iter().enumerate() {
        for &i in &kn[..z] {
            let (a, c, d) = (len[lab[i]].unwrap(), len[lab[j]].unwrap(), d2(p[i], p[j]));
            let u = (a - c + d).div(iv(2.0) * d)?;
            let h = a.div(d)? - u.sq();
            if h.b < 0.0 { return Some(vec![]); }
            let q = h.mid() * d.mid() / a.mid().max(c.mid());
            if best.map_or(true, |b| q > b.0) { best = Some((q, i, j)); }
        }
    }
    let (_, i, j) = best?;
    let (a, c, v) = (len[lab[i]].unwrap(), len[lab[j]].unwrap(), sub(p[j], p[i]));
    let d = dot(v, v);
    let w = perp(v);
    let u = (a - c + d).div(iv(2.0) * d)?;
    let h = (a.div(d)? - u.sq()).sqrt();
    let m = add(p[i], mul(u, v));
    let mut out = vec![];
    'z: for q in [add(m, mul(h, w)), sub(m, mul(h, w))] {
        let mut l = len.to_vec();
        for t in 0..p.len() {
            let e = d2(q, p[t]);
            match l[lab[t]] {
                Some(x) => match x.meet(e) { Some(y) => l[lab[t]] = Some(y), None => continue 'z },
                None => l[lab[t]] = Some(e)
            }
        }
        out.push((q, l));
    }
    Some(out)
}
