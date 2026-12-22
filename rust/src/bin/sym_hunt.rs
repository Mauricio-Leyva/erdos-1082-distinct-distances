// sym_hunt.rs — Zero-dependency multi-threaded hunt for Erdős #1082 counterexamples:
//   1. Exact algebraic ring Z[sqrt(3)]^2 (contains Harborth H8 and the triangular lattice!)
//   2. Exact algebraic ring Z[sqrt(2)]^2 (contains square lattice and regular 8-gon!)
//   3. Continuous multi-orbit C_m with FREE radii AND FREE rotation angles (2xm, 3xm, 4xm [+ center])
//
// Build: rustc -O -C target-cpu=native sym_hunt.rs -o sym_hunt.exe
// Usage: sym_hunt.exe [rings|z3|z2|all]

use std::collections::HashMap;
use std::env;
use std::f64::consts::PI;
use std::sync::Arc;
use std::thread;
use std::time::Instant;

// Simple fast xorshift64* PRNG
#[derive(Clone)]
struct Rng(u64);
impl Rng {
    fn next_u64(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        self.0 = x;
        x.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }
    fn f64(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 * (1.0 / ((1u64 << 53) as f64))
    }
    fn range(&mut self, n: usize) -> usize {
        (self.next_u64() as usize) % n
    }
}

// ------------------------- Part 1: Exact Z[sqrt(d)]^2 -------------------------
// Point = (a, b, c, d) representing (a + b*sqrt(D), c + d*sqrt(D)) with i32 coords.
// Squared distance = (A, B) representing A + B*sqrt(D) with i64.
// Collinearity determinant = (C, E) representing C + E*sqrt(D) with i64.

#[derive(Clone, Copy, PartialEq, Eq, Hash)]
struct QPt {
    a: i16,
    b: i16,
    c: i16,
    d: i16,
}

#[derive(Clone, Copy, PartialEq, Eq, Hash)]
struct QVal(i64, i64);

#[inline]
fn q_mul(x: (i64, i64), y: (i64, i64), rad: i64) -> QVal {
    QVal(x.0 * y.0 + rad * x.1 * y.1, x.0 * y.1 + x.1 * y.0)
}

#[inline]
fn q_dist2(p: QPt, q: QPt, rad: i64) -> QVal {
    let dx = (p.a as i64 - q.a as i64, p.b as i64 - q.b as i64);
    let dy = (p.c as i64 - q.c as i64, p.d as i64 - q.d as i64);
    let s1 = q_mul(dx, dx, rad);
    let s2 = q_mul(dy, dy, rad);
    QVal(s1.0 + s2.0, s1.1 + s2.1)
}

#[inline]
fn q_collinear(p: QPt, q: QPt, r: QPt, rad: i64) -> bool {
    let dx1 = (q.a as i64 - p.a as i64, q.b as i64 - p.b as i64);
    let dy1 = (q.c as i64 - p.c as i64, q.d as i64 - p.d as i64);
    let dx2 = (r.a as i64 - p.a as i64, r.b as i64 - p.b as i64);
    let dy2 = (r.c as i64 - p.c as i64, r.d as i64 - p.d as i64);
    let t1 = q_mul(dx1, dy2, rad);
    let t2 = q_mul(dy1, dx2, rad);
    t1.0 == t2.0 && t1.1 == t2.1
}

#[inline]
fn q_float_val(v: QVal, sqrt_rad: f64) -> f64 {
    v.0 as f64 + v.1 as f64 * sqrt_rad
}

fn generate_zsqrt_points(rad: i64, max_norm: f64, coord_lim: i16) -> Vec<QPt> {
    let sr = (rad as f64).sqrt();
    let mut pts = Vec::new();
    for a in -coord_lim..=coord_lim {
        for b in -coord_lim..=coord_lim {
            let x = a as f64 + b as f64 * sr;
            if x * x > max_norm + 1e-9 {
                continue;
            }
            for c in -coord_lim..=coord_lim {
                for d in -coord_lim..=coord_lim {
                    let y = c as f64 + d as f64 * sr;
                    let r2 = x * x + y * y;
                    if r2 <= max_norm + 1e-9 {
                        pts.push(QPt { a, b, c, d });
                    }
                }
            }
        }
    }
    pts
}

// Simulated annealing directly over n-subsets of a finite point cloud in Z[sqrt(rad)]^2
// minimizing D(A) + 10 * (# collinear triples).
fn hunt_ring(name: &str, rad: i64, max_norm: f64, coord_lim: i16, ns: &[usize], restarts: usize, steps: usize) {
    let t0 = Instant::now();
    let pts = generate_zsqrt_points(rad, max_norm, coord_lim);
    println!("=== Ring {name} (rad={rad}, max_norm={max_norm}, lim={coord_lim}): {} points ===", pts.len());
    let m = pts.len();
    if m < 20 {
        println!("  too few points");
        return;
    }

    // Build exact distance ID table (pair -> u32 ID) only if m <= 400
    let mut dist_map: HashMap<QVal, u32> = HashMap::new();
    let mut get_id = |v: QVal| -> u32 {
        let next = dist_map.len() as u32;
        *dist_map.entry(v).or_insert(next)
    };
    let use_matrix = m <= 500;
    let mut dmat: Vec<u32> = Vec::new();
    if use_matrix {
        dmat.resize(m * m, 0);
        for i in 0..m {
            for j in (i + 1)..m {
                let id = get_id(q_dist2(pts[i], pts[j], rad));
                dmat[i * m + j] = id;
                dmat[j * m + i] = id;
            }
        }
        println!("  built exact dist matrix: {} distinct distances in {:.2}s", dist_map.len(), t0.elapsed().as_secs_f64());
    }
    let num_d = dist_map.len();
    let dmat = Arc::new(dmat);
    let pts = Arc::new(pts);

    let threads = 12usize;
    for &n in ns {
        let target = n / 2 - 1;
        let per_thread = (restarts + threads - 1) / threads;
        let mut handles = Vec::new();
        for tid in 0..threads {
            let dmat = Arc::clone(&dmat);
            let pts = Arc::clone(&pts);
            let h = thread::spawn(move || {
                let mut rng = Rng(0x9E37_79B9_7F4A_7C15 ^ ((rad as u64) << 40) ^ ((n as u64) << 20) ^ (tid as u64 + 1));
                let mut best_d = 9999usize;
                let mut best_pts: Vec<QPt> = Vec::new();
                let mut counts = vec![0u16; num_d];
                let mut sel = vec![0usize; n];
                let mut used = vec![false; m];

                for _r in 0..per_thread {
                    // Pick random initial n points
                    used.fill(false);
                    for i in 0..n {
                        loop {
                            let idx = rng.range(m);
                            if !used[idx] {
                                used[idx] = true;
                                sel[i] = idx;
                                break;
                            }
                        }
                    }
                    counts.fill(0);
                    let mut dist_cnt = 0usize;
                    for i in 0..n {
                        let pi = sel[i];
                        for j in (i + 1)..n {
                            let id = dmat[pi * m + sel[j]] as usize;
                            if counts[id] == 0 {
                                dist_cnt += 1;
                            }
                            counts[id] += 1;
                        }
                    }
                    let mut col_cnt = 0usize;
                    for i in 0..n {
                        for j in (i + 1)..n {
                            for k in (j + 1)..n {
                                if q_collinear(pts[sel[i]], pts[sel[j]], pts[sel[k]], rad) {
                                    col_cnt += 1;
                                }
                            }
                        }
                    }
                    let mut cur_e = dist_cnt as f64 + 6.0 * col_cnt as f64;
                    if col_cnt == 0 && dist_cnt < best_d {
                        best_d = dist_cnt;
                        best_pts = sel.iter().map(|&idx| pts[idx]).collect();
                    }

                    // SA swaps: replace sel[slot] with unused new_p
                    let mut t = 1.6f64;
                    let cool = (0.04f64 / 1.6f64).powf(1.0 / steps as f64);
                    let mut rem_ids = vec![0usize; n];
                    let mut add_ids = vec![0usize; n];
                    for _st in 0..steps {
                        let slot = rng.range(n);
                        let old_p = sel[slot];
                        let mut new_p = rng.range(m);
                        while used[new_p] {
                            new_p = rng.range(m);
                        }
                        // Compute delta dist_cnt
                        let mut d_delta = 0i32;
                        for i in 0..n {
                            if i == slot {
                                continue;
                            }
                            let oid = dmat[old_p * m + sel[i]] as usize;
                            rem_ids[i] = oid;
                            counts[oid] -= 1;
                            if counts[oid] == 0 {
                                d_delta -= 1;
                            }
                        }
                        for i in 0..n {
                            if i == slot {
                                continue;
                            }
                            let aid = dmat[new_p * m + sel[i]] as usize;
                            add_ids[i] = aid;
                            if counts[aid] == 0 {
                                d_delta += 1;
                            }
                            counts[aid] += 1;
                        }
                        // Compute delta col_cnt
                        let mut c_delta = 0i32;
                        for i in 0..n {
                            if i == slot {
                                continue;
                            }
                            let pi = pts[sel[i]];
                            for j in (i + 1)..n {
                                if j == slot {
                                    continue;
                                }
                                let pj = pts[sel[j]];
                                if q_collinear(pi, pj, pts[old_p], rad) {
                                    c_delta -= 1;
                                }
                                if q_collinear(pi, pj, pts[new_p], rad) {
                                    c_delta += 1;
                                }
                            }
                        }
                        let new_e = cur_e + d_delta as f64 + 6.0 * c_delta as f64;
                        let accept = new_e <= cur_e || rng.f64() < ((cur_e - new_e) / t).exp();
                        if accept {
                            used[old_p] = false;
                            used[new_p] = true;
                            sel[slot] = new_p;
                            dist_cnt = (dist_cnt as i32 + d_delta) as usize;
                            col_cnt = (col_cnt as i32 + c_delta) as usize;
                            cur_e = new_e;
                            if col_cnt == 0 && dist_cnt < best_d {
                                best_d = dist_cnt;
                                best_pts = sel.iter().map(|&idx| pts[idx]).collect();
                                if best_d <= target {
                                    return (best_d, best_pts);
                                }
                            }
                        } else {
                            // revert counts
                            for i in 0..n {
                                if i == slot {
                                    continue;
                                }
                                counts[add_ids[i]] -= 1;
                            }
                            for i in 0..n {
                                if i == slot {
                                    continue;
                                }
                                counts[rem_ids[i]] += 1;
                            }
                        }
                        t *= cool;
                    }
                }
                (best_d, best_pts)
            });
            handles.push(h);
        }
        let mut g_best = 9999usize;
        let mut g_pts = Vec::new();
        for h in handles {
            let (bd, bp) = h.join().unwrap();
            if bd < g_best {
                g_best = bd;
                g_pts = bp;
            }
        }
        let tag = if g_best <= target { " *** COUNTEREXAMPLE! ***" } else { "" };
        println!("  n={n:2} (target<={target:2}): best D={g_best:2}{tag}");
        if g_best <= target || g_best <= n / 2 {
            println!("    POINTS ({name}): {:?}", g_pts.iter().map(|p| (p.a, p.b, p.c, p.d)).collect::<Vec<_>>());
        }
    }
    let _ = q_float_val;
}

// ------------------------- Part 2: Continuous multi-orbit C_m with FREE (r, phi) -------------------------

fn eval_orbits(m: usize, radii: &[f64], phis: &[f64], center: bool, tol: f64) -> (usize, f64) {
    let mut pts: Vec<(f64, f64)> = Vec::with_capacity(m * radii.len() + 1);
    if center {
        pts.push((0.0, 0.0));
    }
    for (r, phi) in radii.iter().zip(phis.iter()) {
        for j in 0..m {
            let a = 2.0 * PI * (j as f64) / (m as f64) + phi;
            pts.push((r * a.cos(), r * a.sin()));
        }
    }
    let n = pts.len();
    let mut min_area = 1e9f64;
    let mut d2s = Vec::with_capacity(n * (n - 1) / 2);
    for i in 0..n {
        let (xi, yi) = pts[i];
        for j in (i + 1)..n {
            let (xj, yj) = pts[j];
            let dx = xj - xi;
            let dy = yj - yi;
            let d2 = dx * dx + dy * dy;
            if d2 < 1e-6 {
                return (999, 0.0);
            }
            d2s.push(d2);
            for k in (j + 1)..n {
                let a = (dx * (pts[k].1 - yi) - dy * (pts[k].0 - xi)).abs();
                if a < min_area {
                    min_area = a;
                }
            }
        }
    }
    d2s.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let mut c = 1usize;
    for w in d2s.windows(2) {
        if w[1] - w[0] > tol * w[1].max(1.0) {
            c += 1;
        }
    }
    (c, min_area)
}

fn kmeans_1d_cost(vals: &mut [f64], k: usize) -> f64 {
    vals.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let len = vals.len();
    if k >= len {
        return 0.0;
    }
    // Simple exact DP? No, len can be ~400; use log-ratio gaps (drop top k-1 largest gaps!)
    // Actually for tight clustering into k clusters, sum of squared/abs within-cluster span
    // after splitting at the k-1 largest gaps is super fast & monotonic!
    let mut gaps: Vec<(f64, usize)> = Vec::with_capacity(len - 1);
    for i in 0..(len - 1) {
        gaps.push((vals[i + 1] - vals[i], i + 1));
    }
    gaps.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap());
    let mut cuts: Vec<usize> = gaps.iter().take(k - 1).map(|&(_, idx)| idx).collect();
    cuts.push(0);
    cuts.push(len);
    cuts.sort_unstable();
    let mut cost = 0.0f64;
    for w in cuts.windows(2) {
        let a = vals[w[0]];
        let b = vals[w[1] - 1];
        let span = b - a;
        cost += span * span;
    }
    cost
}

fn orbit_loss(m: usize, radii: &[f64], phis: &[f64], center: bool, target_k: usize) -> (f64, f64) {
    let mut pts: Vec<(f64, f64)> = Vec::with_capacity(m * radii.len() + 1);
    if center {
        pts.push((0.0, 0.0));
    }
    for (r, phi) in radii.iter().zip(phis.iter()) {
        if *r < 0.08 || *r > 4.0 {
            return (1e6, 0.0);
        }
        for j in 0..m {
            let a = 2.0 * PI * (j as f64) / (m as f64) + phi;
            pts.push((r * a.cos(), r * a.sin()));
        }
    }
    let n = pts.len();
    let mut min_area = 1e9f64;
    let mut min_d2 = 1e9f64;
    let mut ld = Vec::with_capacity(n * (n - 1) / 2);
    for i in 0..n {
        let (xi, yi) = pts[i];
        for j in (i + 1)..n {
            let (xj, yj) = pts[j];
            let dx = xj - xi;
            let dy = yj - yi;
            let d2 = dx * dx + dy * dy;
            if d2 < min_d2 {
                min_d2 = d2;
            }
            if d2 < 1e-6 {
                return (1e6, 0.0);
            }
            ld.push(d2.ln());
            for k in (j + 1)..n {
                let a = (dx * (pts[k].1 - yi) - dy * (pts[k].0 - xi)).abs();
                if a < min_area {
                    min_area = a;
                }
            }
        }
    }
    let mut cost = kmeans_1d_cost(&mut ld, target_k);
    if min_area < 0.005 {
        let pen = (0.005 - min_area) / 0.005;
        cost += 50.0 * pen * pen;
    }
    if min_d2 < 0.02 {
        let pen = (0.02 - min_d2) / 0.02;
        cost += 50.0 * pen * pen;
    }
    (cost, min_area)
}

fn hunt_orbits() {
    println!("=== Multi-orbit C_m with FREE (radii, angles) ===");
    let configs: Vec<(usize, usize, bool)> = vec![
        (8, 2, false),  // 16
        (9, 2, false),  // 18
        (10, 2, false), // 20
        (11, 2, false), // 22
        (12, 2, false), // 24
        (13, 2, false), // 26
        (14, 2, false), // 28
        (15, 2, false), // 30
        (6, 3, false),  // 18
        (7, 3, false),  // 21
        (8, 3, false),  // 24
        (9, 3, false),  // 27
        (10, 3, false), // 30
        (5, 3, true),   // 16
        (6, 3, true),   // 19
        (7, 3, true),   // 22
        (8, 3, true),   // 25
        (4, 4, false),  // 16
        (5, 4, false),  // 20
        (6, 4, false),  // 24
        (7, 4, false),  // 28
    ];
    let threads = 12usize;
    let restarts = 600usize;
    let steps = 1600usize;
    for (m, orbits, center) in configs {
        let n = m * orbits + if center { 1 } else { 0 };
        let target_k = n / 2 - 1;
        let per = (restarts + threads - 1) / threads;
        let mut handles = Vec::new();
        for tid in 0..threads {
            let h = thread::spawn(move || {
                let mut rng = Rng(0x517C_C1B7_2722_0A95 ^ ((m as u64) << 32) ^ ((orbits as u64) << 16) ^ ((center as u64) << 8) ^ (tid as u64 + 1));
                let mut best_loss = 1e9f64;
                let mut best_d = 999usize;
                let mut best_area = 0.0f64;
                let mut best_r = vec![1.0f64; orbits];
                let mut best_p = vec![0.0f64; orbits];

                for _ in 0..per {
                    let mut r = vec![1.0f64; orbits];
                    let mut p = vec![0.0f64; orbits];
                    for i in 1..orbits {
                        r[i] = 0.25 + 2.2 * rng.f64();
                        p[i] = (2.0 * PI / m as f64) * rng.f64();
                    }
                    let (mut cur, _) = orbit_loss(m, &r, &p, center, target_k);
                    let mut step = 0.25f64;
                    for st in 0..steps {
                        if st % 200 == 199 {
                            step *= 0.55;
                        }
                        let mut nr = r.clone();
                        let mut np = p.clone();
                        let oi = 1 + rng.range(orbits - 1);
                        if rng.f64() < 0.5 {
                            nr[oi] += (rng.f64() * 2.0 - 1.0) * step;
                        } else {
                            np[oi] += (rng.f64() * 2.0 - 1.0) * step * (PI / m as f64);
                        }
                        let (nl, nma) = orbit_loss(m, &nr, &np, center, target_k);
                        if nl < cur {
                            cur = nl;
                            r = nr;
                            p = np;
                            if cur < best_loss {
                                best_loss = cur;
                                best_area = nma;
                                best_r = r.clone();
                                best_p = p.clone();
                            }
                        }
                    }
                    let (d, ma) = eval_orbits(m, &r, &p, center, 1e-4);
                    if ma > 1e-4 && d < best_d {
                        best_d = d;
                        best_area = ma;
                        best_r = r;
                        best_p = p;
                    }
                }
                (best_d, best_loss, best_area, best_r, best_p)
            });
            handles.push(h);
        }
        let mut g_d = 999usize;
        let mut g_loss = 1e9f64;
        let mut g_area = 0.0f64;
        let mut g_r = Vec::new();
        let mut g_p = Vec::new();
        for h in handles {
            let (d, l, a, r, p) = h.join().unwrap();
            if d < g_d || (d == g_d && l < g_loss) {
                g_d = d;
                g_loss = l;
                g_area = a;
                g_r = r;
                g_p = p;
            }
        }
        let tag = if g_d <= target_k { " *** HIT! ***" } else if g_loss < 1e-3 { " *** NEAR-HIT! ***" } else { "" };
        println!(
            "  {orbits}x{m:2}{}: n={n:2} target<={target_k:2} | best D={g_d:2} loss={g_loss:.2e} ma={g_area:.4}{tag}",
            if center { "+1" } else { "  " }
        );
        if g_d <= target_k || g_loss < 1e-3 {
            println!("    r={:?} phi={:?}", g_r, g_p);
        }
    }
}

fn main() {
    let mode = env::args().nth(1).unwrap_or_else(|| "all".to_string());
    if mode == "rings" || mode == "all" {
        hunt_orbits();
    }
    if mode == "z3" || mode == "all" {
        // Z[sqrt(3)]^2 — contains Harborth H8 and the entire triangular lattice!
        hunt_ring("Z[sqrt(3)]^2", 3, 6.0, 2, &[10, 12, 14, 16, 18, 20], 1800, 12000);
    }
    if mode == "z2" || mode == "all" {
        // Z[sqrt(2)]^2 — contains square lattice and regular 8-gon!
        hunt_ring("Z[sqrt(2)]^2", 2, 6.0, 2, &[10, 12, 14, 16, 18, 20], 1800, 12000);
    }
}
