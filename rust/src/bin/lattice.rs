//! lattice.rs -- exact palette search on 2D lattices.
//!
//! For a palette S of k squared norms, finds the largest subset X of the
//! lattice containing 0 such that:
//!   * every squared pairwise distance Q(x-y) lies in S,
//!   * no three points of X are collinear.
//!
//! Search is exhaustive branch-and-bound (Tomita-style greedy colouring for the
//! compatibility graph plus exact collinearity hypergraph removals), with D6/D4
//! symmetry breaking via a fundamental wedge.  All arithmetic is exact integer
//! arithmetic.  Palettes are enumerated as k-subsets of the first M lattice
//! norms (M chosen on the command line), in parallel.
//!
//! Usage: lattice <tri|square|rect2> <k> <M> <threads> [outfile]

use std::env;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};
use std::sync::{Mutex, OnceLock};
use std::time::Instant;

const WORDS: usize = 4; // up to 256 candidate vectors

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
struct Bits([u64; WORDS]);

impl Bits {
    const EMPTY: Bits = Bits([0; WORDS]);
    #[inline]
    fn one(i: usize) -> Bits {
        let mut b = [0u64; WORDS];
        b[i >> 6] |= 1u64 << (i & 63);
        Bits(b)
    }
    #[inline]
    fn set(&mut self, i: usize) {
        self.0[i >> 6] |= 1u64 << (i & 63);
    }
    #[inline]
    fn remove(&mut self, i: usize) {
        self.0[i >> 6] &= !(1u64 << (i & 63));
    }
    #[inline]
    fn contains(&self, i: usize) -> bool {
        (self.0[i >> 6] >> (i & 63)) & 1 != 0
    }
    #[inline]
    fn is_empty(&self) -> bool {
        (self.0[0] | self.0[1] | self.0[2] | self.0[3]) == 0
    }
    #[inline]
    fn count(&self) -> usize {
        self.0.iter().map(|w| w.count_ones() as usize).sum()
    }
    #[inline]
    fn first(&self) -> usize {
        for (wi, &w) in self.0.iter().enumerate() {
            if w != 0 {
                return (wi << 6) + w.trailing_zeros() as usize;
            }
        }
        panic!("first() on empty Bits");
    }
    #[inline]
    fn and(self, o: Bits) -> Bits {
        Bits([
            self.0[0] & o.0[0],
            self.0[1] & o.0[1],
            self.0[2] & o.0[2],
            self.0[3] & o.0[3],
        ])
    }
    #[inline]
    fn andnot(self, o: Bits) -> Bits {
        Bits([
            self.0[0] & !o.0[0],
            self.0[1] & !o.0[1],
            self.0[2] & !o.0[2],
            self.0[3] & !o.0[3],
        ])
    }
    #[inline]
    fn or(self, o: Bits) -> Bits {
        Bits([
            self.0[0] | o.0[0],
            self.0[1] | o.0[1],
            self.0[2] | o.0[2],
            self.0[3] | o.0[3],
        ])
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Lat {
    Tri,
    Square,
    Rect2,
}

const TRI_NORMS: &[i64] = &[
    1, 3, 4, 7, 9, 12, 13, 16, 19, 21, 25, 27, 28, 31, 36, 37, 39, 43, 48, 49, 52, 57, 61, 63,
    64, 67, 73, 75, 76, 79, 81, 84, 91, 93, 97, 100, 103, 108, 109, 111,
];
const SQUARE_NORMS: &[i64] = &[
    1, 2, 4, 5, 8, 9, 10, 13, 16, 17, 18, 20, 25, 26, 29, 32, 34, 36, 37, 40, 41, 45, 49, 50,
    52, 53, 58, 61, 64, 65,
];
const RECT2_NORMS: &[i64] = &[
    1, 2, 3, 4, 6, 8, 9, 11, 12, 16, 17, 18, 19, 22, 24, 25, 27, 32, 33, 34, 36, 38, 41, 43, 44,
    48, 49, 51, 54, 57,
];

impl Lat {
    #[inline]
    fn norm(self, dx: i32, dy: i32) -> i64 {
        let x = dx as i64;
        let y = dy as i64;
        match self {
            Lat::Tri => x * x + x * y + y * y,
            Lat::Square => x * x + y * y,
            Lat::Rect2 => x * x + 2 * y * y,
        }
    }
    #[inline]
    fn det(dx1: i32, dy1: i32, dx2: i32, dy2: i32) -> i64 {
        dx1 as i64 * dy2 as i64 - dy1 as i64 * dx2 as i64
    }
    #[inline]
    fn in_wedge(self, a: i32, b: i32) -> bool {
        match self {
            Lat::Tri | Lat::Square => a > 0 && b >= 0,
            Lat::Rect2 => (a > 0 && b >= 0) || (a == 0 && b > 0),
        }
    }
    fn norms(self) -> &'static [i64] {
        match self {
            Lat::Tri => TRI_NORMS,
            Lat::Square => SQUARE_NORMS,
            Lat::Rect2 => RECT2_NORMS,
        }
    }
    fn shell(self, n: i64) -> Vec<(i32, i32)> {
        let mut out = Vec::new();
        match self {
            Lat::Tri => {
                let bmax = ((4.0 * n as f64 / 3.0).sqrt().ceil() as i32) + 1;
                let amax = ((n as f64).sqrt().ceil() as i32) + bmax + 1;
                for a in -amax..=amax {
                    for b in -bmax..=bmax {
                        if self.norm(a, b) == n {
                            out.push((a, b));
                        }
                    }
                }
            }
            Lat::Square => {
                let amax = (n as f64).sqrt().ceil() as i32 + 1;
                for a in -amax..=amax {
                    for b in -amax..=amax {
                        if self.norm(a, b) == n {
                            out.push((a, b));
                        }
                    }
                }
            }
            Lat::Rect2 => {
                let amax = (n as f64).sqrt().ceil() as i32 + 1;
                let bmax = ((n as f64) / 2.0).sqrt().ceil() as i32 + 1;
                for a in -amax..=amax {
                    for b in -bmax..=bmax {
                        if self.norm(a, b) == n {
                            out.push((a, b));
                        }
                    }
                }
            }
        }
        out
    }
    fn name(self) -> &'static str {
        match self {
            Lat::Tri => "tri",
            Lat::Square => "square",
            Lat::Rect2 => "rect2",
        }
    }
}

struct Solver<'a> {
    lat: Lat,
    m: usize,
    adj: Vec<Bits>,
    line: Vec<Bits>, // only filled for compatible pairs i<j (both directions)
    best: usize,
    best_set: Vec<u16>,
    improved: bool,
    nodes: u64,
    global_best: &'a AtomicUsize,
    witness: &'a Mutex<Witness>,
    nodes_total: &'a AtomicU64,
}

#[derive(Clone, Debug)]
struct Witness {
    size: usize, // total including origin
    lat: Lat,
    coeffs: Vec<(i32, i32)>,
    palette: Vec<i64>,
    origin_plus: bool,
}

impl<'a> Solver<'a> {
    fn expand(&mut self, chosen: &mut Vec<u16>, avail: Bits) {
        self.nodes += 1;
        let sz = chosen.len();
        if sz > self.best {
            self.best = sz;
            self.best_set = chosen.clone();
            self.improved = true;
            // Publish immediately if this beats the shared global bound.
            let total = sz + 1;
            let mut cur = self.global_best.load(Ordering::Relaxed);
            while total > cur {
                match self.global_best.compare_exchange_weak(
                    cur,
                    total,
                    Ordering::Relaxed,
                    Ordering::Relaxed,
                ) {
                    Ok(_) => {
                        // reconstruct witness is done at palette end; nothing else here
                        break;
                    }
                    Err(x) => cur = x,
                }
            }
        }
        if avail.is_empty() || sz + avail.count() <= self.best {
            return;
        }
        // Greedy colouring of the compatibility graph induced by avail.
        let mut order: Vec<u16> = Vec::with_capacity(128);
        let mut colors: Vec<u16> = Vec::with_capacity(128);
        let mut rem = avail;
        let mut color = 0u16;
        while !rem.is_empty() {
            color += 1;
            let mut q = rem;
            while !q.is_empty() {
                let v = q.first();
                let vb = Bits::one(v);
                rem.remove(v);
                q.remove(v);
                q = q.andnot(self.adj[v]);
                order.push(v as u16);
                colors.push(color);
                let _ = vb;
            }
        }
        let mut cur = avail;
        for idx in (0..order.len()).rev() {
            if sz + colors[idx] as usize <= self.best {
                return;
            }
            let v = order[idx] as usize;
            let mut na = cur.and(self.adj[v]);
            // remove every point collinear with (u, v) for u already chosen
            for &u in chosen.iter() {
                na = na.andnot(self.line[u as usize * self.m + v]);
            }
            chosen.push(v as u16);
            self.expand(chosen, na);
            chosen.pop();
            cur.remove(v);
        }
    }
}

/// Returns true if it improved the shared global bound (and writes witness).
fn search_palette(
    lat: Lat,
    pal: &[i64],
    shells: &[Vec<(i32, i32)>],
    global_best: &AtomicUsize,
    witness: &Mutex<Witness>,
    nodes_total: &AtomicU64,
) -> (usize, bool) {
    let mut v: Vec<(i32, i32)> = Vec::new();
    for &n in pal {
        // shells indexed by position in the first-M list
        let idx = lat.norms().iter().position(|&x| x == n).unwrap();
        v.extend_from_slice(&shells[idx]);
    }
    let m = v.len();
    assert!(m <= 256, "too many candidate vectors: {}", m);
    let max_norm = *pal.iter().max().unwrap();
    let max_q = (4 * max_norm + 2) as usize;
    let mut allowed = vec![false; max_q + 1];
    for &n in pal {
        allowed[n as usize] = true;
    }
    let mut adj = vec![Bits::EMPTY; m];
    for i in 0..m {
        for j in (i + 1)..m {
            let (ai, bi) = v[i];
            let (aj, bj) = v[j];
            if Lat::det(ai, bi, aj, bj) == 0 {
                continue; // collinear with origin
            }
            let q = lat.norm(aj - ai, bj - bi);
            if q as usize <= max_q && allowed[q as usize] {
                adj[i].set(j);
                adj[j].set(i);
            }
        }
    }
    // Collinearity masks for compatible pairs only.
    let mut line = vec![Bits::EMPTY; m * m];
    for i in 0..m {
        for j in (i + 1)..m {
            if !adj[i].contains(j) {
                continue;
            }
            let (ai, bi) = v[i];
            let (aj, bj) = v[j];
            let mut mask = Bits::EMPTY;
            for k in 0..m {
                if k == i || k == j {
                    continue;
                }
                let (ak, bk) = v[k];
                let d1x = aj - ai;
                let d1y = bj - bi;
                let d2x = ak - ai;
                let d2y = bk - bi;
                if Lat::det(d1x, d1y, d2x, d2y) == 0 {
                    mask.set(k);
                }
            }
            line[i * m + j] = mask;
            line[j * m + i] = mask;
        }
    }
    let mut solver = Solver {
        lat,
        m,
        adj,
        line,
        // best counts NONZERO selected vectors, whereas global_best counts
        // total points including the origin.
        best: global_best.load(Ordering::Relaxed).saturating_sub(1),
        best_set: Vec::new(),
        improved: false,
        nodes: 0,
        global_best,
        witness,
        nodes_total,
    };
    // Symmetry breaking: every nonempty valid subset can be moved by the
    // lattice dihedral group so that one of its vectors lies in the wedge.
    let reps: Vec<usize> = (0..m)
        .filter(|&i| lat.in_wedge(v[i].0, v[i].1))
        .collect();
    let mut chosen: Vec<u16> = Vec::with_capacity(32);
    for &w in &reps {
        if 1 + solver.adj[w].count() <= solver.best {
            continue;
        }
        chosen.push(w as u16);
        let av = solver.adj[w];
        solver.expand(&mut chosen, av);
        chosen.pop();
    }
    nodes_total.fetch_add(solver.nodes, Ordering::Relaxed);
    let improved = solver.improved;
    let found_best = solver.best;
    if improved && !solver.best_set.is_empty() {
        // Reconstruct full witness and update if still >= global.
        let mut pts: Vec<(i32, i32)> = vec![(0, 0)];
        for &idx in &solver.best_set {
            pts.push(v[idx as usize]);
        }
        let total = pts.len();
        let mut cur = global_best.load(Ordering::Relaxed);
        if total >= cur {
            let mut w = witness.lock().unwrap();
            if total >= w.size {
                *w = Witness {
                    size: total,
                    lat,
                    coeffs: pts,
                    palette: pal.to_vec(),
                    origin_plus: true,
                };
                if total > cur {
                    // keep atomic at least total; CAS loop
                    loop {
                        match global_best.compare_exchange_weak(
                            cur,
                            total,
                            Ordering::Relaxed,
                            Ordering::Relaxed,
                        ) {
                            Ok(_) => break,
                            Err(x) => cur = x,
                        }
                    }
                }
            }
        }
    }
    let _ = solver.lat;
    (found_best, improved)
}

fn generate_combinations(m: usize, k: usize) -> Vec<Vec<usize>> {
    let mut res = Vec::new();
    let mut cur = Vec::with_capacity(k);
    fn rec(start: usize, m: usize, k: usize, cur: &mut Vec<usize>, res: &mut Vec<Vec<usize>>) {
        if cur.len() == k {
            res.push(cur.clone());
            return;
        }
        let need = k - cur.len();
        for i in start..=(m - need) {
            cur.push(i);
            rec(i + 1, m, k, cur, res);
            cur.pop();
        }
    }
    rec(0, m, k, &mut cur, &mut res);
    res
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 5 {
        eprintln!("usage: lattice <tri|square|rect2> <k> <M> <threads> [outfile]");
        std::process::exit(2);
    }
    let lat = match args[1].as_str() {
        "tri" => Lat::Tri,
        "square" => Lat::Square,
        "rect2" => Lat::Rect2,
        x => panic!("unknown lattice {}", x),
    };
    let k: usize = args[2].parse().unwrap();
    let m_norms: usize = args[3].parse().unwrap();
    let threads: usize = args[4].parse().unwrap();
    let outfile = args.get(5).cloned();
    let norms: Vec<i64> = lat.norms()[..m_norms].to_vec();
    let shells: Vec<Vec<(i32, i32)>> = norms.iter().map(|&n| lat.shell(n)).collect();
    let combos = generate_combinations(m_norms, k);
    let palettes: Vec<Vec<i64>> = combos
        .iter()
        .map(|c| c.iter().map(|&i| norms[i]).collect())
        .collect();
    let total = palettes.len();
    println!(
        "lattice={} k={} M={} palettes={} threads={}",
        lat.name(),
        k,
        m_norms,
        total,
        threads
    );
    let start = Instant::now();
    let next = AtomicUsize::new(0);
    let global_best = AtomicUsize::new(0);
    let nodes_total = AtomicU64::new(0);
    let witness = Mutex::new(Witness {
        size: 0,
        lat,
        coeffs: Vec::new(),
        palette: Vec::new(),
        origin_plus: true,
    });
    let mut outwriter: Option<BufWriter<File>> = outfile.map(|p| {
        BufWriter::new(File::create(p).expect("cannot create outfile"))
    });
    let pal_ref = &palettes;
    let shells_ref = &shells;
    let next_ref = &next;
    let gb_ref = &global_best;
    let ntot_ref = &nodes_total;
    let wit_ref = &witness;
    std::thread::scope(|scope| {
        for _tid in 0..threads {
            scope.spawn(move || {
                loop {
                    let idx = next_ref.fetch_add(1, Ordering::Relaxed);
                    if idx >= total {
                        break;
                    }
                    search_palette(
                        lat,
                        &pal_ref[idx],
                        shells_ref,
                        gb_ref,
                        wit_ref,
                        ntot_ref,
                    );
                }
            });
        }
    });
    let elapsed = start.elapsed().as_secs_f64();
    let gb = global_best.load(Ordering::Relaxed);
    let w = witness.lock().unwrap().clone();
    println!(
        "RESULT lattice={} k={} M={} max_total_points={} (including origin) nodes={} time={:.3}s",
        lat.name(),
        k,
        m_norms,
        gb,
        nodes_total.load(Ordering::Relaxed),
        elapsed
    );
    println!("PALETTE {:?}", w.palette);
    println!("POINTS {:?}", w.coeffs);
    if let Some(out) = outwriter.as_mut() {
        let _ = writeln!(
            out,
            "lattice={} k={} M={} max_total_points={} time={:.3}s nodes={}",
            lat.name(),
            k,
            m_norms,
            gb,
            elapsed,
            nodes_total.load(Ordering::Relaxed)
        );
        let _ = writeln!(out, "PALETTE {:?}", w.palette);
        let _ = writeln!(out, "POINTS {:?}", w.coeffs);
        // Self-check exact validity of witness.
        let mut ok = true;
        if w.size >= 2 {
            let mut ds = std::collections::BTreeSet::new();
            for i in 0..w.coeffs.len() {
                for j in (i + 1)..w.coeffs.len() {
                    let dx = w.coeffs[j].0 - w.coeffs[i].0;
                    let dy = w.coeffs[j].1 - w.coeffs[i].1;
                    ds.insert(lat.norm(dx, dy));
                }
            }
            let pal_set: std::collections::BTreeSet<i64> = w.palette.iter().cloned().collect();
            if !ds.iter().all(|d| pal_set.contains(d)) {
                ok = false;
            }
            'outer: for i in 0..w.coeffs.len() {
                for j in (i + 1)..w.coeffs.len() {
                    for l in (j + 1)..w.coeffs.len() {
                        let d1x = w.coeffs[j].0 - w.coeffs[i].0;
                        let d1y = w.coeffs[j].1 - w.coeffs[i].1;
                        let d2x = w.coeffs[l].0 - w.coeffs[i].0;
                        let d2y = w.coeffs[l].1 - w.coeffs[i].1;
                        if Lat::det(d1x, d1y, d2x, d2y) == 0 {
                            ok = false;
                            break 'outer;
                        }
                    }
                }
            }
            let _ = writeln!(
                out,
                "SELF_CHECK distances={:?} no3col={} ok={}",
                ds, ok, ok
            );
        }
        let _ = out.flush();
    }
    let _ = OnceLock::<()>::new();
}
