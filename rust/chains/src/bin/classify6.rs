// all 6-point patterns with at most 7 lengths: refuted, finitely many sets (enclosed), or undecided
use chain2::{algebra::*, extend, interval::I, patterns::*, subdivide, zeros};
use std::io::Write;
use std::sync::Mutex;
use std::sync::atomic::*;
use std::time::Instant;

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let nt: usize = a[0].parse().unwrap();
    let t0 = Instant::now();
    let mons: Vec<Mon> = (0..=9).map(|k| Mon::new(k.max(1), 5)).collect();
    let (tb, cls, look) = level5(&mons, CM as u8, nt);
    let l5: Vec<u64> = cls.iter().map(|x| x.code).collect();
    let cand = chain2::patterns::extend(6, l5, &tb, CM as u8, nt);
    println!("6 points: {} candidates {:.0?}", cand.len(), t0.elapsed());
    let out = Mutex::new(std::io::BufWriter::new(std::fs::File::create(&a[1]).unwrap()));
    let done = AtomicUsize::new(0);
    let tot = cand.len();
    // spread the hard patterns evenly
    let r = par((0..tot).map(|i| cand[(i * 7919) % tot]).collect(), nt, |&c| {
        let p = decode(c, 6);
        let (k, g) = gather(&mons, 6, &p, &cls, &look);
        let m = &mons[k];
        let res: Result<Vec<Vec<I>>, &str> = (|| {
            match refute(m, 6, &p, &g) {
                Verdict::Rank => return Err("gone rank"),
                Verdict::Cert => return Err("gone cert"),
                _ => {}
            }
            let g = match saturate_fast(m, g, &forms(m, 6, &p), 4) {
                Err(_) => return Err("open lift"),
                Ok(None) => return Err("gone sat"),
                Ok(Some(g)) => g
            };
            let h = hilbert(m, &g, 5);
            if h[5] != h[4] { return Err("open flexible"); }
            let z = zeros::points(m, &g, 6, &p).or_else(|| subdivide::subdivide(m, &g, 6, &p, 1e-6, 300_000)).ok_or("open zeros")?;
            if z.iter().any(|b| (0..k).any(|i| (0..i).any(|j| b[i].hits(b[j])))) { return Err("open near"); }
            if z.iter().any(|b| extend::place(6, &p, b).is_none()) { return Err("open place"); }
            Ok(z)
        })();
        let n = done.fetch_add(1, Ordering::Relaxed);
        if n % 50000 == 0 { println!("{n} of {tot} {:.0?}", t0.elapsed()); std::io::stdout().flush().unwrap(); }
        match res {
            Err(s) => { if s.starts_with("open") { writeln!(out.lock().unwrap(), "{c} {s}").unwrap(); } (k, s) }
            Ok(z) if z.is_empty() => (k, "gone not real"),
            Ok(z) => {
                let s: Vec<String> = z.iter().flatten().map(|x| format!("{:x} {:x}", x.a.to_bits(), x.b.to_bits())).collect();
                writeln!(out.lock().unwrap(), "{c} rigid {} {}", z.len(), s.join(" ")).unwrap();
                (k, "rigid")
            }
        }
    });
    let mut st = std::collections::BTreeMap::new();
    for (_, x) in &r { *st.entry(*x).or_insert(0usize) += 1; }
    println!("{:.0?}", t0.elapsed());
    for (k, v) in st { println!("{k:?} {v}"); }
}
