// Subsets of regular polygons (from arcs.py): can they lie in a set of T points with at most D lengths?    arcs FILE N D T
use chain2::{extend::*, interval::I, patterns::*};
use std::collections::BTreeMap;

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let (n, d, t): (usize, usize, usize) = (a[1].parse().unwrap(), a[2].parse().unwrap(), a[3].parse().unwrap());
    let mut st: BTreeMap<(usize, usize, String), usize> = BTreeMap::new();
    for l in std::fs::read_to_string(&a[0]).unwrap().lines() {
        let v: Vec<usize> = l.split(' ').map(|x| x.parse().unwrap()).collect();
        let (m, pos, p) = (v[0], &v[1..=n], &v[n + 1..]);
        assert_eq!(p.len(), ne(n));
        let p: Vec<u8> = p.iter().map(|x| *x as u8).collect();
        let k = *p.iter().max().unwrap() as usize + 1;
        let mut g = vec![0usize; k];
        for j in 1..n {
            for i in 0..j {
                let s = (pos[j] - pos[i]).min(m + pos[i] - pos[j]);
                let c = p[ei(i, j)] as usize;
                assert!(g[c] == 0 || g[c] == s);
                g[c] = s;
            }
        }
        // squared chords of the unit circle; the margin is far above the error of the library sine
        let x: Vec<I> = g.iter().map(|s| {
            let y = (std::f64::consts::PI * *s as f64 / m as f64).sin();
            let z = 4.0 * y * y;
            I { a: z - 1e-13, b: z + 1e-13 }
        }).collect();
        *st.entry((m, k, format!("{:?}", grow(n, &p, &x, d, t)))).or_insert(0) += 1;
    }
    for ((m, k, r), c) in st {
        println!("{c:4} subsets of the regular {m}-gon with {k} lengths: in a set of {t} points with at most {d} lengths? {r}");
    }
}
