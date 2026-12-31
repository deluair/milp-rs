use milp_core::pivot;
use std::{hint::black_box, time::Instant};
fn main() {
    const W: usize = 512;
    let seed: Vec<_> = (0..1024 * W)
        .map(|k| {
            let (i, j) = (k / W, k % W);
            if i < 65 && i > 0 && j < 64 {
                f64::from(i == j + 1)
            } else {
                ((i * 31 + j * 17 + i * j * 13) % 101) as f64 - 50.
            }
        })
        .collect();
    for _ in 0..10 {
        let mut data = seed.clone();
        let start = Instant::now();
        for j in 0..64 {
            pivot(black_box(&mut data), W, j + 1, j);
        }
        let ns = start.elapsed().as_nanos();
        let checksum: i64 = data
            .iter()
            .enumerate()
            .map(|(k, &v)| v as i64 * ((k % 997 + 1) as i64))
            .sum();
        println!("{ns} {checksum}");
    }
}
