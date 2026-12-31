use milp_cli::Book;
use milp_core::{Cardinality, Knapsack};
use std::{hint::black_box, time::Instant};

fn measure<T>(label: &str, jobs: &[T], repeats: usize, solve: impl Fn(&T) -> (u64, u64)) {
    let mut answers = vec![(0, 0); jobs.len()];
    for _ in 0..10 {
        let start = Instant::now();
        for _ in 0..repeats {
            for (item, out) in black_box(jobs).iter().zip(&mut answers) {
                *out = solve(item);
            }
            black_box(&answers);
        }
        let ns = start.elapsed().as_nanos();
        print!("{label} {ns} {repeats}");
        for &(obj, mask) in &answers {
            print!(" {obj} {mask}");
        }
        println!();
    }
}

fn main() {
    let book = Book::load(&std::env::args().nth(1).unwrap()).unwrap();
    let months = book.periods(Some(4)).unwrap();
    let years = book.periods(None).unwrap();
    let quadratic: Vec<_> = months
        .iter()
        .map(|p| Cardinality::prepare(&p.model).unwrap().unwrap())
        .collect();
    let linear: Vec<_> = years
        .iter()
        .map(|p| Knapsack::prepare(&p.model).unwrap().unwrap())
        .collect();
    measure("monthly", &quadratic, 8, Cardinality::minimize);
    measure("annual", &linear, 512, Knapsack::maximize);
    measure("general", &years, 1, |p| {
        let s = p.model.solve_general(1).unwrap().unwrap();
        assert_eq!(s.objective, s.objective.round());
        let mask =
            s.x.iter()
                .enumerate()
                .fold(0, |m, (i, &x)| m | ((x as u64) << i));
        ((-s.objective) as u64, mask)
    });
}
