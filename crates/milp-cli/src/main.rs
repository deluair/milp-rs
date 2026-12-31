use milp_core::{Model, Row, Variable};
use std::io::{self, Read};
fn run() -> Result<(), String> {
    let threads = std::env::args()
        .nth(1)
        .unwrap_or_else(|| "1".into())
        .parse::<usize>()
        .map_err(|_| "invalid worker count")?;
    let mut input = String::new();
    io::stdin()
        .read_to_string(&mut input)
        .map_err(|e| e.to_string())?;
    let mut tokens = input.split_whitespace();
    macro_rules! read {
        ($t:ty) => {
            tokens
                .next()
                .ok_or("unexpected EOF")?
                .parse::<$t>()
                .map_err(|_| "invalid token")?
        };
    }
    let n = read!(usize);
    let m = read!(usize);
    let q = read!(u8);
    if q > 1 {
        return Err("expected 0 or 1 for quadratic flag".into());
    }
    let mut model = Model {
        cost: vec![],
        variables: vec![],
        rows: vec![],
        quadratic: vec![],
    };
    for _ in 0..n {
        let lower = read!(f64);
        let upper = read!(f64);
        let integer = match read!(u8) {
            0 => false,
            1 => true,
            _ => return Err("invalid variable kind".into()),
        };
        model.variables.push(Variable {
            lower,
            upper,
            integer,
        });
        model.cost.push(read!(f64));
    }
    for _ in 0..m {
        let mut a = vec![];
        for _ in 0..n {
            a.push(read!(f64));
        }
        model.rows.push(Row { a, b: read!(f64) });
    }
    if q == 1 {
        for _ in 0..n {
            let mut a = vec![];
            for _ in 0..n {
                a.push(read!(f64));
            }
            model.quadratic.push(a);
        }
    }
    if tokens.next().is_some() {
        return Err("trailing input".into());
    }
    match model.solve(threads).map_err(|e| format!("{e:?}"))? {
        None => println!("infeasible"),
        Some(s) => {
            print!("{}", s.objective);
            for x in s.x {
                print!(" {x}");
            }
            println!();
        }
    }
    Ok(())
}
fn main() {
    if let Err(e) = run() {
        eprintln!("{e}");
        std::process::exit(2);
    }
}
