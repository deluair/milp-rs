use milp_core::{Model, Row, Variable};
use std::io::{self, Read};
fn run() -> Result<(), String> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let workers = |i: usize| {
        args.get(i).map_or(Ok(1), |v| {
            v.parse::<usize>()
                .map_err(|_| "invalid worker count".to_owned())
        })
    };
    match args.first().map(String::as_str) {
        Some("json") if (2..=3).contains(&args.len()) => {
            let file = std::fs::File::open(&args[1]).map_err(|e| e.to_string())?;
            let model = serde_json::from_reader(file).map_err(|e| e.to_string())?;
            return print_solution(model, workers(2)?);
        }
        Some("monthly" | "annual") if args.len() == if args[0] == "monthly" { 3 } else { 2 } => {
            let book = milp_cli::Book::load(&args[1])?;
            let k = args
                .get(2)
                .map(|v| v.parse::<usize>().map_err(|_| "invalid basket size"))
                .transpose()?;
            let mut results = vec![];
            for period in book.periods(k)? {
                let s = period
                    .model
                    .solve(1)
                    .map_err(|e| format!("{} {e:?}", period.id))?
                    .ok_or("infeasible")?;
                let selected: Vec<_> = book
                    .labels
                    .iter()
                    .zip(s.x)
                    .filter_map(|(name, x)| (x == 1.).then_some(name))
                    .collect();
                results.push(serde_json::json!({"period":period.id,"days":period.observations,"loss_rank":period.rank,
                    "selected":selected,"objective":s.objective}));
            }
            println!(
                "{}",
                serde_json::json!({"omitted":book.omitted,"periods":results})
            );
            return Ok(());
        }
        _ if args.len() > 1 => {
            return Err(
                "usage: milp [workers] | json FILE [workers] | monthly CSV K | annual CSV".into(),
            )
        }
        _ => {}
    }
    let threads = workers(0)?;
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
    print_solution(model, threads)
}
fn print_solution(model: Model, threads: usize) -> Result<(), String> {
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
