//! Daily decimal-return CSV input and bounded binary portfolio models.
use flate2::read::MultiGzDecoder;
use milp_core::{Model, Row, Variable};
use std::{fs::File, io::Read};

pub struct Book {
    pub labels: Vec<String>,
    pub dates: Vec<u32>,
    pub returns: Vec<Vec<i64>>,
    pub omitted: usize,
}

pub struct Period {
    pub id: u32,
    pub observations: usize,
    pub rank: Option<usize>,
    pub model: Model,
}

fn valid_date(date: u32) -> bool {
    let year = date / 10000;
    let leap = year.is_multiple_of(4) && (!year.is_multiple_of(100) || year.is_multiple_of(400));
    let days = match date / 100 % 100 {
        2 => 28 + u32::from(leap),
        4 | 6 | 9 | 11 => 30,
        1 | 3 | 5 | 7 | 8 | 10 | 12 => 31,
        _ => 0,
    };
    year >= 1000 && (1..=days).contains(&(date % 100))
}

impl Book {
    pub fn load(path: &str) -> Result<Self, String> {
        let file = File::open(path).map_err(|e| e.to_string())?;
        if path.ends_with(".gz") {
            Self::parse(MultiGzDecoder::new(file))
        } else {
            Self::parse(file)
        }
    }

    pub fn parse(input: impl Read) -> Result<Self, String> {
        let mut reader = csv::ReaderBuilder::new()
            .trim(csv::Trim::All)
            .from_reader(input);
        let header = reader.headers().map_err(|e| e.to_string())?;
        let labels: Vec<_> = header.iter().skip(1).map(str::to_owned).collect();
        if header.get(0) != Some("date")
            || !(1..=64).contains(&labels.len())
            || labels
                .iter()
                .enumerate()
                .any(|(i, v)| v.is_empty() || v == "date" || labels[..i].contains(v))
        {
            return Err("expected date and 1 to 64 unique return columns".into());
        }
        let mut book = Self {
            labels,
            dates: vec![],
            returns: vec![],
            omitted: 0,
        };
        let mut previous = 0;
        for (i, record) in reader.records().enumerate() {
            let line = i + 2;
            let row = record.map_err(|e| e.to_string())?;
            let date = row[0].parse().unwrap_or(0);
            if row[0].len() != 8 || !valid_date(date) || date <= previous {
                return Err(format!(
                    "record {line} requires an increasing YYYYMMDD date"
                ));
            }
            previous = date;
            let mut values = Vec::with_capacity(book.labels.len());
            for (j, field) in row.iter().skip(1).enumerate() {
                if ["", "na", "n/a", "nan", "null"]
                    .iter()
                    .any(|x| field.eq_ignore_ascii_case(x))
                {
                    continue;
                }
                let invalid = || {
                    format!("record {line}, {} requires finite whole basis points in decimal return units",book.labels[j])
                };
                let x = field.parse::<f64>().map_err(|_| invalid())?;
                let bp = x * 10000.;
                if !bp.is_finite() || x < -1. || bp > 1_000_000. || (bp - bp.round()).abs() > 1e-8 {
                    return Err(invalid());
                }
                values.push(bp.round() as i64);
            }
            if values.len() != book.labels.len() {
                book.omitted += 1;
                continue;
            }
            book.dates.push(date);
            book.returns.push(values);
        }
        if book.dates.is_empty() {
            return Err("no complete observations".into());
        }
        Ok(book)
    }

    /// With k, select k columns by monthly squared aggregate downside.
    /// Without k, maximize the annual sum subject to a worst-day budget.
    pub fn periods(&self, k: Option<usize>) -> Result<Vec<Period>, String> {
        let n = self.labels.len();
        if k.is_some_and(|count| !(1..=n).contains(&count)) {
            return Err("basket size must be between one and the number of return columns".into());
        }
        let divisor = if k.is_some() { 100 } else { 10000 };
        let mut periods = vec![];
        let mut start = 0;
        while start < self.dates.len() {
            let id = self.dates[start] / divisor;
            let end = start + self.dates[start..].partition_point(|d| d / divisor == id);
            let rows = &self.returns[start..end];
            let mut model = Model {
                variables: vec![
                    Variable {
                        lower: 0.,
                        upper: 1.,
                        integer: true
                    };
                    n
                ],
                cost: vec![0.; n],
                rows: vec![],
                quadratic: vec![],
            };
            let mut rank = None;
            if let Some(count) = k {
                let loss: Vec<Vec<f64>> = (0..n)
                    .map(|j| rows.iter().map(|r| (-r[j]).max(0) as f64).collect())
                    .collect();
                for a in &loss {
                    model.quadratic.push(
                        loss.iter()
                            .map(|b| 2. * a.iter().zip(b).map(|(x, y)| x * y).sum::<f64>())
                            .collect(),
                    );
                }
                rank = Some(pivoted_rank(loss));
                for sign in [1., -1.] {
                    model.rows.push(Row {
                        a: vec![sign; n],
                        b: sign * count as f64,
                    });
                }
            } else {
                let mut weights = vec![0_f64; n];
                for row in rows {
                    for (j, &r) in row.iter().enumerate() {
                        weights[j] = weights[j].max(-r as f64);
                        model.cost[j] -= r as f64;
                    }
                }
                let budget = (weights.iter().sum::<f64>() / 10.).floor();
                model.rows.push(Row {
                    a: weights,
                    b: budget,
                });
            }
            periods.push(Period {
                id,
                model,
                rank,
                observations: rows.len(),
            });
            start = end;
        }
        Ok(periods)
    }
}

// Column-pivoted Householder QR on the rectangular design. Do not drop
// dependent columns: they represent distinct binary choices.
fn pivoted_rank(mut cols: Vec<Vec<f64>>) -> usize {
    let m = cols[0].len();
    let n = cols.len();
    let mut tolerance = 0.;
    for k in 0..m.min(n) {
        let (pivot, norm) = cols
            .iter()
            .enumerate()
            .skip(k)
            .map(|(i, col)| (i, col[k..].iter().map(|x| x * x).sum::<f64>().sqrt()))
            .max_by(|a, b| a.1.total_cmp(&b.1))
            .unwrap();
        if k == 0 {
            tolerance = norm * f64::EPSILON * m.max(n) as f64;
        }
        if norm <= tolerance {
            return k;
        }
        cols.swap(k, pivot);
        let (first, rest) = cols.split_at_mut(k + 1);
        let v = &mut first[k][k..];
        v[0] += norm.copysign(v[0]);
        let beta = 2. / v.iter().map(|x| x * x).sum::<f64>();
        for col in rest {
            let a = &mut col[k..];
            let factor = beta * v.iter().zip(a.iter()).map(|(x, y)| x * y).sum::<f64>();
            for (y, x) in a.iter_mut().zip(v.iter()) {
                *y -= factor * x;
            }
        }
    }
    m.min(n)
}
