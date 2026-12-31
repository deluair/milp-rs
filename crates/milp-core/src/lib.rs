//! Bounded mixed-integer minimization with optional convex quadratic cost.
mod cuts;
mod lp;
mod presolve;
mod search;
pub use lp::pivot;
use lp::Lp;
const EPS: f64 = 1e-8;
const TOL: f64 = 1e-6;
#[derive(Debug, Clone)]
pub struct Variable {
    pub lower: f64,
    pub upper: f64,
    pub integer: bool,
}
#[derive(Clone, Debug)]
pub struct Row {
    pub a: Vec<f64>,
    pub b: f64,
}
#[derive(Clone, Debug)]
pub struct Model {
    pub variables: Vec<Variable>,
    pub cost: Vec<f64>,
    /// Symmetric positive semidefinite matrix Q, or empty for linear cost.
    pub quadratic: Vec<Vec<f64>>,
    /// Each row means a dot x <= b.
    pub rows: Vec<Row>,
}
#[derive(Clone, Debug)]
pub struct Solution {
    pub x: Vec<f64>,
    pub objective: f64,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Error {
    InvalidModel,
    NonConvex,
    Numerical,
    IterationLimit,
}
fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}
fn unit(n: usize, i: usize, v: f64, b: f64) -> Row {
    let mut a = vec![0.; n];
    a[i] = v;
    Row { a, b }
}
fn fractional(v: f64) -> bool {
    (v - v.round()).abs() > EPS
}
impl Model {
    fn validate(&self) -> Result<(), Error> {
        let n = self.cost.len();
        let valid = |a: &Vec<f64>| a.len() == n && a.iter().all(|x| x.is_finite());
        if n == 0
            || self.variables.len() != n
            || !valid(&self.cost)
            || self.variables.iter().any(|v| {
                !v.lower.is_finite()
                    || !v.upper.is_finite()
                    || v.lower > v.upper
                    || !(v.upper - v.lower).is_finite()
            })
            || self.rows.iter().any(|r| !valid(&r.a) || !r.b.is_finite())
        {
            return Err(Error::InvalidModel);
        }
        if self.quadratic.is_empty() {
            return Ok(());
        }
        let mut q = self.quadratic.clone();
        if q.len() != n || !q.iter().all(valid) {
            return Err(Error::InvalidModel);
        }
        for (i, row) in q.iter().enumerate() {
            for (j, other) in q[..i].iter().enumerate() {
                if row[j] != other[i] {
                    return Err(Error::InvalidModel);
                }
            }
        }
        for k in 0..n {
            let d = q[k][k];
            if d < 0. || (d == 0. && q[k][k + 1..].iter().any(|&v| v != 0.)) {
                return Err(Error::NonConvex);
            }
            if d > 0. {
                for i in k + 1..n {
                    for j in k + 1..n {
                        q[i][j] -= q[i][k] / d * q[k][j];
                        if !q[i][j].is_finite() {
                            return Err(Error::Numerical);
                        }
                    }
                }
            }
        }
        Ok(())
    }
    pub fn objective(&self, x: &[f64]) -> f64 {
        dot(&self.cost, x)
            + 0.5
                * self
                    .quadratic
                    .iter()
                    .zip(x)
                    .map(|(r, v)| v * dot(r, x))
                    .sum::<f64>()
    }
    /// Returns None on proven infeasibility. Each worker owns a deque.
    pub fn solve(&self, threads: usize) -> Result<Option<Solution>, Error> {
        self.validate()?;
        if threads == 0 {
            return Err(Error::InvalidModel);
        }
        let mut m = self.clone();
        let Some(edges) = m.reduce() else {
            return Ok(None);
        };
        let p = Problem::new(&m, edges);
        let mut lp = Lp::new(&p.cost, dot(&m.cost, &p.base));
        for (i, v) in m.variables.iter().enumerate() {
            lp.add(unit(p.cost.len(), i, 1., v.upper - v.lower));
        }
        if !m.quadratic.is_empty() {
            // The epigraph needs no values above this box-wide bound.
            let radius: Vec<_> = m
                .variables
                .iter()
                .map(|v| v.lower.abs().max(v.upper.abs()))
                .collect();
            let cap = 0.5
                * m.quadratic
                    .iter()
                    .zip(&radius)
                    .map(|(r, x)| x * r.iter().zip(&radius).map(|(a, y)| a.abs() * y).sum::<f64>())
                    .sum::<f64>();
            if !cap.is_finite() {
                return Err(Error::Numerical);
            }
            lp.add(unit(p.cost.len(), radius.len(), 1., cap));
        }
        for r in &m.rows {
            lp.add(p.convert(r));
        }
        search::run(&p, self, lp, threads)
    }
}
struct Problem<'a> {
    m: &'a Model,
    edges: Vec<Vec<bool>>,
    base: Vec<f64>,
    sign: Vec<f64>,
    cost: Vec<f64>,
}
impl<'a> Problem<'a> {
    fn new(m: &'a Model, edges: Vec<Vec<bool>>) -> Self {
        let mut cost: Vec<_> = m.cost.iter().map(|c| c.abs()).collect();
        if !m.quadratic.is_empty() {
            cost.push(1.);
        }
        let sign: Vec<_> = m
            .cost
            .iter()
            .map(|&c| if c < 0. { -1. } else { 1. })
            .collect();
        let base = m
            .variables
            .iter()
            .zip(&sign)
            .map(|(v, &s)| if s < 0. { v.upper } else { v.lower })
            .collect();
        Self {
            m,
            edges,
            base,
            sign,
            cost,
        }
    }
    fn convert(&self, r: &Row) -> Row {
        let mut a: Vec<_> = r.a.iter().zip(&self.sign).map(|(x, s)| x * s).collect();
        a.resize(self.cost.len(), 0.);
        Row {
            a,
            b: r.b - dot(&r.a, &self.base),
        }
    }
    fn decode(&self, y: &[f64]) -> Vec<f64> {
        self.base
            .iter()
            .zip(&self.sign)
            .zip(y)
            .map(|((b, s), v)| b + s * v)
            .collect()
    }
    fn relax(&self, lp: &mut Lp) -> Result<Option<Vec<f64>>, Error> {
        for iteration in 0..512 {
            let Some(y) = lp.solve()? else {
                return Ok(None);
            };
            let x = self.decode(&y);
            let q = &self.m.quadratic;
            if q.is_empty()
                || (iteration >= 3
                    && self
                        .m
                        .variables
                        .iter()
                        .zip(&y)
                        .any(|(v, &a)| v.integer && fractional(a)))
            {
                return Ok(Some(y));
            }
            let a: Vec<_> = q.iter().map(|r| dot(r, &x)).collect();
            let b = dot(&a, &x) * 0.5;
            if b - y[x.len()] <= 1e-7 {
                return Ok(Some(y));
            }
            let mut r = self.convert(&Row { a, b });
            r.a[x.len()] = -1.;
            lp.add(r);
        }
        Err(Error::IterationLimit)
    }
}
