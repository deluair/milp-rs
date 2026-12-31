//! Bounded mixed-integer minimization with optional convex quadratic cost.
mod cardinality;
mod cuts;
pub use cardinality::Cardinality;
mod knapsack;
pub use knapsack::Knapsack;
mod lp;
mod presolve;
mod search;
pub use lp::pivot;
use lp::Lp;
use serde::Deserialize;
const EPS: f64 = 1e-8;
const TOL: f64 = 1e-6;
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Variable {
    pub lower: f64,
    pub upper: f64,
    pub integer: bool,
}
#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Row {
    pub a: Vec<f64>,
    pub b: f64,
}
#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Model {
    pub variables: Vec<Variable>,
    pub cost: Vec<f64>,
    /// Symmetric positive semidefinite matrix Q, or empty for linear cost.
    #[serde(default)]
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
// Preserve small terms even when a later term cancels a large partial sum.
fn compensated(terms: impl Iterator<Item = f64>) -> f64 {
    let (mut sum, mut err) = (0.0_f64, 0.);
    for x in terms {
        let t = sum + x;
        err += if sum.abs() >= x.abs() {
            (sum - t) + x
        } else {
            (x - t) + sum
        };
        sum = t;
    }
    sum + err
}
fn dot(a: &[f64], b: &[f64]) -> f64 {
    compensated(a.iter().zip(b).map(|(x, y)| x * y))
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
        let radius = |v: &Variable| v.lower.abs().max(v.upper.abs());
        let activity = |a: &[f64]| {
            a.iter()
                .zip(&self.variables)
                .map(|(x, v)| x.abs() * radius(v))
                .sum::<f64>()
        };
        if !activity(&self.cost).is_finite()
            || self
                .rows
                .iter()
                .any(|r| !(r.b.abs() + activity(&r.a)).is_finite())
            || self
                .variables
                .iter()
                .any(|v| v.integer && radius(v) >= (1_u64 << 53) as f64)
        {
            return Err(Error::Numerical);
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
        // Equilibrate before symmetric diagonal pivoting. A singular trailing
        // block must be small in its entirety, including the off-diagonals.
        let mut scale = Vec::with_capacity(n);
        for (i, row) in q.iter().enumerate() {
            if row[i] < 0. || (row[i] == 0. && row.iter().any(|&a| a != 0.)) {
                return Err(Error::NonConvex);
            }
            scale.push(if row[i] == 0. { 1. } else { row[i].sqrt() });
        }
        let tol = 32. * f64::EPSILON * n as f64;
        for i in 0..n {
            for j in 0..=i {
                let a = q[i][j] / scale[i] / scale[j];
                if a.abs() > 1. + tol {
                    return Err(Error::NonConvex);
                }
                q[i][j] = a;
                q[j][i] = a;
            }
        }
        for k in 0..n {
            let pivot = (k..n).max_by(|&i, &j| q[i][i].total_cmp(&q[j][j])).unwrap();
            let d = q[pivot][pivot];
            if d <= tol {
                if q[k..]
                    .iter()
                    .any(|row| row[k..].iter().any(|x| x.abs() > tol))
                {
                    return Err(Error::NonConvex);
                }
                break;
            }
            q.swap(k, pivot);
            for r in &mut q {
                r.swap(k, pivot);
            }
            for i in k + 1..n {
                let f = q[i][k] / d;
                #[expect(clippy::needless_range_loop, reason = "update both symmetric entries")]
                for j in k + 1..=i {
                    let v = (-f).mul_add(q[k][j], q[i][j]);
                    if !v.is_finite() {
                        return Err(Error::Numerical);
                    }
                    q[i][j] = v;
                    q[j][i] = v;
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
        if threads == 0 || threads > 256 {
            return Err(Error::InvalidModel);
        }
        if let Some(kernel) = Cardinality::prepare_validated(self) {
            return Ok(Some(kernel.solution()));
        }
        if let Some(kernel) = Knapsack::prepare_validated(self) {
            return Ok(Some(kernel.solution(self.cost.len())));
        }
        self.search(threads)
    }

    /// Force the general branch-and-cut path even for structured models.
    pub fn solve_general(&self, threads: usize) -> Result<Option<Solution>, Error> {
        self.validate()?;
        if threads == 0 || threads > 256 {
            return Err(Error::InvalidModel);
        }
        self.search(threads)
    }

    fn search(&self, threads: usize) -> Result<Option<Solution>, Error> {
        let mut m = self.clone();
        let Some(edges) = m.reduce()? else {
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
        let mut tol = EPS;
        for iteration in 0..512 {
            let Some(y) = lp.solve_with_tol(tol)? else {
                return Ok(None);
            };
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
            let x = self.decode(&y);
            let a: Vec<_> = q.iter().map(|r| dot(r, &x)).collect();
            let b = dot(&a, &x) * 0.5;
            if !b.is_finite() {
                return Err(Error::Numerical);
            }
            if b - y[x.len()] <= 1e-11 {
                return Ok(Some(y));
            }
            if b - y[x.len()] < EPS * 4. {
                tol = 1e-12;
            }
            let mut r = self.convert(&Row { a, b });
            r.a[x.len()] = -1.;
            lp.add(r);
        }
        Err(Error::IterationLimit)
    }
}
