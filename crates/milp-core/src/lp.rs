use super::*;
use std::sync::Arc;

#[derive(Clone)]
pub(crate) struct Lp {
    pub rows: Vec<Arc<Row>>,
    pub basic: Vec<usize>,
    pub nonbasic: Vec<usize>,
    // Objective followed by basic rows. Last column holds RHS (negative value for objective).
    pub data: Vec<f64>,
    pub pivots: usize,
}

/// Apply one dictionary exchange to contiguous rows. The last column is the RHS.
pub fn pivot(data: &mut [f64], width: usize, row: usize, col: usize) {
    assert!(col + 1 < width && data.len().is_multiple_of(width));
    let (top, tail) = data.split_at_mut(row * width);
    let (p, bottom) = tail.split_at_mut(width);
    let inv = 1. / p[col];
    p[col] = 1.;
    for v in p.iter_mut() {
        *v *= inv;
    }
    for r in top
        .chunks_exact_mut(width)
        .chain(bottom.chunks_exact_mut(width))
    {
        let f = r[col];
        if f == 0. {
            continue;
        }
        for (v, &a) in r.iter_mut().zip(p.iter()) {
            *v -= f * a;
        }
        r[col] = -f * inv;
    }
}
impl Lp {
    pub fn new(c: &[f64], offset: f64) -> Self {
        let mut data = c.to_vec();
        data.push(-offset);
        Self {
            rows: vec![],
            pivots: 0,
            basic: vec![],
            nonbasic: (0..c.len()).collect(),
            data,
        }
    }
    pub fn add(&mut self, row: Row) {
        let n = self.nonbasic.len();
        let w = n + 1;
        let start = self.data.len();
        self.data.resize(start + w, 0.);
        let (old, r) = self.data.split_at_mut(start);
        r[n] = row.b;
        for (j, &k) in self.nonbasic.iter().enumerate() {
            if k < n {
                r[j] = row.a[k];
            }
        }
        if self.pivots != 0 {
            for (&k, s) in self.basic.iter().zip(old[w..].chunks_exact(w)) {
                if k < n && row.a[k] != 0. {
                    for (v, &a) in r.iter_mut().zip(s) {
                        *v -= row.a[k] * a;
                    }
                }
            }
        }
        self.basic.push(n + self.rows.len());
        self.rows.push(Arc::new(row));
    }
    pub fn solve(&mut self) -> Result<Option<Vec<f64>>, Error> {
        self.solve_with_tol(EPS)
    }
    pub fn solve_with_tol(&mut self, tol: f64) -> Result<Option<Vec<f64>>, Error> {
        let n = self.nonbasic.len();
        let w = n + 1;
        for _ in 0..50000 {
            let mut leave = None;
            for (i, r) in self.data[w..].chunks_exact(w).enumerate() {
                if !r[n].is_finite() {
                    return Err(Error::Numerical);
                }
                if r[n] < -tol && leave.is_none_or(|l: usize| self.basic[i] < self.basic[l]) {
                    leave = Some(i);
                }
            }
            let Some(i) = leave else {
                let mut x = vec![0.; n];
                for (i, &k) in self.basic.iter().enumerate() {
                    if k < n {
                        x[k] = self.data[(i + 1) * w + n];
                    }
                }
                if self.data.iter().any(|v| !v.is_finite())
                    || self.data[..n].iter().any(|&r| r < -EPS)
                {
                    return Err(Error::Numerical);
                }
                if self.rows.iter().any(|r| dot(&r.a, &x) > r.b + TOL) {
                    return Err(Error::Numerical);
                }
                return Ok(Some(x));
            };
            let r = &self.data[(i + 1) * w..];
            if r[..n].iter().chain(&self.data[..n]).any(|a| !a.is_finite()) {
                return Err(Error::Numerical);
            }
            let mut best = f64::INFINITY;
            let mut enter = None;
            for (j, &coeff) in r[..n].iter().enumerate() {
                if coeff < -1e-11 {
                    let t = self.data[j].max(0.) / -coeff;
                    if t < best
                        || (t == best
                            && enter.is_some_and(|k: usize| self.nonbasic[j] < self.nonbasic[k]))
                    {
                        best = t;
                        enter = Some(j);
                    }
                }
            }
            let Some(j) = enter else {
                // Tiny negative entries can still restore feasibility over a wide box.
                // Bound their total effect before declaring a conflict.
                if r[..n].iter().any(|&v| v < 0.) {
                    let mut upper = vec![f64::INFINITY; n];
                    for row in &self.rows {
                        if let Some(i) = row.a.iter().position(|&a| a > 0.) {
                            if row.a.iter().all(|&a| a >= 0.) {
                                upper[i] = upper[i].min(row.b / row.a[i]);
                            }
                        }
                    }
                    let mut possible = r[n];
                    for (&v, &k) in r.iter().zip(&self.nonbasic) {
                        if v >= 0. {
                            continue;
                        }
                        let cap = if k < n {
                            upper[k]
                        } else {
                            let s = &self.rows[k - n];
                            s.b - s
                                .a
                                .iter()
                                .zip(&upper)
                                .filter(|(a, _)| **a < 0.)
                                .map(|(a, u)| a * u)
                                .sum::<f64>()
                        };
                        possible -= v * cap.max(0.);
                    }
                    if !possible.is_finite() || possible >= -tol {
                        return Err(Error::Numerical);
                    }
                }
                return Ok(None);
            };
            self.pivots += 1;
            pivot(&mut self.data, w, i + 1, j);
            std::mem::swap(&mut self.basic[i], &mut self.nonbasic[j]);
        }
        Err(Error::IterationLimit)
    }
    pub fn bound(&self) -> f64 {
        -self.data[self.nonbasic.len()]
    }
}
