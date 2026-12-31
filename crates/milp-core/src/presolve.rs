use super::*;
impl Variable {
    pub(super) fn binary(&self) -> bool {
        self.integer && self.lower == 0. && self.upper == 1.
    }
}
pub(super) fn propagate(rows: &[Row], v: &mut [Variable]) -> bool {
    for _ in 0..32 {
        let mut changed = false;
        for r in rows {
            let min: f64 =
                r.a.iter()
                    .zip(v.iter())
                    .map(|(&a, x)| a * if a < 0. { x.upper } else { x.lower })
                    .sum();
            if min > r.b + EPS {
                return false;
            }
            for (&a, x) in r.a.iter().zip(v.iter_mut()) {
                if a == 0. {
                    continue;
                }
                let mut b = (r.b - min) / a + if a > 0. { x.lower } else { x.upper };
                if x.integer {
                    b = if a > 0. {
                        (b + EPS).floor()
                    } else {
                        (b - EPS).ceil()
                    };
                }
                if a > 0. && b < x.upper - EPS {
                    x.upper = b;
                    changed = true;
                }
                if a < 0. && b > x.lower + EPS {
                    x.lower = b;
                    changed = true;
                }
                if x.lower > x.upper {
                    return false;
                }
            }
        }
        if !changed {
            break;
        }
    }
    true
}
impl Model {
    pub(super) fn reduce(&mut self) -> Option<Vec<Vec<bool>>> {
        let n = self.cost.len();
        for x in &mut self.variables {
            if x.integer {
                x.lower = x.lower.ceil();
                x.upper = x.upper.floor();
                if x.lower > x.upper {
                    return None;
                }
            }
        }
        // Eliminate equality pivots from other constraints without losing reconstruction.
        for k in 0..self.rows.len() {
            let eq = self.rows[k].clone();
            if !self.rows[..k]
                .iter()
                .any(|r| r.b == -eq.b && r.a.iter().zip(&eq.a).all(|(a, b)| *a == -*b))
            {
                continue;
            }
            if let Some(i) = eq.a.iter().position(|a| a.abs() == 1.) {
                for r in &mut self.rows[k + 1..] {
                    let f = r.a[i] / eq.a[i];
                    if f != 0. {
                        for (a, b) in r.a.iter_mut().zip(&eq.a) {
                            *a -= f * b;
                        }
                        r.b -= f * eq.b;
                    }
                }
            }
        }
        if !propagate(&self.rows, &mut self.variables) {
            return None;
        }
        // Adjacent members of each interchangeable binary class form an ordering chain.
        let mut extra = vec![];
        for i in 0..n {
            if !self.variables[i].binary() {
                continue;
            }
            if let Some(j) = (0..i).rev().find(|&j| {
                self.variables[j].binary()
                    && self.cost[i] == self.cost[j]
                    && self.rows.iter().all(|r| r.a[i] == r.a[j])
                    && self.quadratic.iter().all(|r| r[i] == r[j])
            }) {
                let mut r = unit(n, i, 1., 0.);
                r.a[j] = -1.;
                extra.push(r);
            }
        }
        self.rows.extend(extra);
        let mut edges = vec![vec![false; n]; n];
        let mut implications = vec![];
        for i in 0..n {
            if !self.variables[i].binary() {
                continue;
            }
            for set in [false, true] {
                let mut v = self.variables.clone();
                if set {
                    v[i].lower = 1.;
                } else {
                    v[i].upper = 0.;
                }
                if !propagate(&self.rows, &mut v) {
                    if set {
                        self.variables[i].upper = 0.;
                    } else {
                        self.variables[i].lower = 1.;
                    }
                    break;
                }
                for (j, x) in v.iter().enumerate() {
                    if i == j || !self.variables[j].binary() || x.lower != x.upper {
                        continue;
                    }
                    if set && x.upper == 0. {
                        edges[i][j] = true;
                        edges[j][i] = true;
                    } else {
                        let mut r =
                            unit(n, i, if set { 1. } else { -1. }, f64::from(set) - x.lower);
                        r.a[j] = if x.lower == 1. { -1. } else { 1. };
                        implications.push(r);
                    }
                }
            }
        }
        for i in 0..n {
            let mut clique = vec![i];
            for j in (i + 1..n).filter(|&j| edges[i][j]) {
                if clique.iter().all(|&k| edges[k][j]) {
                    clique.push(j);
                }
            }
            if clique.len() > 1 {
                let mut a = vec![0.; n];
                for j in clique {
                    a[j] = 1.;
                }
                implications.push(Row { a, b: 1. });
            }
        }
        self.rows.extend(implications);
        propagate(&self.rows, &mut self.variables).then_some(edges)
    }
}
