use super::*;
use std::collections::HashMap;
impl Variable {
    pub(super) fn binary(&self) -> bool {
        self.integer && self.lower == 0. && self.upper == 1.
    }
}
pub(super) fn propagate(rows: &[Row], v: &mut [Variable]) -> bool {
    for _ in 0..32 {
        let mut changed = false;
        for r in rows {
            let mut magnitude = r.b.abs();
            let min = compensated(r.a.iter().zip(v.iter()).map(|(&a, x)| {
                let term = a * if a < 0. { x.upper } else { x.lower };
                magnitude += term.abs();
                term
            }));
            // Round slack outward before division, especially for a small
            // coefficient next to a very large fixed contribution.
            let slack = (r.b - min) + 8. * f64::EPSILON * magnitude;
            if slack < -EPS {
                return false;
            }
            for (&a, x) in r.a.iter().zip(v.iter_mut()) {
                if a == 0. {
                    continue;
                }
                let mut b = slack.max(0.) / a + if a > 0. { x.lower } else { x.upper };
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
    pub(super) fn reduce(&mut self) -> Result<Option<Vec<Vec<bool>>>, Error> {
        let n = self.cost.len();
        for x in &mut self.variables {
            if x.integer {
                x.lower = x.lower.ceil();
                x.upper = x.upper.floor();
                if x.lower > x.upper {
                    return Ok(None);
                }
            }
        }
        // A monotone linear column can be placed at its preferred endpoint
        // without worsening any inequality or the objective.
        if self.quadratic.is_empty() {
            for (i, v) in self.variables.iter_mut().enumerate() {
                if self.cost[i] >= 0. && self.rows.iter().all(|r| r.a[i] >= 0.) {
                    v.upper = v.lower;
                } else if self.cost[i] <= 0. && self.rows.iter().all(|r| r.a[i] <= 0.) {
                    v.lower = v.upper;
                }
            }
        }
        // Eliminate equality pivots from other constraints without losing reconstruction.
        let mut index: HashMap<u64, Vec<usize>> = HashMap::new();
        let key = |v: f64| if v == 0. { 0 } else { v.to_bits() };
        for k in 0..self.rows.len() {
            let (previous, later) = self.rows.split_at_mut(k + 1);
            let eq = &previous[k];
            let matched = index.get(&key(-eq.b)).is_some_and(|ids| {
                ids.iter()
                    .any(|&j| previous[j].a.iter().zip(&eq.a).all(|(a, b)| *a == -*b))
            });
            index.entry(key(eq.b)).or_default().push(k);
            if !matched {
                continue;
            }
            if let Some(i) = eq.a.iter().position(|a| a.abs() == 1.) {
                for r in later {
                    let f = r.a[i] / eq.a[i];
                    if f != 0. {
                        for (a, b) in r.a.iter_mut().zip(&eq.a) {
                            *a = (-f).mul_add(*b, *a);
                        }
                        r.b = (-f).mul_add(eq.b, r.b);
                        let activity =
                            r.a.iter()
                                .zip(&self.variables)
                                .fold(r.b.abs(), |sum, (a, v)| {
                                    sum + a.abs() * v.lower.abs().max(v.upper.abs())
                                });
                        if !activity.is_finite() {
                            return Err(Error::Numerical);
                        }
                    }
                }
            }
        }
        if !propagate(&self.rows, &mut self.variables) {
            return Ok(None);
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
        // Probe before ordering to avoid expanding the ordering chain transitively.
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
                    } else if implications.len() < 4 * n {
                        let mut r =
                            unit(n, i, if set { 1. } else { -1. }, f64::from(set) - x.lower);
                        r.a[j] = if x.lower == 1. { -1. } else { 1. };
                        implications.push(r);
                    }
                }
            }
        }
        let mut covered = vec![false; n];
        for i in 0..n {
            if covered[i] {
                continue;
            }
            let mut clique = vec![i];
            for j in (i + 1..n).filter(|&j| edges[i][j]) {
                if clique.iter().all(|&k| edges[k][j]) {
                    clique.push(j);
                }
            }
            if clique.len() > 1 {
                let mut a = vec![0.; n];
                for j in clique {
                    covered[j] = true;
                    a[j] = 1.;
                }
                implications.push(Row { a, b: 1. });
            }
        }
        self.rows.extend(extra);
        self.rows.extend(implications);
        Ok(propagate(&self.rows, &mut self.variables).then_some(edges))
    }
}
