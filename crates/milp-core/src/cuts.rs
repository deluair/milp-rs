use super::*;
fn frac(x: f64) -> f64 {
    x - x.floor()
}
fn violated(r: &Row, y: &[f64]) -> bool {
    dot(&r.a, y) > r.b + TOL
}
impl Problem<'_> {
    pub(super) fn separate(&self, lp: &mut Lp, y: &[f64], root: bool) -> bool {
        let n = y.len();
        let int = |i: usize| self.m.variables.get(i).is_some_and(|v| v.integer);
        let mut cuts = vec![];
        for (i, &k) in lp.basic.iter().enumerate() {
            if !int(k) {
                continue;
            }
            let r = &lp.data[(i + 1) * (n + 1)..];
            let f = frac(r[n]);
            if !(0.001..0.999).contains(&f) {
                continue;
            }
            let mut cut = Row {
                a: vec![0.; n],
                b: -f,
            };
            for (j, &l) in lp.nonbasic.iter().enumerate() {
                let a = r[j];
                let g = if int(l) {
                    frac(a).min((1. - frac(a)) * f / (1. - f))
                } else if a >= 0. {
                    a
                } else {
                    -a * f / (1. - f)
                };
                if l < n {
                    cut.a[l] -= g;
                } else {
                    let s = &lp.rows[l - n];
                    cut.b += g * s.b;
                    for (v, t) in cut.a.iter_mut().zip(&s.a) {
                        *v += g * t;
                    }
                }
            }
            if violated(&cut, y) {
                cuts.push(cut);
            }
            if cuts.len() == 4 {
                break;
            }
        }
        let x = self.decode(y);
        let mut support: Vec<_> = (0..x.len())
            .filter(|&i| x[i] > EPS && self.m.variables[i].binary())
            .collect();
        support.sort_by(|&i, &j| x[j].total_cmp(&x[i]));
        for &seed in support.iter().take(16) {
            let mut clique = vec![seed];
            for &j in &support {
                if clique.iter().all(|&k| self.edges[k][j]) {
                    clique.push(j);
                }
            }
            if clique.iter().map(|&i| x[i]).sum::<f64>() > 1. + TOL {
                let mut a = vec![0.; x.len()];
                for i in clique {
                    a[i] = 1.;
                }
                cuts.push(self.convert(&Row { a, b: 1. }));
                break;
            }
        }
        if root {
            for row in &self.m.rows {
                let r = self.convert(row);
                for d in
                    r.a.iter()
                        .take(n)
                        .filter(|a| a.abs() > EPS)
                        .map(|a| a.abs())
                        .take(4)
                {
                    let b = r.b / d;
                    let f = frac(b);
                    if !(0.001..0.999).contains(&f) {
                        continue;
                    }
                    let a =
                        r.a.iter()
                            .enumerate()
                            .map(|(j, x)| {
                                let v = x / d;
                                if int(j) {
                                    v.floor() + (frac(v) - f).max(0.) / (1. - f)
                                } else {
                                    v.min(0.) / (1. - f)
                                }
                            })
                            .collect();
                    let cut = Row { a, b: b.floor() };
                    if violated(&cut, y) {
                        cuts.push(cut);
                        break;
                    }
                }
                if cuts.len() >= 12 {
                    break;
                }
            }
            self.covers(&x, &mut cuts);
        }
        let mut added = false;
        for r in cuts.into_iter().take(16) {
            if violated(&r, y)
                && r.b.is_finite()
                && r.a.iter().all(|v| v.is_finite())
                && !lp.rows.iter().any(|s| s.b == r.b && s.a == r.a)
            {
                lp.add(r);
                added = true;
            }
        }
        added
    }
    fn covers(&self, x: &[f64], cuts: &mut Vec<Row>) {
        let vars = &self.m.variables;
        let n = x.len();
        let mut links = vec![None; n];
        for r in &self.m.rows {
            if r.b != 0. || r.a.iter().filter(|&&v| v != 0.).count() != 2 {
                continue;
            }
            if let (Some(i), Some(j)) = (
                r.a.iter().position(|&v| v > 0.),
                r.a.iter().position(|&v| v < 0.),
            ) {
                if vars[j].binary() {
                    links[i] = Some((j, -r.a[j] / r.a[i]));
                }
            }
        }
        for r in &self.m.rows {
            if cuts.len() >= 16 {
                break;
            }
            if r.b < 0.
                || r.a
                    .iter()
                    .enumerate()
                    .any(|(i, &a)| a < 0. || (a > 0. && vars[i].lower < 0.))
            {
                continue;
            }
            let mut ids: Vec<_> = (0..n)
                .filter(|&i| r.a[i] > 0. && vars[i].binary())
                .collect();
            ids.sort_by(|&i, &j| x[j].total_cmp(&x[i]));
            let mut sum = 0.;
            for (k, &i) in ids.iter().enumerate() {
                sum += r.a[i];
                if sum > r.b + EPS {
                    let mut a = vec![0.; n];
                    for &j in &ids[..=k] {
                        a[j] = 1.;
                    }
                    // Any replacement at least as heavy as the heaviest
                    // cover member preserves the capacity violation.
                    let largest = ids[..=k].iter().map(|&j| r.a[j]).fold(0., f64::max);
                    for &j in &ids[k + 1..] {
                        if r.a[j] >= largest {
                            a[j] = 1.;
                        }
                    }
                    let cut = Row { a, b: k as f64 };
                    if violated(&cut, x) {
                        cuts.push(self.convert(&cut));
                    }
                    break;
                }
            }
            let mut flows: Vec<_> = (0..n)
                .filter_map(|i| {
                    links[i]
                        .filter(|_| r.a[i] > 0.)
                        .map(|(j, u)| (i, j, u * r.a[i]))
                })
                .collect();
            flows.sort_by(|a, b| (x[b.0] * r.a[b.0]).total_cmp(&(x[a.0] * r.a[a.0])));
            let mut total = 0.;
            for (k, &(_, _, u)) in flows.iter().enumerate() {
                total += u;
                if total > r.b + EPS {
                    let mut cut = Row {
                        a: vec![0.; n],
                        b: r.b,
                    };
                    for &(i, j, cap) in &flows[..=k] {
                        let lift = (cap - (total - r.b)).max(0.);
                        cut.a[i] += r.a[i];
                        cut.a[j] -= lift;
                        cut.b -= lift;
                    }
                    if violated(&cut, x) {
                        cuts.push(self.convert(&cut));
                    }
                    break;
                }
            }
        }
    }
}
