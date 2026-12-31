use super::*;
use std::{
    collections::VecDeque,
    sync::{Condvar, Mutex},
};
struct Node {
    lp: Lp,
    depth: usize,
    path: Option<Vec<(usize, bool)>>,
    seen: usize,
}
#[derive(Clone, Copy, Default)]
struct Estimate {
    sum: f64,
    count: u32,
}
struct Shared {
    queues: Vec<VecDeque<Node>>,
    active: usize,
    inc: Option<Solution>,
    error: Option<Error>,
    costs: Vec<[Estimate; 2]>,
    clauses: Vec<Row>,
}
type Pool = (Mutex<Shared>, Condvar);
pub(super) fn run(
    p: &Problem,
    original: &Model,
    lp: Lp,
    threads: usize,
) -> Result<Option<Solution>, Error> {
    let mut queues: Vec<_> = (0..threads).map(|_| VecDeque::new()).collect();
    queues[0].push_back(Node {
        lp,
        depth: 0,
        path: Some(vec![]),
        seen: 0,
    });
    let pool = (
        Mutex::new(Shared {
            queues,
            active: 0,
            inc: None,
            error: None,
            costs: vec![Default::default(); p.cost.len()],
            clauses: vec![],
        }),
        Condvar::new(),
    );
    let worker = |id: usize| {
        let pool = &pool;
        loop {
            let mut state = pool.0.lock().unwrap();
            let task = loop {
                if state.error.is_some() {
                    return;
                }
                if let Some(node) = state.queues[id]
                    .pop_back()
                    .or_else(|| state.queues.iter_mut().find_map(VecDeque::pop_front))
                {
                    break node;
                }
                if state.active == 0 {
                    return;
                }
                state = pool.1.wait(state).unwrap();
            };
            state.active += 1;
            drop(state);
            let result = process(p, original, pool, task);
            let mut state = pool.0.lock().unwrap();
            state.active -= 1;
            match result {
                Ok(nodes) => state.queues[id].extend(nodes),
                Err(e) => state.error = Some(e),
            }
            pool.1.notify_all();
        }
    };
    if threads == 1 {
        worker(0);
    } else {
        std::thread::scope(|s| {
            for id in 1..threads {
                s.spawn(move || worker(id));
            }
            worker(0);
        });
    }
    let result = pool.0.into_inner().unwrap();
    result.error.map_or(Ok(result.inc), Err)
}
// Rebuild the small continuous LP from original rows after rounding.
// This removes drift from cuts and repeated basis exchanges.
fn polish(m: &Model, x: &mut [f64]) -> bool {
    let mut free = Vec::new();
    let mut cost = Vec::new();
    for (i, v) in m.variables.iter().enumerate() {
        if v.integer {
            continue;
        }
        let sign = if m.cost[i] < 0. { -1. } else { 1. };
        x[i] = if sign < 0. { v.upper } else { v.lower };
        free.push((i, sign));
        cost.push(m.cost[i].abs());
    }
    let mut lp = Lp::new(&cost, 0.);
    for (j, &(i, _)) in free.iter().enumerate() {
        let v = &m.variables[i];
        lp.add(unit(free.len(), j, 1., v.upper - v.lower));
    }
    for row in &m.rows {
        let a = free.iter().map(|&(i, s)| s * row.a[i]).collect();
        lp.add(Row {
            a,
            b: row.b - dot(&row.a, x),
        });
    }
    let Ok(Some(y)) = lp.solve_with_tol(1e-12) else {
        return false;
    };
    for ((i, s), v) in free.into_iter().zip(y) {
        x[i] += s * v;
    }
    true
}

fn accept(p: &Problem, m: &Model, pool: &Pool, y: &[f64]) -> bool {
    let mut x = p.decode(y);
    for (a, v) in x.iter_mut().zip(&m.variables) {
        if v.integer {
            *a = a.round();
        }
        if !a.is_finite() || *a < v.lower - TOL || *a > v.upper + TOL {
            return false;
        }
    }
    if m.quadratic.is_empty()
        && m.variables.iter().any(|v| !v.integer)
        && m.variables.iter().any(|v| v.integer)
        && !polish(m, &mut x)
    {
        return false;
    }
    if x.iter()
        .zip(&m.variables)
        .any(|(&a, v)| a < v.lower - TOL || a > v.upper + TOL)
        || m.rows.iter().any(|r| dot(&r.a, &x) > r.b + TOL)
    {
        return false;
    }
    let objective = m.objective(&x);
    if !objective.is_finite() {
        return false;
    }
    let mut state = pool.0.lock().unwrap();
    if state.inc.as_ref().is_none_or(|s| objective < s.objective) {
        state.inc = Some(Solution { x, objective });
    }
    true
}
fn branch(n: usize, i: usize, v: f64, up: bool) -> Row {
    if up {
        unit(n, i, -1., -v.ceil())
    } else {
        unit(n, i, 1., v.floor())
    }
}
fn candidates(p: &Problem, y: &[f64]) -> Vec<usize> {
    let mut ids: Vec<_> =
        p.m.variables
            .iter()
            .enumerate()
            .filter_map(|(i, v)| (v.integer && fractional(y[i])).then_some(i))
            .collect();
    ids.sort_by(|&i, &j| {
        (y[j] - y[j].round())
            .abs()
            .total_cmp(&(y[i] - y[i].round()).abs())
    });
    ids
}
fn choose(pool: &Pool, lp: &Lp, y: &[f64], ids: &[usize]) -> Result<usize, Error> {
    if ids.len() == 1 {
        return Ok(ids[0]);
    }
    let mut chosen = ids[0];
    let mut score = -1.;
    for &i in ids.iter().take(6) {
        let mut gains = [0.; 2];
        for (dir, g) in gains.iter_mut().enumerate() {
            let dist = if dir == 0 {
                y[i] - y[i].floor()
            } else {
                y[i].ceil() - y[i]
            };
            let est = pool.0.lock().unwrap().costs[i][dir];
            if est.count >= 4 {
                *g = dist * est.sum / est.count as f64;
                continue;
            }
            let mut test = lp.clone();
            test.add(branch(y.len(), i, y[i], dir == 1));
            if test.solve()?.is_none() {
                return Ok(i);
            }
            *g = (test.bound() - lp.bound()).max(0.);
            let mut state = pool.0.lock().unwrap();
            let e = &mut state.costs[i][dir];
            e.count += 1;
            e.sum += *g / dist;
        }
        let s = gains[0].max(EPS) * gains[1].max(EPS);
        if s > score {
            score = s;
            chosen = i;
        }
    }
    Ok(chosen)
}
fn process(p: &Problem, m: &Model, pool: &Pool, mut node: Node) -> Result<Vec<Node>, Error> {
    {
        let state = pool.0.lock().unwrap();
        for r in &state.clauses[node.seen..] {
            node.lp.add(r.clone());
        }
        node.seen = state.clauses.len();
    }
    let lp = &mut node.lp;
    let mut round = 0;
    let y = loop {
        let Some(y) = p.relax(lp)? else {
            if let Some(mut path) = node.path {
                // A literal can be dropped if propagation proves the remaining
                // decisions inconsistent without any node-local cuts.
                for skip in (0..path.len()).rev() {
                    let mut vars = p.m.variables.clone();
                    for (k, &(i, set)) in path.iter().enumerate() {
                        if k != skip {
                            let value = p.base[i] + p.sign[i] * f64::from(set);
                            vars[i].lower = value;
                            vars[i].upper = value;
                        }
                    }
                    if !presolve::propagate(&p.m.rows, &mut vars) {
                        path.remove(skip);
                    }
                }
                if !path.is_empty() {
                    let mut r = Row {
                        a: vec![0.; p.cost.len()],
                        b: -1.,
                    };
                    for (i, set) in path {
                        if set {
                            r.a[i] = 1.;
                            r.b += 1.;
                        } else {
                            r.a[i] = -1.;
                        }
                    }
                    pool.0.lock().unwrap().clauses.push(r);
                }
            }
            return Ok(vec![]);
        };
        if pool
            .0
            .lock()
            .unwrap()
            .inc
            .as_ref()
            .is_some_and(|s| lp.bound() >= s.objective - EPS)
        {
            return Ok(vec![]);
        }
        if !p
            .m
            .variables
            .iter()
            .zip(&y)
            .any(|(v, &a)| v.integer && fractional(a))
            || round >= if node.depth == 0 { 4 } else { 1 }
            || !p.separate(lp, &y, node.depth == 0)
        {
            break y;
        }
        round += 1;
    };
    let ids = candidates(p, &y);
    if ids.is_empty() {
        if !accept(p, m, pool, &y) {
            return Err(Error::Numerical);
        }
        return Ok(vec![]);
    }
    if node.depth == 0 {
        let mut down = y.clone();
        for &i in &ids {
            down[i] = if p.sign[i] < 0. {
                y[i].ceil()
            } else {
                y[i].floor()
            };
        }
        if !accept(p, m, pool, &down) {
            pump(p, m, pool, lp, &y);
        }
    }
    if node.depth.is_multiple_of(8) {
        neighborhood(p, m, pool, lp, &y, node.depth);
    }
    if pool
        .0
        .lock()
        .unwrap()
        .inc
        .as_ref()
        .is_some_and(|s| lp.bound() >= s.objective - EPS)
    {
        return Ok(vec![]);
    }
    let i = choose(pool, lp, &y, &ids)?;
    let near = y[i].round() > y[i];
    let mut children = Vec::with_capacity(2);
    for (up, mut child) in [(!near, node.lp.clone()), (near, node.lp)] {
        child.add(branch(y.len(), i, y[i], up));
        let mut path = node.path.clone();
        if m.variables[i].binary() {
            if let Some(a) = &mut path {
                a.push((i, up));
            }
        } else {
            path = None;
        }
        children.push(Node {
            lp: child,
            path,
            depth: node.depth + 1,
            seen: node.seen,
        });
    }
    Ok(children)
}
// Alternate integer rounding and L1 projection. Perturb one target on a cycle.
fn pump(p: &Problem, m: &Model, pool: &Pool, lp: &Lp, y: &[f64]) {
    let ids: Vec<_> = (0..m.variables.len())
        .filter(|&i| m.variables[i].integer && p.m.variables[i].lower < p.m.variables[i].upper)
        .collect();
    let n = y.len();
    let w = n + ids.len();
    let mut point = y.to_vec();
    let mut last = vec![];
    for t in 0..6 {
        if accept(p, m, pool, &point) {
            break;
        }
        let mut target: Vec<_> = ids.iter().map(|&i| point[i].round()).collect();
        if target == last {
            let k = t % ids.len();
            let v = &p.m.variables[ids[k]];
            target[k] += if target[k] < v.upper - v.lower {
                1.
            } else {
                -1.
            };
        }
        let mut cost = vec![0.; w];
        cost[n..].fill(1.);
        let mut proj = Lp::new(&cost, 0.);
        for r in &lp.rows {
            let mut r = (**r).clone();
            r.a.resize(w, 0.);
            proj.add(r);
        }
        for (k, &i) in ids.iter().enumerate() {
            for s in [-1., 1.] {
                let mut r = unit(w, i, s, s * target[k]);
                r.a[n + k] = -1.;
                proj.add(r);
            }
        }
        let Ok(Some(z)) = proj.solve() else { break };
        point.copy_from_slice(&z[..n]);
        last = target;
    }
}
// RINS fixes agreement variables. A rotating block stays free during the second search.
fn neighborhood(p: &Problem, m: &Model, pool: &Pool, lp: &Lp, y: &[f64], depth: usize) {
    for block in [false, true] {
        let inc = pool.0.lock().unwrap().inc.clone();
        let mut sub = lp.clone();
        if let Some(s) = inc {
            for (i, v) in m.variables.iter().enumerate() {
                let a = (s.x[i] - p.base[i]) * p.sign[i];
                if v.integer
                    && p.m.variables[i].lower < p.m.variables[i].upper
                    && if block {
                        !(i + depth / 8).is_multiple_of(3)
                    } else {
                        (a - y[i]).abs() < EPS
                    }
                {
                    for sign in [-1., 1.] {
                        sub.add(unit(y.len(), i, sign, sign * a));
                    }
                }
            }
        } else if block {
            break;
        }
        let mut stack = vec![sub];
        for _ in 0..16 {
            let Some(mut dive) = stack.pop() else { break };
            let Ok(Some(x)) = p.relax(&mut dive) else {
                continue;
            };
            let Some(&i) = candidates(p, &x).last() else {
                accept(p, m, pool, &x);
                break;
            };
            let near = x[i].round() > x[i];
            for (up, mut next) in [(!near, dive.clone()), (near, dive)] {
                next.add(branch(y.len(), i, x[i], up));
                stack.push(next);
            }
        }
    }
}
