use super::*;

/// Prepared exact search for up to 64 binaries, a cardinality equality and
/// nonnegative integer singleton and pair costs. Bits follow model order.
pub struct Cardinality {
    k: usize,
    order: Vec<usize>,
    diagonal: Vec<u64>,
    pairs: Vec<[u64; 65]>,
}

impl Cardinality {
    /// Returns None for a valid model outside this kernel's domain.
    pub fn prepare(m: &Model) -> Result<Option<Self>, Error> {
        m.validate()?;
        Ok(Self::prepare_validated(m))
    }

    pub(super) fn prepare_validated(m: &Model) -> Option<Self> {
        let n = m.cost.len();
        if n > 64
            || m.rows.len() != 2
            || m.quadratic.is_empty()
            || !m.variables.iter().all(Variable::binary)
        {
            return None;
        }
        let (mut a, mut b) = (&m.rows[0], &m.rows[1]);
        if a.a[0] < 0. {
            std::mem::swap(&mut a, &mut b);
        }
        if !a.a.iter().all(|&x| x == 1.)
            || !b.a.iter().all(|&x| x == -1.)
            || a.b != -b.b
            || a.b.fract() != 0.
            || !(0.0..=n as f64).contains(&a.b)
        {
            return None;
        }
        let mut total = 0_u64;
        let mut exact = |x: f64| {
            if x < 0. || x.fract() != 0. {
                return None;
            }
            total = total.checked_add(x as u64)?;
            (total <= 1 << 53).then_some(x as u64)
        };
        let mut costs = Vec::with_capacity(n);
        for (i, row) in m.quadratic.iter().enumerate() {
            costs.push(exact(m.cost[i])?.checked_add(exact(row[i] * 0.5)?)?);
            for &x in &row[..i] {
                exact(x)?;
            }
        }
        let mut order: Vec<_> = (0..n).collect();
        order.sort_unstable_by_key(|&i| (costs[i], i));
        let mut pairs = Vec::with_capacity(n);
        for &i in &order {
            let mut row = [0; 65];
            for (v, &j) in row.iter_mut().zip(&order) {
                *v = m.quadratic[i][j] as u64;
            }
            pairs.push(row);
        }
        let diagonal = order.iter().map(|&i| costs[i]).collect();
        Some(Self {
            k: a.b as usize,
            order,
            diagonal,
            pairs,
        })
    }

    /// Returns the objective and the selected columns as a bit mask.
    pub fn minimize(&self) -> (u64, u64) {
        let mut best = (u64::MAX, 0);
        self.visit(0, self.k, 0, 0, &mut best);
        let mut mask = 0;
        while best.1 != 0 {
            let i = best.1.trailing_zeros() as usize;
            mask |= 1 << self.order[i];
            best.1 &= best.1 - 1;
        }
        (best.0, mask)
    }

    fn visit(&self, start: usize, need: usize, sum: u64, chosen: u64, best: &mut (u64, u64)) {
        if need == 0 {
            *best = (sum, chosen);
            return;
        }
        let n = self.diagonal.len();
        let end = n + 1 - need;
        // Decode the first four selected columns once for all siblings.
        // trailing_zeros(0) indexes the zero padding at the end of each row.
        let mut tail = chosen;
        let prefix: [usize; 4] = std::array::from_fn(|_| {
            let j = tail.trailing_zeros() as usize;
            tail &= tail.wrapping_sub(1);
            j
        });
        for (offset, (&diagonal, row)) in self.diagonal[start..end]
            .iter()
            .zip(&self.pairs[start..end])
            .enumerate()
        {
            let i = start + offset;
            // Later singletons cost at least this much. All interactions
            // are nonnegative, so the bound also applies to later siblings.
            if sum + need as u64 * diagonal >= best.0 {
                break;
            }
            let mut cost = sum + diagonal + prefix.iter().map(|&j| row[j]).sum::<u64>();
            let mut bits = tail;
            while bits != 0 {
                cost += row[bits.trailing_zeros() as usize];
                bits &= bits - 1;
            }
            if cost < best.0 {
                let next = chosen | (1 << i);
                if need == 1 {
                    *best = (cost, next);
                } else {
                    self.visit(i + 1, need - 1, cost, next, best);
                }
            }
        }
    }

    pub(super) fn solution(&self) -> Solution {
        let (value, mask) = self.minimize();
        Solution {
            objective: value as f64,
            x: (0..self.order.len())
                .map(|i| ((mask >> i) & 1) as f64)
                .collect(),
        }
    }
}
