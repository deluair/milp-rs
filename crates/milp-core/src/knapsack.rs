use super::*;

/// Exact density-ordered binary knapsack with integral weights and profits.
pub struct Knapsack {
    items: Vec<Item>,
    capacity: u64,
    free: (u64, u64),
}

struct Item {
    weight: u32,
    profit: u32,
    bit: u64,
    min_remaining: u32,
}

impl Knapsack {
    pub fn prepare(m: &Model) -> Result<Option<Self>, Error> {
        m.validate()?;
        Ok(Self::prepare_validated(m))
    }

    pub(super) fn prepare_validated(m: &Model) -> Option<Self> {
        if !m.quadratic.is_empty()
            || m.rows.len() != 1
            || m.cost.len() > 64
            || !m.variables.iter().all(Variable::binary)
        {
            return None;
        }
        let integral = |x: f64| x.fract() == 0. && (0.0..=u32::MAX as f64).contains(&x);
        let r = &m.rows[0];
        if !integral(r.b) || !r.a.iter().copied().all(integral) {
            return None;
        }
        let mut free = (0, 0);
        let mut items = Vec::with_capacity(m.cost.len());
        for (i, (&w, &c)) in r.a.iter().zip(&m.cost).enumerate() {
            if c >= 0. || w > r.b {
                continue;
            }
            if !integral(-c) {
                return None;
            }
            let bit = 1 << i;
            let profit = (-c) as u64;
            if w == 0. {
                free.0 += profit;
                free.1 |= bit;
            } else {
                items.push(Item {
                    weight: w as u32,
                    profit: profit as u32,
                    bit,
                    min_remaining: 0,
                });
            }
        }
        // Certify the largest possible cross-product in the bound once.
        let max_delta = 1 + items.iter().map(|t| u64::from(t.profit)).sum::<u64>();
        max_delta.checked_mul(r.b as u64)?;
        items.sort_by(|a, b| {
            (u64::from(b.profit) * u64::from(a.weight))
                .cmp(&(u64::from(a.profit) * u64::from(b.weight)))
        });
        let mut min_remaining = u32::MAX;
        for item in items.iter_mut().rev() {
            min_remaining = min_remaining.min(item.weight);
            item.min_remaining = min_remaining;
        }
        Some(Self {
            items,
            capacity: r.b as u64,
            free,
        })
    }

    /// Maximum profit and mask in original variable order.
    pub fn maximize(&self) -> (u64, u64) {
        let mut best = self.free;
        Self::visit(&self.items, self.capacity, self.free, &mut best);
        best
    }

    fn visit(mut items: &[Item], capacity: u64, current: (u64, u64), best: &mut (u64, u64)) {
        while let Some((first, rest)) = items.split_first() {
            // The parent's greedy prefix already considered current.
            if capacity < u64::from(first.min_remaining) {
                return;
            }
            items = rest;
            let Some(remaining) = capacity.checked_sub(u64::from(first.weight)) else {
                continue;
            };
            let child = (current.0 + u64::from(first.profit), current.1 | first.bit);
            let mut room = remaining;
            let (mut value, mut mask) = child;
            let mut prefix = rest.iter();
            let split = loop {
                let Some(item) = prefix.next() else {
                    if value > best.0 {
                        *best = (value, mask);
                    }
                    return;
                };
                let Some(left) = room.checked_sub(u64::from(item.weight)) else {
                    break item;
                };
                room = left;
                value += u64::from(item.profit);
                mask |= item.bit;
            };
            if value > best.0 {
                *best = (value, mask);
            }
            // A fractional completion must improve by a whole unit.
            if room * u64::from(split.profit) < (best.0 - value + 1) * u64::from(split.weight) {
                return;
            }
            if rest
                .first()
                .is_some_and(|item| u64::from(item.min_remaining) <= remaining)
            {
                Self::visit(rest, remaining, child, best);
            }
        }
    }

    pub(super) fn solution(&self, n: usize) -> Solution {
        let (profit, bits) = self.maximize();
        Solution {
            objective: -(profit as f64),
            x: (0..n).map(|i| ((bits >> i) & 1) as f64).collect(),
        }
    }
}
