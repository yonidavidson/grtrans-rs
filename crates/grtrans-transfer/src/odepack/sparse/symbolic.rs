//! Yale NSFC. Compressed column indices for L and row indices for U.
use super::{order::inverse_permutation, OrderingError};
use std::collections::BTreeSet;

/// Yale's three integer arrays for either strict triangular factor.
/// All entries use native one-based indexing. For the last pivot, `starts`
/// records the total number of compressed indices, as in IJL(N) and IJU(N).
#[derive(Debug, PartialEq, Eq)]
pub struct YaleIndices {
    /// IL or IU. Consecutive differences give the uncompressed lengths.
    pub pointers: Vec<usize>,
    /// IJL or IJU. Identical index sequences can share their starting index.
    pub starts: Vec<usize>,
    /// JL or JU. A row/column index in the permuted system.
    pub indices: Vec<usize>,
}

struct Factor {
    data: YaleIndices,
    cursor: Vec<usize>,
    next: Vec<usize>,
    last_start: usize,
    capacity: usize,
}

impl Factor {
    fn new(n: usize, capacity: usize) -> Self {
        Self {
            data: YaleIndices {
                pointers: vec![1],
                starts: vec![0; n],
                indices: Vec::new(),
            },
            cursor: vec![0; n],
            next: vec![n; n],
            last_start: 0,
            capacity,
        }
    }

    fn end(&self, i: usize) -> usize {
        self.data.starts[i] + (self.data.pointers[i + 1] - self.data.pointers[i])
    }

    fn merge_tail(
        &self,
        i: usize,
        k: usize,
        pattern: &mut BTreeSet<usize>,
        reuse: &mut (usize, usize),
    ) -> bool {
        let pos = self.cursor[i];
        if pos >= self.end(i) {
            return false;
        }
        let tail = &self.data.indices[pos - 1..self.end(i) - 1];
        let includes_pivot = tail[0] == k + 1;
        pattern.extend(tail.iter().copied());
        let count = tail.len() - usize::from(includes_pivot);
        if count > reuse.0 {
            *reuse = (count, pos + usize::from(includes_pivot));
        }
        includes_pivot
    }

    fn store(
        &mut self,
        k: usize,
        mut pattern: BTreeSet<usize>,
        reuse: (usize, usize),
        overflow: usize,
    ) -> Result<(), OrderingError> {
        let n = self.cursor.len();
        if pattern.pop_first() != Some(k + 1) {
            return Err(OrderingError::NativeFlag(5 * n + k + 1));
        }
        let len = pattern.len();
        let packed = &mut self.data.indices;
        let start = if len == 0 {
            packed.len()
        } else if reuse.0 == len {
            reuse.1
        } else {
            let row: Vec<_> = pattern.into_iter().collect();
            // NSFC first tries to overlap with the most recently written segment.
            let overlap = packed[self.last_start..]
                .binary_search(&row[0])
                .ok()
                .map(|p| self.last_start + p)
                .filter(|&p| {
                    let common = row.len().min(packed.len() - p);
                    packed[p..p + common] == row[..common]
                });
            let p = overlap.unwrap_or(packed.len());
            if p + len > packed.len() {
                if p + len > self.capacity {
                    return Err(OrderingError::NativeFlag(overflow * n + k + 1));
                }
                self.last_start = p;
                packed.truncate(p);
                packed.extend(row);
            }
            p + 1
        };
        self.data.starts[k] = start;
        self.cursor[k] = start;
        self.data.pointers.push(self.data.pointers[k] + len);
        Ok(())
    }

    fn link_cursor(&mut self, i: usize) {
        if self.cursor[i] < self.end(i) {
            let j = self.data.indices[self.cursor[i] - 1] - 1;
            self.next[i] = self.next[j];
            self.next[j] = i;
        }
    }

    fn finish(mut self) -> YaleIndices {
        *self.data.starts.last_mut().unwrap() = self.data.indices.len();
        self.data
    }
}

/// Symbolically factor a row-oriented matrix. Row indices and both permutation
/// inputs are zero-based. The columns in each row must already be sorted by
/// inverse column permutation (see NROC). No implicit diagonal is inserted.
/// Capacities count integer entries in JL and JU, independently.
pub fn nsfc(
    rows: &[Vec<usize>],
    order: &[usize],
    inverse_columns: &[usize],
    jlmax: usize,
    jumax: usize,
) -> Result<(YaleIndices, YaleIndices), OrderingError> {
    let n = rows.len();
    if n == 0 || rows.iter().flatten().any(|&j| j >= n) {
        return Err(OrderingError::InvalidStructure);
    }
    if inverse_permutation(order, n).is_none() || inverse_permutation(inverse_columns, n).is_none()
    {
        return Err(OrderingError::InvalidPermutation);
    }
    let mut head = vec![n; n];
    let mut next = vec![n; n];
    let mut pos = vec![0; n];
    for (k, &r) in order.iter().enumerate() {
        let Some(&j) = rows[r].first() else {
            return Err(OrderingError::NativeFlag(n + r + 1));
        };
        let col = inverse_columns[j];
        if col > k {
            return Err(OrderingError::NativeFlag(5 * n + k + 1));
        }
        next[k] = head[col];
        head[col] = k;
    }
    let mut lower = Factor::new(n, jlmax);
    let mut upper = Factor::new(n, jumax);
    let mut shared_pivot = vec![false; n];
    for (k, &r) in order.iter().enumerate() {
        let mut pattern = BTreeSet::new();
        let mut i = head[k];
        while i != n {
            pattern.insert(i + 1);
            i = next[i];
        }
        let mut reuse = (0, 0);
        i = upper.next[k];
        while i != n {
            shared_pivot[i] = lower.merge_tail(i, k, &mut pattern, &mut reuse);
            i = upper.next[i];
        }
        lower.store(k, pattern, reuse, 3)?;

        let mut pattern = BTreeSet::new();
        for &j in &rows[r][pos[k]..] {
            if !pattern.insert(inverse_columns[j] + 1) {
                return Err(OrderingError::NativeFlag(2 * n + r + 1));
            }
        }
        let mut reuse = (0, 0);
        i = lower.next[k];
        while i != n {
            let following = lower.next[i];
            if upper.cursor[i] < upper.end(i) && !upper.merge_tail(i, k, &mut pattern, &mut reuse) {
                lower.cursor[i] += 1;
                lower.link_cursor(i);
            }
            i = following;
        }
        lower.link_cursor(k);
        upper.store(k, pattern, reuse, 6)?;

        i = k;
        loop {
            let following = upper.next[i];
            if shared_pivot[i] {
                shared_pivot[i] = false;
            } else {
                upper.link_cursor(i);
            }
            if following == n {
                break;
            }
            i = following;
            upper.cursor[i] += 1;
        }
        i = head[k];
        while i != n {
            let following = next[i];
            pos[i] += 1;
            if let Some(&j) = rows[order[i]].get(pos[i]) {
                let col = inverse_columns[j];
                if col <= i {
                    next[i] = head[col];
                    head[col] = i;
                }
            }
            i = following;
        }
    }
    Ok((lower.finish(), upper.finish()))
}
