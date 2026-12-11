//! Yale Sparse Matrix Package minimum-degree ordering (MDI, MDM, MDP, MDU).
//! Link index zero is the end-of-list sentinel. Signed NEXT and LAST also
//! encode eliminated vertices, degree-list heads and prototype elements.
struct Graph {
    vertex: Vec<usize>,
    link: Vec<usize>,
    head: Vec<usize>,
    last: Vec<isize>,
    next: Vec<isize>,
    mark: Vec<isize>,
}

impl Graph {
    fn from_columns(columns: &[Vec<usize>], max: usize) -> Result<Self, usize> {
        let n = columns.len();
        let mut g = Self {
            vertex: vec![0; n + 1],
            link: vec![0; n + 1],
            head: vec![0; n + 1],
            last: vec![0; n + 1],
            next: vec![0; n + 1],
            mark: vec![1; n + 1],
        };
        for (col, rows) in columns.iter().enumerate() {
            let i = col + 1;
            for &row in rows {
                let j = row + 1;
                if i == j {
                    continue;
                }
                if j < i {
                    let mut cursor = g.link[i];
                    while cursor != 0 && g.vertex[cursor] != j {
                        cursor = g.link[cursor];
                    }
                    if cursor != 0 {
                        continue;
                    }
                }
                if g.vertex.len() >= max {
                    return Err(9 * n + i);
                }
                g.insert_edge(i, j);
                g.insert_edge(j, i);
            }
        }
        for i in 1..=n {
            let degree = g.mark[i] as usize;
            g.insert_degree(i, degree);
            g.mark[i] = 0;
        }
        Ok(g)
    }
    fn insert_edge(&mut self, i: usize, j: usize) {
        self.vertex.push(j);
        self.link.push(self.link[i]);
        self.link[i] = self.link.len() - 1;
        self.mark[i] += 1;
    }
    fn insert_degree(&mut self, v: usize, degree: usize) {
        let next = self.head[degree];
        self.next[v] = next as isize;
        self.head[degree] = v;
        self.last[v] = -(degree as isize);
        if next != 0 {
            self.last[next] = v as isize;
        }
    }
    fn select_minimum(
        &mut self,
        minimum: &mut usize,
        number: &mut usize,
        tag: &mut isize,
    ) -> usize {
        while self.head[*minimum] == 0 {
            *minimum += 1;
        }
        let element = self.head[*minimum];
        let new_head = self.next[element] as usize;
        self.head[*minimum] = new_head;
        if new_head != 0 {
            self.last[new_head] = -(*minimum as isize);
        }
        *number += 1;
        self.next[element] = -(*number as isize);
        self.last[element] = *minimum as isize - 1;
        *tag += self.last[element];
        self.mark[element] = *tag;
        element
    }
    // MDM. Expand eliminated elements into this element's boundary list.
    fn boundary(&mut self, element: usize) -> usize {
        let tag = self.mark[element];
        let mut tail = element;
        let mut s = self.link[element];
        while s != 0 {
            let next = self.link[s];
            let v = self.vertex[s];
            if self.next[v] >= 0 {
                self.mark[v] = tag;
                self.link[tail] = s;
                tail = s;
            } else {
                let mut cursor = self.link[v];
                for _ in 0..self.last[v] {
                    let entry = cursor;
                    cursor = self.link[entry];
                    let other = self.vertex[entry];
                    if self.mark[other] < tag {
                        self.mark[other] = tag;
                        self.link[tail] = entry;
                        tail = entry;
                    }
                }
                self.mark[v] = tag;
            }
            s = next;
        }
        self.link[tail] = 0;
        tail
    }
    // MDP. Eliminate interior vertices and move prototypes to the tail.
    fn purge(&mut self, element: usize, mut tail: usize, number: &mut usize) -> usize {
        let tag = self.mark[element];
        let mut cursor = element;
        for _ in 0..self.last[element] {
            let previous = cursor;
            cursor = self.link[previous];
            let v = self.vertex[cursor];
            let prior = self.last[v];
            if prior != 0 {
                let next = self.next[v];
                if prior > 0 {
                    self.next[prior as usize] = next;
                } else {
                    self.head[(-prior) as usize] = next as usize;
                }
                if next > 0 {
                    self.last[next as usize] = prior;
                }
            }
            let mut before = v;
            let mut free = 0;
            while self.link[before] != 0 {
                let s = self.link[before];
                if self.mark[self.vertex[s]] >= tag {
                    free = s;
                    self.link[before] = self.link[s];
                } else {
                    before = s;
                }
            }
            let first = self.link[v];
            if first == 0 {
                self.link[previous] = self.link[cursor];
                cursor = previous;
                *number += 1;
                self.next[v] = -(*number as isize);
                self.last[element] -= 1;
                continue;
            }
            let old = self.vertex[first];
            if self.link[first] == 0 && self.next[old] < 0 {
                if self.mark[old] >= 0 {
                    self.last[v] = old as isize;
                    self.mark[old] = -1;
                    self.link[tail] = cursor;
                    tail = cursor;
                    self.link[previous] = self.link[cursor];
                    cursor = previous;
                } else {
                    self.last[v] = 0;
                    self.mark[old] -= 1;
                }
            } else {
                self.last[v] = -(element as isize);
            }
            debug_assert_ne!(free, 0);
            self.vertex[free] = element;
            self.link[free] = first;
            self.link[v] = free;
        }
        self.link[tail] = 0;
        tail
    }
    // MDU. Merge overlapping active elements to update exterior degrees.
    fn update_degrees(&mut self, element: usize, minimum: &mut usize) {
        let mut tag = self.mark[element] - self.last[element];
        let mut cursor = element;
        'vertex: for _ in 0..self.last[element] {
            cursor = self.link[cursor];
            let v = self.vertex[cursor];
            let kind = self.last[v];
            if kind == 0 {
                continue;
            }
            let mut degree = self.last[element];
            if kind > 0 {
                let prototype = kind as usize;
                degree += self.last[prototype] + self.mark[prototype];
                self.mark[prototype] = 0;
            } else {
                tag += 1;
                let mut s = self.link[self.link[v]];
                while s != 0 {
                    let item = self.vertex[s];
                    if self.next[item] >= 0 {
                        self.mark[item] = tag;
                        degree += 1;
                    } else if self.mark[item] < 0 {
                        self.last[v] = 0;
                        while s != 0 {
                            let item = self.vertex[s];
                            if self.mark[item] < 0 {
                                self.mark[item] -= 1;
                            }
                            s = self.link[s];
                        }
                        continue 'vertex;
                    } else {
                        let mut b = item;
                        for _ in 0..self.last[item] {
                            b = self.link[b];
                            let neighbor = self.vertex[b];
                            if self.mark[neighbor] < tag {
                                self.mark[neighbor] = tag;
                                degree += 1;
                            }
                        }
                    }
                    s = self.link[s];
                }
            }
            self.insert_degree(v, degree as usize);
            *minimum = (*minimum).min(degree as usize);
        }
    }
}

pub(super) fn minimum_degree(columns: &[Vec<usize>]) -> Vec<usize> {
    minimum_degree_with_limit(columns, usize::MAX).expect("unlimited ordering workspace")
}

fn minimum_degree_with_limit(columns: &[Vec<usize>], max: usize) -> Result<Vec<usize>, usize> {
    let n = columns.len();
    let mut g = Graph::from_columns(columns, max)?;
    let mut minimum = 1;
    let mut number = 0;
    let mut tag = 0;
    while number < n {
        let element = g.select_minimum(&mut minimum, &mut number, &mut tag);
        let tail = g.boundary(element);
        g.purge(element, tail, &mut number);
        g.update_degrees(element, &mut minimum);
    }
    let mut order = vec![0; n];
    for v in 1..=n {
        order[(-g.next[v]) as usize - 1] = v - 1;
    }
    Ok(order)
}

/// A Yale sparse ordering failure. Native flags use the original one-based row numbers.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OrderingError {
    InvalidStructure,
    InvalidPermutation,
    NativeFlag(usize),
}

/// Yale ODRV on row-oriented sparse storage. Column indices and permutations are zero-based.
///
/// Path 1 computes an ordering. Paths 2 and 4 also rearrange entries of a
/// symmetrically stored matrix. Paths 3 and 5 reuse the supplied inverse
/// permutation. Paths 4 and 5 place the diagonal first. Workspace is measured
/// in Fortran integer words. A successful computed ordering sets both permutations.
pub fn odrv(
    rows: &mut [Vec<(usize, f64)>],
    permutation: &mut [usize],
    inverse: &mut [usize],
    workspace: usize,
    path: i32,
) -> Result<(), OrderingError> {
    let n = rows.len();
    if !(1..=5).contains(&path) {
        return Err(OrderingError::NativeFlag(11 * n + 1));
    }
    if n == 0 || permutation.len() != n || inverse.len() != n {
        return Err(OrderingError::InvalidStructure);
    }
    let mut seen = vec![usize::MAX; n];
    for (i, row) in rows.iter().enumerate() {
        for &(j, _) in row {
            if j >= n || seen[j] == i {
                return Err(OrderingError::InvalidStructure);
            }
            seen[j] = i;
        }
    }
    if matches!(path, 1 | 2 | 4) {
        let max = workspace.saturating_sub(n) / 2;
        if max < n {
            return Err(OrderingError::NativeFlag(10 * n + 1));
        }
        let columns: Vec<_> = rows
            .iter()
            .map(|r| r.iter().map(|&(j, _)| j).collect())
            .collect();
        let order = minimum_degree_with_limit(&columns, max).map_err(OrderingError::NativeFlag)?;
        permutation.copy_from_slice(&order);
        for (position, &row) in order.iter().enumerate() {
            inverse[row] = position;
        }
    } else if inverse_permutation(inverse, n).is_none() {
        return Err(OrderingError::InvalidPermutation);
    }
    if path != 1 {
        let entries: usize = rows.iter().map(Vec::len).sum();
        if workspace < n + entries {
            return Err(OrderingError::NativeFlag(10 * n + 1));
        }
        let mut output = vec![Vec::new(); n];
        for (row, values) in rows.iter().enumerate() {
            for &(col, value) in values {
                let (i, j) = if inverse[col] < inverse[row] {
                    (col, row)
                } else {
                    (row, col)
                };
                output[i].push((j, value));
            }
        }
        for (i, mut row) in output.into_iter().enumerate() {
            if path >= 4 {
                if let Some(diagonal) = row.iter().position(|&(col, _)| col == i) {
                    row[..=diagonal].rotate_right(1);
                }
            }
            rows[i] = row;
        }
    }
    Ok(())
}

pub(super) fn inverse_permutation(order: &[usize], n: usize) -> Option<Vec<usize>> {
    if order.len() != n {
        return None;
    }
    let mut inverse = vec![usize::MAX; n];
    for (k, &i) in order.iter().enumerate() {
        if i >= n || inverse[i] != usize::MAX {
            return None;
        }
        inverse[i] = k;
    }
    Some(inverse)
}

/// Yale NROC. Reorder each row's column indices and values together in
/// ascending order of their position in the supplied inverse column permutation.
pub fn nroc(rows: &mut [Vec<(usize, f64)>], inverse: &[usize]) -> Result<(), OrderingError> {
    let n = rows.len();
    if inverse_permutation(inverse, n).is_none() {
        return Err(OrderingError::InvalidPermutation);
    }
    let mut seen = vec![usize::MAX; n];
    for (i, row) in rows.iter_mut().enumerate() {
        for &(j, _) in row.iter() {
            if j >= n {
                return Err(OrderingError::InvalidStructure);
            }
            if seen[j] == i {
                return Err(OrderingError::NativeFlag(n + i + 1));
            }
            seen[j] = i;
        }
        row.sort_unstable_by_key(|&(j, _)| inverse[j]);
    }
    Ok(())
}

#[cfg(test)]
mod tests;
