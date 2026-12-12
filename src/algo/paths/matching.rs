//! Sparse partial bipartite matching. A row may remain unmatched for zero profit.

use std::cmp::Reverse;
use std::collections::BinaryHeap;

use crate::types::UnionFind;

type Edge = (usize, usize, i64);
const FREE: usize = usize::MAX;
const INF: i64 = i64::MAX / 4;

/// Solve independent connected blocks. Edges have positive profit and arrive in row order.
pub(super) fn solve(rows: usize, columns: usize, edges: &[Edge]) -> Vec<Option<usize>> {
    let mut result = vec![None; rows];
    if edges.is_empty() {
        return result;
    }
    // Components already run in parallel. Keep each block's scratch space on one worker.
    for block in split_blocks(rows, columns, edges) {
        for (row, column) in block.solve() {
            result[row] = Some(column);
        }
    }
    result
}

#[derive(Default)]
struct Block {
    rows: Vec<usize>,
    columns: Vec<usize>,
    edges: Vec<Edge>,
}

impl Block {
    fn solve(&self) -> Vec<(usize, usize)> {
        if self.rows.len() == 1 || self.columns.len() == 1 {
            // Equal profits in a one-sided block favor the lowest row or column.
            let &(row, col, _) = self
                .edges
                .iter()
                .max_by_key(|&&(r, c, profit)| (profit, Reverse(r), Reverse(c)))
                .expect("an active block has at least one edge");
            return vec![(self.rows[row], self.columns[col])];
        }
        let matches = sparse_max_weight_matching(self.rows.len(), self.columns.len(), &self.edges);
        matches
            .into_iter()
            .enumerate()
            .filter_map(|(row, col)| Some((self.rows[row], self.columns[col?])))
            .collect()
    }
}

fn split_blocks(rows: usize, columns: usize, edges: &[Edge]) -> Vec<Block> {
    // Allocate union-find nodes only for vertices with a positive edge.
    let mut sets = UnionFind::with_capacity((rows + columns).min(2 * edges.len()));
    let mut row_nodes = vec![FREE; rows];
    let mut col_nodes = vec![FREE; columns];
    for &(row, col, _) in edges {
        if row_nodes[row] == FREE {
            row_nodes[row] = sets.new_set();
        }
        if col_nodes[col] == FREE {
            col_nodes[col] = sets.new_set();
        }
        sets.union(row_nodes[row], col_nodes[col]);
    }

    debug_assert!(edges.is_sorted_by_key(|&(row, _, _)| row));
    let mut blocks = Vec::new();
    let mut block_of = vec![FREE; sets.len()];
    for &(row, col, profit) in edges {
        let index = &mut block_of[sets.find(row_nodes[row])];
        if *index == FREE {
            *index = blocks.len();
            blocks.push(Block::default());
        }
        let block = &mut blocks[*index];
        if block.rows.last() != Some(&row) {
            block.rows.push(row);
        }
        block.edges.push((block.rows.len() - 1, col, profit));
    }

    // Column IDs must be ascending for deterministic ties. Preserve edge encounter order.
    // Reuse the column map for block-local indices once each root has been read.
    for (col, node) in col_nodes.iter_mut().enumerate() {
        if *node != FREE {
            let block = &mut blocks[block_of[sets.find(*node)]];
            *node = block.columns.len();
            block.columns.push(col);
        }
    }
    for block in &mut blocks {
        for (_, col, _) in &mut block.edges {
            *col = col_nodes[*col];
        }
    }
    blocks
}

#[derive(Clone, Copy)]
struct Vertex {
    mate: usize,
    potential: i64,
}

#[derive(Clone, Copy)]
struct Label {
    distance: i64,
    from_row: usize,
    settled: bool,
}

const UNREACHED: Label = Label {
    distance: INF,
    from_row: FREE,
    settled: false,
};

/// Scratch space reused across augmentations. Only touched columns need resetting.
struct Search {
    labels: Vec<Label>,
    touched: Vec<usize>,
    visited_rows: Vec<(usize, i64)>,
    // Reverse only the distance. On ties the larger column is popped first.
    queue: BinaryHeap<(Reverse<i64>, usize)>,
}

impl Search {
    fn new(columns: usize) -> Self {
        Self {
            labels: vec![UNREACHED; columns],
            touched: Vec::new(),
            visited_rows: Vec::new(),
            queue: BinaryHeap::new(),
        }
    }

    fn next_column(&mut self) -> Option<(usize, i64)> {
        while let Some((Reverse(distance), col)) = self.queue.pop() {
            let label = &self.labels[col];
            if !label.settled && label.distance == distance {
                return Some((col, distance));
            }
        }
        None
    }

    fn augment(
        &mut self,
        start: usize,
        adjacency: &[Vec<(usize, i64)>],
        rows: &mut [Vertex],
        columns: &mut [Vertex],
    ) {
        self.queue.clear();
        let (mut row, mut distance) = (start, 0);
        let (mut exit_row, mut exit_cost) = (start, -rows[start].potential);
        let (delta, mut end) = loop {
            self.visited_rows.push((row, distance));
            let unmatched = distance - rows[row].potential;
            if unmatched < exit_cost {
                exit_row = row;
                exit_cost = unmatched;
            }
            for &(col, profit) in &adjacency[row] {
                let label = &mut self.labels[col];
                let cost = -profit - rows[row].potential - columns[col].potential;
                let next = distance + cost;
                if label.settled || next >= label.distance {
                    continue;
                }
                if label.distance == INF {
                    self.touched.push(col);
                }
                label.distance = next;
                label.from_row = row;
                self.queue.push((Reverse(next), col));
            }

            // Leaving a row unmatched wins a tie with the next column.
            let Some((col, cost)) = self.next_column().filter(|&(_, cost)| cost < exit_cost) else {
                let released = std::mem::replace(&mut rows[exit_row].mate, FREE);
                break (exit_cost, released);
            };
            self.labels[col].settled = true;
            if columns[col].mate == FREE {
                break (cost, col);
            }
            row = columns[col].mate;
            distance = cost;
        };

        // Flip the alternating path back to the initially unmatched row.
        while end != FREE {
            let row = self.labels[end].from_row;
            columns[end].mate = row;
            end = std::mem::replace(&mut rows[row].mate, end);
        }

        // Update dual potentials and reset the sparse search state for the next row.
        for (row, distance) in self.visited_rows.drain(..) {
            if distance < delta {
                rows[row].potential += delta - distance;
            }
        }
        for col in self.touched.drain(..) {
            let label = std::mem::replace(&mut self.labels[col], UNREACHED);
            if label.settled && label.distance < delta {
                columns[col].potential -= delta - label.distance;
            }
        }
    }
}

/// Minimize negative profit using shortest augmenting paths and feasible dual potentials.
/// Search from the smaller side, then return partners in the original row order.
fn sparse_max_weight_matching(
    row_count: usize,
    column_count: usize,
    edges: &[Edge],
) -> Vec<Option<usize>> {
    let transposed = row_count > column_count;
    let mut adjacency = vec![Vec::new(); row_count.min(column_count)];
    for &(row, col, profit) in edges {
        if profit > 0 {
            let (r, c) = if transposed { (col, row) } else { (row, col) };
            adjacency[r].push((c, profit));
        }
    }
    let mut columns = vec![
        Vertex {
            mate: FREE,
            potential: 0
        };
        row_count.max(column_count)
    ];
    let mut rows = Vec::with_capacity(adjacency.len());
    for (row, neighbors) in adjacency.iter().enumerate() {
        let best = neighbors
            .iter()
            .map(|&(_, profit)| profit)
            .max()
            .unwrap_or(0);
        let mut vertex = Vertex {
            mate: FREE,
            potential: -best,
        };
        // Greedily match the first available tight edge, preserving encounter order.
        for &(col, profit) in neighbors {
            if columns[col].mate == FREE && profit == best {
                vertex.mate = col;
                columns[col].mate = row;
                break;
            }
        }
        rows.push(vertex);
    }

    let mut search = Search::new(columns.len());
    for row in 0..rows.len() {
        if rows[row].mate == FREE && rows[row].potential != 0 {
            search.augment(row, &adjacency, &mut rows, &mut columns);
        }
    }
    let original_rows = if transposed { columns } else { rows };
    original_rows
        .into_iter()
        .map(|v| (v.mate != FREE).then_some(v.mate))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use pathfinding::matrix::Matrix;
    use pathfinding::prelude::kuhn_munkres;

    #[test]
    fn equal_cost_exits_keep_the_original_matching() {
        // Greedy initialization uses encounter order. The queue resolves equal
        // distances by the larger column, and an unmatched exit wins a tie.
        let edges = [(0, 0, 10), (0, 1, 8), (0, 2, 8), (1, 0, 10)];
        assert_eq!(sparse_max_weight_matching(2, 3, &edges), [Some(2), Some(0)]);
        assert_eq!(
            sparse_max_weight_matching(2, 2, &[(0, 0, 4), (1, 0, 4)]),
            [Some(0), None]
        );
        assert_eq!(
            sparse_max_weight_matching(2, 2, &[(0, 0, 4), (1, 0, 6)]),
            [None, Some(0)]
        );
    }

    #[test]
    fn transposed_matching_returns_original_row_indices() {
        let edges = [(2, 0, 8), (0, 0, 8), (2, 1, 8), (0, 1, 8), (1, 1, 0)];
        assert_eq!(
            sparse_max_weight_matching(3, 2, &edges),
            [Some(1), None, Some(0)]
        );
    }

    #[test]
    fn blocks_restore_sparse_ids_and_break_one_sided_ties() {
        // Holes in both dimensions. The first row encounters the larger column first.
        let edges = [(1, 6, 7), (1, 3, 7), (2, 1, 9), (4, 1, 9)];
        assert_eq!(
            solve(6, 8, &edges),
            [None, Some(3), Some(1), None, None, None]
        );
    }

    #[test]
    fn independent_blocks_restore_interleaved_columns() {
        let edges = [
            (0, 0, 2),
            (0, 2, 1),
            (1, 1, 1),
            (1, 3, 2),
            (2, 0, 1),
            (2, 2, 2),
            (3, 1, 2),
            (3, 3, 1),
        ];
        assert_eq!(solve(4, 4, &edges), [Some(0), Some(3), Some(2), Some(1)]);
    }

    /// Verify the full block solver against
    /// `pathfinding::kuhn_munkres` across rectangular sparse and dense bipartite graphs.
    #[test]
    fn sparse_matching_equals_kuhn_munkres_profit() {
        const FORBIDDEN: i64 = -1_000_000_000_000;
        let mut seed: u64 = 0x9E37_79B9_7F4A_7C15;
        let mut next_u64 = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };

        let shapes = [
            (3, 3),
            (4, 9),
            (9, 4),
            (12, 12),
            (25, 10),
            (10, 25),
            (30, 35),
            (35, 20),
        ];

        for &(br, bc) in &shapes {
            for trial in 0..12 {
                let density_mod = if trial % 2 == 0 { 3 } else { 7 };
                let mut edges = Vec::new();
                let mut mat = Matrix::new(br, bc + br, 0i64);
                for r in 0..br {
                    for c in 0..bc {
                        mat[(r, c)] = FORBIDDEN;
                        if next_u64() % density_mod == 0 {
                            let w = (next_u64() % 1_000_000) as i64 + 1;
                            edges.push((r, c, w));
                            mat[(r, c)] = w;
                        }
                    }
                }

                let (km_profit, _) = kuhn_munkres(&mat);
                let ans = solve(br, bc, &edges);

                // Validate matching feasibility (distinct columns) and exact total profit.
                let mut used_cols = vec![false; bc];
                let mut sp_profit = 0i64;
                for (r, opt_c) in ans.into_iter().enumerate() {
                    if let Some(c) = opt_c {
                        assert!(!used_cols[c], "duplicate column assignment {c}");
                        used_cols[c] = true;
                        let w = mat[(r, c)];
                        assert!(w > 0, "matched forbidden edge ({r}, {c})");
                        sp_profit += w;
                    }
                }
                assert_eq!(
                    sp_profit, km_profit,
                    "Mismatch on {br}x{bc} trial {trial}: sparse={sp_profit} vs km={km_profit}"
                );
            }
        }
    }
}
