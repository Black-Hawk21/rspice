//! Fill-reducing ordering for the sparse LU.
//!
//! Minimum degree on the graph of `A + Aᵀ`, as KLU orders with AMD: the
//! unknown with the fewest neighbours is eliminated first, and its
//! neighbours become a clique (the fill its elimination would create). MNA
//! matrices are structurally almost symmetric, so the symmetric graph is a
//! good model of the fill; the numeric factorisation still pivots by rows,
//! so the zero diagonals of voltage-source branch equations are no problem.

use std::cmp::Reverse;
use std::collections::BinaryHeap;

/// Elimination order (a permutation of `0..n`) for the `n`-by-`n` pattern
/// given in compressed-column form.
pub fn min_degree(n: usize, colptr: &[usize], rowidx: &[usize]) -> Vec<usize> {
    // Symmetric adjacency without the diagonal.
    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); n];
    for c in 0..n {
        for &r in &rowidx[colptr[c]..colptr[c + 1]] {
            if r != c {
                adj[r].push(c);
                adj[c].push(r);
            }
        }
    }
    for a in &mut adj {
        a.sort_unstable();
        a.dedup();
    }

    let mut heap: BinaryHeap<Reverse<(usize, usize)>> =
        (0..n).map(|v| Reverse((adj[v].len(), v))).collect();
    let mut done = vec![false; n];
    let mut order = Vec::with_capacity(n);
    let mut merged = Vec::new();
    while let Some(Reverse((deg, v))) = heap.pop() {
        if done[v] || deg != adj[v].len() {
            continue; // stale heap entry
        }
        done[v] = true;
        order.push(v);
        let nbrs = std::mem::take(&mut adj[v]);
        for &u in &nbrs {
            // adj[u] = (adj[u] ∪ nbrs) \ {u, v}, both sides sorted.
            let old = &adj[u];
            merged.clear();
            let (mut i, mut j) = (0, 0);
            while i < old.len() || j < nbrs.len() {
                let take_old = j == nbrs.len() || (i < old.len() && old[i] <= nbrs[j]);
                let w = if take_old {
                    if j < nbrs.len() && old[i] == nbrs[j] {
                        j += 1;
                    }
                    i += 1;
                    old[i - 1]
                } else {
                    j += 1;
                    nbrs[j - 1]
                };
                if w != u && w != v {
                    merged.push(w);
                }
            }
            std::mem::swap(&mut adj[u], &mut merged);
            heap.push(Reverse((adj[u].len(), u)));
        }
    }
    order
}

#[cfg(test)]
mod tests {
    use super::*;

    fn csc(n: usize, entries: &[(usize, usize)]) -> (Vec<usize>, Vec<usize>) {
        let mut colptr = vec![0; n + 1];
        let mut rowidx = Vec::new();
        for c in 0..n {
            let mut rows: Vec<usize> = entries.iter().filter(|e| e.1 == c).map(|e| e.0).collect();
            rows.sort();
            rowidx.extend(rows);
            colptr[c + 1] = rowidx.len();
        }
        (colptr, rowidx)
    }

    #[test]
    fn is_a_permutation() {
        let n = 30;
        let mut e = Vec::new();
        for i in 0..n {
            e.push((i, i));
            e.push((i, (i * 7 + 3) % n));
            e.push(((i * 11 + 5) % n, i));
        }
        let (cp, ri) = csc(n, &e);
        let mut o = min_degree(n, &cp, &ri);
        o.sort();
        assert_eq!(o, (0..n).collect::<Vec<_>>());
    }

    #[test]
    fn star_centre_goes_last() {
        // Node 0 is connected to every other node: eliminating it first
        // would fill the whole matrix.
        let n = 6;
        let mut e = vec![];
        for i in 0..n {
            e.push((i, i));
            e.push((0, i));
            e.push((i, 0));
        }
        let (cp, ri) = csc(n, &e);
        let o = min_degree(n, &cp, &ri);
        // Once only one leaf is left the centre ties with it.
        assert!(o.iter().position(|&v| v == 0).unwrap() >= n - 2);
    }
}
