//! Simple VF2-style Maximum Common Subgraph (MCS) implementation.
//! Works on your molecule graph type:
//!     Graph<String, u8, Undirected>
//!
//! Node weight = element symbol (String)
//! Edge weight = bond order (u8)

use petgraph::graph::Graph;
use petgraph::prelude::*;
use petgraph::Undirected;

/// Alias for molecule graph
pub type MolGraph = Graph<String, u8, Undirected>;

/// Result type containing list of matched node pairs
#[derive(Debug, Clone)]
pub struct MCSResult {
    pub mapping: Vec<(usize, usize)>, // g0 node → g1 node
}

/// Public API: find the maximum common subgraph between two molecules
pub fn maximum_common_subgraph(g0: &MolGraph, g1: &MolGraph) -> MCSResult {
    let mut best = Vec::new();
    let mut current = Vec::new();

    backtrack(g0, g1, &mut current, &mut best);

    MCSResult { mapping: best }
}

/// Backtracking search
fn backtrack(
    g0: &MolGraph,
    g1: &MolGraph,
    current: &mut Vec<(usize, usize)>,
    best: &mut Vec<(usize, usize)>,
) {
    // Update the best mapping
    if current.len() > best.len() {
        println!("best is {}!", current.len());
        *best = current.clone();
        if (current.len() == 46) {
            println!("got to 46");
            return;
        }
    }

    // Try pairing nodes
    for n0 in 0..g0.node_count() {
        if current.iter().any(|(a, _)| *a == n0) {
            continue;
        }

        for n1 in 0..g1.node_count() {
            if current.iter().any(|(_, b)| *b == n1) {
                continue;
            }

            // Node match: symbols must match
            if g0[NodeIndex::new(n0)] != g1[NodeIndex::new(n1)] {
                continue;
            }

            // Adjacency consistency
            if !is_locally_consistent(g0, g1, current, n0, n1) {
                continue;
            }

            // Try adding
            current.push((n0, n1));
            backtrack(g0, g1, current, best);
            current.pop();
        }
    }
}

/// Check adjacency and edge-weight consistency
fn is_locally_consistent(
    g0: &MolGraph,
    g1: &MolGraph,
    mapping: &Vec<(usize, usize)>,
    new0: usize,
    new1: usize,
) -> bool {
    let ni0 = NodeIndex::new(new0);
    let ni1 = NodeIndex::new(new1);

    for (a0, a1) in mapping {
        let ai0 = NodeIndex::new(*a0);
        let ai1 = NodeIndex::new(*a1);

        let e0 = g0.find_edge(ai0, ni0);
        let e1 = g1.find_edge(ai1, ni1);

        match (e0, e1) {
            (None, None) => {}
            (Some(e0i), Some(e1i)) => {
                if g0.edge_weight(e0i) != g1.edge_weight(e1i) {
                    return false;
                }
            }
            _ => return false,
        }
    }

    true
}
