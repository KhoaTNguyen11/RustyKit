use petgraph::graph::{Graph, NodeIndex};
use petgraph::Undirected;
use std::collections::{HashMap, HashSet, VecDeque};
use petgraph::dot::{Dot, Config};
use std::fs::File;
use std::io::Write;

/// Result of an MCS computation
#[derive(Debug)]
pub struct MCSResult {
    pub mapping: HashMap<NodeIndex, NodeIndex>, // large -> small
}

/// Entry point: VF2-style simplified MCS
pub fn maximum_common_subgraph(
    g0: &Graph<String, u8, Undirected>,
    g1: &Graph<String, u8, Undirected>,
) -> MCSResult {
    let (g_large, g_small, swapped) = if g0.node_count() >= g1.node_count() {
        (g0, g1, false)
    } else {
        (g1, g0, true)
    };

    println!(
        "[MCS] Starting search: large={} nodes, small={} nodes",
        g_large.node_count(),
        g_small.node_count()
    );

    let mut best_mapping: HashMap<NodeIndex, NodeIndex> = HashMap::new();

    for start in g_small.node_indices() {
        let mapping = compute_mapping_from_seed(g_large, g_small, start);
        if mapping.len() > best_mapping.len() {
            best_mapping = mapping;
        }
    }

    // Keep only largest connected component
    let best_mapping = largest_connected_component(g_large, best_mapping);

    if swapped {
        let flipped = best_mapping.into_iter().map(|(k, v)| (v, k)).collect();
        MCSResult { mapping: flipped }
    } else {
        MCSResult { mapping: best_mapping }
    }
}

/// BFS order helper
fn bfs_order(g: &Graph<String, u8, Undirected>, start: NodeIndex) -> Vec<NodeIndex> {
    let mut visited = HashSet::new();
    let mut queue = VecDeque::new();
    let mut order = Vec::new();

    visited.insert(start);
    queue.push_back(start);

    while let Some(n) = queue.pop_front() {
        order.push(n);
        for nb in g.neighbors(n) {
            if visited.insert(nb) {
                queue.push_back(nb);
            }
        }
    }

    order
}

/// Compute candidate mapping from a seed node
fn compute_mapping_from_seed(
    g_large: &Graph<String, u8, Undirected>,
    g_small: &Graph<String, u8, Undirected>,
    seed: NodeIndex,
) -> HashMap<NodeIndex, NodeIndex> {
    let mut mapping: HashMap<NodeIndex, NodeIndex> = HashMap::new();
    let mut used_large: HashSet<NodeIndex> = HashSet::new();

    let small_nodes = bfs_order(g_small, seed);

    for &small_node in &small_nodes {
        for large_node in g_large.node_indices() {
            // Element must match and large node not used
            if used_large.contains(&large_node) || g_large[large_node] != g_small[small_node] {
                continue;
            }

            // Neighbor consistency: edges in small must exist in large with same bond type
            let mut ok = true;
            for (&s_prev, &l_prev) in &mapping {
                if let Some(e_small) = g_small.find_edge(s_prev, small_node) {
                    match g_large.find_edge(l_prev, large_node) {
                        Some(e_large) => {
                            if g_small[e_small] != g_large[e_large] {
                                ok = false;
                                break;
                            }
                        }
                        None => {
                            ok = false;
                            break;
                        }
                    }
                }
            }

            if ok {
                mapping.insert(small_node, large_node);
                used_large.insert(large_node);
                break;
            }
        }
    }

    mapping
}

/// Keep only largest connected component in large graph
fn largest_connected_component(
    g: &Graph<String, u8, Undirected>,
    mapping: HashMap<NodeIndex, NodeIndex>,
) -> HashMap<NodeIndex, NodeIndex> {
    let large_nodes: Vec<NodeIndex> = mapping.values().copied().collect();
    let node_set: HashSet<NodeIndex> = large_nodes.iter().copied().collect();

    let mut visited = HashSet::new();
    let mut components = Vec::new();

    for &start in &large_nodes {
        if visited.contains(&start) {
            continue;
        }

        let mut stack = vec![start];
        let mut component = Vec::new();
        visited.insert(start);

        while let Some(n) = stack.pop() {
            component.push(n);
            for nb in g.neighbors(n) {
                if node_set.contains(&nb) && visited.insert(nb) {
                    stack.push(nb);
                }
            }
        }

        components.push(component);
    }

    // Largest component
    let largest: HashSet<NodeIndex> = components
        .into_iter()
        .max_by_key(|c| c.len())
        .unwrap_or_default()
        .into_iter()
        .collect();

    // Filter mapping
    mapping
        .into_iter()
        .filter(|(_, large_node)| largest.contains(large_node))
        .collect()
}

/// Print MCS mapping
pub fn print_mcs_result(
    g_large: &Graph<String, u8, Undirected>,
    g_small: &Graph<String, u8, Undirected>,
    mapping: &HashMap<NodeIndex, NodeIndex>,
) {
    println!("Maximum Common Subgraph (mapping large → small):");
    for (large_idx, small_idx) in mapping {
        println!(
            "  {} ({}) -> {} ({})",
            large_idx.index(),
            g_large[*large_idx],
            small_idx.index(),
            g_small[*small_idx]
        );
    }
}

/// Build graph of MCS
pub fn build_mcs_graph(
    g_large: &Graph<String, u8, Undirected>,
    mapping: &HashMap<NodeIndex, NodeIndex>,
) -> Graph<String, u8, Undirected> {
    let mut g = Graph::new_undirected();
    let mut node_map = HashMap::new();

    for &large in mapping.values() {
        let new_idx = g.add_node(g_large[large].clone());
        node_map.insert(large, new_idx);
    }

    for (&l1, &n1) in &node_map {
        for l2 in g_large.neighbors(l1) {
            if let Some(&n2) = node_map.get(&l2) {
                if g.find_edge(n1, n2).is_none() {
                    g.add_edge(n1, n2, 1);
                }
            }
        }
    }

    g
}

/// Write DOT file
pub fn write_dot(filename: &str, graph: &Graph<String, u8, Undirected>) {
    let mut file = File::create(filename).unwrap();
    write!(file, "{:?}", Dot::with_config(graph, &[Config::EdgeNoLabel])).unwrap();
}

pub fn write_dot_with_highlight(
    filename: &str,
    graph: &Graph<String, u8, Undirected>,
    highlight: &HashSet<NodeIndex>,
) {
    let mut file = File::create(filename).unwrap();

    let node_attr = |_: &Graph<String, u8, Undirected>, (idx, label): (NodeIndex, &String)| {
        if highlight.contains(&idx) {
            format!("label=\"{}\", shape=circle, style=filled, fillcolor=lightblue", label)
        } else {
            format!("label=\"{}\", shape=circle, style=filled, fillcolor=white", label)
        }
    };

    let edge_attr = |_: &Graph<String, u8, Undirected>, _: petgraph::graph::EdgeReference<u8>| {
        String::new()
    };

    let dot = Dot::with_attr_getters(
        graph,
        &[Config::EdgeNoLabel],
        &edge_attr,
        &node_attr,
    );

    write!(file, "{:?}", dot).unwrap();
}