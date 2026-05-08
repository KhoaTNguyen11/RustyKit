mod parse_sdf;
mod ding_mcs;

use crate::parse_sdf::{parse_sdf, to_graph};
use ding_mcs::{maximum_common_subgraph, print_mcs_result, build_mcs_graph, write_dot};
use std::time::Instant;
use petgraph::dot::{Dot, Config};

fn main() {
    // Start timing
    let start = Instant::now();

    // Load entire SDF file
    let molecules = parse_sdf(
        "/Users/khoanguyen/Desktop/Ding_Lab/RustyKit/rdkit_benchmark/ligands_syk.sdf"
    );

    println!("Done reading in file!");
    println!("Loaded {} molecules", molecules.len());

    // Pick two molecules to test
    let mol0 = &molecules[39];
    let mol1 = &molecules[28];

    // let mol0 = &molecules[0];
    // let mol1 = &molecules[27];

    println!(
        "Comparing molecules '{}' and '{}'",
        mol0.name, mol1.name
    );

    // Convert molecules into graphs
    let g0 = to_graph(mol0);
    let g1 = to_graph(mol1);

    println!(
        "g0 has {} nodes and {} edges",
        g0.node_count(),
        g0.edge_count()
    );
    println!(
        "g1 has {} nodes and {} edges",
        g1.node_count(),
        g1.edge_count()
    );

    // Run MCS
    let result = maximum_common_subgraph(&g0, &g1);


    print_mcs_result(&g0, &g1, &result.mapping);

    // Stop timing
    let duration = start.elapsed();

    println!();
    println!("===== MCS RESULT =====");
    println!("Matched {} atoms", result.mapping.len());

    for (i, j) in &result.mapping {
        println!("  g0[{:?}] ↔ g1[{:?}]", i, j);
    }

    println!();
    println!("MCS computation took: {:.3?}", duration);

    // println!("g0 as DOT:\n{:?}", Dot::with_config(&g0, &[Config::EdgeNoLabel]));
    // let mcs_graph = build_mcs_graph(&g0, &result.mapping);

    // write_dot("g0.dot", &g0);
    // write_dot("mcs.dot", &mcs_graph);  
    
    use std::collections::HashSet;

    // Nodes in g0 and g1 that are part of the MCS
    let g0_highlight: HashSet<NodeIndex> = result.mapping.keys().copied().collect();
    let g1_highlight: HashSet<NodeIndex> = result.mapping.values().copied().collect();

    write_dot_with_highlight("g0.dot", &g0, &g0_highlight);
    write_dot_with_highlight("g1.dot", &g1, &g1_highlight);

    // Also write MCS graph (all nodes highlighted)
    let mcs_graph = build_mcs_graph(&g0, &result.mapping);
    let all_mcs_nodes: HashSet<NodeIndex> = mcs_graph.node_indices().collect();
    write_dot_with_highlight("mcs.dot", &mcs_graph, &all_mcs_nodes);
    }
