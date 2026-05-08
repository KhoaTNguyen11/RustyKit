mod parse_sdf;

use crate::parse_sdf::{parse_sdf, to_graph};
use petgraph::dot::{Dot, Config};
use std::fs::File;
use std::io::Write;
use std::process::Command;

fn main() {

    // read in full sdf file
    let molecules = parse_sdf("/Users/khoanguyen/Desktop/Ding_Lab/RustyKit/rdkit_benchmark/ligands_syk.sdf"); // returns vector of Molecule objects
    for (i, mol) in molecules.iter().enumerate() {

        // General information about the molecule
        println!("Parsed molecule: {}", mol.name);
        println!("Atoms: {}", mol.atoms.len());
        println!("Bonds: {}", mol.bonds.len());

        // Conver molecule to graph
        let mol_graph = to_graph(mol);

        // Save DOT file
        let dot = Dot::with_config(&mol_graph, &[Config::EdgeNoLabel]);
        let dot_filename = format!("molecule_{}.dot", i + 1);
        let mut dot_file = File::create(&dot_filename).expect("Failed to create DOT file");
        write!(dot_file, "{:?}", dot).expect("Failed to write DOT file");

        // Call Graphviz to generate PNG
        let png_filename = format!("molecule_{}.png", i + 1);
        let output = Command::new("dot")
            .args(&["-Tpng", &dot_filename, "-o", &png_filename])
            .output()
            .expect("Failed to execute Graphviz");

        if output.status.success() {
            println!("Graph saved to {}", png_filename);
        } else {
            eprintln!("Graphviz error: {}", String::from_utf8_lossy(&output.stderr));
        }

    }


}
