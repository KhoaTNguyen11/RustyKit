use std::fs;
use petgraph::{graph::{Graph, NodeIndex}, Undirected};

#[derive(Debug, Clone)]
pub struct Atom {
    pub index: usize,
    pub element: String,
    pub x: f64,
    pub y: f64,
    pub z: f64,
}

#[derive(Debug, Clone)]
pub struct Bond {
    pub atom1: usize,       // number of first atom (1-indexed like in mol file)
    pub atom2: usize,       // number of second atom
    pub bond_type: u8,      // 1: single, 2: double, 4: aromatic, ...
    pub stereo: u8,         // sss
    pub topology: u8,       // 1: ring, 2: chain, 0: either
    // pub reacting_center: i8, 
}

#[derive(Debug, Clone)]
pub struct Molecule {
    pub name: String,
    pub atoms: Vec<Atom>,
    pub bonds: Vec<Bond>,
}


// Takes in a reference to a Molecule object and returns a Graph of it
pub fn to_graph(mol: &Molecule) -> Graph<String, u8, Undirected> {
    let mut g = Graph::<String, u8, Undirected>::new_undirected();

    let mut nodes = Vec::new();
    for atom in &mol.atoms {
        let idx = g.add_node(atom.element.clone());
        nodes.push(idx);
    }

    for bond in &mol.bonds {
        let a = nodes[bond.atom1 - 1];
        let b = nodes[bond.atom2 - 1];
        g.add_edge(a, b, bond.bond_type);
    }

    g // last expression with out ";" is implicitly returned
}

// Parses a MOL block (passed in a a string) into a Molecule object
pub fn parse_mol_block(block: &str) -> Molecule {
    let lines: Vec<&str> = block.lines().collect();

    // println!("lines in block: {:?}", lines);
    let name = lines[0].trim().to_string();

    // counts line
    let counts_line = lines[3];
    let num_atoms: usize = counts_line[0..3].trim().parse().unwrap();
    let num_bonds: usize = counts_line[3..6].trim().parse().unwrap();


    if lines.len() < 4 {
        println!("Mol block too short, skipping: {:?}", lines);
        return Molecule { name: "INVALID".to_string(), atoms: vec![], bonds: vec![] };
    }

    // counts line
    let counts_line = &lines[3]; // still line 3
    let parts: Vec<&str> = counts_line.split_whitespace().collect();
    let num_atoms: usize = parts[0].parse().unwrap();

    println!("name is {} and {} atoms", lines[0], num_atoms);
    let num_bonds: usize = parts[1].parse().unwrap();

    // atoms
    let mut atoms = Vec::new();
    for (i, line) in lines[4..4 + num_atoms].iter().enumerate() {
        let x: f64 = line[0..10].trim().parse().unwrap();
        let y: f64 = line[10..20].trim().parse().unwrap();
        let z: f64 = line[20..30].trim().parse().unwrap();
        let element = line[31..34].trim().to_string();
        atoms.push(Atom { index: i + 1, element, x, y, z });
    }

    // bonds
    let mut bonds = Vec::new();
    for line in &lines[4 + num_atoms..4 + num_atoms + num_bonds] {
    let a1: usize = line[0..3].trim().parse().unwrap();
    let a2: usize = line[3..6].trim().parse().unwrap();
    let bond_type: u8 = line[6..9].trim().parse().unwrap();
    let stereo: u8 = line[9..12].trim().parse().unwrap();
    let _xxx: u8 = line[12..15].trim().parse().unwrap(); // ignored
    let topology: u8 = line[15..18].trim().parse().unwrap();
    // let reacting_center: i8 = line[18..21].trim().parse().unwrap();

    bonds.push(Bond {
        atom1: a1,
        atom2: a2,
        bond_type,
        stereo,
        topology,
        // reacting_center,
    });
}

    Molecule { name, atoms, bonds }
}

// Takes in the path to a Structure Data file 
// and return a vector of Molecule objects
pub fn parse_sdf(path: &str) -> Vec<Molecule> {
    let content = fs::read_to_string(path).unwrap();
    let blocks: Vec<&str> = content.split("$$$$\n").collect();

    blocks
        .iter() // iterate through each block
        .filter(|b| b.lines().any(|l| !l.trim().is_empty()))
        .map(|b| parse_mol_block(b)) // parse each block to a Molecule object
        .collect() // gather results into a Vectorue
}