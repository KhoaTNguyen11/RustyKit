import time
import itertools
from rdkit import Chem
from rdkit.Chem import Draw
import rustworkx as rx


########################################
# Helpers: RDKit → PyGraph
########################################

def rdkit_to_rx(mol):
    """Convert RDKit Mol to rustworkx PyGraph with atomic number as node data."""
    g = rx.PyGraph()
    for atom in mol.GetAtoms():
        g.add_node(atom.GetAtomicNum())
    for bond in mol.GetBonds():
        a = bond.GetBeginAtomIdx()
        b = bond.GetEndAtomIdx()
        # Encode bond type as simple integer
        bond_type = int(bond.GetBondTypeAsDouble())
        g.add_edge(a, b, bond_type)
    return g


########################################
# Extract RDKit subgraph from node indices
########################################

def mcs_to_rdkit_submol(original_mol, node_indices):
    from rdkit.Chem import RWMol
    node_set = set(node_indices)
    rw = RWMol()
    atom_map = {}

    # Add atoms
    for idx in node_indices:
        atom = original_mol.GetAtomWithIdx(idx)
        new_atom = Chem.Atom(atom.GetAtomicNum())
        new_idx = rw.AddAtom(new_atom)
        atom_map[idx] = new_idx

    # Add bonds between included atoms
    for bond in original_mol.GetBonds():
        a = bond.GetBeginAtomIdx()
        b = bond.GetEndAtomIdx()
        if a in node_set and b in node_set:
            rw.AddBond(atom_map[a], atom_map[b], bond.GetBondType())

    submol = rw.GetMol()
    Chem.SanitizeMol(submol)
    return submol


########################################
# 2D drawing helpers (from your script)
########################################

def mol_to_2d(mol):
    mol = Chem.Mol(mol)
    Chem.Kekulize(mol, clearAromaticFlags=True)
    Chem.rdDepictor.Compute2DCoords(mol)
    return mol


def draw_triplet(m1, m_mcs, m2, legend_left, legend_mid, legend_right, out_file):
    img = Draw.MolsToImage(
        [m1, m_mcs, m2],
        molsPerRow=3,
        subImgSize=(280, 280),
        legends=[legend_left, legend_mid, legend_right],
    )
    img.save(out_file)


########################################
# MCS using rustworkx
########################################

def find_mcs_rx(m1, m2):
    """Return node indices (from m1) representing the MCS."""
    g1 = rdkit_to_rx(m1)
    g2 = rdkit_to_rx(m2)

    n_small = min(g1.num_nodes(), g2.num_nodes())
    G_small, G_big = (g1, g2) if g1.num_nodes() <= g2.num_nodes() else (g2, g1)
    mol_small, mol_big = (m1, m2) if g1.num_nodes() <= g2.num_nodes() else (m2, m1)

    # Try largest possible subgraph downwards
    for k in range(n_small, 0, -1):
        subgraphs = rx.connected_subgraphs(G_small, k)
        for nodes in subgraphs:
            sub = G_small.subgraph(nodes)

            if rx.is_subgraph_isomorphic(G_big, sub,
                                         node_matcher=lambda x, y: x == y,
                                         edge_matcher=lambda x, y: x == y,
                                         induced=True):
                return nodes, mol_small  # return nodes relative to smaller molecule

    return [], mol_small


########################################
# Main execution: Find MCS and draw triplet
########################################

def main():
    sdf = "ligands_syk.sdf"
    suppl = Chem.SDMolSupplier(sdf)
    mols = [m for m in suppl if m is not None]

    i = 4
    j = 9
    print(f"Processing MCS between molecules {i} and {j}")

    m1 = mols[i]
    m2 = mols[j]

    t0 = time.time()
    nodes, mol_ref = find_mcs_rx(m1, m2)
    t1 = time.time()

    print(f"MCS size = {len(nodes)}")
    print(f"Took {t1 - t0:.3f} seconds")

    mcs_mol = mcs_to_rdkit_submol(mol_ref, nodes)
    m1_2d = mol_to_2d(m1)
    m2_2d = mol_to_2d(m2)
    mcs_2d = mol_to_2d(mcs_mol)

    out_file = f"triplet_{i}_{j}.png"
    draw_triplet(
        m1_2d,
        mcs_2d,
        m2_2d,
        legend_left=f"Mol {i}",
        legend_mid=f"MCS ({len(nodes)} atoms)",
        legend_right=f"Mol {j}",
        out_file=out_file,
    )

    print(f"Saved triplet image: {out_file}")


if __name__ == "__main__":
    main()
