import json
import time
from rdkit import Chem
import rustworkx as rx
from rustworkx import PyGraph, connected_subgraphs, is_subgraph_isomorphic
import itertools

# ----------------------------
# Helpers from your working MCS
# ----------------------------
def mol_to_rx_graph(mol: Chem.Mol) -> PyGraph:
    g = PyGraph()
    for atom in mol.GetAtoms():
        g.add_node(atom.GetSymbol())
    for bond in mol.GetBonds():
        g.add_edge(bond.GetBeginAtomIdx(), bond.GetEndAtomIdx(), bond.GetBondType())
    return g


def find_largest_common_subgraph(g_small: PyGraph, g_large: PyGraph):
    """Return the largest connected subgraph of g_small isomorphic to a subgraph of g_large"""
    k = g_small.num_nodes()
    while k > 0:
        try:
            subgraphs = connected_subgraphs(g_small, k)
        except ValueError:
            k -= 1
            continue

        for sg_nodes in subgraphs:
            sg = g_small.subgraph(sg_nodes)
            if is_subgraph_isomorphic(
                g_large,
                sg,
                node_matcher=lambda x, y: x == y,
                edge_matcher=lambda x, y: x == y,
            ):
                return sg_nodes  # return node indices of MCS
        k -= 1
    return []


def extract_subgraph_as_rdkit(mol: Chem.Mol, nodes):
    """Convert node indices back into RDKit molecule for visualization"""
    if not nodes:
        return None
    nodes = sorted(nodes)
    amap = {idx: i for i, idx in enumerate(nodes)}
    em = Chem.EditableMol(Chem.Mol())
    for idx in nodes:
        em.AddAtom(mol.GetAtomWithIdx(idx))
    for b in mol.GetBonds():
        a1 = b.GetBeginAtomIdx()
        a2 = b.GetEndAtomIdx()
        if a1 in amap and a2 in amap:
            em.AddBond(amap[a1], amap[a2], b.GetBondType())
    return em.GetMol()


# ----------------------------
# Benchmarking loop
# ----------------------------
def benchmark_all_pairs(sdf_file: str, output_json: str, timeout=60):
    suppl = Chem.SDMolSupplier(sdf_file)
    mols = [m for m in suppl if m is not None]
    # n = len(mols) 
    n = 12

    results = []

    print(f"Loaded {n} molecules")

    # PAIRS_TO_RUN = [
    #     (4, 9), (4, 7), (7, 9), (1, 9),
    #     (0, 4), (0, 9), (1, 7), (0, 7),
    #     (22, 27), (0, 2), (2, 5), (1, 2),
    #     (2, 4), (28, 41), (28, 39), (3, 6),
    #     (0, 6), (5, 6), (1, 6)
    # ]

    PAIRS_TO_RUN = list(itertools.combinations(range(n), 2))

    for i, j in PAIRS_TO_RUN:
        print(f"Comparing pair ({i}, {j})...")

        g0 = mol_to_rx_graph(mols[i])
        g1 = mol_to_rx_graph(mols[j])

        start = time.perf_counter()
        nodes = find_largest_common_subgraph(g0, g1)
        elapsed = time.perf_counter() - start

        timeout_flag = elapsed > timeout

        if nodes:
            submol = extract_subgraph_as_rdkit(mols[i], nodes)
            smarts = Chem.MolToSmarts(submol)
            num_atoms = submol.GetNumAtoms()
        else:
            smarts = ""
            num_atoms = 0

        results.append({
            "i": i,
            "j": j,
            "smarts": smarts,
            "num_atoms": num_atoms,
            "time": elapsed,
            "timeout": timeout_flag
        })


    with open(output_json, "w") as f:
        json.dump(results, f, indent=2)

    print(f"Saved results → {output_json}")


# ----------------------------
# Run
# ----------------------------
if __name__ == "__main__":
    benchmark_all_pairs("ligands_syk.sdf", "mcs_benchmark_results_full.json")
