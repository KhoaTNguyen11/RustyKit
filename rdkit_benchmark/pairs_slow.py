import json
from rdkit import Chem
from rdkit.Chem import Draw
from rdkit.Chem.Draw import rdMolDraw2D

RESULTS_JSON = "mcs_results_2.json"
SDF_FILE = "ligands_syk.sdf"
NUM_PAIRS = 20
OUT_DIR = "./rdkit"

# RESULTS_JSON = "/Users/khoanguyen/Desktop/Ding_Lab/RustyKit/rdkit_benchmark/mcs_benchmark_results.json"
# SDF_FILE = "rdkit_benchmark/ligands_syk.sdf"
# NUM_PAIRS = 20
# OUT_DIR = "./rustworks"


def mol_to_2d(mol):
    """Generate 2D coordinates safely."""
    mol = Chem.Mol(mol)
    Chem.Kekulize(mol, clearAromaticFlags=True)
    Chem.rdDepictor.Compute2DCoords(mol)
    return mol


def draw_triplet(m1, m_mcs, m2, legend_left, legend_mid, legend_right, out_file):
    """
    Create a 3-panel image:
       mol1 | MCS | mol2
    """
    draw_mols = [m1, m_mcs, m2]
    legends = [legend_left, legend_mid, legend_right]

    img = Draw.MolsToImage(
        draw_mols,
        molsPerRow=3,
        subImgSize=(280, 280),
        legends=legends,
    )

    img.save(out_file)


def main():
    # Load JSON results
    with open(RESULTS_JSON, "r") as f:
        data = json.load(f)

    valid = [d for d in data if d["time"] >= 0 and d["smarts"]]

    if not valid:
        print("No valid FMCS results.")
        return

    # Pick the 5 slowest pairs
    slowest = sorted(valid, key=lambda x: x["time"], reverse=True)[:(NUM_PAIRS - 1)]

    print(f"\n===== {NUM_PAIRS} Slowest FMCS Pairs =====")
    for entry in slowest:
        print(f"Pair ({entry['i']}, {entry['j']}) "
              f"time={entry['time']:.3f}s, atoms={entry['num_atoms']}")
    print("================================\n")

    # Load original molecules
    suppl = Chem.SDMolSupplier(SDF_FILE)
    mols = [m for m in suppl if m is not None]

    # Draw each slow pair + MCS
    for entry in slowest:
        i, j = entry["i"], entry["j"]

        mol1 = mol_to_2d(mols[i])
        mol2 = mol_to_2d(mols[j])

        # Convert MCS SMARTS → mol
        mcs = Chem.MolFromSmarts(entry["smarts"])
        mcs = mol_to_2d(mcs)

        out_name = f"{OUT_DIR}/slow_triplet_{i}_{j}.png"

        draw_triplet(
            mol1,
            mcs,
            mol2,
            legend_left=f"Mol {i}",
            legend_mid=f"MCS ({entry['num_atoms']} atoms)",
            legend_right=f"Mol {j}",
            out_file=out_name,
        )

        print(f"Saved: {out_name}")

    print("\nDone — all images written.\n")


if __name__ == "__main__":
    main()
