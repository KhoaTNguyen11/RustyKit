import time
import itertools
import json
from rdkit import Chem
from rdkit.Chem import rdFMCS
from concurrent.futures import ProcessPoolExecutor, as_completed
import multiprocessing

# Load molecules from SDF
suppl = Chem.SDMolSupplier("ligands_syk.sdf")
mols = [m for m in suppl if m is not None]  # filter out failed molecules
print(f"Loaded {len(mols)} molecules")

# Convert molecules to canonical SMILES for safe multiprocessing
smis = [Chem.MolToSmiles(m) for m in mols]
N = len(smis)

# Generate all unique pairs of indices and smiles
pairs = [(i, j, smis[i], smis[j]) for i in range(N) for j in range(i + 1, N)]

# Worker function (must be top-level for pickling)
def compute_mcs_pair(i, j, smi1, smi2, timeout=120):
    """
    Compute MCS for a pair of SMILES strings with a timeout.
    Returns a dictionary with indices, SMARTS, num_atoms, time, timeout flag.
    """
    m1 = Chem.MolFromSmiles(smi1)
    m2 = Chem.MolFromSmiles(smi2)
    
    try:
        # Start timing
        t0 = time.perf_counter()
        res = rdFMCS.FindMCS([m1, m2])
        t1 = time.perf_counter()

        return {
            "i": i,
            "j": j,
            "smarts": res.smartsString,
            "num_atoms": res.numAtoms,
            "time": t1 - t0,
            "timeout": False
        }
    except Exception as e:
        return {
            "i": i,
            "j": j,
            "smarts": None,
            "num_atoms": -1,
            "time": -1,
            "timeout": True,
            "error": str(e)
        }

def main():
    num_workers = multiprocessing.cpu_count()
    print(f"Running FMCS on {len(pairs)} pairs using {num_workers} workers")

    results_file = "mcs_results_2.json"

    # Open file in append mode
    with open(results_file, "w") as f_out:
        f_out.write("[\n")  # start JSON array

        with ProcessPoolExecutor(max_workers=num_workers) as executor:
            futures = {executor.submit(compute_mcs_pair, *p): p for p in pairs}
            first = True
            try:
                for future in as_completed(futures):
                    result = future.result()

                    # Save to file
                    if not first:
                        f_out.write(",\n")
                    else:
                        first = False
                    json.dump(result, f_out)

                    # Print progress
                    i, j = result["i"], result["j"]
                    if result["timeout"]:
                        print(f"Pair ({i},{j}): TIMEOUT")
                    else:
                        print(f"Pair ({i},{j}): atoms={result['num_atoms']}, time={result['time']:.3f}s")

            except KeyboardInterrupt:
                print("Interrupted by user! Saving partial results...")

        f_out.write("\n]\n")  # close JSON array

    print(f"Results saved to {results_file}")

if __name__ == "__main__":
    main()
