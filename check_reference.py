"""Check the reference ligand in the legacy PDB-format 5J89 deposition."""

import argparse
from collections import Counter
from pathlib import Path


def check_reference(path):
    elements = Counter()
    atoms = set()
    with path.open(encoding="ascii") as coordinates:
        header = coordinates.readline()
        if not header.startswith("HEADER") or header[62:66].upper() != "5J89":
            raise ValueError("Expected an uncompressed legacy PDB file with entry ID 5J89.")
        for line in coordinates:
            if line[:6] != "HETATM" or line[17:20] != "6GX":
                continue
            if line[21:27] != "C 201 ":
                continue
            element = line[76:78].strip()
            if element in {"H", "D"}:
                continue
            name = line[12:16].strip()
            if name in atoms or line[16] != " ":
                raise ValueError(f"Ambiguous coordinate for ligand atom {name}.")
            atoms.add(name)
            elements[element] += 1
    expected = {"C": 25, "N": 3, "O": 3}
    if elements != expected:
        raise ValueError(f"Expected {expected} for 6GX C 201. Observed {dict(elements)}.")
    return elements


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdb", type=Path, help="Path to the uncompressed 5J89.pdb file")
    args = parser.parse_args()
    try:
        counts = check_reference(args.pdb)
    except (OSError, ValueError) as error:
        parser.exit(1, f"Reference check failed: {error}\n")
    print("5J89 | 6GX | author chain C | residue 201")
    print(f"Heavy atoms: {sum(counts.values())} (C={counts['C']}, N={counts['N']}, O={counts['O']})")
