"""Check both published heavy-atom mappings against the RCSB 6GX bond list."""
import argparse
import csv
import json
from pathlib import Path


def read_table(name):
    with Path(__file__).with_name(name).open(encoding="ascii", newline="") as stream:
        return list(csv.DictReader(stream))


def check(component):
    if component["rcsb_id"] != "6GX":
        raise ValueError("Expected the 6GX chemical component.")
    atoms = read_table("atom_correspondence.csv")
    names = {row["reference_atom"] for row in atoms}
    if len(names) != 31 or len(atoms) != 31:
        raise ValueError("Expected 31 unique reference heavy atoms.")
    reference = set()
    for bond in component["chem_comp_bond"]:
        pair = bond["atom_id_1"], bond["atom_id_2"]
        if not any(name.startswith("H") for name in pair):
            reference.add(pair)
    if {name for pair in reference for name in pair} != names:
        raise ValueError("Reference atom names disagree with the chemical component.")
    bonds = {tuple(sorted((int(row["serial_a"]), int(row["serial_b"]))))
             for row in read_table("ligand_bonds.csv")}
    for column in ["model_1_serial", "alternative_serial"]:
        mapping = {row["reference_atom"]:int(row[column]) for row in atoms}
        projected = {tuple(sorted((mapping[a], mapping[b]))) for a,b in reference}
        if len(set(mapping.values())) != 31 or projected != bonds:
            raise ValueError(f"Connectivity mismatch in {column}.")
        print(f"{column}: 31 atoms and {len(bonds)} heavy-atom bonds matched")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("component_json", type=Path)
    args = parser.parse_args()
    check(json.loads(args.component_json.read_text(encoding="utf-8-sig")))
