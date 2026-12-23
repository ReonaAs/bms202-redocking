"""Recalculate the two RMSDs from the published per-atom distances."""
import csv
import math
from pathlib import Path


def rows(path):
    with path.open(encoding="ascii", newline="") as source:
        return list(csv.DictReader(source))


if __name__ == "__main__":
    root = Path(__file__).resolve().parent
    atoms = rows(root / "results/pose_distances.csv")
    summary, = rows(root / "results/pose_rmsd.csv")
    names = {row["reference_atom"] for row in rows(root / "atom_correspondence.csv")}
    if len(atoms) != len(names) or len(names) != int(summary["ligand_heavy_atoms"]) or {
        atom["reference_atom"] for atom in atoms
    } != names:
        raise ValueError("Distance table and atom mapping disagree.")
    for column in ("model_1", "alternative"):
        distances = [float(atom[column + "_distance_A"]) for atom in atoms]
        if not all(math.isfinite(d) and d >= 0 for d in distances):
            raise ValueError("Expected finite non-negative distances.")
        value = math.sqrt(math.fsum(d*d for d in distances) / len(distances))
        if f"{value:.4f}" != summary[column + "_serial_rmsd_A"]:
            raise ValueError(f"Published RMSD disagrees with distances for {column}.")
        print(f"{column}: {len(atoms)} heavy atoms, RMSD {value:.4f} A")
