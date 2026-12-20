"""Measure model 1 using the published atom mappings and a receptor-only fit."""
import argparse
import csv
from pathlib import Path

import numpy as np


def xyz(line):
    return [float(line[i:i + 8]) for i in (30, 38, 46)]


def receptor_ca(lines):
    return {s[21:27]: xyz(s) for s in lines if s.startswith("ATOM  ")
            and s[12:16].strip() == "CA" and s[21] in "CD" and s[16] in " A"}


def rms(delta):
    return np.sqrt(np.mean(np.sum(delta ** 2, axis=1)))


def measure(reference, receptor, poses, output):
    raw = reference.read_text(encoding="ascii").splitlines()
    exp_ca = receptor_ca(raw)
    run_ca = receptor_ca(receptor.read_text(encoding="ascii").splitlines())
    keys = sorted(run_ca)
    if len(keys) != 249 or not set(keys).issubset(exp_ca):
        raise ValueError("Expected 249 matched receptor C-alpha atoms from chains C and D.")
    a, b = (np.array([ca[k] for k in keys]) for ca in (run_ca, exp_ca))
    u, _, vt = np.linalg.svd((a-a.mean(0)).T @ (b-b.mean(0)))
    rotation = u @ np.diag([1, 1, np.sign(np.linalg.det(u @ vt))]) @ vt

    def align(points):
        return (points-a.mean(0)) @ rotation + b.mean(0)

    ref = {s[12:16].strip(): xyz(s) for s in raw if s.startswith("HETATM")
           and s[17:27] == "6GX C 201 " and s[16] == " "}
    records = poses.read_text(encoding="ascii").splitlines()
    if records[0].split() != ["MODEL", "1"]:
        raise ValueError("Expected model 1 at the start of the pose file.")
    pose = {int(s[6:11]): xyz(s) for s in records[:records.index("ENDMDL")]
            if s.startswith(("ATOM  ", "HETATM")) and s.split()[-1] not in ("H", "HD")}
    with Path(__file__).with_name("atom_correspondence.csv").open() as f:
        rows = list(csv.DictReader(f))
    if len(rows) != 31 or {row["reference_atom"] for row in rows} != set(ref):
        raise ValueError("Reference and mapping must cover the same 31 atoms.")
    r = np.array([ref[row["reference_atom"]] for row in rows])
    output.mkdir(parents=True, exist_ok=True)
    values = []
    distances = []
    for column in ("model_1_serial", "alternative_serial"):
        ids = [int(row[column]) for row in rows]
        if set(ids) != set(pose) or len(set(ids)) != len(rows):
            raise ValueError(f"Pose atom serials disagree with {column}.")
        delta = align(np.array([pose[n] for n in ids])) - r
        values.append(rms(delta))
        distances.append(np.linalg.norm(delta, axis=1))
    with (output/"pose_distances.csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["reference_atom", "model_1_distance_A", "alternative_distance_A"])
        for row, d1, d2 in zip(rows, *distances):
            writer.writerow([row["reference_atom"], f"{d1:.6f}", f"{d2:.6f}"])
    with (output/"pose_rmsd.csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["model","receptor_ca_pairs","receptor_rmsd_A","ligand_heavy_atoms",
                         "model_1_serial_rmsd_A","alternative_serial_rmsd_A"])
        writer.writerow([1,len(keys),f"{rms(align(a)-b):.5f}",len(rows),*(f"{v:.4f}" for v in values)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("reference", "receptor", "poses", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    measure(args.reference, args.receptor, args.poses, args.output)
