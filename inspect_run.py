"""Summarize an archived multi-model Vina PDBQT and its receptor."""

import argparse
import csv
import math
import sys
from pathlib import Path


def read_scores(pose_file):
    models = {}
    active = None
    for line in pose_file.read_text(encoding="ascii").splitlines():
        if line.startswith("MODEL "):
            number = int(line.split()[1])
            if active is not None or number in models:
                raise ValueError("Overlapping or repeated MODEL record")
            active = number
            models[number] = None
        elif line.startswith("REMARK VINA RESULT:"):
            if active is None or models[active] is not None:
                raise ValueError("Misplaced or duplicate score")
            score = float(line.split()[3])
            if not math.isfinite(score):
                raise ValueError("Non-finite score")
            models[active] = score
        elif line.startswith("ENDMDL"):
            if active is None or models[active] is None:
                raise ValueError("Missing model or score")
            active = None
    if active is not None or not models:
        raise ValueError("Incomplete pose archive")
    return models


def summarize(pose_file, receptor_file):
    models = read_scores(pose_file)
    chains = sorted({s[21] for s in receptor_file.read_text(encoding="ascii").splitlines()
                     if s.startswith("ATOM  ") and s[12:16].strip() == "CA"})
    if not chains or " " in chains:
        raise ValueError("Expected chain-labelled receptor C-alpha atoms")
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["model", "vina_score_kcal_mol", "receptor_chains"])
    for number, score in models.items():
        writer.writerow([number, f"{score:.3f}", "+".join(chains)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("poses", type=Path)
    parser.add_argument("receptor", type=Path)
    args = parser.parse_args()
    summarize(args.poses, args.receptor)
