# BMS-202 redocking against the PD-L1 crystal structure

How closely does the top-ranked archived docking pose reproduce the position of BMS-202 in the experimental PD-L1 dimer? This structural bioinformatics case study grew out of BIO220 coursework at Xi’an Jiaotong-Liverpool University.

**Result.** After aligning the receptor, the 31 ligand heavy atoms differ from the crystal pose by **3.85 Å RMSD** under the lower-deviation mapping. The largest displacement is at C12 (**10.79 Å**). [Pose overlay](results/pose_overlay.png) · [Numerical results](results/pose_rmsd.csv) · [Data sources and contributions](SOURCES.md)

**Quick check from a fresh clone.** Run `python check_results.py` from the repository directory. Python 3 alone can verify both RMSDs from the published atom distances (3.8453 and 3.9420 Å). This checks the reported arithmetic. Regenerating the distances and figure from coordinates additionally requires the archived docking files described below.

## Start with the experimental reference

The crystal entry contains two copies of ligand 6GX. Selecting both would mix coordinates from two distinct binding sites. The coursework comparison used PD-L1 receptor chains C and D and the ligand on chain C. These are **author chain identifiers** in the legacy PDB file. [RCSB PDB entry 5J89](https://www.rcsb.org/structure/5J89)

| Reference item | Selection for this case |
| --- | --- |
| Experimental structure | 5J89, X-ray diffraction, 2.20 Å resolution |
| Receptor | Human PD-L1, author chains C and D |
| Reference ligand | 6GX, author chain C, residue 201 |
| Expected heavy atoms in this copy | 31 (25 carbon, 3 nitrogen, 3 oxygen) |

## Reproduce the first check

Download the [uncompressed 5J89 PDB file](https://files.rcsb.org/download/5J89.pdb). With Python 3, run the following from the repository directory. The script uses only the standard library.

```sh
python check_reference.py 5J89.pdb
```

Expected output for the deposited file:

```text
5J89 | 6GX | author chain C | residue 201
Heavy atoms: 31 (C=25, N=3, O=3)
```

## Inspect the archived predictions

The historical SwissDock/Vina output contains 17 models against PD-L1 chains C and D. Model 1 has the lowest reported Vina score (−10.802 kcal/mol). This is the scoring function's ranking; pose agreement requires a separate coordinate comparison. See the [17-model score table](archived_scores.csv).

With the two original SwissDock output files, regenerate the table from the numbered MODEL blocks and receptor C-alpha records:

```sh
python inspect_run.py vina_dock.pdbqt system.pdbqt
```

The original coursework archive is kept locally. Readers can inspect the derived table directly or use the parser with their own compatible files. Archive fingerprints and provenance are recorded in [SOURCES.md](SOURCES.md).

## Which ligand atoms correspond?

Two assignments preserve the element identities and all 33 heavy-atom bonds. The [atom table](atom_correspondence.csv) lists both assignments for all 31 experimental atoms. The [bond table](ligand_bonds.csv) comes from the archived input SDF. To link its indices to model 1, each SDF heavy atom was matched by element and input coordinates (within 0.002 Å) to a unique atom in the prepared ligand PDBQT. Model 1 retains those serials and elements.

Save the [6GX chemical component JSON](https://data.rcsb.org/rest/v1/core/chemcomp/6GX) as `6GX.json`, then check that both assignments preserve its heavy-atom connectivity:

```sh
python check_correspondence.py 6GX.json
```

The check compares bond endpoints. The SDF bond-order column is included for inspection; aromatic bond-order conventions are outside this check.

## How far is model 1 from the experimental pose?

The smaller heavy-atom RMSD is **3.8453 Å**. The alternative mapping gives **3.9420 Å**. Both use the same 31 ligand atoms and the same rigid fit of 249 receptor C-alpha pairs on chains C and D (receptor RMSD 0.00000 Å to the reported precision). The ligand follows the receptor transformation without a separate ligand fit. These measurements describe model 1 of this archived run.

![Experimental and predicted BMS-202 poses projected onto a common plane, with the two positions of atom C12 circled](results/pose_overlay.png)

The overlay uses the lower-RMSD mapping and a shared projection onto the crystal ligand’s first two principal axes. The circled positions mark C12, the heavy atom with the largest 3D displacement (10.79 Å). The dotted line shows its projected displacement; the values beneath the plot use all three dimensions.

The [summary](results/pose_rmsd.csv) labels the two RMSDs by their columns in the atom correspondence table. To check either value from the [per-atom distances](results/pose_distances.csv), square the 31 distances in that column, take their mean, then take the square root.

To regenerate both tables from the experimental PDB and the archived receptor and pose files, run with Python and NumPy:

```sh
python measure_pose.py 5J89.pdb system.pdbqt vina_dock.pdbqt results
```

With Matplotlib installed, append `--plot` to the command to regenerate the overlay from the same aligned coordinates.

## Interpretation and reproduction

The top score identifies which of the 17 archived models Vina ranked first. The aligned distances show a localized deviation at C12. This single ligand–receptor case supports a comparison with one crystal structure; evaluating docking accuracy across targets or estimating experimental affinity would require separate evidence.

On 23 December 2026, the checks were run from a clean checkout using Python 3.13.1, NumPy 2.5.0 and Matplotlib 3.11.0. The public tables support the quick check above. For the coordinate-level check, local archive copies of the two inputs listed in SOURCES.md were used alongside 5J89. The run reproduced the score table, both distance summaries and the overlay.

See [sources and contributions](SOURCES.md) for data credit and the origin of the comparison.
