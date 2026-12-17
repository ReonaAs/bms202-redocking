# BMS-202 redocking against the PD-L1 crystal structure

How closely does the top-ranked archived docking pose reproduce the position of BMS-202 in the experimental PD-L1 dimer? This structural bioinformatics case study grew out of BIO220 coursework at Xi’an Jiaotong-Liverpool University.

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

## What comes next

The original coursework produced SwissDock/Vina poses. This first release identifies the experimental ligand and verifies its atom count. The next analysis will align the receptor, establish atom correspondence with the archived rank-one ligand and compare the poses in that coordinate frame. The pose deviation remains to be calculated and checked for this release.

See [sources and contributions](SOURCES.md) for data credit and the origin of the comparison.
