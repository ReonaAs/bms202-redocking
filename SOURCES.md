# Sources and contributions

**Experimental data.** Zak and colleagues deposited the crystal structure of human PD-L1 with BMS-202. Their coordinates provide the experimental reference for this case study. [PDB deposition 5J89](https://doi.org/10.2210/pdb5J89/pdb) · [Primary paper, Zak et al., 2016](https://doi.org/10.18632/oncotarget.8730)

**Ligand selection.** The small molecule has component ID 6GX. The deposited legacy PDB file has copies at author chain B residue 201 and author chain C residue 201. This project selects the chain C copy to match the receptor used in the coursework. The reported atom count comes from reading the coordinate records for that single copy. [RCSB ligand entry](https://www.rcsb.org/ligand/6GX)

**Coursework.** The starting point was Keyi Zhao’s BIO220 structural bioinformatics coursework at Xi’an Jiaotong-Liverpool University. That work included a SwissDock/Vina redocking run and a visual comparison. The experimental structure is credited to its depositors.

**Portfolio adaptation, 17 December 2026.** The first release documents the reference selection and provides a Python check for it. Codex drafted the documentation and script and ran the check against the locally archived 5J89 deposition. The docking run predates this adaptation.

## Archived run audit, 18 December 2026

Codex assisted with parsing the saved SwissDock/Vina export and checking its receptor chain identifiers. The deposited results are derived scores. The input files below identify the local export by SHA-256.

- vina_dock.pdbqt — 121aff8fbb1004a95bc41b215fdc213ceda50f48eebd9a1c401272e8ebec4027
- system.pdbqt — dd396ecb2e87ad4d2e7fd4e6487c73488139f8008b2282509197b15b23305233

## Atom correspondence, 19 December 2026

The reference bond endpoints come from the RCSB Chemical Component Dictionary entry for 6GX. The prediction-side bond endpoints and orders were extracted from the archived SwissDock input smiles.sdf, matched to ligand.pdbqt serials and checked against model 1. Codex assisted with the extraction, graph comparison and reproducibility check. This audit uses explicit input bonds independently of the earlier coordinate-distance inference.
