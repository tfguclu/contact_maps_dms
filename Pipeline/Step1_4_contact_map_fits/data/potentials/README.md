# Residue–residue contact potentials (20×20, symmetric, order ARNDCQEGHILKMFPSTWYV)

Source: AAindex3 (Kawashima et al. 2008 *NAR* 36:D202), downloaded 2026-11-22 from
https://www.genome.jp/ftp/db/community/aaindex/aaindex3 (md5 497810c530c74fec7aa1c39ecaae59fa,
kept as `aaindex3.txt`). The lower triangles were parsed into full matrices. Values are exactly as
AAindex lists them; they were not checked against the original paper tables. The scale is irrelevant,
because a global λ is calibrated (PDZ3_PLAN Amendment 5); only relative values matter.

| File | AAindex | Paper | Reference state | Role |
|---|---|---|---|---|
| MIYS990106.csv | MIYS990106 | Miyazawa & Jernigan 1999 *Proteins* 34:49 | water (includes hydrophobic transfer) | primary |
| BETM990101.csv | BETM990101 | Betancourt & Thirumalai 1999 *Protein Sci* 8:361 | Thr as solvent proxy | sensitivity |
| MIYS990107.csv | MIYS990107 | Miyazawa & Jernigan 1999 | average buried residue (hydrophobicity removed) | sensitivity |

Negative = favourable contact.

- `RRCE20.csv`: Anishchenko, Kundrotas & Vakser 2018 (Biophys J 115:809), Potts-model residue-residue contact couplings J,
  RRCE20_7.8A_k5 (residue centroids, 7.8 A, sequence separation 5), copied from github.com/gjoni/iPot src/RRCE.cpp (J_ table);
  order ARNDCQEGHILKMFPSTWYV; negative = favourable. Fields h not included.
- `ZHAC000101..106.csv`: Zhang & Kim 2000 (PNAS 97:2550) environment-dependent contact energies from AAindex3
  (101 H-H, 102 H-S, 103 H-C, 104 S-S, 105 S-C, 106 C-C; rows = first state).
