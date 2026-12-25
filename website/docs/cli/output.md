---
sidebar_position: 3
---

# Output & Analysis

## Output Formats

### JSON (default)

Pretty-printed JSON with 2-space indentation:

```json
{
  "total_area": 18923.28,
  "atom_areas": [
    32.47,
    0.25,
    15.82
  ]
}
```

Use JSON for pipelines; `freesasa` and `rsa` are best-effort text formats for tools that expect FreeSASA/NACCESS output. JSON and JSONL hold only finite numbers: a result with an infinite or NaN area (for example from an input radius so large that the area overflows) is not written, and the command fails with `NonFiniteValue`.

### Compact JSON

Single-line JSON without whitespace:

```json
{"total_area":18923.28,"atom_areas":[32.47,0.25,15.82]}
```

### CSV

Basic CSV with atom index and area:

```csv
atom_index,area
0,32.470000
1,0.250000
2,15.820000
total,18923.280000
```

When the input of `calc` has residue information (PDB, mmCIF, BinaryCIF and SDF/MOL input), `calc` writes the rich CSV instead, with one row per atom:

```csv
chain,residue,resnum,insertion_code,atom_name,x,y,z,radius,area
A,MET,1,,N,27.340,24.430,2.614,1.650,49.097438
A,MET,1,,CA,26.266,25.413,2.842,1.870,16.124513
H,SER,10,A,CB,28.523,15.820,8.182,1.870,45.686121
,,,,,,,,,699.097218
```

<details><summary>The columns, and how to read them safely</summary>

| Column | Content |
|--------|---------|
| `chain` | Chain ID, in full (mmCIF chain IDs can be longer than four characters) |
| `residue` | Residue name |
| `resnum` | Residue number |
| `insertion_code` | Insertion code; empty for a residue without one. Residues `10`, `10A` and `10B` differ only in this column |
| `atom_name` | Atom name |
| `x`, `y`, `z` | Coordinates in Å |
| `radius` | Atom radius in Å |
| `area` | SASA of the atom in Å² |

The last row holds the total area, with every other column empty. Text fields follow RFC 4180: a field that contains a comma, a double quote or a line break is enclosed in double quotes, with inner double quotes doubled (the PDB chain ID `,` is written as `","`). Use a CSV parser rather than splitting at commas, and read columns by name: `insertion_code`, new after zsasa 0.9.1, moved `atom_name` and the columns after it one position to the right.

</details>

`batch --format=csv` always writes the basic `atom_index,area` CSV per input file, also for structure input.

### FreeSASA-Compatible Text (`calc --format=freesasa`)

A FreeSASA-style text summary, for workflows that expect FreeSASA's human-readable report:

```text
## zsasa FreeSASA-compatible output ##

PARAMETERS
algorithm    : Shrake & Rupley
classifier   : naccess
probe-radius : 1.40
Test-points  : 100
input        : structure.pdb

RESULTS (A^2)
Total   :   18923.28
```

### RSA Text (`calc --format=rsa`)

A residue table in the `.rsa` format of NACCESS, which FreeSASA writes too:

```text
REM  zsasa FreeSASA/NACCESS-compatible RSA
REM  Absolute and relative SASAs for structure.pdb
REM  Atomic radii and polar/non-polar classes: NACCESS
REM  Reference values for relative SASA: Tien et al. 2013
REM  Algorithm: Shrake & Rupley
REM  Probe-radius: 1.40
REM  Test-points: 100
REM RES _ NUM      All-atoms   Total-Side   Main-Chain    Non-polar    All polar
REM                ABS   REL    ABS   REL    ABS   REL    ABS   REL    ABS   REL
RES MET A   1   241.62 107.9 149.97   N/A  91.65   N/A 169.86   N/A  71.76   N/A
RES GLN A   2   232.62 103.4 156.88   N/A  75.74   N/A  99.54   N/A 133.07   N/A
RES SER H  10A  224.86 145.1  83.12   N/A 141.74   N/A 100.89   N/A 123.97   N/A
END  Absolute sums over single chains surface
CHAIN  1 A      474.2        306.9        167.4        269.4        204.8
CHAIN  2 H      224.9         83.1        141.7        100.9        124.0
END  Absolute sums over all chains
TOTAL           699.1        390.0        309.1        370.3        328.8
```

- The input needs chain, residue name, residue number and insertion code (PDB, mmCIF, ...; not JSON).
- One `RES` row per residue as defined under [Residue Identity](#residue-identity), one `CHAIN` row per chain ID.
- `REL` (percent) is given for the all-atom value of the 20 standard amino acids: the absolute value divided by the maximum SASA of [Tien et al. (2013)](#rsa-calculation---rsa), whatever the classifier. Every other relative value is `N/A`, FreeSASA's notation for a missing reference value.
- `Non-polar` and `All polar` split the area by the [atom classes](#polarnonpolar-summary---polar) of the active classifier, which differ between classifiers (see [Classifiers](../guide/classifiers.mdx#radii-reference-table)). `--polar` prints the same split for the whole structure.

#### RSA Column Layout

<details><summary>Column positions, for readers that go by position</summary>

Rows follow the fixed columns of NACCESS, so readers that take fields by position can read them (columns counted from 1):

| Row | Columns | Content |
|-----|---------|---------|
| `RES` | 1-3 | `RES` |
| | 5-7 | Residue name, right-justified |
| | 9 | Chain ID |
| | 10-13 | Residue number, right-justified |
| | 14 | Insertion code |
| | 16-80 | Five pairs of an absolute value (7 columns, 2 decimals) and a relative value (6 columns, 1 decimal): all atoms, side chain, main chain, non-polar, polar |
| `CHAIN` | 1-5 | `CHAIN` |
| | 6-8 | Number of the chain, right-justified |
| | 10 | Chain ID |
| | 12-21, 25-34, 38-47, 51-60, 64-73 | Absolute sums (10 columns, 1 decimal) in the order of the `RES` row |
| `TOTAL` | 1-5 | `TOTAL`, then the sums in the columns of the `CHAIN` row |

Chain ID, residue number and insertion code follow each other without a blank, as in a PDB file (`A1000B`), so read `RES` rows by column, not by splitting at blanks.

The columns hold a residue name of up to three characters, a one-character chain ID and insertion code, a residue number from `-999` to `9999`, absolute values up to `999.99` and relative values up to `999.9`; the first column of every value field is left blank to keep values apart. A wider label or value (a five-character residue name, a chain ID such as `AA`, a ligand with more than 1000 Å²) is written in full with a blank on each side, which shifts the rest of the row, and zsasa warns that columns may be misaligned. Use `--format=json` for robust machine-readable output.

:::note
Biopython's `Bio.PDB.NACCESS.process_rsa_data` reads these columns but converts
every relative value to a number, so it stops with `ValueError` at the first
`N/A`. This also happens with the RSA files of FreeSASA. Replace `   N/A` with
` -99.9` (the same width) before passing the lines to it.
:::

</details>

### Annotated mmCIF and PDB (`calc --format=cif`, `--format=pdb`)

These formats write the input structure back with the area of every atom in it, so the areas stay with the structure and a viewer can color by them. They follow FreeSASA's `--format=cif` (with `zsasa` in place of `FreeSASA` in the names) and its PDB output.

| | `--format=cif` (or `mmcif`) | `--format=pdb` |
|---|---|---|
| Input | mmCIF (`.cif`, `.mmcif`, also `.gz`/`.zst`) | PDB (`.pdb`, `.ent`, also `.gz`/`.zst`) |
| Default output file | `output.cif` | `output.pdb` |
| Area and radius | New `_atom_site.zsasa_value` (Å²) and `_atom_site.zsasa_radius` (Å) columns, three decimals | Radius in the occupancy column (55-60), area in the B-factor column (61-66), two decimals |
| Atoms not in the calculation | Kept, with `?` in both columns | Dropped |
| Calculation parameters | `_zsasa_parameters` and `_zsasa_results` categories | `REMARK 999 ZSASA` lines |

In both, the output is uncompressed text, and its file name must not end in `.gz` or `.zst`. Atoms outside the calculation are, with the defaults, hydrogens, HETATM records, water, models after the first and the alternate locations that `--altloc` did not select, and with `--chain` the other chains. A file that zsasa has already annotated can be read again: the earlier values and `zsasa` entries are replaced, so a second run with the same options gives the same file.

#### Annotated mmCIF {#annotated-mmcif-calc---formatcif}

```bash
zsasa calc --format=cif structure.cif structure_sasa.cif
```

Everything else in the input is copied unchanged. The two new columns go into the first `_atom_site` loop, and two categories are added at the end of the data block that holds it: `_zsasa_parameters` (`algorithm`, `classifier`, `probe_radius`, and `n_points` or `n_slices`) and the loop `_zsasa_results` with the total area, its polar and apolar parts by the classifier's atom classes (as in [`--polar`](#polarnonpolar-summary---polar)) and the area of each chain.

<details><summary>What the file looks like, and running it twice</summary>

```text
_atom_site.pdbx_PDB_model_num
_atom_site.zsasa_value
_atom_site.zsasa_radius
ATOM   1   N N   . MET A 1 1  ? 27.340 24.430 2.614  1.00 9.67  ? 1   MET A N   1 17.420 1.640
...
HETATM 660 O O   . HOH B 2 .  ? 37.667 43.421 17.000 0.50 33.32 ? 134 HOH A O   1 ? ?
...
_zsasa_parameters.algorithm shrake_rupley
_zsasa_parameters.classifier CCD
_zsasa_parameters.probe_radius 1.400
_zsasa_parameters.n_points 100
#
loop_
_zsasa_results.type
_zsasa_results.chain_id
_zsasa_results.surface_area
total . 4834.716
polar . 2515.821
apolar . 2318.895
chain A 4834.716
#
```

On a second run, earlier `_zsasa_*` categories in the block (and in the blocks before it) are removed before the new ones are written. The chain IDs in `_zsasa_results` are `label_asym_id`, or `auth_asym_id` with `--auth-chain`. The values are those of the JSON output, rounded; with `--model=all` every model is part of the calculation and has values. zsasa does not write FreeSASA's per-residue `_freeSASA_rsa` category; use `--format=rsa` for residue values.

</details>

#### Annotated PDB {#annotated-pdb-calc---formatpdb}

```bash
zsasa calc --format=pdb structure.pdb structure_sasa.pdb
```

<details><summary>What the file looks like, and which records are kept</summary>

```text
HEADER    CHROMOSOMAL PROTEIN                     02-JAN-87   1UBQ
REMARK 999 ZSASA: OCCUPANCY = RADIUS (A), B-FACTOR = SASA (A^2)
REMARK 999 ZSASA: ALGORITHM shrake_rupley, PROBE RADIUS 1.40, n_points 100
REMARK 999 ZSASA: CLASSIFIER CCD
REMARK 999 ZSASA: TOTAL AREA 4834.72
...
ATOM      1  N   MET A   1      27.340  24.430   2.614  1.64 17.42           N
ATOM      2  CA  MET A   1      26.266  25.413   2.842  1.88 16.22           C
```

A PDB record has no room for a missing value, so only the atoms of the calculation are written. With the ATOM and HETATM records of the others go their ANISOU, SIGATM and SIGUIJ records, MODEL blocks and TER records left without atoms, CONECT records that name a dropped atom, and the MASTER record, whose counts no longer hold. Every other record is copied unchanged. The `REMARK 999 ZSASA` lines go after the HEADER record (or at the top of a file without one). An area of 1000 Å² or more is written with one decimal to fit the six columns; one of 10,000 Å² or more stops the command with `ValueTooWide`.

</details>

The `freesasa`, `rsa`, `cif` and `pdb` formats are for `calc` only; `batch` writes `json`, `compact`, `csv` or `jsonl`.

### Trajectory Output (CSV)

The `traj` subcommand outputs CSV with per-frame total SASA:

```csv
frame,step,time,total_sasa
0,1,1.000,1840.88
1,2,2.000,1944.47
2,3,3.000,1848.46
...
```

## Analysis Features

### Per-Residue Aggregation (`--per-residue`)

Sums atom SASA per residue:

```
Per-residue SASA:
Chain  Res    Num       SASA  Atoms
----- ---- ------ ---------- ------
    A  MET      1     198.52     19
    A  LYS      2     142.31     22
    A  ALA      3      45.67      5
```

For mmCIF and BinaryCIF input, residue numbers are `label_seq_id` values by default and `auth_seq_id` values with `--auth-chain`; see [mmCIF Format](input.md#mmcif-format).

#### Residue Identity

The per-residue table, the [RSA text format](#rsa-text-calc---formatrsa) and the [JSONL residue map](../guide/batch.md#residue-maps-in-jsonl) use one definition of a residue, so they report the same residues with the same atoms and areas. Two atoms belong to the same residue when they are adjacent in the input and have the same

- chain ID (the full ID, also when it is longer than four characters),
- residue number,
- insertion code, and
- residue name.

A residue is therefore a run of consecutive atoms, and residues are listed in input order. Residues `10`, `10A` and `10B` are three residues, and so are `GLY 10` and `LYS 10` of one chain.

<details><summary>Split residues and multi-model files</summary>

- **Non-contiguous residues.** If the atoms of a residue are not contiguous in the input, each run is reported as its own entry with the same labels. The entries are not merged, because the residue map describes a residue as an atom range (`residue_atom_start`, `residue_atom_count`).
- **Multi-model files.** `calc` and `batch` read the first model (`calc --model=N` selects another). With `calc --model=all` every model is read superimposed, so every residue appears once per model. Each copy is its own entry, with the area that this copy has inside the superimposed structure; the copies are not summed. (When each model consists of a single residue, consecutive models continue the same run and are reported as one entry.)

</details>

### RSA Calculation (`--rsa`)

Calculates Relative Solvent Accessibility (RSA = SASA / MaxSASA).

The reference values are those of Tien et al. (2013).

<details><summary>MaxSASA of the 20 amino acids</summary>

| Residue | MaxSASA (Å²) | Residue | MaxSASA (Å²) |
|---------|-------------|---------|-------------|
| ALA | 129.0 | LEU | 201.0 |
| ARG | 274.0 | LYS | 236.0 |
| ASN | 195.0 | MET | 224.0 |
| ASP | 193.0 | PHE | 240.0 |
| CYS | 167.0 | PRO | 159.0 |
| GLN | 225.0 | SER | 155.0 |
| GLU | 223.0 | THR | 172.0 |
| GLY | 104.0 | TRP | 285.0 |
| HIS | 224.0 | TYR | 263.0 |
| ILE | 197.0 | VAL | 174.0 |

</details>

Output with RSA values (can exceed 1.0 for exposed terminal residues):

```
Per-residue SASA with RSA:
Chain  Res    Num       SASA    RSA  Atoms
----- ---- ------ ---------- ------ ------
    A  MET      1     198.52   0.89     19
    A  LYS      2     142.31   0.60     22
    A  ALA      3      45.67   0.35      5
```

### Polar/Nonpolar Summary (`--polar`)

Prints two summaries of the SASA, one by residue type and one by atom class. Automatically enables `--per-residue`.

```
Polar/Nonpolar SASA:
  Polar:       3478.56 Å² ( 72.1%) - 42 residues
  Nonpolar:    1344.73 Å² ( 27.9%) - 34 residues

Polar/Nonpolar SASA by atom class (classifier: NACCESS):
  Polar:       2353.88 Å² ( 48.8%) - 223 atoms
  Nonpolar:    2469.41 Å² ( 51.2%) - 379 atoms
```

**By residue type.** The first block adds up whole residues:

- **Polar**: ARG, ASN, ASP, GLN, GLU, HIS, LYS, SER, THR, TYR
- **Nonpolar**: ALA, CYS, PHE, GLY, ILE, LEU, MET, PRO, TRP, VAL
- **Unknown**: Non-standard residues (ligands, modified residues, etc.)

An `Unknown` line (`Unknown:  <area> Å² - <n> residues (excluded from %)`) is added only when the structure has non-standard residues with SASA; the percentages leave them out.

**By atom class.** The second block adds up atoms by the polarity class that the active classifier gives each of them, so it depends on `--classifier`: NACCESS classes sulfur as nonpolar where CCD, ProtOr and OONS class it as polar, and OONS classes carbonyl carbon as polar. An atom the classifier does not class (hydrogens, ligands outside its tables) is classed by element: N, O, P and S polar, everything else nonpolar; when there are any, a line `(<n> atoms without a class from the classifier are classed by element)` follows. The same atom classes give the `Non-polar` and `All polar` columns of the [RSA text format](#rsa-text-calc---formatrsa) (the last two values of its `TOTAL` row), the annotated mmCIF totals and the [JSONL polar split](../guide/batch.md#polar-split).

The two blocks answer different questions and do not agree: the carbon atoms of a polar residue count as polar in the first block and as nonpolar in the second.
