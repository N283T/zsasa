---
sidebar_position: 2
---

# Batch Processing

Batch mode calculates SASA for every structure file in a directory with the same settings.

## Basic Directory Batch

```bash
zsasa batch structures/ results/
```

This reads every supported file in `structures/` (`.pdb`, `.ent`, `.cif`, `.mmcif`, `.bcif`, `.json`, `.sdf`, `.mol` and their `.gz`/`.zst` variants; see [Input Formats](../cli/input.md)) and writes one output per file to `results/`, named after the input stem.

Common options:

```bash
zsasa batch structures/ results/ --threads=8 --format=json
zsasa batch structures/ --format=jsonl --output=results.jsonl
zsasa batch structures/ results/ --classifier=ccd --ccd=components.zsdc
```

`1ubq.pdb` and `1ubq.cif.gz` would both write `results/1ubq.json`. When two inputs would share an output file, batch mode lists them and stops before processing anything:

```text
Error: 1 output name is shared by more than one input:
  1ubq.json <- 1ubq.cif.gz, 1ubq.pdb
```

<details><summary>Names that differ only in case</summary>

Names are compared ignoring ASCII case, because names that differ only in case are one file on the default macOS and Windows filesystems; `PROT.pdb` and `prot.cif.gz` are rejected on every platform:

```text
Error: 1 output name is shared by more than one input:
  PROT.json <- PROT.pdb, prot.cif.gz (the output names differ only in case)
```

</details>

Split those inputs into separate directories, or use JSONL output, which keeps one record per input.

### SDF and MOL Output Names

An SDF or MOL file gives one result per molecule. The molecule's name, made of the file stem and the title, is its `filename` in JSONL rows and `process_directory()` results, and names its output file. The stem is the file name without `.sdf` or `.mol` (and `.gz` or `.zst`).

| Molecule | Name |
|----------|------|
| Has a title | `stem_title` |
| Title is blank | `stem_N`, where `N` is the position of the molecule in the file, starting at 1 |
| Shares that name with other molecules of the file | `stem_title_N` for each of them |

<details><summary>Examples, unusual titles and collisions</summary>

| File and titles | Names |
|-----------------|-------|
| `dup.sdf`: `ethanol`, `ethanol` | `dup_ethanol_1`, `dup_ethanol_2` |
| `c.sdf`: `x`, `x`, `x_2` (a name with `_N` that is still taken gets `_N` again) | `c_x_1`, `c_x_2_2`, `c_x_2` |
| `c.sdf`: `Ethanol`, `ethanol` (names that would be one file count as shared) | `c_Ethanol_1`, `c_ethanol_2` |
| `lig.v2.sdf`: `v1.5` (dots are kept) | `lig.v2_v1.5`, written to `lig.v2_v1.5.json` |
| `lig.sdf`: `a/b` | `filename` `lig_a/b`, written to `lig_a_b.json` |

A molecule whose name is not shared keeps the plain `stem_title` or `stem_N`. In the output file name, characters that cannot be part of one are replaced by `_` (`/`, `\` and control characters everywhere, `< > : " | ? *` on Windows), so no title can write outside the output directory; the `filename` in JSONL rows and API results keeps the title as written.

Molecules take part in the collision check under their own names: `lig.sdf` and `lig.mol` can be processed together if their molecules have different names, while an unnamed first molecule in `lig.sdf` collides with `lig_1.pdb`:

```text
Error: 1 output name is shared by more than one input:
  lig_1.json <- lig.sdf (molecule 1), lig_1.pdb
```

</details>

## JSONL for Large Runs

For large data sets, prefer JSONL: one line per structure, easy to stream, concatenate and filter.

```bash
zsasa batch structures/ --format=jsonl --output=results.jsonl
```

The output path names the JSONL file, as `-o`/`--output` or as the second positional argument; with both, `--output` wins, and with neither the rows go to standard output. Rows are written in completion order, not input order. A success row has `status: "ok"`:

```json
{"status":"ok","filename":"1ubq.pdb","total_area":4834.716264864688,"atom_areas":[17.420005600449258,16.223284994102602]}
```

A failed input gets a `status: "err"` row, in addition to the [report on standard error](#failed-inputs):

```json
{"status":"err","filename":"bad.pdb","error":"read/parse failed: NoAtomsFound"}
```

`--jsonl-decimals=N` rounds every floating-point value (`total_area`, `atom_areas`, residue arrays, BSA values) to make the file smaller; without it values keep full precision. A workflow can also leave out bulky fields or write a metadata sidecar with [`[output.jsonl]`](workflows.md#jsonl-output-options).

## Failed Inputs and Exit Status {#failed-inputs}

A batch run does not stop at an input it cannot read, parse, classify or calculate. It carries on and lists the failed inputs on standard error at the end:

```text
2 of 40 inputs failed:
  bad.pdb: read/parse failed: NoAtomsFound
  empty.cif: read/parse failed: NoAtomSiteLoop
```

<details><summary>What is listed, and the exit status</summary>

- The report is printed also with `-q`/`--quiet`, which hides progress and the summary, not errors (a quiet run without failures prints nothing). Without `--quiet` it follows the `Batch Results` block.
- At most 20 inputs are listed; a last line counts the rest and, for JSONL output, names the file: `... and 131 more (every failure is a "status":"err" row in results.jsonl)`.
- A failed input has no per-file output, and a `status: "err"` row in JSONL output.
- Failed inputs do not change the exit status: a run that got through its input directory exits with 0, so scripts should check standard error or the `status` of the rows. Exit status 1 means the run itself failed: a missing input directory, inputs that [share an output name](#basic-directory-batch), an output that cannot be created, or invalid options.

</details>

[Workflows](workflows.md#failures) report failed inputs per job in the same form, and exit with status 1 when a whole job could not run.

## Thread Count for Large File Sets

`zsasa batch` uses the detected CPU count by default. A large directory of small files can spend much of its time waiting on opening and reading files; then `--threads=N` above the CPU count keeps more files in flight:

```bash
zsasa batch structures/ results.jsonl \
  --format=jsonl \
  --threads=40 \
  --precision=f32 \
  --bitmask=filter
```

This can help on fast local SSDs; the best value depends on the machine and the data. More threads use more memory and stop helping once storage or the CPU is saturated.

### File Scanners on macOS

Security software that scans files on access checks every input inside `open()`, and on files it has not scanned yet that wait can be longer than the SASA calculation. macOS also holds back lower-priority disk I/O, the scanner's reads included, while a normal-priority process reads, so the batch slows down the scan it waits for. `--passive-io` runs the batch with a passive disk I/O policy (`IOPOL_PASSIVE`): its reads keep their priority and no longer delay other I/O on the disk.

```bash
zsasa batch structures/ results.jsonl \
  --format=jsonl \
  --passive-io
```

It is off by default, does nothing on other systems and does not change results; `taskpolicy -d passive zsasa batch ...` does the same, also for other tools. Try it when a first run over a large directory keeps few cores busy. A second run over the same files can be much faster without it, because the scanner remembers for a while which files it has checked.

## Experimental AlphaFold mmCIF Fast Parser

`--af-model-fast` turns on an experimental parser for AlphaFold-like mmCIF files with simple, consecutive `_atom_site` `ATOM` rows:

```bash
zsasa batch afdb/ results.jsonl \
  --format=jsonl \
  --af-model-fast
```

<details><summary>When it falls back, and how files are read</summary>

- It keeps chain, residue, atom, element and residue-number metadata, multiple chains included.
- It falls back to the generic parser for other layouts, alternate locations, multiple models, hydrogens and extended chain IDs. Malformed coordinates and I/O errors are reported, not hidden by the fallback.
- Chain filters, `--auth-chain`, `--altloc`, `--include-hydrogens` and `--include-hetatm` use the generic parser directly: the fast parser reads only the leading `ATOM` rows, which are all the atoms only while HETATM records are excluded.

A batch reads each input file into memory with one read (`--input-io=auto`, the default, or `read`). `--input-io=mmap` maps the files instead, the default up to 0.10.1 for everything but the AF fast path. The two are equally fast on sets that fit in memory; on larger sets mapping was slower in our measurements, because its page faults wait for memory once the file cache has filled it.

`--timing --profile-stages` adds machine-readable lines with the total read/parse, classifier and JSONL write times of the batch.

</details>

## Experimental Adaptive Bitmask SR

`--adaptive-sr` runs a coarse bitmask pass for every atom and recomputes only the atoms of intermediate exposure with more test points:

```bash
zsasa batch structures/ results/ \
  --bitmask=table \
  --adaptive-sr \
  --coarse-points=64 \
  --fine-points=256 \
  --adaptive-low=0.10 \
  --adaptive-high=0.90
```

It is available for `zsasa batch` only and requires `--bitmask=table` and `--algorithm=sr`. The output schema is unchanged; compare against fixed fine-point bitmask runs when validating a new data set.

## Residue Maps in JSONL

Add `--residue-map` to include compact residue-level arrays in each JSONL row:

```bash
zsasa batch structures/ \
  --format=jsonl \
  --output=results.jsonl \
  --residue-map
```

This adds `residue_chain`, `residue_name`, `residue_number`, `residue_insertion_code`, `residue_atom_start`, `residue_atom_count` and `residue_sasa`. A residue is a run of consecutive atoms with the same chain ID, residue number, insertion code and name, as in the per-residue table and RSA text of `calc`; see [Residue Identity](../cli/output.md#residue-identity). Without `--residue-map` and `--polar`, rows hold only `status`, `filename`, `total_area` and `atom_areas`.

## Polar/Apolar Split in JSONL {#polar-split}

Add `--polar` (or `polar = true` under `[calculation]` in a workflow) to split each area into its polar and apolar parts:

```bash
zsasa batch structures/ \
  --format=jsonl \
  --output=results.jsonl \
  --polar
```

```json
{"status":"ok","filename":"1ubq.pdb","total_area":4834.716264864688,"polar_area":2515.8212382307715,"apolar_area":2318.8950266339166,"atom_areas":[...]}
```

`polar_area` and `apolar_area` follow `total_area` and add up to it. Atoms are classed as in [`calc --polar`](../cli/output.md#polarnonpolar-summary---polar), by the active classifier's polarity classes (so the split depends on `--classifier`) and by element where the classifier has none. Chain-map rows get the same two fields, and a [BSA analysis](workflows.md#bsa-analysis) row gets the split of each of its areas. `--polar` needs JSONL output; with another format `batch` stops with an error.

## Chain Filters

For a single non-workflow batch job, use `--chain` or `--auth-chain`:

```bash
zsasa batch structures/ results/ --chain=A
zsasa batch structures/ results/ --auth-chain --chain=A
```

`--chain` matches label (asym) chain IDs; with `--auth-chain` it matches the author chain IDs of mmCIF input, and residue numbers are `auth_seq_id` too. For named runs such as chain A, chain B and the AB complex, use [workflow jobs](workflows.md); when the chains differ by file, use a [`chain_map`](workflows.md#per-file-chain-maps), which can also calculate several chain sets per file from one parsed structure.

## When to Use Workflow Files

Use a [workflow file](workflows.md) for settings checked into a project, several named jobs (each with its own chains) in one run, or a custom classifier in batch.

## Reference

- [CLI Commands](../cli/commands.md)
- [Input Formats](../cli/input.md)
- [Output Formats](../cli/output.md)
