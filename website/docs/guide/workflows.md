---
sidebar_position: 3
---

# Workflow Files

A workflow file keeps the input, output, calculation and classifier settings of a run in one TOML file. Use one when command lines get long, when you need named batch jobs, or when the settings should be committed with an analysis.

## Commands

```bash
zsasa calc --workflow sasa.toml
zsasa batch --workflow bsa.toml
```

`batch --manifest` is a compatibility alias for `--workflow` that also reads the older [flat-root manifest layout](#legacy-flat-root-manifests); use `--workflow` in new scripts.

Every key is listed in the [Key Reference](#key-reference). A file is written for one command: a key that command does not read is an error or a warning, never ignored silently (see [Keys a Command Does Not Read](#unused-keys)).

## Calc Workflow Example

```toml
version = 1
kind = "workflow"

[input]
path = "structure.cif"

[output]
path = "sasa.json"
format = "json"

[calculation]
algorithm = "sr"
rsa = true
n_points = 100
probe_radius = 1.4
threads = 0

[classifier]
type = "ccd"
ccd = "components.zsdc"
```

Run it with:

```bash
zsasa calc --workflow sasa.toml
```

## Batch Workflow Example

Batch workflows contain one or more named `[[jobs]]` entries:

```toml
version = 1
kind = "workflow"

[input]
dir = "structures"

[output]
dir = "results"
format = "jsonl"

[output.jsonl]
decimals = 3
atom_areas = false
total_area = true
metadata = "sidecar"

[calculation]
algorithm = "sr"
residue_map = true
n_points = 100
threads = 8

[classifier]
type = "custom"
config = "my_classifier.toml"

[[jobs]]
name = "chain_a"
chains = ["A"]

[[jobs]]
name = "chain_b"
chains = ["B"]

[[jobs]]
name = "complex_ab"
chains = ["A", "B"]
```

Run it with:

```bash
zsasa batch --workflow bsa.toml
```

List only the jobs you want. For PDB, JSON and unfiltered mmCIF/BinaryCIF input, zsasa parses each structure once and calculates every job's chain selection from it. SDF input, per-job `auth_chain` changes and mmCIF/BinaryCIF workflows with chain filters run job by job instead, so that chain selection matches the parser exactly.

## Alternate Locations {#alternate-locations}

Set `altloc` under `[calculation]` to choose which alternate locations are used. It takes the values of the `--altloc` option: `"auto"` (the default), `"none"`, `"all"`, `"highest-occupancy"`, or one altloc ID such as `"B"`.

```toml
[calculation]
altloc = "highest-occupancy"
```

It applies to `calc --workflow` and to every batch workflow (jobs, chain maps and BSA analysis). `--altloc` on the command line takes precedence, and any other value is rejected when the file is read. The modes are described in [Alternate Locations](../cli/input.md#alternate-locations).

## Per-file Chain Maps

Use a chain map when each structure needs a different chain selection. Set
`chain_map` on a workflow job instead of `chains`:

```toml
version = 1
kind = "workflow"

[input]
dir = "structures"

[output]
dir = "results"
format = "jsonl"

[[jobs]]
name = "selected_complexes"
chain_map = "chains.csv"
```

The map has one row per requested selection, with these columns:

| Column | Required | Meaning |
|--------|----------|---------|
| `filename` | yes | Basename of an input file, matching it exactly, compression extension included |
| `chains` | yes | Comma-separated chain set, calculated together as one complex |
| `id` | when a filename appears more than once | Output ID, unique across the whole map. Without it the ID is the filename (one result per structure) |
| `asym_id_type` | no | `label` (default) or `auth`; the same for every row of one file |

```csv
filename,id,chains,asym_id_type
1111.cif,a,A,label
1111.cif,bc,"B,C",label
1111.cif,abc,"A,B,C",label
2222.cif,a_2222,X,label
2222.cif,b_2222,Y,label
2222.cif,complex_2222,"X,Y",label
```

A row with `A,C` gives the SASA of the A+C complex, in which the two chains occlude each other, not of A and C separately. The first three rows above give SASA(A), SASA(B+C) and SASA(A+B+C); a chain map does not calculate ΔSASA or BSA, so derive those downstream (or use a [BSA analysis](#bsa-analysis)).

<details><summary>The same map as JSON</summary>

```json
[
  {"filename": "1111.cif", "id": "a", "chains": ["A"], "asym_id_type": "label"},
  {"filename": "1111.cif", "id": "bc", "chains": ["B", "C"], "asym_id_type": "label"},
  {"filename": "1111.cif", "id": "abc", "chains": ["A", "B", "C"], "asym_id_type": "label"}
]
```

</details>

Keep a JSON map outside the input directory, where `.json` would be read as a structure. Chain maps work with PDB, mmCIF and BinaryCIF input, not with JSON atom arrays or SDF molecules. These are rejected: missing or duplicate IDs, mixed `asym_id_type` values for one file, empty chain lists, and a job with both `chains` and `chain_map`. Every input file needs a map entry; one without is written as a failed result.

For mmCIF and BinaryCIF, `label` matches `_atom_site.label_asym_id` and `auth` matches `_atom_site.auth_asym_id`; PDB has one chain-ID field, which both select. The choice also sets the residue numbers of residue- and atom-level output: `label_seq_id` with `label` (`auth_seq_id` for waters and ligands, which have no `label_seq_id`), `auth_seq_id` with `auth`.

<details><summary>How a map runs: threads, order and progress</summary>

- Each file is read, decompressed, parsed and classified once, and all its selections are calculated from that. Chain sets are compared as sets: `["B", "C"]` and `["C", "B"]` share one calculation and still give two rows, each with its own ID and chain order.
- `threads` sets the number of concurrent file workers. With more than one worker, each SASA calculation uses one thread, so threads are not nested; with one file, its calculations get all the threads.
- Files with more selections start first (filename order breaks ties), without reading any file to decide. Once every file is claimed, idle workers help with the selections of files still running, so one large assembly with thousands of selections does not finish on a single core. A worker holds at most one parsed structure at a time. Generic batch scans, BSA workflows and one-row-per-file maps keep their usual order.
- Progress advances once per file, after all its selections finish.
- Rows are written as selections finish: the rows of one chain set come out together, but other rows can appear in any order, so join on `filename` and `id` rather than on row order.

</details>

**Output.** A map with several selections per file requires JSONL output (and `total_area = true`). Each selection gives one complete success or error row:

```json
{"status":"ok","filename":"1111.cif","id":"bc","chains":["B","C"],"total_area":1234.5,"atom_areas":[12.3,0]}
{"status":"err","filename":"1111.cif","id":"missing","chains":["Z"],"error":"selected chain not found: Z"}
```

Success rows always have `filename`, `id`, `chains` and `total_area`; `atom_areas` follows `[output.jsonl].atom_areas` and residue arrays follow `[calculation].residue_map`. A missing map row, input file or chain, or a failed calculation, gives an error row for that selection only; the other selections of the file are kept.

To join atoms across selections, add identity arrays to the atom areas:

```toml
[output.jsonl]
atom_areas = true
atom_identity = true
```

This adds `source_atom_index`, `atom_chain`, `atom_residue_name`, `atom_residue_number`, `atom_insertion_code`, `atom_name` and `atom_element`, parallel to `atom_areas`. `source_atom_index` is the zero-based index in the source structure after the model, alternate-location, hydrogen and HETATM filters, so it lines up the atoms of the A, B+C and A+B+C rows of one file and settings. `atom_element` allows a polar/apolar split downstream. `atom_identity` works only for `chain_map` jobs and requires `atom_areas = true`.

## BSA / ΔSASA Analysis {#bsa-analysis}

A batch workflow can also write one JSONL file for a two-partner interface:

```toml
version = 1
kind = "workflow"

[input]
dir = "structures"

[output]
dir = "results"
format = "jsonl"

[calculation]
algorithm = "sr"
n_points = 100
threads = 8

[classifier]
type = "ccd"

[analysis]
type = "bsa"
name = "interface_ab"
partner_a = ["A"]
partner_b = ["B"]
level = "residue"
```

```bash
zsasa batch --workflow bsa.toml
```

This writes `results/interface_ab.jsonl`. zsasa calculates partner A, partner B and the complex, and reports:

```text
delta_sasa_total = sasa_partner_a + sasa_partner_b - sasa_complex
bsa = delta_sasa_total / 2
```

ΔSASA and BSA are separate fields: `delta_sasa_total`, `residue_delta_sasa` and `atom_delta_sasa` are not halved, and `bsa` is the buried surface area after the factor 1/2.

### Interface maps

When the partners differ by structure, replace `partner_a` and `partner_b` with a `chain_map` (the two are mutually exclusive):

```toml
[analysis]
type = "bsa"
name = "interfaces"
chain_map = "interfaces.csv"
level = "residue"
```

Each partner is a comma-separated chain set:

```csv
filename,id,partner_a,partner_b,asym_id_type
1abc.cif,interaction-001,"A,B","C,D",auth
1abc.cif,interaction-002,E,"C,D",auth
2xyz.cif,interaction-003,A,"B,C",label
```

<details><summary>The same map as JSON</summary>

```json
[
  {
    "filename": "1abc.cif",
    "id": "interaction-001",
    "partner_a": ["A", "B"],
    "partner_b": ["C", "D"],
    "asym_id_type": "auth"
  },
  {
    "filename": "1abc.cif",
    "id": "interaction-002",
    "partner_a": ["E"],
    "partner_b": ["C", "D"],
    "asym_id_type": "auth"
  }
]
```

</details>

For the first row zsasa calculates A+B, C+D and A+B+C+D, so `delta_sasa_total = sasa(A+B) + sasa(C+D) - sasa(A+B+C+D)`. `id` and `asym_id_type` follow the rules of [chain maps](#per-file-chain-maps): `id` is required when a file has several rows and is unique across the map, a one-row-per-file map may omit it (the ID is then the filename, as for fixed `partner_a`/`partner_b`), and `asym_id_type` defaults to `label` and is the same for all rows of a file, which can differ from file to file.

### Output and progress

- One row per interface. A success row has `status = "ok"` and its `id`. An invalid chain selection, a read, parse, classification or calculation failure, or a map row whose file is missing gives a `status = "err"` row with the same `filename` and `id`; an input file without a map entry gives an error row with its filename as the ID.
<details><summary>Row order, threads and the progress bar</summary>

- Rows of different files are written in completion order, each row whole; within a file they follow the map order.
- `threads` (or `--threads=N`) sets the number of files processed at once, and an explicit value may exceed the CPU count for I/O-bound data sets. With several workers, each SASA calculation uses one thread and the interfaces of a file run one after another on the same parsed input; with one file or one worker, the calculations of that file get all the threads.
- Progress advances once per file after all its interfaces finish, also for a file that fails. `quiet = true` or `--quiet` hides it. The progress bar needs standard error to be a terminal: redirecting standard error (also `2>&1 | tee`) turns it off, while piping standard output alone leaves it on the terminal, not in `tee`.

</details>

### Fields

| `level` | Fields |
|---------|--------|
| `"total"` (default) | `sasa_partner_a`, `sasa_partner_b`, `sasa_complex`, `delta_sasa_total`, `bsa` |
| `"residue"` | Also parallel residue arrays: `residue_partner`, residue identity, `residue_sasa_isolated`, `residue_sasa_complex`, `residue_delta_sasa` |

The schema has no `total_area` or `atom_areas`, names that would be ambiguous for an interface. Atom detail is off by default because it can make the JSONL much larger; turn it on together with residue detail:

```toml
[analysis]
type = "bsa"
chain_map = "interfaces.csv"
level = "residue"
atom_output = true
```

Atom rows add `atom_index` (zero-based in the selected interface complex), `atom_partner`, chain, residue and atom identity, element, `atom_sasa_isolated`, `atom_sasa_complex` and `atom_delta_sasa`. Atom and residue ΔSASA add up to the unhalved `delta_sasa_total` within floating-point tolerance, before any JSONL rounding.

With `polar = true` under `[calculation]` (or `--polar`), each row also splits its areas into polar and apolar parts, written after `bsa`:

<details><summary>The polar and apolar fields</summary>

| Field | Value |
| --- | --- |
| `sasa_partner_a_polar`, `sasa_partner_a_apolar` | split of `sasa_partner_a` |
| `sasa_partner_b_polar`, `sasa_partner_b_apolar` | split of `sasa_partner_b` |
| `sasa_complex_polar`, `sasa_complex_apolar` | split of `sasa_complex` |
| `delta_sasa_polar`, `delta_sasa_apolar` | `partner_a + partner_b - complex` of each part; they add up to `delta_sasa_total` |

</details>

The atoms are classed as in [Polar/Apolar Split in JSONL](batch.md#polar-split). Like `delta_sasa_total`, the two ΔSASA parts are not halved.

## Failures and Exit Status {#failures}

A batch workflow tells an input that fails apart from a job that cannot run.

**Failed inputs** do not stop the run and do not change the exit status, which stays 0. An input that cannot be read, parsed, classified or calculated fails for the job (a file that cannot be read fails for every job), and with JSONL output each affected job gets a `status: "err"` row for it. At the end, the failed inputs of each job are listed on standard error after the totals, also with `quiet = true` or `--quiet`, which hide progress, not errors:

```text
Workflow complete: 76 successful, 4 failed
Job 'chain_a': 2 of 40 inputs failed:
  bad.pdb: read/parse failed: NoAtomsFound
  empty.cif: read/parse failed: NoAtomSiteLoop
Job 'complex_ab': 2 of 40 inputs failed:
  bad.pdb: read/parse failed: NoAtomsFound
  empty.cif: read/parse failed: NoAtomSiteLoop
```

<details><summary>Long lists, chain maps and BSA runs</summary>

At most 20 inputs are listed per job; a last line counts the rest and names the JSONL file that has a row for each (`... and 131 more (every failure is a "status":"err" row in results/chain_a.jsonl)`). A [chain-map](#per-file-chain-maps) job counts selections and a [BSA analysis](#bsa-analysis) counts interfaces, named `file [id]`.

</details>

**Failed jobs** make `zsasa batch --workflow` exit with status 1. A job fails when its input directory is missing, its inputs would [share a per-file output name](batch.md#basic-directory-batch), or its output directory or JSONL file cannot be created. When zsasa runs the jobs one after another, the other jobs still run, and the failed ones are reported with their cause and not counted among the inputs:

```text
Error running workflow job 'complex_ab': cannot create JSONL output 'results/complex_ab.jsonl': AccessDenied
Workflow complete: 76 successful, 4 failed
Job 'chain_a': 2 of 40 inputs failed:
  bad.pdb: read/parse failed: NoAtomsFound
  empty.cif: read/parse failed: NoAtomSiteLoop
1 of 3 jobs failed: complex_ab
Error: WorkflowJobFailed
```

When zsasa parses each input once for all jobs, the same conditions are found before any job starts, and the run stops there with the error (`Error: FileNotFound`, the list of shared output names, ...).

## Override Precedence

```text
built-in defaults < workflow settings < job settings < explicit CLI options
```

For example, this run takes everything from the workflow except the thread count:

```bash
zsasa batch structures/ results/ --workflow bsa.toml --threads=16
```

`batch --chain=A` is for a single run without a workflow and stops with an error next to `--workflow`; in a workflow, put chain selections in named [jobs](#batch-workflow-example).

## Custom Classifier Configs

A batch workflow sets a custom classifier (a TOML file) in its `[classifier]` section; `calc` also accepts `--config=my_classifier.toml` on the command line.

```toml
[classifier]
type = "custom"
config = "my_classifier.toml"
```

## JSONL Output Options

`[output.jsonl]` tunes the rows of batch JSONL output:

```toml
[output]
dir = "results"
format = "jsonl"

[output.jsonl]
atom_areas = false    # omit per-atom SASA arrays
atom_identity = false # chain-map-only stable atom identity arrays
total_area = true     # keep per-structure totals
decimals = 3          # round JSONL floating-point values
metadata = "sidecar"  # none | sidecar
```

The defaults give the CLI JSONL schema: `atom_areas = true`, `atom_identity = false`, `total_area = true`, full precision and no sidecar. `metadata = "sidecar"` writes `<job>.meta.json` next to `<job>.jsonl` with the effective JSONL and calculation settings. These keys choose the fields of each row, not where rows go: with `atom_areas = false` a job still writes one row per input to `<job>.jsonl`, or to standard output when the workflow has one job and no output directory.

## Key Reference

A workflow file starts with `version = 1` (required) and an optional `kind = "workflow"`, followed by the sections below. A command-line value overrides the same setting in the file, and the **Used by** column says which command reads each key (a key the other command does not read is [reported](#unused-keys)).

The whole file is rejected, with `Error reading workflow file '<path>': <name>`, when it has:

- an unknown or repeated section or key (`UnknownField`), or a value of the wrong type or out of range (`InvalidFieldType`, `UnsupportedVersion`, `InvalidKind`);
- a `[[jobs]]` table without a `name`, wherever it stands and also when it is empty (`MissingJobName`);
- an `[analysis]` section together with `[[jobs]]` (`AnalysisWithJobs`): an analysis workflow runs one BSA analysis and has no jobs, so move one of them into a separate file.

### Top level

| Key | Type | Default | Used by | Description |
|-----|------|---------|---------|-------------|
| `version` | integer | required | calc, batch | Must be `1` |
| `kind` | string | none | calc, batch | If present, must be `"workflow"` |

### `[input]`

<details><summary><code>path</code>, <code>dir</code>, <code>chain</code>, <code>model</code>, <code>mol</code></summary>

| Key | Type | Default | Used by | Description |
|-----|------|---------|---------|-------------|
| `path` | string | none | calc | Input structure file. A positional input argument overrides it. `batch` rejects it: set `dir` |
| `dir` | string | none | batch | Input directory. A positional `input_dir` overrides it. `calc` rejects it |
| `chain` | string | all chains | calc, batch | Chain filter such as `"A"` or `"A,B"` (`--chain`). In a batch workflow with `[[jobs]]` it is the default `chains` of every job that has neither `chains` nor `chain_map`; see [`[input] chain` in batch workflows](#input-chain-in-batch). An `[analysis]` workflow rejects it: choose the chains with `partner_a` and `partner_b` |
| `model` | integer ≥ 1 or `"all"` | first model | calc | Model number, or every model superimposed (`--model`). `batch` rejects it and reads the first model |
| `mol` | string | first molecule | calc | Molecule title or 1-based index in a multi-molecule SDF (`--mol`). `batch` rejects it (it processes every molecule) |

</details>

### `[output]` and `[output.jsonl]`

<details><summary><code>path</code>, <code>dir</code>, <code>format</code>, <code>atom_areas</code>, <code>atom_identity</code>, <code>total_area</code> and 2 more</summary>

| Key | Type | Default | Used by | Description |
|-----|------|---------|---------|-------------|
| `path` | string | `output.json` | calc | Output file. A positional output argument or `-o` overrides it. `batch` warns that it does not read it |
| `dir` | string | none | batch | Output directory; each job writes into its own `<job name>` subdirectory, or to `<job name>.jsonl` for JSONL output. A positional `output_dir` overrides it. A workflow with several jobs requires it; with one job and no directory, JSONL rows go to standard output and `json`/`csv` write no files. `calc` warns that it does not read it |
| `format` | string | `"json"` | calc, batch | `calc`: `json`, `compact`, `csv`, `freesasa` or `rsa`. `batch`: `json`, `compact`, `csv` or `jsonl` |

The `[output.jsonl]` keys apply to batch JSONL output only. See [JSONL Output Options](#jsonl-output-options). `calc` writes no JSONL and warns if the table is present. An `[analysis]` workflow writes its own rows: it reads `decimals` and `metadata`, rejects `atom_identity = true`, and has no use for `atom_areas` and `total_area`.

| Key | Type | Default | Used by | Description |
|-----|------|---------|---------|-------------|
| `atom_areas` | boolean | `true` | batch | Write the per-atom `atom_areas` array |
| `atom_identity` | boolean | `false` | batch | Write stable atom identity arrays; `chain_map` jobs only, requires `atom_areas = true` |
| `total_area` | boolean | `true` | batch | Write `total_area`; selection-map output requires it |
| `decimals` | integer 0-15 | full precision | batch | Round floating-point values (`--jsonl-decimals`) |
| `metadata` | string | `"none"` | batch | `"none"` or `"sidecar"` (write `<job>.meta.json`) |

</details>

### `[calculation]`

<details><summary><code>algorithm</code>, <code>threads</code>, <code>probe_radius</code>, <code>n_points</code>, <code>n_slices</code>, <code>lr_trig</code> and 16 more</summary>

| Key | Type | Default | Used by | Description |
|-----|------|---------|---------|-------------|
| `algorithm` | string | `"sr"` | calc, batch | `"sr"` or `"lr"` |
| `threads` | integer ≥ 0 | `0` (auto) | calc, batch | Worker threads; concurrent file workers in batch |
| `probe_radius` | number | `1.4` | calc, batch | Probe radius in Å, above 0 and at most 10 |
| `n_points` | integer | `100` | calc, batch | Test points per atom for SR, 1-10000 |
| `n_slices` | integer | `20` | calc, batch | Slices per atom diameter for LR, 1-1000 |
| `lr_trig` | string | `"exact"` | calc, batch | [Arc angles](algorithms.mdx#lee-richards-arc-angles) of LR: `"exact"`, or `"fast"` for the approximation of zsasa 0.9.1 and earlier (`--lr-trig`) |
| `precision` | string | `"f64"` | calc, batch | `"f32"` or `"f64"` |
| `include_hydrogens` | boolean | `false` | calc, batch | Include hydrogen atoms |
| `include_hetatm` | boolean | `false` | calc, batch | Include HETATM records |
| `include_water` | boolean | `false` | calc, batch | Keep water, left out by default (`--include-water`) |
| `exclude_residues` | string or array of strings | none | calc, batch | Residue names to leave out (`--exclude-residues`), e.g. `["SO4", "GOL"]` |
| `bitmask` | string | none | calc, batch | [Bitmask lookup table](algorithms.mdx#bitmask-lut-optimization) (SR only, `n_points` 1-1024): `"table"` or `"filter"`, as for `--bitmask`. `--bitmask` or `--use-bitmask` on the command line takes precedence |
| `use_bitmask` | boolean | `false` | calc, batch | The older key: `true` is `bitmask = "table"`. A file gives one of the two keys, not both (`InvalidFieldType`) |
| `timing` | boolean | `false` | calc, batch | Print the timing breakdown. In `batch` only an `[analysis]` workflow reports it (the SASA time); a workflow with `[[jobs]]` warns that the key has no effect |
| `quiet` | boolean | `false` | calc, batch | Suppress progress output. Batch workflows still report [failed inputs and jobs](#failures) |
| `auth_chain` | boolean | `false` | calc, batch | Match chains and number residues by `auth_asym_id` / `auth_seq_id` (mmCIF/BinaryCIF). A job can override it with its own `auth_chain` |
| `altloc` | string | `"auto"` | calc, batch | Alternate-location handling: `"auto"`, `"none"`, `"all"`, `"highest-occupancy"` or one altloc ID such as `"A"`; see [Alternate Locations](../cli/input.md#alternate-locations). `--altloc` on the command line takes precedence |
| `residue_map` | boolean | `false` | batch | Add residue map arrays to JSONL rows (`--residue-map`). `calc` rejects `true`, and so does an `[analysis]` workflow |
| `per_residue` | boolean | `false` | calc | Per-residue aggregation. `batch` rejects `true` |
| `rsa` | boolean | `false` | calc | Relative solvent accessibility; implies `per_residue`. `batch` rejects `true` |
| `polar` | boolean | `false` | calc, batch | `calc`: polar/nonpolar summary; implies `per_residue`. `batch`: split the areas of each JSONL row into polar and apolar parts (`--polar`); needs JSONL output |
| `validate_only` | boolean | `false` | calc | Validate the input without calculating (`--validate`). `batch` rejects `true` |

</details>

### `[classifier]`

<details><summary><code>type</code>, <code>config</code>, <code>ccd</code>, <code>sdf</code></summary>

| Key | Type | Default | Used by | Description |
|-----|------|---------|---------|-------------|
| `type` | string | as the command line | calc, batch | `"ccd"`, `"protor"`, `"naccess"`, `"oons"` or `"custom"`. Without it the command default applies (`ccd` for structure files) |
| `config` | string | none | calc, batch | Path of a custom classifier TOML file. Required with `type = "custom"` and not allowed with any other `type` |
| `ccd` | string | none | calc, batch | External CCD dictionary (CIF, `.gz`/`.zst` or ZSDC). Only with `type = "ccd"` |
| `sdf` | string or array of strings | none | calc, batch | SDF file or files with bond topology. Only with `type = "ccd"` |

Set `type = "ccd"` whenever `ccd` or `sdf` is given. A file that combines them with another classifier type is rejected with `InvalidClassifierConfig`.

</details>

### `[analysis]`

<details><summary><code>type</code>, <code>name</code>, <code>partner_a</code>, <code>partner_b</code>, <code>chain_map</code>, <code>level</code> and 1 more</summary>

| Key | Type | Default | Used by | Description |
|-----|------|---------|---------|-------------|
| `type` | string | required | batch | Must be `"bsa"`. `calc` rejects the section, and so does a file that also has `[[jobs]]` |
| `name` | string | `"bsa"` | batch | Output name: results go to `<name>.jsonl`. Must not contain `/`, `\` or `..` |
| `partner_a`, `partner_b` | arrays of strings | none | batch | Chain IDs of the two partners. Required unless `chain_map` is set, and not allowed together with it |
| `chain_map` | string | none | batch | CSV or JSON file with one interface per row, instead of `partner_a`/`partner_b` |
| `level` | string | `"total"` | batch | `"total"` or `"residue"` |
| `atom_output` | boolean | `false` | batch | Add atom-level ΔSASA; requires `level = "residue"` |

See [BSA / ΔSASA Analysis](#bsa-analysis) for the output.

</details>

### `[[jobs]]`

A batch workflow needs at least one job unless it has an `[analysis]` section (`NoJobs` otherwise); it cannot have both (`AnalysisWithJobs`). Every `[[jobs]]` table needs a `name` (`MissingJobName`). `calc` rejects a file with jobs.

| Key | Type | Default | Used by | Description |
|-----|------|---------|---------|-------------|
| `name` | string | required | batch | Job name, unique within the file; used as the output subdirectory or file name, so it must not contain `/`, `\` or `..` |
| `chains` | array of strings | all chains | batch | Chain IDs to calculate together as one complex. Leave the key out to select every chain: an empty array (`chains = []`) is rejected with `EmptyJobChains` |
| `chain_map` | string | none | batch | Per-file chain map; see [Per-file Chain Maps](#per-file-chain-maps). Not allowed together with `chains` or `auth_chain` |
| `auth_chain` | boolean | from `[calculation]` | batch | Use author chain IDs for this job |

### `[input] chain` in batch workflows {#input-chain-in-batch}

`chain` under `[input]` is the batch counterpart of `--chain` for a workflow: it is the chain selection of every job that sets neither `chains` nor `chain_map`, written as for `--chain` (`"A"` or `"A,B"`; the chains are calculated together as one complex, like the `chains` of a job). A job's own `chains` take precedence over it, as job settings take precedence over workflow settings. These combinations are errors, because the key would not do what it says: a blank value, a `chain_map` job in the same file (the map chooses the chains per file), and a file in which every job sets its own `chains`.

```toml
[input]
dir = "structures"
chain = "A,B"

[[jobs]]
name = "ab"           # takes chains A and B from [input]

[[jobs]]
name = "c"
chains = ["C"]        # its own selection wins
```

### Keys a Command Does Not Read {#unused-keys}

zsasa does not drop a key silently. When a command meets a key it does not read, the key is an **error** when honoring it would change the results or the file is a workflow for the other command, and a **warning** when it would only change reporting or where the output goes. An error stops the command with exit status 1 before any work is done, and its message names the key and what to do. A warning is printed on standard error and the run goes on; it is printed with `--quiet` as well, as `--quiet` suppresses progress, not messages like this. A boolean key set to `false` asks for what the command does anyway and is not reported.

| Command | Errors | Warnings |
|---------|--------|----------|
| `calc --workflow` | `[analysis]`, `[[jobs]]`, `[input] dir`, `[calculation] residue_map = true`: the file is a batch workflow, run it with `zsasa batch --workflow` | `[output] dir`, `[output.jsonl]` (calc writes `[output] path` and no JSONL) |
| `batch --workflow` | `[input] path`, `model`, `mol`; `[calculation] rsa`, `per_residue`, `validate_only` set to `true`: only `calc` reads them, run the file with `zsasa calc --workflow` | `[output] path`; `[calculation] timing = true` and `--timing` with `[[jobs]]`; `--profile-stages` |
| `batch --workflow` with `[analysis]` | `[input] chain`; `[calculation] residue_map = true`; `[output.jsonl] atom_identity = true`; `--residue-map`; `--format` other than `jsonl` | `[output] path`; `--profile-stages` |

The legacy flat-root keys follow the key they stand for (`input_dir` is `[input] dir`, `output_dir` is `[output] dir`).

## Legacy Flat-root Manifests

<details><summary>The older layout, and which key each flat key stands for</summary>

Batch also reads the older manifest layout, in which the settings sit at the root of the file instead of in sections. It is selected automatically when the root contains any of the flat keys below, and it is read by `--manifest` as well as `--workflow`:

```toml
version = 1
input_dir = "examples"
output_dir = "zig-out/workflow-smoke/legacy"
format = "jsonl"
classifier = "ccd"
n_points = 32
quiet = true

[[jobs]]
name = "all"
```

(`test_data/legacy-batch-manifest.toml` in the repository is a working copy of this file.)

| Flat key | Same as |
|----------|---------|
| `input_dir` | `[input] dir` |
| `output_dir` | `[output] dir` |
| `format` | `[output] format` |
| `classifier` | `[classifier] type` (a built-in name) |
| `ccd`, `sdf` | `[classifier] ccd`, `sdf` |
| `algorithm`, `threads`, `probe_radius`, `n_points`, `n_slices`, `precision`, `include_hydrogens`, `include_hetatm`, `use_bitmask`, `timing`, `quiet`, `auth_chain`, `residue_map` | the key of the same name in `[calculation]` |

`version` is required, `kind` is optional, and `[[jobs]]` entries work as above. A legacy manifest cannot also contain sections such as `[input]` or `[calculation]`, and it cannot use the keys that only exist in the sectioned layout (`custom` classifiers, `[output.jsonl]`, `[analysis]`, `lr_trig`, `bitmask`, `per_residue`, `rsa`, `polar`, `validate_only`): the file is rejected (`UnknownField`, or `InvalidClassifierConfig` for `classifier = "custom"`). New files should use the sectioned layout.

</details>

## Reference

- [Batch Processing](batch.md)
- [CLI Commands](../cli/commands.md)
- [Input Formats](../cli/input.md)
- [Output Formats](../cli/output.md)
