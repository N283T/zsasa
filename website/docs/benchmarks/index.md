---
sidebar_position: 0
sidebar_label: "Overview"
---

# Benchmarks

These pages report the `zsasa` 0.15.0 benchmark suite: agreement with established SASA implementations, proteome-scale batch throughput, large single structures, and MD trajectories. Every chart and table is generated from the result tables of [`zsasa-benchmarks`](https://github.com/N283T/zsasa-benchmarks), archived at [doi:10.5281/zenodo.24976548](https://doi.org/10.5281/zenodo.24976548).

:::info[Numbers differ from the preprint]
The current [bioRxiv preprint](https://doi.org/10.64898/2026.06.29.733683) reports the `zsasa` 0.12.1 suite, which predates the bitmask filter mode. These pages use the 0.15.0 rerun. The 0.12.1 archive remains available at [doi:10.5281/zenodo.23898582](https://doi.org/10.5281/zenodo.23898582).
:::

<div data-chart="batch/map"></div>

Hover or focus a mark to read its values. Each chart also has a data table underneath it.

## Benchmark suites

| Suite | Question | Data | Readouts |
| --- | --- | --- | --- |
| [Validation](validation.md) | Does `zsasa` agree with established implementations? | 4,370 *E. coli* AFDB structures; 1,001 frames of 5wvo_C | Signed relative difference, R² |
| [Batch throughput](batch.md) | How fast is a whole directory? | *E. coli*, Human and SwissProt AFDB | Structures/s, peak RSS, thread scaling |
| [Single-file stress tests](single-file.md) | How does one large structure behave? | 8 structures, 10,919 to 4,506,416 atoms | Runtime, peak RSS, thread scaling |
| [MD trajectories](md.md) | How fast is frame-by-frame SASA? | 5wvo_C, 6sup_A, 5vz0_A | Frames/s, peak RSS |

## Reading the charts

- **Colour is the tool.** Yellow is `zsasa`. Blue is the reference implementation of each suite (FreeSASA, MDTraj), magenta the Rust implementation (RustSASA, mdsasa-bolt), and green the remaining comparator (Lahuta, PDBTools.jl).
- **Marker shape is the mode.** Circles are the standard Shrake–Rupley mode and diamonds the two bitmask modes: a solid line for the filter mode, a dashed line for the table mode. Hollow markers are f32. Squares and triangles mark the Python integrations and the mmCIF parser paths, as named in each legend.
- **Whiskers** show one standard deviation over three measured runs.
- **Speedup** is comparator runtime divided by `zsasa` runtime, so higher is better.
- **Peak RSS** is the peak resident set size of the whole process.

The standard mode (f64, f32) is plain Shrake–Rupley and matches FreeSASA under matched settings. The two bitmask modes use a lookup table of occluded sphere points (see [Algorithms](../guide/algorithms.mdx#bitmask-lut-optimization)). The filter mode (`--bitmask=filter`) returns the same areas as the standard mode, about four times faster. The table mode (`--bitmask=table`) is a little faster still but reports about 0.7% less area; its difference from FreeSASA is on the [validation page](validation.md).

## Test environment

All runs were collected on one consumer laptop:

| Item | Value |
| --- | --- |
| Machine | MacBook Pro (`Mac16,1`) |
| Chip | Apple M4 |
| Cores | 10 total: 4 performance + 6 efficiency |
| Memory | 32 GB |
| OS | macOS 26 |
| Timing | hyperfine 1.20.0, three measured runs per condition, `--prepare sync` |
| Tool pinning | Nix for native tools, uv for Python dependencies |
| `zsasa` version | 0.15.0 |

Batch FreeSASA timings use a `freesasa_batch` wrapper, because upstream FreeSASA has no native directory mode. The pinned comparator builds did not change between `zsasa` releases. Lahuta's bitmask mode was measured again at 10 threads in the batch suites, alongside `zsasa` 0.15.0. The other comparator timings are retained from earlier sessions on the same machine: batch and trajectory comparators from the 0.12.1 session, the single-file comparators and mdsasa-bolt on 5vz0_A from the 0.6.0 session (FreeSASA and RustSASA on PDB input) and the 0.9.0 session (the other rows). Comparator validation values are deterministic and were computed again in the 0.15.0 session.

## Evidence sources

- Benchmark harness and result tables: [`N283T/zsasa-benchmarks`](https://github.com/N283T/zsasa-benchmarks)
- Archived results: [doi:10.5281/zenodo.24976548](https://doi.org/10.5281/zenodo.24976548) ([`v0.15.0-benchmark-archive`](https://github.com/N283T/zsasa-benchmarks/releases/tag/v0.15.0-benchmark-archive))
- Preprint: [Nagae and Tomii, *bioRxiv* (2026)](https://doi.org/10.64898/2026.06.29.733683)
- Feature comparison: [Comparison with Other Tools](/docs/comparison)
