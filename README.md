<h1 align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="logos/logo-inline-corners-on-dark.svg">
    <img src="logos/logo-inline-corners-on-light.svg" alt="zsasa" width="440">
  </picture>
</h1>

<p align="center">
  <a href="https://github.com/N283T/zsasa/actions/workflows/ci.yml"><img src="https://github.com/N283T/zsasa/actions/workflows/ci.yml/badge.svg" alt="CI"></a>
  <a href="https://pypi.org/project/zsasa/"><img src="https://img.shields.io/pypi/v/zsasa?color=blue" alt="PyPI"></a>
  <a href="https://doi.org/10.64898/2026.06.29.733683"><img src="https://img.shields.io/badge/bioRxiv-10.64898%2F2026.06.29.733683-B31B1B" alt="bioRxiv"></a>
  <a href="https://doi.org/10.5281/zenodo.24925700"><img src="https://zenodo.org/badge/DOI/10.5281/zenodo.24925700.svg" alt="Zenodo DOI"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/License-MIT-blue.svg" alt="License: MIT"></a>
  <a href="https://ziglang.org/"><img src="https://img.shields.io/badge/Zig-0.17.0+-f7a41d?logo=zig&logoColor=white" alt="Zig"></a>
  <a href="https://www.python.org/"><img src="https://img.shields.io/badge/Python-3.11+-3776ab?logo=python&logoColor=white" alt="Python"></a>
  <a href="https://nixos.org/"><img src="https://img.shields.io/badge/Nix-flake-5277C3?logo=nixos&logoColor=white" alt="Nix"></a>
</p>

High-performance Solvent Accessible Surface Area (SASA) calculator in Zig.
Paper-era benchmarks cover FreeSASA agreement, proteome-scale batch throughput, large single structures, and low-memory MD trajectory analysis.

**[Documentation](https://n283t.github.io/zsasa/)** · **[Preprint](https://doi.org/10.64898/2026.06.29.733683)** · **[Benchmarks](https://n283t.github.io/zsasa/docs/benchmarks)** · **[Comparison](https://n283t.github.io/zsasa/docs/comparison)**

## Features

- **Two algorithms**: Shrake-Rupley and Lee-Richards, with bitmask LUT optimization
- **Multiple input formats**: mmCIF, BinaryCIF (`.bcif`), PDB, SDF/MOL, JSON, XTC, TRR, DCD, AMBER NetCDF
- **Output**: JSON, CSV, JSONL, FreeSASA/NACCESS-style text, and the input mmCIF or PDB with per-atom areas added
- **Batch & trajectory**: Proteome-scale directory processing, MD trajectory analysis
- **Python bindings**: NumPy, Gemmi, BioPython, Biotite, MDTraj, MDAnalysis
- **Four classifiers**: ProtOr, NACCESS, OONS, and CCD (bond-topology-based radii for any chemical component)
- **High performance**: SIMD, multi-threading, f64/f32 selectable, no runtime dependencies (the trajectory readers come from the first-party [`ztraj`](https://github.com/N283T/ztraj) Zig package, fetched at build time)
- **Cross-platform**: Linux, macOS, Windows (pre-built wheels on PyPI)

## Quick Start

### Python

```bash
pip install zsasa
```

```python
import numpy as np
from zsasa import calculate_sasa

coords = np.array([[0.0, 0.0, 0.0], [3.0, 0.0, 0.0]])
radii = np.array([1.5, 1.5])
result = calculate_sasa(coords, radii)
print(f"Total SASA: {result.total_area:.2f} Å²")
```

### CLI

```bash
# One-line install for Linux/macOS (downloads a pre-built binary unless Zig 0.17.1 is available)
curl -fsSL https://raw.githubusercontent.com/N283T/zsasa/main/install.sh | sh

# Or with custom install directory
curl -fsSL https://raw.githubusercontent.com/N283T/zsasa/main/install.sh | INSTALL_DIR=/usr/local/bin sh

# The installer verifies the downloaded binary against the release's SHA256SUMS and stops
# if it cannot (no SHA256SUMS, no sha256sum/shasum, no entry, mismatch). To install anyway
# (not recommended): curl -fsSL .../install.sh | SKIP_CHECKSUM=1 sh

# Or with Nix
nix run github:N283T/zsasa -- calc structure.cif output.json

# Or build from source (requires Zig 0.17)
git clone https://github.com/N283T/zsasa.git
cd zsasa && zig build -Doptimize=ReleaseFast
```

```bash
zsasa calc structure.cif output.json
zsasa calc --workflow sasa.toml
zsasa batch --workflow bsa.toml
```

## Documentation

| | |
|---|---|
| [Getting Started](https://n283t.github.io/zsasa/docs/getting-started) | Installation and first calculation |
| [CLI Reference](https://n283t.github.io/zsasa/docs/cli/commands) | Commands, input formats, output options |
| [Python API](https://n283t.github.io/zsasa/docs/python-api) | Core API, integrations, trajectory |
| [Benchmarks](https://n283t.github.io/zsasa/docs/benchmarks) | Performance and accuracy results |
| [Comparison](https://n283t.github.io/zsasa/docs/comparison) | vs FreeSASA, RustSASA, Lahuta |

## Citation

If you use zsasa in your research, please cite the bioRxiv preprint:

> Nagae, T.; Tomii, K. **zsasa: a Zig-based engine for high-throughput solvent accessible surface area at proteome scale.** *bioRxiv* 2026. [doi:10.64898/2026.06.29.733683](https://doi.org/10.64898/2026.06.29.733683)

```bibtex
@article{Nagae2026zsasa,
  author  = {Nagae, Tsubasa and Tomii, Kentaro},
  title   = {zsasa: a Zig-based engine for high-throughput solvent accessible surface area at proteome scale},
  journal = {bioRxiv},
  year    = {2026},
  doi     = {10.64898/2026.06.29.733683}
}
```

Each release from v0.15.0 on is archived on Zenodo. [doi:10.5281/zenodo.24925700](https://doi.org/10.5281/zenodo.24925700) always points to the latest release, and every release has a DOI of its own on that page; use it to name the version of the software you ran.

## Feedback

Found a bug, or missing a feature? [Open an issue](https://github.com/N283T/zsasa/issues/new/choose); the forms ask for what it takes to reproduce a problem. Questions about using zsasa go to [Discussions](https://github.com/N283T/zsasa/discussions/categories/q-a). If zsasa is useful to you, a star on GitHub helps other people find it.

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md) for development setup and guidelines.

## License

The zsasa software is licensed under the [MIT License](LICENSE).

The zsasa name and logo assets are not covered by the MIT License. Unmodified use is permitted for referring to zsasa, including in academic publications, presentations, and posters. See the [zsasa Logo and Name Policy](TRADEMARKS.md) for details.

## Acknowledgments

zsasa builds on ideas and methods from several excellent SASA implementations:

- **[FreeSASA](https://github.com/mittinatten/freesasa)** by Simon Mitternacht — the foundational C library that established open-source SASA calculation. zsasa uses FreeSASA as the accuracy reference for validation.
- **[RustSASA](https://github.com/maxall41/RustSASA)** by Max Campbell — a modern Rust implementation that demonstrated SIMD-accelerated SASA calculation.
- **[Lahuta](https://github.com/bisejdiu/lahuta)** by Besian I. Sejdiu — a C++ toolkit that pioneered bitmask LUT optimization for SASA.

We also thank the developers of [MDTraj](https://github.com/mdtraj/mdtraj), [MDAnalysis](https://github.com/MDAnalysis/mdanalysis), [Gemmi](https://github.com/project-gemmi/gemmi), [BioPython](https://github.com/biopython/biopython), and [Biotite](https://github.com/biotite-tools/biotite) for their libraries that make structural biology analysis accessible.

## References

- Shrake, A.; Rupley, J. A. *J. Mol. Biol.* 1973, 79(2), 351-371. [doi:10.1016/0022-2836(73)90011-9](https://doi.org/10.1016/0022-2836(73)90011-9)
- Lee, B.; Richards, F. M. *J. Mol. Biol.* 1971, 55(3), 379-400. [doi:10.1016/0022-2836(71)90324-x](https://doi.org/10.1016/0022-2836(71)90324-x)
- Mitternacht, S. *F1000Res.* 2016, 5, 189. [doi:10.12688/f1000research.7931.1](https://doi.org/10.12688/f1000research.7931.1)
- Campbell, M. J. *J. Open Source Softw.* 2026, 11(117), 9537. [doi:10.21105/joss.09537](https://doi.org/10.21105/joss.09537)
