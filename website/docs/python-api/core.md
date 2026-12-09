# Core API

Basic SASA calculation functions.

## calculate_sasa

```python
def calculate_sasa(
    coords: NDArray[np.float64],
    radii: NDArray[np.float64],
    *,
    algorithm: Literal["sr", "lr"] = "sr",
    n_points: int = 100,
    n_slices: int = 20,
    probe_radius: float = 1.4,
    n_threads: int = 0,
    use_bitmask: bool = False,
    bitmask_correction: bool = False,
    bitmask_correction_coeff: float | None = None,
    bitmask: Literal["table", "filter"] | None = None,
) -> SasaResult
```

Calculate Solvent Accessible Surface Area.

**Parameters:**

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `coords` | `NDArray[float64]` | required | Atom coordinates as (N, 3) array |
| `radii` | `NDArray[float64]` | required | Atom radii as (N,) array |
| `algorithm` | `"sr"` or `"lr"` | `"sr"` | Shrake-Rupley or Lee-Richards |
| `n_points` | `int` | `100` | Test points per atom (SR only) |
| `n_slices` | `int` | `20` | Slices per atom (LR only) |
| `probe_radius` | `float` | `1.4` | Water probe radius in Å |
| `n_threads` | `int` | `0` | Number of threads (0 = auto) |
| `use_bitmask` | `bool` | `False` | Same as `bitmask="table"` (the older spelling); cannot be combined with `bitmask="filter"` |
| `bitmask_correction` | `bool` | `False` | Experimental exposed-fraction correction for bitmask quantization bias; requires `bitmask="table"`. Planned for removal; use `bitmask="filter"` for the areas of standard SR |
| `bitmask_correction_coeff` | `float \| None` | `None` | Override the experimental correction coefficient (`None` uses library default); planned for removal with `bitmask_correction` |
| `bitmask` | `"table"`, `"filter"` or `None` | `None` | Use the [bitmask lookup table](../guide/algorithms.mdx#bitmask-lut-optimization) (SR only, n_points must be 1..1024). `"table"`: the table decides every test point, fastest and approximate. `"filter"`: the areas of plain SR in less time |

Lee-Richards (`algorithm="lr"`) always computes its arc angles with exact trigonometry (`acos`/`atan2`). The approximate mode of the command line, [`--lr-trig=fast`](../guide/algorithms.mdx#lee-richards-arc-angles), is not available from Python, so LR results from Python differ by a few tenths of a percent from those of zsasa 0.9.1 and earlier. This applies to every Python function that takes `algorithm="lr"`.

**Returns:** `SasaResult`

**Raises:** `ValueError` for invalid input

## SasaResult

```python
@dataclass
class SasaResult:
    total_area: float           # Total SASA in Å²
    atom_areas: NDArray[float64] # Per-atom SASA values
```

---

## Batch API

For trajectory analysis with multiple frames.

### calculate_sasa_batch

```python
def calculate_sasa_batch(
    coordinates: NDArray[np.floating],
    radii: NDArray[np.floating],
    *,
    algorithm: Literal["sr", "lr"] = "sr",
    n_points: int = 100,
    n_slices: int = 20,
    probe_radius: float = 1.4,
    n_threads: int = 0,
    precision: Literal["f64", "f32"] = "f64",
    use_bitmask: bool = False,
    bitmask_correction: bool = False,
    bitmask_correction_coeff: float | None = None,
    bitmask: Literal["table", "filter"] | None = None,
) -> BatchSasaResult
```

Calculate SASA for multiple frames in batch.

**Parameters:**

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `coordinates` | `NDArray[floating]` | required | Coordinates as (n_frames, n_atoms, 3) array |
| `radii` | `NDArray[floating]` | required | Atom radii as (n_atoms,) array |
| `algorithm` | `"sr"` or `"lr"` | `"sr"` | Shrake-Rupley or Lee-Richards |
| `n_points` | `int` | `100` | Test points per atom (SR only) |
| `n_slices` | `int` | `20` | Slices per atom (LR only) |
| `probe_radius` | `float` | `1.4` | Water probe radius in Å |
| `n_threads` | `int` | `0` | Number of threads (0 = auto) |
| `precision` | `"f64"` or `"f32"` | `"f64"` | Floating-point precision |
| `use_bitmask` | `bool` | `False` | Same as `bitmask="table"` (the older spelling); cannot be combined with `bitmask="filter"` |
| `bitmask_correction` | `bool` | `False` | Experimental exposed-fraction correction for bitmask quantization bias; requires `bitmask="table"`. Planned for removal; use `bitmask="filter"` for the areas of standard SR |
| `bitmask_correction_coeff` | `float \| None` | `None` | Override the experimental correction coefficient (`None` uses library default); planned for removal with `bitmask_correction` |
| `bitmask` | `"table"`, `"filter"` or `None` | `None` | Use the [bitmask lookup table](../guide/algorithms.mdx#bitmask-lut-optimization) (SR only, n_points must be 1..1024). `"table"`: the table decides every test point, fastest and approximate. `"filter"`: the areas of plain SR in less time |

**Returns:** `BatchSasaResult`

### BatchSasaResult

```python
@dataclass
class BatchSasaResult:
    atom_areas: NDArray[float32]  # Per-atom SASA, shape (n_frames, n_atoms)

    # Properties
    n_frames: int                  # Number of frames
    n_atoms: int                   # Number of atoms
    total_areas: NDArray[float32]  # Total SASA per frame, shape (n_frames,)
```

### Precision Parameter

The `precision` parameter controls the floating-point precision used internally:

| Precision | Description | Use Case |
|-----------|-------------|----------|
| `"f64"` (default) | 64-bit double precision | Higher accuracy, recommended |
| `"f32"` | 32-bit single precision | Comparison with RustSASA/mdsasa-bolt |

**Note:** The difference between f64 and f32 is typically < 0.01% for SASA calculations. f64 is recommended unless you need exact comparison with f32-based implementations.

**Example:**

```python
import numpy as np
from zsasa import calculate_sasa_batch

# Multiple frames
n_frames = 100
n_atoms = 1000
coords = np.random.rand(n_frames, n_atoms, 3).astype(np.float32) * 50
radii = np.full(n_atoms, 1.5, dtype=np.float32)

# f64 precision (default)
result = calculate_sasa_batch(coords, radii, n_threads=4)
print(f"Shape: {result.atom_areas.shape}")  # (100, 1000)

# f32 precision (for comparison with RustSASA)
result_f32 = calculate_sasa_batch(coords, radii, precision="f32")
```

---

## Directory Batch Processing

Process all supported structure files in a directory at once.

### process_directory

```python
def process_directory(
    input_dir: str | Path,
    *,
    output_dir: str | Path | None = None,
    algorithm: Literal["sr", "lr"] = "sr",
    n_points: int = 100,
    n_slices: int = 20,
    probe_radius: float = 1.4,
    n_threads: int = 0,
    classifier: ClassifierType | None = ClassifierType.CCD,
    include_hydrogens: bool = False,
    include_hetatm: bool = False,
    include_water: bool = False,
    exclude_residues: Iterable[str] | None = None,
) -> BatchDirResult
```

Process all supported structure files (.pdb, .cif, .mmcif, .bcif, .ent, .json, .sdf, .mol, and .gz/.zst variants including .bcif.gz and .bcif.zst) in a directory.

**Parameters:**

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `input_dir` | `str \| Path` | required | Directory containing structure files |
| `output_dir` | `str \| Path \| None` | `None` | Output directory for per-file results, named after the input stem |
| `algorithm` | `"sr"` or `"lr"` | `"sr"` | Shrake-Rupley or Lee-Richards |
| `n_points` | `int` | `100` | Test points per atom (SR only) |
| `n_slices` | `int` | `20` | Slices per atom (LR only) |
| `probe_radius` | `float` | `1.4` | Water probe radius in Å |
| `n_threads` | `int` | `0` | Number of threads (0 = auto) |
| `classifier` | `ClassifierType \| None` | `CCD` | Classifier for radii. `None` = use input radii |
| `include_hydrogens` | `bool` | `False` | Include hydrogen atoms |
| `include_hetatm` | `bool` | `False` | Include HETATM records |
| `include_water` | `bool` | `False` | Keep water residues (HOH, WAT, SOL, ...), which are left out by default, also with `include_hetatm` |
| `exclude_residues` | `Iterable[str] \| None` | `None` | Residue names to leave out as well, e.g. `["SO4", "GOL"]` |

**Returns:** `BatchDirResult`

**Raises:**

| Exception | Cause |
|-----------|-------|
| `ValueError` | Invalid parameters (algorithm, probe_radius, n_points, etc.), or `output_dir` is set and several inputs share an output file name (`1crn.pdb` and `1crn.cif`) |
| `FileNotFoundError` | `input_dir` does not exist |
| `NotADirectoryError` | `input_dir` is not a directory, or a parent of `output_dir` is a file |
| `FileExistsError` | `output_dir` exists and is not a directory |
| `PermissionError` | `input_dir` cannot be read, or `output_dir` cannot be created for lack of permission |
| `OSError` | `output_dir` cannot be created for another reason |
| `MemoryError` | Out of memory |
| `RuntimeError` | Calculation or other processing error |

### BatchDirResult

```python
@dataclass
class BatchDirResult:
    total_files: int        # Number of supported files found
    successful: int         # Number successfully processed
    failed: int             # Number that failed
    filenames: list[str]    # Per-file basenames
    n_atoms: list[int]      # Per-file atom counts
    total_sasa: list[float] # Per-file SASA in Å² (NaN if failed)
    status: list[int]       # Per-file status (1=ok, 0=failed)
```

**Example:**

```python
from zsasa import process_directory

# Process all structure files in a directory
result = process_directory("path/to/structures/")
print(f"Processed {result.successful}/{result.total_files} files")

# Per-file results
for i in range(result.total_files):
    if result.status[i] == 1:
        print(f"  {result.filenames[i]}: {result.n_atoms[i]} atoms, "
              f"SASA={result.total_sasa[i]:.1f} Å²")

# With output files and LR algorithm
result = process_directory(
    "input/",
    output_dir="output/",
    algorithm="lr",
    n_threads=4,
)
```
