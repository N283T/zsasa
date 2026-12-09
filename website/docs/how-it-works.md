---
description: "How zsasa computes solvent accessible surface area: Shrake-Rupley test points, Lee-Richards slices, and the bitmask lookup table in its table and filter modes, with figures."
---

# How zsasa computes SASA

This page explains, with figures, how `zsasa` arrives at a surface area: the Shrake–Rupley and Lee–Richards algorithms, and the bitmask lookup table that makes Shrake–Rupley about four times faster in batch and trajectory work. In its filter mode the table gives exactly the areas of the calculation without it. The options themselves are listed on the [Algorithms](guide/algorithms.mdx) page.

<nav class="jump" aria-label="On this page">
<a href="#the-solvent-accessible-surface">The surface</a>
<a href="#shrake-rupley-test-points">Shrake–Rupley</a>
<a href="#lee-richards-slices">Lee–Richards</a>
<a href="#the-bitmask-lookup-table">Bitmask table</a>
<a href="#table-mode-and-filter-mode">Table and filter</a>
<a href="#speed-and-accuracy">Speed and accuracy</a>
</nav>

## The solvent accessible surface

A water molecule is modelled as a sphere of radius 1.4 Å, the probe. Roll it over the atoms of a molecule, which are spheres of their van der Waals radii, and its center traces the solvent accessible surface (SAS). An equivalent picture is to grow every atom by the probe radius, to *r* + 1.4 Å: the SAS is the part of each grown sphere that lies outside all the others. The area of that part, summed over the atoms, is the SASA.

The atom radii come from a classifier, which assigns a radius to each atom from its residue and atom names (see [Classifiers](guide/classifiers.mdx)). Everything below works on the grown spheres.

## Shrake–Rupley: test points {#shrake-rupley-test-points}

Shrake and Rupley (1973) place a fixed set of test points, evenly spread over a unit sphere, on every grown atom. A point is buried if it lies inside the grown sphere of any neighbor, and exposed otherwise. The exposed area of the atom is its sphere area times the exposed fraction of the points:

```text
SASA(i) = 4π (rᵢ + 1.4)² × exposed points / all points
```

<figure class="xfig" data-xfig="sr"><figcaption>Atom <em>i</em> grown by the probe radius carries the test points (here 36, in one plane). The points inside the grown sphere of the neighbor <em>j</em> are buried (filled); the others are exposed (open).</figcaption></figure>

`zsasa` spreads the points with the golden-section spiral used by FreeSASA, 100 by default (`--n-points`). Only atoms closer than the sum of the two grown radii can bury a point, so a cell grid first finds these neighbors. For each atom, the plain calculation then tests every point against the neighbors with a distance comparison. With 128 points and 30 neighbors that is up to 3,840 tests per atom, and it is this loop that the bitmask table replaces.

The sampling causes a small error that shrinks as the number of points grows; at the default 100 points the totals of the bundled examples are within 0.9% of the converged value (see [Accuracy](guide/algorithms.mdx#accuracy)).

## Lee–Richards: slices {#lee-richards-slices}

Lee and Richards (1971) cut each grown atom into thin parallel slices. In a slice, every atom that reaches the plane is a circle, and the exposed part of the atom's circle is a set of arcs that can be computed exactly. The arc lengths times the slice thickness, summed over the slices, give the area.

<figure class="xfig" data-xfig="lr"><figcaption>One slice through a group of atoms. Each grown atom that the plane cuts is a circle; the arcs outside all other circles (orange) are the exposed parts.</figcaption></figure>

The thickness of the slices (`--n-slices`, 20 per atom by default) is the only approximation. Lee–Richards is about five times slower than Shrake–Rupley in `zsasa` and has no table mode.

## The bitmask lookup table

The shape of what a neighbor buries is always the same: a cap of the sphere around the direction of the neighbor. Two numbers fix it:

- the **direction** from *i* to *j*, and
- the **opening** of the cap, the angle α between that direction and the edge of the cap. It follows from the two grown radii and the distance *d* between the atoms (law of cosines), and the table uses its cosine *t*:

```text
t = cos α = (Rᵢ² + d² − Rⱼ²) / (2 Rᵢ d)
```

<figure class="xfig" data-xfig="cap"><figcaption>The test points that <em>j</em> buries form a cap around the direction of <em>j</em>. Its opening α depends only on the two radii and the distance.</figcaption></figure>

Every atom carries the same arrangement of test points. A neighbor with the same direction and the same *t* therefore always buries the same points, whatever the atom. This allows the work to be done in advance: divide the directions into cells and *t* into bins, and store for each pair of cell and bin the set of buried points as a string of bits, one bit per point.

<figure class="xfig" data-xfig="table"><figcaption>The table holds one mask per direction cell and <em>t</em> bin (a few shown, in one plane). The table mode of <code>zsasa</code> divides the directions into 24 × 24 cells on an octahedral map of the sphere and <em>t</em> into 256 bins.</figcaption></figure>

At run time each atom starts with all bits set (all points visible). For each neighbor, the cell and the bin are found with a few arithmetic operations, and the neighbor's mask clears its points:

```text
visible &= ~mask      one AND per 64 points
```

<figure class="xfig" data-xfig="bits"><figcaption>Two neighbors clear their points from the visible bits; counting the bits left (<code>popcount</code>, one instruction per 64 bits) gives the exposed points. With 128 points a neighbor costs two 64-bit operations instead of up to 128 distance tests.</figcaption></figure>

This idea goes back to Le Grand and Merz (1993) and is also used by [Lahuta](https://github.com/bisejdiu/lahuta). `zsasa` evaluates the cells and bins of four neighbors at a time with SIMD vectors.

## Table mode and filter mode

The table knows the mask of a neighbor at the *center* of each cell and bin, but a real neighbor lies anywhere inside them. The two modes handle this differently.

**Table mode** (`--bitmask=table`) uses the mask as it is. Points near the edge of the cap can then fall on the wrong side: the table buries a point that the real neighbor leaves exposed, or the other way round. These errors do not average out. Total SASA comes out about 0.7% low at 128 points, and the offset does not shrink with more points.

**Filter mode** (`--bitmask=filter`) stores two masks for each cell and bin:

- the **inner** mask: points buried by *every* neighbor position and opening in the cell and bin, and
- the **outer** mask: points buried by *at least one* of them.

A point in the inner mask is buried, and a point outside the outer mask is untouched by this neighbor, both without a distance test. Only the points in between, a thin band along the edge of the cap, go through the same distance test as the plain calculation. The result is therefore exactly that of Shrake–Rupley without the table, in `f32` and in `f64`. The table resolution only changes the speed: a finer table leaves a thinner band. The filter table of `zsasa` has 40 × 40 direction cells and 64 bins up to 256 points, and 32 × 32 cells and 128 bins above.

Move the neighbor in the figure below and switch between the modes.

<figure class="xfig xfig--live" data-xfig="modes"><figcaption>Atom <em>i</em> with 48 test points and a neighbor <em>j</em>; the shaded wedge is the direction cell that <em>j</em> falls in. <strong>Standard</strong>: every point is decided by a distance test. <strong>Table</strong>: the mask of a neighbor at the center of the cell and bin (dashed) decides every point; magenta rings mark the points it gets wrong. <strong>Filter</strong>: the table decides the points inside the inner mask and outside the outer mask; the points in the orange band go through the distance test, and the result is that of the standard mode.</figcaption></figure>

The filter mode takes up to 14% longer than the table mode and returns the areas of the standard mode; it is the bitmask mode to use unless the last few percent of speed matter more than an offset of about 0.7% (about 2% on trajectories with explicit hydrogens).

## Speed and accuracy

`zsasa` 0.15.0, 128 points, `f32`, Apple M4 (10 threads), from the [Benchmarks](benchmarks/index.md) pages:

| Workload | Filter mode vs standard | Table mode vs standard | Difference from standard SR |
|---|---:|---:|---|
| Batch, AFDB *E. coli* and Human proteomes | 3.7–3.8× faster | 4.2× faster | filter: none; table: −0.66% median |
| MD trajectories (3,858 to 33,377 atoms) | 3.6–3.8× faster | – | filter: none; table: about −2% |
| Single file, 107,500 to 4.5 million atoms (100 points) | 1.2–1.9× faster | 1.1–2.0× faster | filter: none |

A single small structure gains little: below about 25,000 atoms one `calc` run takes as long with either bitmask mode as without. The table adds about 2 MB of memory.

```bash
zsasa batch --bitmask=filter --n-points=128 input_dir/ output_dir/
zsasa traj --bitmask=filter --n-points=128 trajectory.xtc topology.pdb
```

```python
from zsasa import calculate_sasa
result = calculate_sasa(coords, radii, n_points=128, bitmask="filter")
```

## References

- Shrake, A.; Rupley, J. A. Environment and Exposure to Solvent of Protein Atoms. Lysozyme and Insulin. *J. Mol. Biol.* 1973, 79(2), 351–371.
- Lee, B.; Richards, F. M. The Interpretation of Protein Structures: Estimation of Static Accessibility. *J. Mol. Biol.* 1971, 55(3), 379–400.
- Le Grand, S. M.; Merz, K. M. Rapid Approximation to Molecular Surface Area via the Use of Boolean Logic and Look-Up Tables. *J. Comput. Chem.* 1993, 14(3), 349–352.
- [Lahuta](https://github.com/bisejdiu/lahuta): bitmask neighbor occlusion for SASA.
