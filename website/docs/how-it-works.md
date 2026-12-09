---
description: "How zsasa computes solvent accessible surface area: Shrake-Rupley test points and the bitmask lookup table in its table and filter modes, with figures. Lee-Richards at the end."
---

# How zsasa computes SASA

`zsasa` computes SASA with the Shrake–Rupley algorithm by default, in one of three modes. All three start from the same test points on each atom; they differ in how they decide which points a neighbor buries.

<div class="xcards">
<a class="xcard" href="#shrake-rupley-test-points"><span class="xcard__fig" data-xmini="standard"></span><span class="xcard__k">Standard</span><span class="xcard__h">A distance test for every point</span><span class="xcard__p">The reference result. The default.</span></a>
<a class="xcard" href="#table-mode"><span class="xcard__fig" data-xmini="table"></span><span class="xcard__k"><code>--bitmask=table</code></span><span class="xcard__h">One precomputed mask per neighbor</span><span class="xcard__p">Fastest, but about 0.7% less area.</span></a>
<a class="xcard xcard--pick" href="#filter-mode"><span class="xcard__fig" data-xmini="filter"></span><span class="xcard__k"><code>--bitmask=filter</code><span class="xcard__tag">recommended</span></span><span class="xcard__h">Two masks; test only the edge</span><span class="xcard__p">The standard result, 3.6–3.8× faster in batch and MD.</span></a>
</div>

The options are listed on the [Algorithms](guide/algorithms.mdx) page.

## The solvent accessible surface

Water is modelled as a probe sphere of radius 1.4 Å. Grow every atom by the probe radius, to *r* + 1.4 Å: the solvent accessible surface is the part of each grown sphere that lies outside all the others, and SASA is its area. The atom radii come from a [classifier](guide/classifiers.mdx).

## Shrake–Rupley: test points {#shrake-rupley-test-points}

Shrake and Rupley (1973) place a fixed set of evenly spread test points on every grown atom. A point inside the grown sphere of a neighbor is buried; the exposed area of the atom is its sphere area times the fraction of points left:

```text
SASA(i) = 4π (rᵢ + 1.4)² × exposed points / all points
```

<figure class="xfig" data-xfig="sr"><figcaption>Atom <em>i</em> with its test points (36, in one plane). The points inside the grown sphere of the neighbor <em>j</em> are buried (filled).</figcaption></figure>

`zsasa` uses the golden-section spiral of FreeSASA, 100 points by default (`--n-points`), and a cell grid to find the neighbors. The plain calculation tests every point against every neighbor: with 128 points and 30 neighbors, up to 3,840 distance tests per atom. The bitmask table replaces this loop.

## The bitmask lookup table

What a neighbor buries is always a cap around its direction. Two numbers fix the cap: the **direction** from *i* to *j*, and its **opening** α, which follows from the two grown radii and the distance *d*:

```text
t = cos α = (Rᵢ² + d² − Rⱼ²) / (2 Rᵢ d)
```

<figure class="xfig" data-xfig="cap"><figcaption>The points that <em>j</em> buries form a cap around its direction, with opening α.</figcaption></figure>

Every atom carries the same test points, so the same direction and *t* always bury the same points. The work can be done in advance: divide the directions into cells and *t* into bins, and store for each cell and bin the buried points as bits.

<figure class="xfig" data-xfig="table"><figcaption>One mask per direction cell and <em>t</em> bin (a few shown, in one plane). The table mode of <code>zsasa</code> uses 24 × 24 cells on an octahedral map of the sphere and 256 bins.</figcaption></figure>

At run time each neighbor looks up its mask and clears its points, one AND per 64 points; counting the bits left gives the exposed points. This idea goes back to Le Grand and Merz (1993) and is also used by [Lahuta](https://github.com/bisejdiu/lahuta).

<figure class="xfig" data-xfig="bits"><figcaption>Two neighbors clear their points from the visible bits; <code>popcount</code> counts the rest. With 128 points a neighbor costs two 64-bit operations instead of up to 128 distance tests.</figcaption></figure>

## Table mode and filter mode

The table holds the mask of a neighbor at the *center* of each cell and bin; a real neighbor lies anywhere inside them.

### Table mode {#table-mode}

`--bitmask=table` uses the mask as it is. Points near the edge of the cap can fall on the wrong side, and the errors do not average out: total SASA is about 0.7% low at 128 points, at any number of points.

### Filter mode {#filter-mode}

`--bitmask=filter` stores two masks per cell and bin: **inner**, the points buried for *every* position in the cell and bin, and **outer**, the points buried for *at least one*. Inner points are buried and points outside outer are untouched, without a distance test. Only the band in between, along the edge of the cap, goes through the distance test of the plain calculation, so the result is exactly that of standard SR, in `f32` and `f64`. A finer table only makes the band thinner: the filter table has 40 × 40 cells and 64 bins up to 256 points, 32 × 32 and 128 above.

Move the neighbor and switch modes:

<figure class="xfig xfig--live" data-xfig="modes"><figcaption>The shaded wedge is the cell of <em>j</em>. <strong>Table</strong>: the dashed circle is <em>j</em> as the table sees it; magenta rings mark wrong points. <strong>Filter</strong>: only the points in the orange band are tested, and the result is that of the standard mode.</figcaption></figure>

The filter mode takes up to 14% longer than the table mode. Use it unless the last few percent of speed matter more than an offset of about 0.7% (about 2% on trajectories with explicit hydrogens).

## Speed and accuracy

`zsasa` 0.15.0, 128 points, `f32`, Apple M4, 10 threads ([Benchmarks](benchmarks/index.md)):

| Workload | Filter vs standard | Table vs standard | Area vs standard |
|---|---:|---:|---|
| Batch, AFDB *E. coli* and Human | 3.7–3.8× faster | 4.2× faster | filter: same; table: −0.66% median |
| MD trajectories, 3,858 to 33,377 atoms | 3.6–3.8× faster | – | filter: same; table: about −2% |
| Single file, 0.1 to 4.5 million atoms (100 points) | 1.2–1.9× faster | 1.1–2.0× faster | filter: same |

Below about 25,000 atoms a single `calc` run gains nothing. The table adds about 2 MB of memory.

```bash
zsasa batch --bitmask=filter --n-points=128 input_dir/ output_dir/
zsasa traj --bitmask=filter --n-points=128 trajectory.xtc topology.pdb
```

```python
from zsasa import calculate_sasa
result = calculate_sasa(coords, radii, n_points=128, bitmask="filter")
```

## Lee–Richards: slices {#lee-richards-slices}

The other algorithm (`--algorithm=lr`). Lee and Richards (1971) cut each grown atom into thin slices. In a slice every atom is a circle, and the exposed arcs of the atom's circle are computed exactly; arc length times slice thickness, summed over the slices, gives the area.

<figure class="xfig" data-xfig="lr"><figcaption>One slice: the arcs outside all other circles (orange) are exposed.</figcaption></figure>

The slice thickness (`--n-slices`, 20 by default) is its only approximation. It is about five times slower than Shrake–Rupley and has no bitmask mode.

## References

- Shrake, A.; Rupley, J. A. Environment and Exposure to Solvent of Protein Atoms. Lysozyme and Insulin. *J. Mol. Biol.* 1973, 79(2), 351–371.
- Lee, B.; Richards, F. M. The Interpretation of Protein Structures: Estimation of Static Accessibility. *J. Mol. Biol.* 1971, 55(3), 379–400.
- Le Grand, S. M.; Merz, K. M. Rapid Approximation to Molecular Surface Area via the Use of Boolean Logic and Look-Up Tables. *J. Comput. Chem.* 1993, 14(3), 349–352.
- [Lahuta](https://github.com/bisejdiu/lahuta): bitmask neighbor occlusion for SASA.
