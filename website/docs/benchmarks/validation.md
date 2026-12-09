# SASA Validation

Validation compares total SASA from `zsasa` with established implementations on the same inputs: FreeSASA for static structures and MDTraj for trajectory frames. All values are from `zsasa` 0.15.0.

## Static structure validation against FreeSASA

The static set is the *E. coli* K-12 AlphaFold proteome, 4,370 structures, evaluated at 64, 128, 256, 512 and 1,024 sphere points.

<div data-chart="validation/static-diff"></div>

In the standard f64 mode `zsasa` and FreeSASA agree to within floating-point noise on every structure, so the points form a flat line at zero. The bitmask filter mode returns the same areas as the standard mode, structure by structure, in f64 and in f32. The bitmask table mode reports slightly less area than FreeSASA, with a spread that narrows as the structure grows.

<div data-chart="validation/static-points"></div>

The table-mode difference is a systematic offset rather than sampling noise. The table decides each sphere point from a neighbor placed at the center of its direction cell, so points near the edge of an occluded cap can land on the wrong side. The median stays near −0.7% at every point count, and more sphere points narrow the spread without moving the median. The filter mode keeps the table only for the points it can decide for every neighbor position in the cell and sends the points near the cap edge through the distance test, which removes the offset (see [Algorithms](../guide/algorithms.mdx#table-and-filter-modes)).

For scale, two independent implementations of the same algorithm differ by a similar amount: in the table below RustSASA differs from FreeSASA by 0.28% on average at 128 points, with a maximum of 2.15%.

<div data-table="validation/static-summary"></div>

"Mean" and "max" are over the absolute relative difference from FreeSASA. Lahuta's bitmask mode supports 64 to 256 sphere points, so it has no row at 1,024.

## Trajectory validation against MDTraj

Trajectory validation uses 1,001 frames of the 5wvo_C ATLAS trajectory, with explicit hydrogens and the NACCESS classifier. The MDTraj reference is computed one frame at a time.

<div data-chart="validation/md-points"></div>

Called through its MDTraj integration, which uses MDTraj's element radii, `zsasa` agrees with MDTraj without bias: the median difference is within 0.02% at every point count. The band narrows as the point count rises, because the two tools place their sphere points along different axes and that difference averages out.

The CLI differs from MDTraj by a nearly constant −0.17% to −0.20%. That offset comes from the radius set, not the algorithm: the CLI runs use the NACCESS classifier, and MDTraj uses its own element radii. The filter mode gives the same per-frame totals as the standard mode, so its line lies on the CLI f64 line.

<div data-chart="validation/md-bitmask"></div>

On this explicit-hydrogen trajectory the table mode is about 1.9% below the standard mode, a larger offset than for static structures. The filter mode has no offset, frame by frame. An experimental bias-correction option of the table mode removes most of the offset. It is planned for removal: the filter mode gives the areas without the offset.

<div data-table="validation/md-summary"></div>

## Reproducibility notes

- Static validation: 4,370 *E. coli* K-12 AFDB structures, 60 Shrake–Rupley conditions.
- Trajectory validation: 5wvo_C, 1,001 frames, 95 conditions.
- Sphere-point counts: 64, 128, 256, 512 and 1,024.
- The charts are computed from the per-structure and per-frame records in the `zsasa-benchmarks` result database, using the validation runs of the 0.15.0 session, as in the paper.
