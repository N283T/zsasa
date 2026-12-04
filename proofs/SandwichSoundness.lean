/-
Soundness of the two masks of `src/shrake_rupley_sandwich.zig`.

A test point `p` of atom `i` is buried by neighbor `j` when it lies inside the
neighbor sphere. With `d` the unit direction to the neighbor this is the cap
condition `c < ⟪p, d⟫` (`buried_iff_cap`). The lookup table knows `d` only up to
the cell it falls in (center `m`, angular radius `ρ`) and `c` only up to its bin
`[lo, hi)`. `inner_sound` and `outer_sound` show that the two masks built from
`m`, `ρ`, `lo` and `hi` bracket the exact answer for every such `d` and `c`.

Checked with Lean 4.36.0 and Mathlib.
-/
import Mathlib

open InnerProductGeometry

variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]

/-- The distance test of the exact kernel is a cap condition on the unit sphere. -/
theorem buried_iff_cap {p d : V} (hp : ‖p‖ = 1) (hd : ‖d‖ = 1) {r D s : ℝ}
    (hr : 0 < r) (hD : 0 < D) :
    ‖r • p - D • d‖ ^ 2 < s ^ 2 ↔ (r ^ 2 + D ^ 2 - s ^ 2) / (2 * r * D) < inner ℝ p d := by
  have h : ‖r • p - D • d‖ ^ 2 = r ^ 2 - 2 * r * D * inner ℝ p d + D ^ 2 := by
    rw [norm_sub_sq_real, norm_smul, norm_smul, hp, hd, inner_smul_left, inner_smul_right]
    simp [abs_of_pos hr, abs_of_pos hD]
    ring
  rw [h, div_lt_iff₀ (by positivity)]
  constructor <;> intro h' <;> nlinarith

theorem inner_eq_cos_angle {p d : V} (hp : ‖p‖ = 1) (hd : ‖d‖ = 1) :
    inner ℝ p d = Real.cos (angle p d) := by
  rw [cos_angle, hp, hd]; simp

/-- Inner mask: a point set there is buried for every direction of the cell and
every threshold of the bin. -/
theorem inner_sound {m d p : V} (hp : ‖p‖ = 1) (hd : ‖d‖ = 1) {ρ c hi : ℝ}
    (hcell : angle m d ≤ ρ) (hwrap : angle m p + ρ ≤ Real.pi)
    (hmask : hi ≤ Real.cos (angle m p + ρ)) (hbin : c < hi) :
    c < inner ℝ p d := by
  rw [inner_eq_cos_angle hp hd]
  have htri : angle p d ≤ angle m p + ρ := by
    have := angle_le_angle_add_angle p m d
    rw [angle_comm p m] at this
    linarith
  have := Real.cos_le_cos_of_nonneg_of_le_pi (angle_nonneg p d) hwrap htri
  linarith

/-- Outer mask: a point not set there is exposed to this neighbor for every
direction of the cell and every threshold of the bin. -/
theorem outer_sound {m d p : V} (hp : ‖p‖ = 1) (hd : ‖d‖ = 1) {ρ c lo : ℝ}
    (hcell : angle m d ≤ ρ)
    (hmask : Real.cos (max (angle m p - ρ) 0) < lo) (hbin : lo ≤ c) :
    ¬ c < inner ℝ p d := by
  rw [inner_eq_cos_angle hp hd, not_lt]
  have htri : max (angle m p - ρ) 0 ≤ angle p d := by
    have := angle_le_angle_add_angle m d p
    rw [angle_comm d p] at this
    exact max_le (by linarith) (angle_nonneg p d)
  have := Real.cos_le_cos_of_nonneg_of_le_pi (le_max_right _ _) (angle_le_pi p d) htri
  linarith

/-- Cell radius: a direction cell is the central projection of a planar convex
polygon (one face piece of the octahedral map), so each of its points is a
convex combination of the corners. If every corner makes an angle of at most
`ρ ≤ π / 2` with the cell center `m` (stated here as `t * ‖v i‖ ≤ ⟪m, v i⟫`
with `t = cos ρ ≥ 0` and `‖m‖ = 1`), then so does every point of the cell.
The table can therefore take `ρ` as the largest corner angle. -/
theorem cell_radius_sound {ι : Type*} (s : Finset ι) (m : V) (v : ι → V) (w : ι → ℝ)
    {t : ℝ} (ht : 0 ≤ t) (hw : ∀ i ∈ s, 0 ≤ w i)
    (hcorner : ∀ i ∈ s, t * ‖v i‖ ≤ inner ℝ m (v i)) :
    t * ‖∑ i ∈ s, w i • v i‖ ≤ inner ℝ m (∑ i ∈ s, w i • v i) := by
  have hnorm : ‖∑ i ∈ s, w i • v i‖ ≤ ∑ i ∈ s, w i * ‖v i‖ := by
    refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun i hi => ?_)
    rw [norm_smul, Real.norm_of_nonneg (hw i hi)]
  calc t * ‖∑ i ∈ s, w i • v i‖
      ≤ t * ∑ i ∈ s, w i * ‖v i‖ := mul_le_mul_of_nonneg_left hnorm ht
    _ = ∑ i ∈ s, w i * (t * ‖v i‖) := by rw [Finset.mul_sum]; congr 1; ext i; ring
    _ ≤ ∑ i ∈ s, w i * inner ℝ m (v i) :=
        Finset.sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (hcorner i hi) (hw i hi)
    _ = inner ℝ m (∑ i ∈ s, w i • v i) := by
        rw [inner_sum]; congr 1; ext i; rw [inner_smul_right]
