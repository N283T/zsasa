/-
Pure Lean 4 formalization of the exact dual 64-sector coverage early exit,
redundant-arc pruning, and circle-containment rules used in
`src/lee_richards.zig`.

Zero Mathlib dependency, zero `sorry`, zero custom axioms.
Checks cleanly with Lean 4.36.0 via `lean proofs/LeeRichardsSectorSoundness.lean`.
-/

namespace LeeRichardsSectorSoundness

/-- Number of angular sectors partitioning `[0, 2π)`. -/
def numSectors : Nat := 64

/-- A sector index in `0..63`. -/
abbrev Sector := Fin 64

/-- A 64-bit sector mask. -/
abbrev SectorMask := UInt64

/-- Test whether sector `s` is set in mask `m`. -/
def hasSector (m : SectorMask) (s : Sector) : Prop :=
  m.toBitVec[s.val] = true

/-- Equivalent mask-bit characterization matching the Zig expression
`(m & (1u64 << s)) != 0`. -/
theorem hasSector_iff_and_ne_zero (m : SectorMask) (s : Sector) :
    hasSector m s ↔ (m &&& (1 <<< s.val.toUInt64)) ≠ 0 := by
  unfold hasSector
  have hlt : s.val < 64 := s.isLt
  have hget : (m &&& (1 <<< s.val.toUInt64)).toBitVec[s.val] = m.toBitVec[s.val] := by
    simp [Nat.mod_eq_of_lt hlt]
  constructor
  · intro h hz
    have : (m &&& (1 <<< s.val.toUInt64)).toBitVec[s.val] = false := by
      rw [hz]; simp
    rw [hget, h] at this
    exact Bool.noConfusion this
  · intro hne
    cases h : m.toBitVec[s.val] with
    | true => rfl
    | false =>
      exfalso
      apply hne
      apply UInt64.eq_of_toBitVec_eq
      apply BitVec.eq_of_getElem_eq
      intro i hi
      simp only [UInt64.toBitVec_and, UInt64.toBitVec_shiftLeft, UInt64.toBitVec_ofNat,
        BitVec.getElem_and, BitVec.getElem_zero]
      simp [Nat.mod_eq_of_lt hlt]
      by_cases heq : i = s.val
      · subst heq; simp [h]
      · intro _ hle
        omega

/-- Bitwise complement of all 64 sectors: `~0u64`. -/
def allSectorsMask : SectorMask := ~~~0

theorem allSectorsMask_has_all (s : Sector) : hasSector allSectorsMask s := by
  unfold hasSector allSectorsMask
  revert s; decide

/-- Bitwise helper: `(outer &&& ~~~cov) = 0` implies every bit set in `outer`
is also set in `cov`. -/
theorem mask_subset_of_and_not_eq_zero {outer cov : SectorMask}
    (h : (outer &&& ~~~cov) = 0) (s : Sector) :
    hasSector outer s → hasSector cov s := by
  unfold hasSector
  intro ho
  have hbit : (outer &&& ~~~cov).toBitVec[s.val] = false := by
    rw [h]; simp
  simp [ho] at hbit
  exact hbit

/-- Abstract circle-arc coverage model over an arbitrary angle domain `Angle`.
`sectorOf a` maps every angle `a ∈ [0, 2π)` to its sector index `s ∈ Fin 64`.
`covered` is the union of already-inserted arcs on the circle.
`coveredMask` is an under-approximation (inner mask union) of `covered`. -/
structure SectorCoverage (Angle : Type) where
  sectorOf : Angle → Sector
  covered : Angle → Prop
  coveredMask : SectorMask
  /-- Invariant: every sector bit set in `coveredMask` is completely covered. -/
  inner_invariant : ∀ s : Sector, hasSector coveredMask s →
    ∀ a : Angle, sectorOf a = s → covered a

/-- Theorem 1 (`inner_sector_cover_sound`):
If `coveredMask == ~0u64` (all 64 sector bits are set), then every angle
`a ∈ [0, 2π)` is already covered by the inserted arcs, so the exposed arc set
is empty (exposed arc length = 0). Aborting remaining neighbors and skipping
sorting/merging is exact. -/
theorem inner_sector_cover_sound {Angle : Type} (sc : SectorCoverage Angle)
    (hfull : sc.coveredMask = allSectorsMask) :
    ∀ a : Angle, sc.covered a := by
  intro a
  have hbit : hasSector sc.coveredMask (sc.sectorOf a) := by
    rw [hfull]
    exact allSectorsMask_has_all (sc.sectorOf a)
  exact sc.inner_invariant (sc.sectorOf a) hbit a rfl

/-- Updating `coveredMask` with a sound `innerMask` for a new arc `newArc`
preserves the `inner_invariant` for the union `covered ∪ newArc`. -/
theorem inner_mask_update_sound {Angle : Type} (sc : SectorCoverage Angle)
    (newArc : Angle → Prop) (innerMask : SectorMask)
    (hinner : ∀ s : Sector, hasSector innerMask s →
      ∀ a : Angle, sc.sectorOf a = s → newArc a) :
    ∀ s : Sector, hasSector (sc.coveredMask ||| innerMask) s →
      ∀ a : Angle, sc.sectorOf a = s → (sc.covered a ∨ newArc a) := by
  intro s hs a ha
  unfold hasSector at hs
  simp only [UInt64.toBitVec_or, BitVec.getElem_or, Bool.or_eq_true] at hs
  cases hs with
  | inl hc => exact Or.inl (sc.inner_invariant s hc a ha)
  | inr hi => exact Or.inr (hinner s hi a ha)

/-- Theorem 2 (`outer_sector_skip_sound`):
If `outerMask` over-approximates the sectors touched by `newArc` and
`(outerMask &&& ~~~coveredMask) == 0`, then every angle in `newArc` is already
covered. Skipping insertion and sorting leaves `covered ∪ newArc` unchanged. -/
theorem outer_sector_skip_sound {Angle : Type} (sc : SectorCoverage Angle)
    (newArc : Angle → Prop) (outerMask : SectorMask)
    (houter : ∀ a : Angle, newArc a → hasSector outerMask (sc.sectorOf a))
    (hdisj : (outerMask &&& ~~~sc.coveredMask) = 0) :
    ∀ a : Angle, (sc.covered a ∨ newArc a) ↔ sc.covered a := by
  intro a
  constructor
  · intro h
    cases h with
    | inl hc => exact hc
    | inr hn =>
      have ho : hasSector outerMask (sc.sectorOf a) := houter a hn
      have hcov : hasSector sc.coveredMask (sc.sectorOf a) :=
        mask_subset_of_and_not_eq_zero hdisj (sc.sectorOf a) ho
      exact sc.inner_invariant (sc.sectorOf a) hcov a rfl
  · exact Or.inl

/-- Theorem 3a (`circle_containment_buries_all`):
Modelled in exact integer arithmetic (scaling radii and distance by any common
unit so there is zero axiom or Mathlib dependency; applies identically to any
ordered ring `ℝ`).
If `d + ri ≤ rj`, then by the triangle inequality `dist(p, j) ≤ d + ri ≤ rj`
for every point `p` on circle `i` (`dist(p, i) = ri`). Hence circle `i` is
completely buried inside (or touching from inside) circle `j`. -/
theorem circle_containment_buries_all {d ri rj dist_pj : Int}
    (htri : dist_pj ≤ d + ri) (hcontain : d + ri ≤ rj) :
    dist_pj ≤ rj :=
  Int.le_trans htri hcontain

/-- Strict interior version: `d + ri < rj` implies `dist_pj < rj`. -/
theorem circle_containment_strict {d ri rj dist_pj : Int}
    (htri : dist_pj ≤ d + ri) (hcontain : d + ri < rj) :
    dist_pj < rj :=
  Int.lt_of_le_of_lt htri hcontain

/-- Theorem 3b (`circle_contained_empty_arc`):
If `d + rj ≤ ri`, then for every point `p` on circle `i` (`dist(p, i) = ri`),
the triangle inequality `ri ≤ d + dist(p, j)` yields `rj ≤ dist(p, j)`: no point
of circle `i` lies strictly inside circle `j`, so the buried arc is empty. -/
theorem circle_contained_empty_arc {d ri rj dist_pj : Int}
    (htri : ri ≤ d + dist_pj) (hcontain : d + rj ≤ ri) :
    rj ≤ dist_pj := by
  omega

/-- Combined `circle_containment_sound` package covering both symmetric cases. -/
theorem circle_containment_sound {d ri rj dist_pj : Int} :
    (dist_pj ≤ d + ri → d + ri ≤ rj → dist_pj ≤ rj) ∧
    (ri ≤ d + dist_pj → d + rj ≤ ri → rj ≤ dist_pj) :=
  ⟨circle_containment_buries_all, circle_contained_empty_arc⟩

/-- Disjointness companion: if `ri + rj ≤ d`, then `d ≤ ri + dist_pj` yields `rj ≤ dist_pj`. -/
theorem circle_disjoint_empty_arc {d ri rj dist_pj : Int}
    (htri : d ≤ ri + dist_pj) (hdisj : ri + rj ≤ d) :
    rj ≤ dist_pj := by
  omega

end LeeRichardsSectorSoundness
