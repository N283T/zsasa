/-
Pure Lean 4 formalization of the exact containment early exit, inner-mask
early exit, and outer-mask redundant-neighbor skipping rules used in
`src/shrake_rupley_sandwich.zig`.

Zero Mathlib dependency, zero `sorry`, zero custom axioms.
Checks cleanly with Lean 4.36.0 via `lean proofs/SandwichPruningSoundness.lean`.

Note: `proofs/SandwichSoundness.lean` proves the real-analytic cap and cell
radius bounds using Mathlib. This file proves the bitmask/word pruning and
containment-exit logic in pure Lean 4 core (no Mathlib, compiles in <1s).
-/

namespace SandwichPruningSoundness

/-- Word-level bitmask operations (64 test points per word). -/
abbrev MaskWord := UInt64

/-- Test whether bit `b` (`0..63`) is set in `w`. -/
def bitSet (w : MaskWord) (b : Fin 64) : Prop :=
  w.toBitVec[b.val] = true

/-- Equivalent mask-bit characterization matching the Zig expression
`(w & (1u64 << b)) != 0`. -/
theorem bitSet_iff_and_ne_zero (w : MaskWord) (b : Fin 64) :
    bitSet w b ↔ (w &&& (1 <<< b.val.toUInt64)) ≠ 0 := by
  unfold bitSet
  have hlt : b.val < 64 := b.isLt
  have hget : (w &&& (1 <<< b.val.toUInt64)).toBitVec[b.val] = w.toBitVec[b.val] := by
    simp [Nat.mod_eq_of_lt hlt]
  constructor
  · intro h hz
    have : (w &&& (1 <<< b.val.toUInt64)).toBitVec[b.val] = false := by
      rw [hz]; simp
    rw [hget, h] at this
    exact Bool.noConfusion this
  · intro hne
    cases h : w.toBitVec[b.val] with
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
      by_cases heq : i = b.val
      · subst heq; simp [h]
      · intro _ hle
        omega

/-- Bitwise helper: `(w &&& ~~~clear) = 0` implies every bit set in `w` is also
set in `clear`. -/
theorem bit_clear_all {w clear : MaskWord} (h : (w &&& ~~~clear) = 0) (b : Fin 64) :
    bitSet w b → bitSet clear b := by
  unfold bitSet
  intro hw
  have hbit : (w &&& ~~~clear).toBitVec[b.val] = false := by
    rw [h]; simp
  simp [hw] at hbit
  exact hbit

/-- Abstract model of a single word of test points on atom `i`.
`buried` is the true set of test points buried by all neighbors processed so far.
`vis` is the surviving visibility bitmask: every set bit might still be exposed,
every cleared bit is guaranteed buried. -/
structure SandwichWordState where
  vis : MaskWord
  allMask : MaskWord
  buried : Fin 64 → Prop
  /-- Every point outside `vis` (within `allMask`) is truly buried. -/
  vis_sound : ∀ b : Fin 64, bitSet allMask b → ¬ bitSet vis b → buried b

/-- Theorem 1 (`sphere_containment_buries_all`):
If neighbor sphere `j` (radius `s`, center distance `D`) satisfies `D + r < s`
(strict containment, scaled to integers for Mathlib-free verification — exact same
triangle inequality over `ℝ`), then every test point `p` at distance `r` from
atom `i` satisfies `dist(p, j) ≤ D + r < s`, so every test point is buried and
the atom's exact SASA is `0`. -/
theorem sphere_containment_buries_all {D r s dist_pj : Int}
    (htri : dist_pj ≤ D + r) (hcontain : D + r < s) :
    dist_pj < s :=
  Int.lt_of_le_of_lt htri hcontain

/-- Corollary: a sphere-containment neighbor reduces the surviving exposed count to `0`
for every point domain `P`. -/
theorem sphere_containment_zero_exposed {P : Type}
    (buried : P → Prop) (hburied : ∀ p : P, buried p) :
    ¬ ∃ p : P, ¬ buried p := by
  intro ⟨p, hp⟩
  exact hp (hburied p)

/-- Theorem 2 (`inner_all_buried_early_exit`):
After clearing the union of `inner` masks from `allMask`, if the surviving
visibility word is `0`, then every valid test point in `allMask` is truly buried
by already-processed neighbors. Remaining neighbors cannot un-bury any point, so
aborting remaining neighbor lookups and distance tests is exact. -/
theorem inner_all_buried_early_exit (st : SandwichWordState)
    (hzero : st.vis = 0) :
    ∀ b : Fin 64, bitSet st.allMask b → st.buried b := by
  intro b hall
  apply st.vis_sound b hall
  rw [hzero]
  unfold bitSet
  simp

/-- Multi-word version of `inner_all_buried_early_exit`:
If the bitwise OR across all words is `0`, then every word is `0` and every
test point of the atom is buried. -/
theorem multiword_or_zero_implies_all_zero (words : List MaskWord)
    (hor : words.foldl (· ||| ·) 0 = 0) :
    ∀ w ∈ words, w = 0 := by
  have haux : ∀ (acc : MaskWord) (ws : List MaskWord),
      ws.foldl (· ||| ·) acc = 0 → acc = 0 ∧ ∀ w ∈ ws, w = 0 := by
    intro acc ws
    induction ws generalizing acc with
    | nil =>
      intro h
      exact ⟨h, fun _ hw => nomatch hw⟩
    | cons x xs ih =>
      intro h
      simp only [List.foldl_cons] at h
      have ⟨hor0, hxs⟩ := ih (acc ||| x) h
      have hacc_x : acc = 0 ∧ x = 0 := by
        constructor
        · apply UInt64.eq_of_toBitVec_eq
          apply BitVec.eq_of_getElem_eq
          intro i hi
          have ht : (acc ||| x).toBitVec[i] = false := by rw [hor0]; simp
          simp only [UInt64.toBitVec_or, BitVec.getElem_or, Bool.or_eq_false_iff] at ht
          simpa using ht.1
        · apply UInt64.eq_of_toBitVec_eq
          apply BitVec.eq_of_getElem_eq
          intro i hi
          have ht : (acc ||| x).toBitVec[i] = false := by rw [hor0]; simp
          simp only [UInt64.toBitVec_or, BitVec.getElem_or, Bool.or_eq_false_iff] at ht
          simpa using ht.2
      exact ⟨hacc_x.1, fun w hw => by
        cases hw with
        | head => exact hacc_x.2
        | tail _ hmem => exact hxs w hmem⟩
  exact (haux 0 words hor).2

/-- Theorem 3 (`outer_disjoint_from_surviving_skip`):
If neighbor `j`'s outer mask `outer` over-approximates every point buried by `j`,
and `vis &&& outer = 0`, then neighbor `j` buries NO point still set in `vis`.
Hence skipping exact distance tests for neighbor `j` on this word leaves the
set of surviving exposed points identical. -/
theorem outer_disjoint_from_surviving_skip
    (vis outer : MaskWord)
    (buriesJ : Fin 64 → Prop)
    (houter : ∀ b : Fin 64, buriesJ b → bitSet outer b)
    (hdisj : (vis &&& outer) = 0) :
    ∀ b : Fin 64, bitSet vis b → ¬ buriesJ b := by
  intro b hvis hbj
  have ho : bitSet outer b := houter b hbj
  have hbit : (vis &&& outer).toBitVec[b.val] = false := by
    rw [hdisj]; simp
  unfold bitSet at hvis ho
  simp [hvis, ho] at hbit

/-- Applying `inner` clears a subset of `vis` while preserving `vis_sound`. -/
theorem apply_inner_preserves_sound (st : SandwichWordState)
    (inner : MaskWord) (buriesJ : Fin 64 → Prop)
    (hinner : ∀ b : Fin 64, bitSet inner b → buriesJ b) :
    ∀ b : Fin 64, bitSet st.allMask b → ¬ bitSet (st.vis &&& ~~~inner) b →
      (st.buried b ∨ buriesJ b) := by
  intro b hall hn
  unfold bitSet at hn
  simp at hn
  cases hv : st.vis.toBitVec[b.val] with
  | false =>
    left
    apply st.vis_sound b hall
    unfold bitSet
    simp [hv]
  | true =>
    exact Or.inr (hinner b (hn hv))

end SandwichPruningSoundness
