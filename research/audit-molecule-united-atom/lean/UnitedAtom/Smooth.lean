import UnitedAtom.Coulomb

/-! # Every smooth wave function of compact support is admissible

So the hypotheses of `molecule_floor` are met by the usual core of the Coulomb Hamiltonian: no convergence of
a Coulomb integral is taken for granted. -/

open MeasureTheory
open scoped BigOperators

namespace UnitedAtom

variable {N : ℕ}

theorem locInt_inv_dist (R : E3) : LocallyIntegrable fun y : E3 => (dist y R)⁻¹ := by
  have h0 : LocallyIntegrable fun y : E3 => ‖y‖⁻¹ := by
    refine locallyIntegrable_of_norm_le_rpow (C := 1) (α := 1) (by simp) (by simp) ?_ ?_
    · refine .of_forall fun x => ?_
      rw [Real.rpow_neg_one, one_mul, norm_inv, norm_norm]
    · exact (measurable_norm.inv).aestronglyMeasurable
  rw [locallyIntegrable_iff] at h0 ⊢
  intro K hK
  have hK' : IsCompact ((fun y => y + R) ⁻¹' K) := by
    simpa using (Homeomorph.addRight R).isCompact_preimage.mpr hK
  have h1 := h0 _ hK'
  have hm : MeasurePreserving (fun y : E3 => y + R) volume volume := measurePreserving_add_right _ R
  rw [← hm.integrableOn_comp_preimage (Homeomorph.addRight R).measurableEmbedding]
  refine h1.congr_fun (fun y _ => ?_) (hK'.measurableSet)
  simp [dist_eq_norm]

/-- A locally integrable function of one electron is locally integrable on configuration space. -/
theorem locInt_coord {f : E3 → ℝ} (hf : LocallyIntegrable f) (i : Fin N) :
    LocallyIntegrable fun x : Config N => f (x i) := by
  rw [locallyIntegrable_iff]
  intro K hK
  obtain ⟨r, hr⟩ := hK.isBounded.subset_closedBall 0
  let B : Set E3 := Metric.closedBall 0 r
  have hB : IsCompact B := isCompact_closedBall 0 r
  let g : Fin N → E3 → ℝ := fun k => B.indicator (if k = i then f else fun _ => 1)
  have hg : ∀ k, Integrable (g k) := by
    intro k
    refine (integrable_indicator_iff hB.measurableSet).mpr ?_
    split_ifs
    · exact hf.integrableOn_isCompact hB
    · exact (continuous_const.locallyIntegrable).integrableOn_isCompact hB
  have hp : Integrable fun x : Config N => ∏ k, g k (x k) := Integrable.fintype_prod hg
  refine (hp.integrableOn (s := K)).congr_fun (fun x hx => ?_) hK.measurableSet
  have hxB : ∀ k, x k ∈ B := fun k => by
    have h1 := hr hx
    rw [mem_closedBall_zero_iff] at h1
    exact mem_closedBall_zero_iff.mpr ((norm_le_pi_norm x k).trans h1)
  simp only [g, Set.indicator_of_mem (hxB _)]
  rw [Finset.prod_eq_single i (fun k _ hk => by simp [hk]) (by simp)]
  simp

/-- `x ↦ x` with `xᵢ` replaced by `xᵢ - xⱼ`. -/
def shear (i j : Fin N) (h : i ≠ j) : Config N ≃ₗ[ℝ] Config N where
  toFun x := x - Pi.single i (x j)
  invFun x := x + Pi.single i (x j)
  map_add' x y := by simp [Pi.single_add]; abel
  map_smul' c x := by simp [Pi.single_smul, smul_sub]
  left_inv x := by simp [h.symm]
  right_inv x := by simp [h.symm]

theorem locInt_comp_linear {F : Config N → ℝ} (hF : LocallyIntegrable F)
    (e : Config N ≃ₗ[ℝ] Config N) : LocallyIntegrable fun x => F (e x) := by
  let E := e.toContinuousLinearEquiv.toHomeomorph
  have hE : (E : Config N → Config N) = e := rfl
  rw [locallyIntegrable_iff]
  intro K hK
  have hK' : IsCompact (E '' K) := hK.image E.continuous
  have h1 : IntegrableOn F (E '' K) (Measure.map E volume) := by
    have : Measure.map (e : Config N →ₗ[ℝ] Config N) volume = _ :=
      Measure.map_linearMap_addHaar_eq_smul_addHaar volume (LinearEquiv.isUnit_det' e).ne_zero
    change IntegrableOn F (E '' K) (Measure.map (e : Config N →ₗ[ℝ] Config N) volume)
    rw [this]
    unfold IntegrableOn
    rw [Measure.restrict_smul]
    exact (hF.integrableOn_isCompact hK').smul_measure ENNReal.ofReal_ne_top
  rw [E.measurableEmbedding.integrableOn_map_iff, Set.preimage_image_eq _ E.injective] at h1
  exact h1

theorem locInt_sum {ι : Type*} (s : Finset ι) {f : ι → Config N → ℝ}
    (h : ∀ i ∈ s, LocallyIntegrable (f i)) : LocallyIntegrable fun x => ∑ i ∈ s, f i x := by
  rw [locallyIntegrable_iff]
  intro K hK
  exact integrable_finsetSum s fun i hi => (h i hi).integrableOn_isCompact hK

theorem locInt_en (R : E3) : LocallyIntegrable (en (N := N) R) := by
  unfold en
  exact locInt_sum _ fun i _ => locInt_coord (locInt_inv_dist R) i

theorem locInt_ee : LocallyIntegrable (ee (N := N)) := by
  unfold ee
  refine locInt_sum _ fun i _ => locInt_sum _ fun j _ => ?_
  split_ifs with h
  · have := locInt_comp_linear (locInt_coord (locInt_inv_dist 0) i) (shear i j h.ne)
    simpa [shear, dist_eq_norm] using this
  · exact continuous_const.locallyIntegrable

theorem admissible_of_smooth {σ : Fin N → Bool} {ψ : Config N → ℂ} (hd : ContDiff ℝ 1 ψ)
    (hc : HasCompactSupport ψ)
    (ha : ∀ π : Equiv.Perm (Fin N), (∀ i, σ (π i) = σ i) →
      ∀ x, ψ (fun i => x (π i)) = (Equiv.Perm.sign π : ℤ) * ψ x) : Admissible σ ψ := by
  have hsq : Continuous fun x => ‖ψ x‖ ^ 2 := hd.continuous.norm.pow 2
  have hsc : HasCompactSupport fun x => ‖ψ x‖ ^ 2 :=
    hc.comp_left (g := fun z : ℂ => ‖z‖ ^ 2) (by simp)
  have hf : Continuous (fderiv ℝ ψ) := hd.continuous_fderiv (by norm_num)
  refine ⟨hd.differentiable (by norm_num), ha, hsq.integrable_of_hasCompactSupport hsc, ?_, ?_, ?_⟩
  · refine Continuous.integrable_of_hasCompactSupport (by unfold kin; fun_prop) ?_
    exact (hc.fderiv (𝕜 := ℝ)).comp_left (g := fun T : Config N →L[ℝ] ℂ => (1 / 2 : ℝ) *
      ∑ i : Fin N, ∑ a : Fin 3, ‖T (Pi.single i (EuclideanSpace.single a (1 : ℝ)))‖ ^ 2) (by simp)
  · exact locInt_ee.integrable_smul_right_of_hasCompactSupport hsq hsc
  · exact fun R => (locInt_en R).integrable_smul_right_of_hasCompactSupport hsq hsc

end UnitedAtom
