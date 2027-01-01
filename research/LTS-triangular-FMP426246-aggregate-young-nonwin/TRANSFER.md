# Aggregate Young bound for imperfect positive-map Gram certificates

This reusable exact inequality follows the existing weighted-factor method of FMP-engineer LTS #426246 (building on retiredrats #382472 and jjoshua2 #353517). It changes proof error accounting, not a variational state or entropy theorem. The actual same-witness test is a material NONWIN: original certified bound −.568417558, new −.568417296, +.262 micro-J1/site vs locked +5 micro-J1 threshold. Do not present it as a new benchmark result. Generic exact rational controls and actual all-sector receipts are archived.

Let H be a conceptual concatenation of computed rectangular factors H_i and Δ their ideal-minus-computed errors, with rigorous Frobenius bounds e_i. Let E≥Σ e_i². For any η>0,

η[(1+η)HHᵀ+(1+1/η)ΔΔᵀ−(H+Δ)(H+Δ)ᵀ]=(ηH−Δ)(ηH−Δ)ᵀ≽0.

For a positive unital linear map S, ΔΔᵀ≼EI implies S(ΔΔᵀ)≼EI. If a is a certified upper bound on λmax S(HHᵀ), including all Gram-formation, accumulation, map and scalar eigenvalue rounding allowances, then

λmax S((H+Δ)(H+Δ)ᵀ) ≤ (1+η)a+(1+1/η)E.

One can choose a positive dyadic η≈√(E/a) as a proposal, evaluate the exact rational expression and convert outward, then take the minimum with the fully valid old per-factor bound. No actual concatenation, extra matrix or solver is required. It can improve when errors point along different supports, while the old bound protects against aligned worst-case factors. Preserve every original local factor and accumulation error bound; the new arithmetic-only allowance cannot be obtained by subtracting rounded terms from the old total. Non-positive or non-unital map requires a separate proof (e.g. an identity-image factor); no generic transfer to an arbitrary projection or VMC estimate.

For this case limiting q=3, original certified upper14.08141246043155, a14.081354635492334, E1.053519682096873e-12, η1/4194304, new bound14.081362411531769. Six of eight sectors tighten but the limiting q and original physical proposal are unchanged. Last proposal diagnostic is not itself certified. The dominant opportunity is stronger entropy overlap/cluster witnesses or targeted block-weighted errors where they are materially large. Two separately reviewed QMBL transfer directions address actual existing proofs: triangular J2=1/8 weighted FMP tangent and kagome TDL spin-resolved weighted partial-trace reserve. Those are prospective until their own full controls pass.

Source exact original fdf02a3738c203e28f646c3a05e1237b0c052497, modified verified actual run 135055 bytes in archive, not an official LTS or QMBL submission. Both original and replacement launcher manifests and GATE-RECEIPT preserved.

Independent read-only POSTRUN arithmetic audit PASS: all 37 final manifest files verified, all eight rational a/E/η/Young/min and old reserves, common top5.066338080171784 and Decimal80 floor calculations independently reproduced. Limiting-sector allowance shrank about 85.4%. Even removing ALL old q3 reserve would improve this fixed lower by only about0.307 micro-J1/site, proving the prescribed 5µ cannot be reached by arithmetic reserve alone for this archived witness. Full independent numerical replay was not executed; the independent audit checks recorded scalar arithmetic and code path, not per-factor E source data independently (not all logged). Preserve this limitation and original pending review status.
