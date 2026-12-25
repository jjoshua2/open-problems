# Capped-radius radial screening and molecular IMS synergy
Complete rigorous continuum packet: 30 stronger official atoms/ions and 218 stronger molecular bounds over the exact registry e29d180f80b0c279976b27b6a3ce02a444950f34. The 42 capped atomic witnesses independently pass 588 radial checks. Independent checks of all molecular occupation sums, source geometry, interval nuclear distances, and normalization passed. The earlier standard shell and exponential IMS proofs and failures are retained. Consult CAPPED_PROOF.md and IMS_SYNERGY_PROOF.md for mathematical details and replay commands. No finite-basis estimate is used as a continuum floor.
 
Reassemble the complete compressed archive:
 
    cat qmbl_screening_capped_ims.tar.gz.part-* > qmbl_screening_capped_ims.tar.gz
    sha256sum qmbl_screening_capped_ims.tar.gz
    tar xzf qmbl_screening_capped_ims.tar.gz
 
Expected SHA256: 1adb59f3a207d710a03fab6f750038006e7fee76d48abb34c453932ceb9842fd
 
The standalone extracted directory includes proof code, full official QMBL inputs pinned to 8f93cdc52874c5da118c520485f6ce9b5d2eda16, exact rational witnesses, previous registry comparison, and losing proposals as well as winners. See qmbl_rigorous_screening/capped/atomic_results.json and qmbl_rigorous_screening/ims_synergy/best_results.json for 248 final strict improvements.
