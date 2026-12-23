#!/usr/bin/env bash
# Deletes the 36 branches in the "Safe now" table of CLEANUP.md, which M approved on 2026-12-23.
# Run it from a clone of the fork whose `origin` is jjoshua2/open-problems.
# Each branch is skipped if it has moved since it was listed, or if its commits
# are no longer on the branch that keeps them. Running it twice is harmless.
set -u
git fetch -q origin '+refs/heads/*:refs/remotes/origin/*' || exit 1
deleted=0; skipped=0; gone=0
while read -r branch commit keeper; do
  now=$(git ls-remote origin "refs/heads/$branch" </dev/null | cut -f1)
  if [ -z "$now" ]; then echo "already gone  $branch"; gone=$((gone+1)); continue; fi
  if [ "$now" != "$commit" ]; then echo "SKIPPED moved $branch"; skipped=$((skipped+1)); continue; fi
  if ! git merge-base --is-ancestor "$commit" "refs/remotes/origin/$keeper" 2>/dev/null; then
    echo "SKIPPED not on $keeper  $branch"; skipped=$((skipped+1)); continue; fi
  if git push -q --force-with-lease="refs/heads/$branch:$commit" origin ":refs/heads/$branch" </dev/null; then
    echo "deleted       $branch  (commit $commit stays on $keeper)"; deleted=$((deleted+1))
  else echo "SKIPPED refused $branch"; skipped=$((skipped+1)); fi
done <<'LIST'
heg2d-113p10-submission 01f03887e161510e51dfa481e94fad2b9d2e2a48 heg2d-113p20-submission
heg2d-113p5-submission e2a2cda48ec922a706210c9eaffa2f7854fb7259 heg2d-114b5-submission
heg2d-114b10-submission 3bedde16052bdd3060e26800295fe0c5d86a9c92 heg2d-114b5-submission
heg2d-114b20-submission d958492a1bca37a0bdc274005ba2c32f3bc39e78 heg2d-114b5-submission
heg2d-114b30-submission 478376d6373c8df1a0f21325f6a0391a8afa500b heg2d-crowd30-submission
heg2d-21p30-submit-rebase-20261222 045c0217e3036293a2208e2282c774871fdd120f submit-heg2d-21-P-21-0-30-three-body-20261217
heg2d-26b20-submit-rebase-20261222 85bf56a84e540663f10dfd78493c4c1c43aebaaf submit-heg2d-26-P-13-13-20-three-body-20261217
heg2d-37p30-submit-rebase-20261222 9dadedcf0f02f7149ae518a44b509a7fc0b5a0ec submit-heg2d-37-P-37-0-30-three-body-20261217
heg2d-42b10-submission 8cdfcefeabf37d58b25ab55138049ae392e3a4e7 heg2d-74b5-submission
heg2d-57p5-submission aaa03d396a7f79f0f2e2642d28a369ae1abbe7db heg2d-114b5-submission
heg2d-69p20-submission 5771296aa0f1f8011cb95002e2aecf445f6d1b13 heg2d-114b5-submission
heg2d-69p30-submission d79a3d2cd6e80c7918b598213dcf76dc2ae5846f heg2d-57p40-submission
heg2d-69p5-submission f9eaf1c9b6dba37b0afe433fb04bcbfd00934779 heg2d-114b5-submission
heg2d-74b10-submission 68900f498ffa4f3fdd2d9a3274a4afc6863a05ba heg2d-74b30-layer2-submission
heg2d-74b20-submission 48124283334a00378aae9e085d4c500239625184 heg2d-74b20-layer2-submission
heg2d-74b30-submission b04f24d6afe05a99feb9d55ae4e68245355da559 heg2d-74b30-layer2-submission
heg2d-alt30-submission 992818b5ee87249619a350a96e293a2b112404bb heg2d-crowd30-submission
heg2d-capped-records 8d95d6e462a765877c80f000c2c5803e3f466b07 heg2d-capped-draft-rescues
heg2d-ext30-submission b32df4cfd4311add9abeb2335fe654ba7eb54eb9 heg2d-crowd30-submission
heg2d-rs50-angular a0fbb2fcefdc72bc8c14e9af46d13880cd8e0050 heg-periodic-fields
heg2d-rs50-artifacts 8e8c686586267155701e863c795d16bece04d3e8 heg-periodic-fields
heg2d-rs50-grouped 81442eb8ebb1a1afa385968e6297d7fdffeacc17 heg-periodic-fields
heg2d-rs50-joint 530701d0fa72449a00b614259d4f2fdc0849b83d heg-periodic-fields
heg2d-rs50-learned 036299eae7f500f18c47ad73cf4222a52d339866 heg-periodic-fields
heg2d-rs50-neural 6692197e57a06bdf5a9e8d2d3338137eb6468130 heg-periodic-fields
heg2d-rs50-neural-backflow 7229d94e05c57447de12e408615d793b104a213a heg-periodic-fields
heg2d-size-holdout ec927875c85cb3be8b67426080a1327511f0ee8c heg2d-3710-submission
heg3d-sc66b20-submission 1ba40a536235de38726808f76d0b5dd120ba1a81 heg3d-sc66b5b10-submission
qmbl-heg2d-agp-singlet 6048ff710b3bb9a7c0d72a53b41c94de901d80c3 qmbl-heg2d-ode-combined
qmbl-heg2d-multi-agp-pfaffian f19ba49323bf8d0e821c17a6385087ff04878181 qmbl-heg2d-ode-combined
qmbl-heg2d-sjb 721d64cbb833317e24d11cc24c0058c878fa7cd6 heg2d-capped-draft-rescues
qmbl-heg2d-spin-ext-three-body 07db5500b24c793f56a1e0683d34e5b9ab784742 heg2d-42b30-refit-submission
qmbl-heg2d-spin-three-body f985022048d65bc16c46c1a51e2c1a7d4cad19f8 heg2d-42b30-refit-submission
qmbl-heg3d-modes-upgrades d3c82a7e9926c31d32b1439338414a82b2a98a3f qmbl-heg3d-beyond-modes-css
qmbl-heg3d-three-body c5395cba6d3c74b7f5e3351cebef5911f6d1c2f2 qmbl-heg3d-sc66-sjb
submit-heg2d-42-P-21-21-50-extended-sjb-20261215 b35b134c5a70c9ad5b853ce284688214adafb699 submit-heg2d-42-P-21-21-50-extended-sjb-nj-20261215
LIST
echo "deleted $deleted, skipped $skipped, already gone $gone"
