# CompositeDyna.jl: status and next steps

Julia port of `plane.f` (`/media/rahul/Data/IITKGP/host/dcicomb`). Last updated 26 Dec 2026.

## Done
- Laminate stiffness, mesh, element stiffness and mass, skyline assembly, free vibration.
- First 10 frequencies match `plane.f` for four plates (`test/runtests.jl`).
- Plane stress (`src/PlaneStress.jl`): all four load types match the Gauss point stresses from `plane.f`.
  - If the supports leave the plate free to slide or rotate, `pinrigid` fixes just enough displacements.
- Buckling (`src/Buckling.jl`): critical loads match `plane.f` and the textbook 4π² for a square plate.
  - Positive loads are a push on the edges. The curvature terms in Kg (thesis eq. 3.37) are left out, as in `plane.f`.
  - Some higher critical loads printed by `plane.f` are not real (unconverged iteration); the first ones agree.
  - `CRIT` uses the length AC, while thesis table 4.4 uses the width b. The two differ unless the plate is square.
- Dynamic instability (`src/DynamicInstability.jl`, Bolotin): matches `plane.f`, thesis table 5.5 and the exact
  answer for a uniformly loaded square plate. The lower bound is 0 once α + β/2 exceeds 1 (buckled).
  - `CreateModel.jl` runs it only if the number of Bolotin resonances in `data.in` is above 0.
  - The tests take about a minute, mostly for this part and the 10×10 meshes.
- Combination resonance (`src/CombinationResonance.jl`): first-order formula of `plane.f` (thesis eq. 3.84). Matches
  `plane.f`, and Floquet theory at β = 0.05.
  - It is a small-β formula. For mode 1 of the plate in `data.in` at α = 0.2, β = 1, its lower bound is 14% above Bolotin's.
  - `CreateModel.jl` runs it only if the number of combinations in `data.in` is above 0.
- Damage (`Γ1`, `Γ2` in `composit`; `ccd`, `damage` in `geo`; `cd` in `planestress`): follows thesis eq. 3.57 for
  both the plate and the plane stress step. Reproduces thesis table 5.6 (2×2, 3×2, 4×2 patches, all layups).
- Committed locally on branch `free-vibration-to-buckling`, not pushed to GitHub.

## Decisions and changes to `plane.f`
- **Plane stress material.** Julia uses the laminate in-plane stiffness (`plaminate`), as in the thesis (ch. 3).
  `plane.f` uses an isotropic plate (E22, PR12); use `pconstitutive(PR12, E22)` to reproduce it.
  Critical load changes: none for full-width loads, up to 42% for a square plate with a narrow patch.
- **`SSTIF` in `plane.f` corrected.** It included TH twice, so critical loads were too high by 1/TH.
  Thesis table 4.1 gives a thickness of 1.0 mm, which is not affected.
  Older `plane.f` results with TH other than 1 have this error, as do its variants such as `plane (full).f`.
- `W(NV)` in `plane.f` is now `W(NDOF)`. `P(0)` is still written out of bounds when u is fixed on a loaded edge.

## Problems found with damaged plates
- **`PSTIFD` and `PSTRESSD` in `plane.f` corrected.** The terms C(1,2) and C(2,1) used O2/O1 and O1/O2 where thesis
  eq. 3.57 has O1*O2. For the thesis cantilever with Γ1=0.9 and a 3×2 patch, the critical load was 0.908, higher than
  undamaged (0.723); it is now 0.052, as in Julia. Older damaged results from `plane.f` have this error.
  They still treat the damaged material as isotropic (E22), like the undamaged plane stress step.
- **`SUBSPACE` can miss the lowest critical loads.** For the 45/-30/10 damaged test plate it reports 6.76 as the first;
  the first is 3.72 (confirmed with the matrices from `plane.f`). More iterations do not help.
- Thesis table 5.6: the 3×1 rows equal the undamaged plate. With the damage applied, 0/90/0 gives 20.7662 (mild)
  and 19.4773 (heavy) instead of 20.8515 and 20.8514.
- Thesis table 5.7 (critical loads) is not reproduced, except roughly for lightly damaged 0/90/0 and 15/-15/15. The load
  type is not stated there. For 45/-45/45 without damage: 12.8 here, 58.1 in the table; scaling by the frequencies in
  table 5.6 suggests about 14.

## Udar and Datta (2006), tables III, V and VI (critical loads)
All three tables are in the tests.
- Table V: all 8 values reproduced by Julia and `plane.f`.
- Table III: all 12 values reproduced by both. The inputs are not in the paper; these fit exactly: glass/epoxy E1=60.7,
  E2=24.8, G=12.0, ν12=0.23, a/h=100, equal plies, load scaled by D0 = E1h³/(12(1-ν12ν21)) instead of E2h³.
- Table VI: both values reproduced by Julia (isotropic, ν=0.3, b/h=100, 10×10 mesh). c/b=0.25 needs the load on the
  mid-side node of element row 3, which `NTYPE=3` cannot do. For c/b=0.5 `plane.f` gives 25.676 instead of 25.648.
- **Plane stress supports matter for partial and point loads.** `1 0 0 0` holds u along the left edge, so the load there
  goes into the support. For a pair of equal opposite loads, as in table VI, use `0 0 0 0`.

## Next (choose one)
- Follower-force matrices (`SQK.txt`, `SQKMT.txt`), used by a separate program.
- Second-order combination resonance (thesis eq. 3.99 to 3.103), which `plane.f` does not have.

## Housekeeping
- `Manifest.toml` has been updated from Julia 1.8.1 to 1.13.5.
- Consider removing Plots and CSV: `src/` loads them but does not use them, and Plots is slow to compile.
- Decide whether to delete the two `backup 1.jl` files in `test/` (same as the committed versions).
