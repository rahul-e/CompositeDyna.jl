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
  - The tests take about two minutes (`test/follower.jl` can be run separately), mostly for this part and the 10×10 meshes.
- Combination resonance (`src/CombinationResonance.jl`): first-order formula of `plane.f` (thesis eq. 3.84). Matches
  `plane.f`, and Floquet theory at β = 0.05.
  - It is a small-β formula. For mode 1 of the plate in `data.in` at α = 0.2, β = 1, its lower bound is 14% above Bolotin's.
  - `CreateModel.jl` runs it only if the number of combinations in `data.in` is above 0.
- Damage (`Γ1`, `Γ2` in `composit`; `ccd`, `damage` in `geo`; `cd` in `planestress`): follows thesis eq. 3.57 for
  both the plate and the plane stress step. Reproduces thesis table 5.6 (2×2, 3×2, 4×2 patches, all layups).
- Follower forces (`src/FollowerForce.jl`, thesis eq. 3.63): flutter and divergence loads. Replaces the dump files and
  `follower.f`. Matches both, Beck's column, and published flutter loads (see Ravi Kumar et al. below). Tests in `test/follower.jl`.
  - The plate in `data.in` is simply supported at x = a, so w is fixed on the loaded edge and the follower force has no effect.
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

## Follower forces: Ravi Kumar et al. (2003), Int. J. Mech. Sci. 45, 1429
- Use plane stress supports `0 0 0 0` to reproduce the paper; `1 0 0 0` changes partial-load results by up to about 10%.
- Table 2 (isotropic): 51.63 and 26.92, paper 51.651 and 26.923, exact (Adali) 51.650 and 27.11.
- Tables 3 and 4, distributed loads, 0/90/0 and 0/90/90/0: 25 of 28 reproduced. In the other three Julia finds an earlier
  flutter: 0/90/0 C-F-S-S c/b=0.6 (22.3, paper 40.28) and 0.8 (23.9, paper 57.16), 0/90/90/0 C-F-S-S c/b=0.2 (49.8, paper 81.00).
  The first was checked with `1 0 0 0` supports: it stays with a finer mesh, 80 modes and the full matrices.
- 0/90: C-F-F-F distributed loads reproduced (5 of 5). C-F-S-S loads differ by up to 14%, not explained.
- Concentrated loads (table 4, case 3): mostly not reproduced, not explained.
- **The flutter load depends on how many modes are watched (`nlow`).** The model has no damping, so high modes can flutter at
  low loads: 0/90/90/0 C-F-F-F with a central load c/b=0.2 gives 25.5 with 6 modes and 11.4 with 10 (modes near frequency 98,
  also with a finer mesh). The default is 6, which reproduces the paper.
- Faults in `plane.f`/`follower.f` (left as they are, by choice):
  - `SQK` still holds the mass matrix when the load terms are added, so every ω² is too high by P. This does not
    change the flutter load, but it shifts divergence loads (`follower(full).f`) and frequencies slightly.
  - `follower.f` only sees flutter if both modes are among the lowest 4, so it can miss the first one.
  - `follower.f` never stops if there is no flutter for P up to 1.0.

## Next topic: effect of damage on vibration amplitude (paused 26 Dec 2026, nothing implemented)
Goal: change in vibration amplitude under a **transverse harmonic force**, for different levels of damage.

What we know:
- The port has no damping, no transverse force and no nonlinear stiffness (only linear strain in K; nonlinear strain only in Kg).
- One-mode estimate, 0/90/0 with the 3×1 patch (frequencies 20.85, mild 20.77, heavy 19.48), 1% damping, unchanged mode shape:
  peak amplitude ×1.01 (mild) and ×1.15 (heavy); at the undamaged resonance ×0.93 and ×0.16. So compare whole response curves.
- Small amplitudes need no harmonic balance (HBM): solve (K - ω²M + iωC)x = F on the full model.
- Large amplitudes (roughly half the thickness or more) need von Kármán stiffness: cubic terms, plus quadratic ones for curved or
  unsymmetric plates, reduced to a few modes with in-plane stretching included. Recompute them for each damage level.

Packages reviewed (clones in `/media/rahul/Sussex/Projects`, both unchanged):
- `HarmonicBalance.jl` (v0.5.2, 2022; Košata et al. 2022; source read, not run): finds all steady states and their stability.
  Polynomial forces only, realistic for 2-3 modes. Needs damping and non-dimensional equations. May not install on Julia 1.13.5.
  Its one-harmonic form gives the same boundaries as our Bolotin method.
- `PyHBM-ToolBox` (run on small problems): follows the response curve with frequency, any nonlinear force, about 10 modes. Correct for
  a linear and a Duffing oscillator. No stability check. Reports the mean deflection at twice its value, does not converge without an
  external force, makes K symmetric (wrong for follower forces), needs NumPy 1.x. README says non-commercial, the licence is GPL.

Proposed order:
1. Linear response curves for each damage level (full model).
2. Nonlinear stiffness for a few modes, with damage.
3. Our own HBM and curve-following solver in Julia, with a stability check; written from the published method, not from PyHBM code.
4. `HarmonicBalance.jl` as a check on one or two modes.

Decisions needed (step 1 needs the first five):
- [ ] Plate: layup, size, thickness, supports. Suggest a thesis table 5.6 plate, whose damaged frequencies are already checked.
- [ ] Damage: patch sizes, positions and levels (Γ1, Γ2).
- [ ] Force: at a point or spread over the plate, where, and how large.
- [ ] Damping: value per mode, and whether damage increases it (the thesis model does not).
- [ ] Output: point where amplitude is measured, frequency range, and whether to report peak, fixed frequency or both.
- [ ] Is an in-plane load applied at the same time? It changes the frequencies.
- [ ] Largest amplitude of interest relative to the thickness: decides whether steps 2 to 4 are needed.
- [ ] Published results to check against, especially for step 2.

## Other options
- Damping in the follower force problem (Ravi Kumar et al. eq. 17; `dcfollowdamp/follower.f`).
- Second-order combination resonance (thesis eq. 3.99 to 3.103), which `plane.f` does not have.

## Housekeeping
- `Manifest.toml` has been updated from Julia 1.8.1 to 1.13.5.
- Consider removing Plots and CSV: `src/` loads them but does not use them, and Plots is slow to compile.
- Decide whether to delete the two `backup 1.jl` files in `test/` (same as the committed versions).
