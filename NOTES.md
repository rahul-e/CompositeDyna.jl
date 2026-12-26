# CompositeDyna.jl: status and next steps

Julia port of `plane.f` (`/media/rahul/Data/IITKGP/host/dcicomb`). Last updated 26 Dec 2026.

## Done
- Laminate stiffness, mesh, element stiffness and mass, skyline assembly, free vibration.
- First 10 frequencies match `plane.f` for four plates (`test/runtests.jl`).
- Plane stress (`src/PlaneStress.jl`): all four load types match the Gauss point stresses from `plane.f`.
  - If the supports leave the plate free to slide or rotate, `pinrigid` fixes just enough displacements.
  - Damaged elements are not handled yet.
- Buckling (`src/Buckling.jl`): critical loads match `plane.f` and the textbook 4π² for a square plate.
  - Positive loads are a push on the edges. The curvature terms in Kg (thesis eq. 3.37) are left out, as in `plane.f`.
  - Some higher critical loads printed by `plane.f` are not real (unconverged iteration); the first ones agree.
  - `CRIT` uses the length AC, while thesis table 4.4 uses the width b. The two differ unless the plate is square.
- Committed locally on branch `free-vibration-to-buckling`; not pushed to GitHub.

## Decisions and changes to `plane.f`
- **Plane stress material.** Julia uses the laminate in-plane stiffness (`plaminate`), as in the thesis (ch. 3).
  `plane.f` uses an isotropic plate (E22, PR12); use `pconstitutive(PR12, E22)` to reproduce it.
  Critical load changes: none for full-width loads, up to 42% for a square plate with a narrow patch.
- **`SSTIF` in `plane.f` corrected.** It included TH twice, so critical loads were too high by 1/TH.
  Older `plane.f` results with TH other than 1 have this error, as do its variants such as `plane (full).f`.
- `W(NV)` in `plane.f` is now `W(NDOF)`. `P(0)` is still written out of bounds when u is fixed on a loaded edge.

## Next: dynamic instability (Bolotin)
1. Read `ALPHA`, the number of resonances and the combinations from the input.
2. For β = 0 to 1, solve free vibration with K - (α ± β/2) Pcr Kg; excitation frequency = 2ω. `buckling` builds
   Kg internally, so it will need to be returned or split out.
3. Check β = 0, α = 0: the ratio to the first natural frequency must be 2. Then compare with `plane.f`
   (set the number of resonances to 1), and with thesis table 5.5.

## Later
- Combination resonance.
- Damage: `COMPOSITD`, `PSTIFD`, `PSTRESSD`.
- Follower-force matrices (`SQK.txt`, `SQKMT.txt`), used by a separate program.

## Housekeeping
- `Manifest.toml` has been updated from Julia 1.8.1 to 1.13.5.
- Consider removing Plots and CSV: `src/` loads them but does not use them, and Plots is slow to compile.
- Decide whether to delete the two `backup 1.jl` files in `test/` (same as the committed versions).
