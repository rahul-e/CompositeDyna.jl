using Test
using LinearAlgebra
using CompositeDyna

# Files in test/reference were written by plane.f for the same inputs:
#   flat    - 0/90/0, 10×1, 2×2 mesh, clamped/simply supported/free/free
#   curved  - 45/-30/10, 10×6, 4×3 mesh, same supports, a/Rx=0.2, b/Ry=0.3
#   plate10 - last deck in test/data.in (0/90/0, 10×10, 10×10 mesh, simply supported)
# Plane stress references (NTYPE, NPATCH, plane stress supports left/right/top/bottom):
#   edge    - 1, 5, 1 0 0 0: test/data.in (100×10, 10×10 mesh)
#   central - 2, 1, 2 0 0 0: 10×6, 4×4 mesh
#   point   - 3, 2, 1 0 0 1: 10×6, 4×4 mesh
#   split   - 4, 1, 0 0 0 0: 10×6, 4×4 mesh
#   laminate - as central, but from a copy of plane.f changed to use the laminate
#              stiffness CC(1:3,1:3)/TH, layup 45/-30/10
reference(name) = parse.(Float64, split(read(joinpath(@__DIR__, "reference", name), String)))
relerr(a, b) = maximum(abs.(a .- b))/maximum(abs.(b))

const TOL = 1e-6      # plane.f has some single precision constants
const FREQTOL = 1e-4  # subspace iteration converges to 1e-5

zpos = [0.5, 0.25, -0.25, -0.5]
Cflat = CompositeDyna.composit(3, [0.0, 90.0, 0.0], zpos, 40.0, 1.0, 0.25, 0.6, 0.6, 0.5)
Ccurved = CompositeDyna.composit(3, [45.0, -30.0, 10.0], zpos, 40.0, 1.0, 0.25, 0.6, 0.6, 0.5)

# Local node coordinates of a dx × dy element
coords(dx, dy) = ([0, dx, dx, 0, dx/2, dx, dx/2, 0], [0, 0, dy, dy, 0, dy/2, dy, dy/2])

function frequencies(model, bc, th, e22, pr12)
    ω, _ = CompositeDyna.freevibration(model[1:5]...)
    return ω[1:10] .* CompositeDyna.freqfactor(2, bc, th, e22, pr12)
end

@testset "CompositeDyna" begin
    @testset "Element matrices" begin
        ek = CompositeDyna.bstif(Cflat, coords(5.0, 0.5)..., 1.0E20, 1.0E20)
        @test relerr(vec(ek'), reference("flat_EK.txt")) < TOL
        em = CompositeDyna.mass(coords(5.0, 0.5)..., 1.0)
        @test relerr(vec(em'), reference("flat_EM.txt")) < TOL
        ek = CompositeDyna.bstif(Ccurved, coords(2.5, 2.0)..., 10.0/0.2, 6.0/0.3)
        @test relerr(vec(ek'), reference("curved_EK.txt")) < TOL
    end

    flat = CompositeDyna.geo(Cflat, 10.0, 1.0, 1.0, 2, 2, 2, 1, 0, 0, 1, 0, 0, 0)

    @testset "Global stiffness" begin
        @test relerr(flat[1], reference("flat_GK.txt")) < TOL
    end

    @testset "Free vibration" begin
        @test frequencies(flat, 1.0, 1.0, 1.0, 0.25) ≈ reference("flat_freq.txt") rtol=FREQTOL

        curved = CompositeDyna.geo(Ccurved, 10.0, 6.0, 1.0, 4, 3, 2, 1, 0, 0, 1, 0, 0, 0;
            radx=10.0/0.2, rady=6.0/0.3)
        @test frequencies(curved, 6.0, 1.0, 1.0, 0.25) ≈ reference("curved_freq.txt") rtol=FREQTOL

        C = CompositeDyna.composit(3, [0.0, 90.0, 0.0], [0.05, 0.025, -0.025, -0.05],
            175.0, 7.0, 0.25, 3.5, 3.5, 1.4)
        plate = CompositeDyna.geo(C, 10.0, 10.0, 0.1, 10, 10, 1, 1, 1, 1, 0, 0, 0, 0)
        @test frequencies(plate, 10.0, 0.1, 7.0, 0.25) ≈ reference("plate10_freq.txt") rtol=FREQTOL

        # Mode shapes satisfy K*x = ω²*M*x and are mass normalised
        gk, gm, nbig, nsky, cht = flat
        K = Symmetric(CompositeDyna.Sky2Mat(gk, nbig, nsky, cht))
        M = Symmetric(CompositeDyna.Sky2Mat(gm, nbig, nsky, cht))
        ω, X = CompositeDyna.freevibration(gk, gm, nbig, nsky, cht; nmodes=10)
        @test size(X) == (nbig, 10)
        @test X'*M*X ≈ I atol=1e-6
        @test X'*K*X ≈ Diagonal(ω.^2) rtol=1e-6

        # Simply supported on two opposite edges only: free to slide along y
        loose = CompositeDyna.geo(Cflat, 10.0, 1.0, 1.0, 2, 2, 1, 1, 0, 0, 0, 0, 0, 0)
        @test_throws ErrorException CompositeDyna.freevibration(loose[1:5]...)
    end

    @testset "Static solver" begin
        gk, _, nbig, nsky, cht = flat
        K = Symmetric(CompositeDyna.Sky2Mat(gk, nbig, nsky, cht))
        nds, _ = CompositeDyna.CadNum(cht, nbig, nsky)
        x = collect(1.0:nbig)
        @test CompositeDyna.pasolv(copy(gk), K*x, nds, nbig) ≈ x rtol=1e-6
        @test_throws ErrorException CompositeDyna.pasolv([-1.0], [1.0], [1, 2], 1)
    end

    @testset "Plane stress" begin
        small(sup...) = CompositeDyna.geo(Cflat, 10.0, 6.0, 1.0, 4, 4, 2, 1, 0, 0, sup...)[6]
        # Fortran writes one line of σx, σy, τxy per Gauss point, element by element
        fortran(name) = permutedims(reshape(reference(name), 3, 2, 2, :), (4, 3, 2, 1))
        iso = CompositeDyna.pconstitutive(0.25, 1.0)    # as in plane.f
        solve(mesh, ntype, npatch, c=iso) = CompositeDyna.planestress(mesh,
            CompositeDyna.edgeload(mesh, ntype, npatch)[1], 1.0, c)

        ek = CompositeDyna.pstif(coords(2.5, 1.5)..., 1.0, iso)
        @test relerr(vec(ek), reference("central_EKP.txt")) < TOL

        plate = CompositeDyna.geo(Cflat, 100.0, 10.0, 1.0, 10, 10, 2, 1, 0, 0, 1, 0, 0, 0)
        @test frequencies(plate, 10.0, 1.0, 1.0, 0.25) ≈ reference("edge_freq.txt") rtol=FREQTOL
        for (name, mesh, ntype, npatch) in (("edge", plate[6], 1, 5), ("central", small(2, 0, 0, 0), 2, 1),
                ("point", small(1, 0, 0, 1), 3, 2), ("split", small(0, 0, 0, 0), 4, 1))
            stress, _ = solve(mesh, ntype, npatch)
            err = relerr(stress, fortran(name*"_STRES.txt"))
            println(name, ": largest stress difference from plane.f = ", err)
            @test err < TOL
        end

        # Laminate stiffness, 45/-30/10
        claminate = CompositeDyna.plaminate(Ccurved, 1.0)
        stress, _ = solve(small(2, 0, 0, 0), 2, 1, claminate)
        @test relerr(stress, fortran("laminate_STRES.txt")) < TOL
        # For an isotropic material both options must agree, for any thickness
        C = CompositeDyna.composit(1, [0.0], [0.1, -0.1], 70.0, 70.0, 0.3, 70/2.6, 70/2.6, 70/2.6)
        @test CompositeDyna.plaminate(C, 0.2) ≈ CompositeDyna.pconstitutive(0.3, 70.0)

        # Load over the full width: uniform σx = 1/(width × thickness), and
        # end displacement = σx × length / E
        for sup in ((0, 0, 0, 0), (1, 0, 0, 0))
            mesh = small(sup...)
            stress, disp = solve(mesh, 1, 4)
            @test stress[:,:,:,1] ≈ fill(1/6, 16, 2, 2)
            @test maximum(abs.(stress[:,:,:,2:3])) < 1e-10
            # Measured along the bottom edge, so a rigid rotation has no effect
            @test disp[mesh.nelmat[4,2],1] - disp[mesh.nelmat[1,1],1] ≈ 10/6
            stress, _ = solve(mesh, 1, 4, claminate)
            @test stress[:,:,:,1] ≈ fill(1/6, 16, 2, 2)
        end

        mesh = small(1, 0, 0, 0)
        @test CompositeDyna.edgeload(mesh, 4, 1)[2] == 0.5
        for (ntype, npatch) in ((1, 5), (2, 3), (3, 6), (4, 3), (1, 0), (5, 1))
            @test_throws ErrorException CompositeDyna.edgeload(mesh, ntype, npatch)
        end
        # A vertical load is not balanced if nothing holds the plate in y
        load = zeros(length(mesh.xnode), 2)
        load[1,2] = 1.0
        @test_throws ErrorException CompositeDyna.planestress(mesh, load, 1.0, iso)
    end

    # Critical loads from plane.f (*_iso_crit.txt) and from the copy that uses the
    # laminate stiffness (*_laminate_crit.txt), both with the corrected SSTIF:
    #   edge   - test/data.in (100×10, 10×10 mesh), NTYPE 1, NPATCH 5
    #   square - 0/90/0, 10×10×0.1, 10×10 mesh, simply supported, NTYPE 1, NPATCH 2
    #   curved - 45/-30/10, 10×6×0.2, 4×4 mesh, a/Rx=0.2, b/Ry=0.3, NTYPE 2, NPATCH 1
    # Only one value is kept for square_iso: the next ones from plane.f are not
    # real eigenvalues (its subspace iteration has not converged for them).
    @testset "Buckling" begin
        function critical(C, a, b, th, nx, ny, sup, ntype, npatch, plane; e22=1.0, pr12=0.25, iatype=2, curv...)
            gk, _, nbig, nsky, cht, mesh = CompositeDyna.geo(C, a, b, th, nx, ny, sup...; curv...)
            load, _ = CompositeDyna.edgeload(mesh, ntype, npatch)
            stress, _ = CompositeDyna.planestress(mesh, load, th, plane)
            gs = CompositeDyna.geostiffness(nbig, nsky, cht, mesh, stress, th)
            pcr, modes = CompositeDyna.buckling(gk, gs, nbig, nsky, cht; nmodes=5)
            @test size(modes) == (nbig, 5)
            @test issorted(pcr) && all(>(0), pcr)
            return pcr*CompositeDyna.critfactor(iatype, a, th, e22, pr12)
        end
        iso = CompositeDyna.pconstitutive(0.25, 1.0)
        layup(ori, z) = CompositeDyna.composit(3, ori, z*zpos, 40.0, 1.0, 0.25, 0.6, 0.6, 0.5)
        Csquare = layup([0.0, 90.0, 0.0], 0.1)
        Cshell = layup([45.0, -30.0, 10.0], 0.2)

        for (option, material) in (("iso", (C, th) -> iso), ("laminate", CompositeDyna.plaminate))
            edge = critical(Cflat, 100.0, 10.0, 1.0, 10, 10, (2, 1, 0, 0, 1, 0, 0, 0), 1, 5, material(Cflat, 1.0))
            @test edge ≈ reference("edge_$(option)_crit.txt") rtol=FREQTOL
            square = critical(Csquare, 10.0, 10.0, 0.1, 10, 10, (1, 1, 1, 1, 1, 0, 0, 0), 1, 2, material(Csquare, 0.1))
            ref = reference("square_$(option)_crit.txt")
            @test square[1:length(ref)] ≈ ref rtol=FREQTOL
            curved = critical(Cshell, 10.0, 6.0, 0.2, 4, 4, (2, 1, 0, 0, 2, 0, 0, 0), 2, 1, material(Cshell, 0.2);
                radx=10.0/0.2, rady=6.0/0.3)
            @test curved ≈ reference("curved_$(option)_crit.txt") rtol=FREQTOL
        end

        # Textbook value for a thin, square, simply supported isotropic plate: 4π²
        for th in (0.1, 0.05)
            g = 70/2.6
            C = CompositeDyna.composit(1, [0.0], [th/2, -th/2], 70.0, 70.0, 0.3, g, g, g)
            pcr = critical(C, 10.0, 10.0, th, 8, 8, (1, 1, 1, 1, 1, 0, 0, 0), 1, 8,
                CompositeDyna.plaminate(C, th); e22=70.0, pr12=0.3, iatype=1)
            @test pcr[1] ≈ 4π^2 rtol=1e-3
        end
    end

    # *_dynamic.txt: lower and upper bounds from plane.f for α = 0.2, β = 0:0.1:1,
    # mode 1 then mode 2, for the edge and curved plates of the buckling tests
    @testset "Dynamic instability" begin
        # Non-dimensional bounds, one row per β
        function bounds(C, a, b, th, nx, ny, sup, ntype, npatch, plane, α; e22=1.0, pr12=0.25, iatype=2,
                βs=0.0:0.1:1.0, nmodes=2, curv...)
            gk, gm, nbig, nsky, cht, mesh = CompositeDyna.geo(C, a, b, th, nx, ny, sup...; curv...)
            load, _ = CompositeDyna.edgeload(mesh, ntype, npatch)
            stress, _ = CompositeDyna.planestress(mesh, load, th, plane)
            gs = CompositeDyna.geostiffness(nbig, nsky, cht, mesh, stress, th)
            pcr, _ = CompositeDyna.buckling(gk, gs, nbig, nsky, cht; nmodes=1)
            lower, upper = CompositeDyna.instability(gk, gm, gs, nbig, nsky, cht, pcr[1], α; βs=βs, nmodes=nmodes)
            return (lower, upper) .* CompositeDyna.freqfactor(iatype, b, th, e22, pr12)
        end
        # Fortran gives lower and upper on one line, mode by mode
        fortran(name) = (r = reshape(reference(name), 2, 11, 2); (r[1,:,:], r[2,:,:]))

        Cshell = CompositeDyna.composit(3, [45.0, -30.0, 10.0], 0.2*zpos, 40.0, 1.0, 0.25, 0.6, 0.6, 0.5)
        for (name, plane) in (("curved_iso", CompositeDyna.pconstitutive(0.25, 1.0)),
                ("curved_laminate", CompositeDyna.plaminate(Cshell, 0.2)))
            lower, upper = bounds(Cshell, 10.0, 6.0, 0.2, 4, 4, (2, 1, 0, 0, 2, 0, 0, 0), 2, 1, plane, 0.2;
                radx=10.0/0.2, rady=6.0/0.3)
            flower, fupper = fortran(name*"_dynamic.txt")
            @test lower ≈ flower rtol=FREQTOL
            @test upper ≈ fupper rtol=FREQTOL
        end
        lower, upper = bounds(Cflat, 100.0, 10.0, 1.0, 10, 10, (2, 1, 0, 0, 1, 0, 0, 0), 1, 5,
            CompositeDyna.plaminate(Cflat, 1.0), 0.2; βs=(0.0, 0.5, 1.0))
        flower, fupper = fortran("edge_laminate_dynamic.txt")
        @test lower ≈ flower[[1,6,11],:] rtol=FREQTOL
        @test upper ≈ fupper[[1,6,11],:] rtol=FREQTOL

        # Square, simply supported isotropic plate, b/h = 100, full-width load:
        # thesis table 5.5, and Ω = 2ω1*sqrt(1 - α ∓ β/2) with ω1 = 2π²
        g = 70/2.6
        C = CompositeDyna.composit(1, [0.0], [0.05, -0.05], 70.0, 70.0, 0.3, g, g, g)
        square(α, βs) = bounds(C, 10.0, 10.0, 0.1, 8, 8, (1, 1, 1, 1, 1, 0, 0, 0), 1, 8,
            CompositeDyna.plaminate(C, 0.1), α; e22=70.0, pr12=0.3, iatype=1, βs=βs, nmodes=1)
        for (α, βs, tlower, tupper) in (
                (0.0, (0.0, 0.4, 0.8, 1.2), [39.4650, 35.2986, 30.5695, 24.9599], [39.4650, 43.2317, 46.6956, 49.9197]),
                (0.6, (0.0, 0.16, 0.32, 0.48), [24.9599, 22.3248, 19.3339, 15.7860], [24.9599, 27.3422, 29.5329, 31.5720]))
            lower, upper = square(α, βs)
            @test vec(lower) ≈ tlower rtol=1e-3
            @test vec(upper) ≈ tupper rtol=1e-3
            @test vec(lower) ≈ [4π^2*sqrt(1-α-β/2) for β in βs] rtol=1e-3
        end

        # Beyond buckling (α + β/2 > 1) the region reaches down to zero frequency
        lower, upper = square(0.6, (1.0,))
        @test lower[1] == 0.0
        @test upper[1] ≈ 4π^2*sqrt(0.9) rtol=1e-3
    end

    # *_combination.txt: lower and upper bounds from plane.f for α = 0.2, β = 0:0.1:1,
    # for each of these pairs, for the edge and curved plates of the buckling tests
    @testset "Combination resonance" begin
        pairs = [(1, 1), (2, 2), (1, 2), (1, 3), (2, 3), (1, 4)]
        α = 0.2
        # Everything the resonance functions need, from geo to the first critical load
        function setup(C, a, b, th, nx, ny, sup, ntype, npatch, plane; curv...)
            gk, gm, nbig, nsky, cht, mesh = CompositeDyna.geo(C, a, b, th, nx, ny, sup...; curv...)
            load, _ = CompositeDyna.edgeload(mesh, ntype, npatch)
            stress, _ = CompositeDyna.planestress(mesh, load, th, plane)
            gs = CompositeDyna.geostiffness(nbig, nsky, cht, mesh, stress, th)
            pcr, _ = CompositeDyna.buckling(gk, gs, nbig, nsky, cht; nmodes=1)
            return gk, gm, gs, nbig, nsky, cht, pcr[1]
        end
        function compare(model, b, th, name)
            lower, upper = CompositeDyna.combinationresonance(model..., α, pairs)
            r = reshape(reference(name), 2, 11, length(pairs))
            f = CompositeDyna.freqfactor(2, b, th, 1.0, 0.25)
            @test lower*f ≈ r[1,:,:] rtol=FREQTOL
            @test upper*f ≈ r[2,:,:] rtol=FREQTOL
        end

        Cshell = CompositeDyna.composit(3, [45.0, -30.0, 10.0], 0.2*zpos, 40.0, 1.0, 0.25, 0.6, 0.6, 0.5)
        shell(plane) = setup(Cshell, 10.0, 6.0, 0.2, 4, 4, (2, 1, 0, 0, 2, 0, 0, 0), 2, 1, plane;
            radx=10.0/0.2, rady=6.0/0.3)
        compare(shell(CompositeDyna.pconstitutive(0.25, 1.0)), 6.0, 0.2, "curved_iso_combination.txt")
        model = shell(CompositeDyna.plaminate(Cshell, 0.2))
        compare(model, 6.0, 0.2, "curved_laminate_combination.txt")
        edge = setup(Cflat, 100.0, 10.0, 1.0, 10, 10, (2, 1, 0, 0, 1, 0, 0, 0), 1, 5, CompositeDyna.plaminate(Cflat, 1.0))
        compare(edge, 10.0, 1.0, "edge_laminate_combination.txt")

        # For small β a pair (m, m) must agree with Bolotin's method
        lower, upper = CompositeDyna.combinationresonance(model..., α, [(1, 1), (2, 2)]; βs=(0.02,))
        blower, bupper = CompositeDyna.instability(model..., α; βs=(0.02,), nmodes=2)
        @test upper-lower ≈ bupper-blower rtol=1e-3

        # Floquet theory: integrate the modal equations over one load cycle. The
        # motion grows if an eigenvalue of the resulting matrix is larger than 1.
        ω, κ = CompositeDyna.modalload(model..., α; nmodes=6)
        function growth(Ω, β; steps=2000)
            n = length(ω)
            rate(t, y) = [y[n+1:2n,:]; -ω.^2 .* y[1:n,:] + β*cos(Ω*t)*(κ*y[1:n,:])]
            y = Matrix{Float64}(I, 2n, 2n)
            h = 2π/Ω/steps
            for i=0:steps-1
                k1 = rate(i*h, y)
                k2 = rate((i+0.5)*h, y+0.5h*k1)
                k3 = rate((i+0.5)*h, y+0.5h*k2)
                k4 = rate((i+1)*h, y+h*k3)
                y += h/6*(k1+2k2+2k3+k4)
            end
            return maximum(abs.(eigvals(y)))
        end
        β = 0.05
        lower, upper = CompositeDyna.combinationresonance(model..., α, [(1, 3), (1, 4)]; βs=(β,))
        for k=1:2
            half = (upper[1,k]-lower[1,k])/2
            @test growth(lower[1,k]+0.1half, β) > 1+1e-4
            @test growth(upper[1,k]-0.1half, β) > 1+1e-4
            @test growth(lower[1,k]-0.1half, β) < 1+1e-6
            @test growth(upper[1,k]+0.1half, β) < 1+1e-6
        end

        @test_throws ErrorException CompositeDyna.combinationresonance(model..., 1.0, [(1, 2)])
    end

    # damaged_*.txt are from the copy of plane.f that uses the laminate stiffness:
    #   damaged_STRES, damaged_freq - 45/-30/10, 10×6, 4×4 mesh, elements 2-3 × 1-2
    #     damaged with Γ1=0.6, Γ2=0.2, NTYPE 1, NPATCH 2. Its critical loads are not
    #     used: the solver in plane.f misses the four lowest ones for this plate.
    #   damaged_mild_crit, damaged_heavy_crit - cantilever of thesis tables 5.6 and 5.7,
    #     0/90/0, 3×2 patch, Γ2=0.1, Γ1=0.1 and 0.9
    @testset "Damage" begin
        laminate(ori; damage...) = CompositeDyna.composit(length(ori), ori,
            length(ori)==1 ? [0.5, -0.5] : zpos, 40.0, 1.0, 0.25, 0.6, 0.6, 0.5; damage...)
        stresses(mesh, C, CD, npatch) = CompositeDyna.planestress(mesh, CompositeDyna.edgeload(mesh, 1, npatch)[1],
            1.0, CompositeDyna.plaminate(C, 1.0); cd=CompositeDyna.plaminate(CD, 1.0))[1]

        # One ply against eq. 3.56: compliance* = Ψ' × compliance × Ψ, where the
        # shear stress is shared equally between σ12 and σ21
        o1, o2 = 0.3, 0.8
        flexible = inv(laminate([0.0])[1:3,1:3])
        damaged = inv(laminate([0.0]; Γ1=1-o1, Γ2=1-o2)[1:3,1:3])
        @test damaged[1:2,1:2] ≈ Diagonal([1/o1, 1/o2])*flexible[1:2,1:2]*Diagonal([1/o1, 1/o2])
        @test damaged[3,3] ≈ flexible[3,3]*(1/o1^2+1/o2^2)/2
        @test_throws ErrorException laminate([0.0]; Γ1=1.0)

        ori = [45.0, -30.0, 10.0]
        C, CD = laminate(ori), laminate(ori; Γ1=0.6, Γ2=0.2)
        sup = (2, 1, 0, 0, 1, 0, 0, 0)
        model = CompositeDyna.geo(C, 10.0, 6.0, 1.0, 4, 4, sup...; ccd=CD, damage=(2, 3, 1, 2))
        @test findall(model[6].damaged) == [2, 3, 6, 7]
        @test frequencies(model, 6.0, 1.0, 1.0, 0.25) ≈ reference("damaged_freq.txt") rtol=FREQTOL
        ref = permutedims(reshape(reference("damaged_STRES.txt"), 3, 2, 2, :), (4, 3, 2, 1))
        @test relerr(stresses(model[6], C, CD, 2), ref) < TOL

        # Damaging every element is the same as using the damaged laminate throughout
        all_damaged = CompositeDyna.geo(C, 10.0, 6.0, 1.0, 4, 4, sup...; ccd=CD, damage=(1, 4, 1, 4))
        @test all_damaged[1] ≈ CompositeDyna.geo(CD, 10.0, 6.0, 1.0, 4, 4, sup...)[1]
        for damage in ((1, 5, 1, 1), (3, 2, 1, 1), (0, 1, 1, 1))
            @test_throws ErrorException CompositeDyna.geo(C, 10.0, 6.0, 1.0, 4, 4, sup...; ccd=CD, damage=damage)
        end

        # Thesis table 5.6: first frequency of a damaged cantilever, 22×2 mesh, Γ2 = 0.1.
        # The table is scaled as ω*a²*sqrt(12ρ/(E22*h²)), 100*sqrt(12) times freqfactor.
        # Its 3×1 rows are left out: they equal the undamaged plate.
        cantilever(ori, Γ1, damage) = CompositeDyna.geo(laminate(ori), 1000.0, 100.0, 1.0, 22, 2,
            2, 0, 0, 0, 1, 0, 0, 0; ccd=laminate(ori; Γ1=Γ1, Γ2=0.1), damage=damage)
        cross, angle = [0.0, 90.0, 0.0], [45.0, -45.0, 45.0]
        for (ori, Γ1, damage, value) in ((cross, 0.1, (11, 12, 1, 2), 20.7486), (cross, 0.1, (10, 12, 1, 2), 20.6709),
                (cross, 0.1, (10, 13, 1, 2), 20.6406), (cross, 0.9, (11, 12, 1, 2), 9.7818),
                (cross, 0.9, (10, 12, 1, 2), 7.7794), (cross, 0.9, (10, 13, 1, 2), 7.2324),
                (angle, 0.1, (10, 12, 1, 2), 5.8053), (angle, 0.9, (10, 12, 1, 2), 3.9422))
            ω, _ = CompositeDyna.freevibration(cantilever(ori, Γ1, damage)[1:5]...; nmodes=1)
            @test ω[1]*CompositeDyna.freqfactor(2, 100.0, 1.0, 1.0, 0.25)*100*sqrt(12) ≈ value atol=2e-4
        end

        for (name, Γ1) in (("mild", 0.1), ("heavy", 0.9))
            gk, _, nbig, nsky, cht, mesh = cantilever(cross, Γ1, (10, 12, 1, 2))
            stress = stresses(mesh, laminate(cross), laminate(cross; Γ1=Γ1, Γ2=0.1), 2)
            gs = CompositeDyna.geostiffness(nbig, nsky, cht, mesh, stress, 1.0)
            pcr, _ = CompositeDyna.buckling(gk, gs, nbig, nsky, cht; nmodes=3)
            @test pcr*CompositeDyna.critfactor(2, 1000.0, 1.0, 1.0, 0.25) ≈ reference("damaged_$(name)_crit.txt") rtol=FREQTOL
        end
    end

    # Udar and Datta (2006), Aircraft Engineering and Aerospace Technology 78(2),
    # 107-119, "Present" columns: critical loads of square, simply supported plates.
    # Inputs that the paper does not state were chosen to fit; see NOTES.md.
    @testset "Udar and Datta (2006)" begin
        a = 10.0
        # First critical load times a/(E22*h³), for equal plies on an n×n mesh.
        # edge(mesh) gives the nodal loads.
        function critical(ori, material, h, n, edge; supports=(1, 0, 0, 0))
            plies = length(ori)
            C = CompositeDyna.composit(plies, ori, [h*(0.5-i/plies) for i=0:plies], material...)
            gk, _, nbig, nsky, cht, mesh = CompositeDyna.geo(C, a, a, h, n, n, 1, 1, 1, 1, supports...)
            stress, _ = CompositeDyna.planestress(mesh, edge(mesh), h, CompositeDyna.plaminate(C, h))
            gs = CompositeDyna.geostiffness(nbig, nsky, cht, mesh, stress, h)
            pcr, _ = CompositeDyna.buckling(gk, gs, nbig, nsky, cht; nmodes=1)
            return pcr[1]*a/(material[2]*h^3)
        end
        uniform(mesh) = CompositeDyna.edgeload(mesh, 1, mesh.ny)[1]

        # Glass/epoxy, a/h = 100, scaled by D0 = E11*h³/(12*(1-ν12*ν21))
        @testset "Table III" begin
            e1, e2, g, ν = 60.7, 24.8, 12.0, 0.23
            scale = 12*(1-ν^2*e2/e1)*e2/e1
            for (n, values) in ((4, (24.6225, 26.5042, 27.4580)), (6, (24.0646, 25.4828, 26.2209)),
                    (8, (24.0054, 25.3313, 26.0242)), (10, (23.9924, 25.2938, 25.9742)))
                for (θ, value) in zip((15.0, 30.0, 45.0), values)
                    @test scale*critical([θ, -θ, θ], (e1, e2, ν, g, g, g), a/100, n, uniform) ≈ value atol=1e-4
                end
            end
        end

        # Cross-ply plates, for a/h = 10, 20, 50 and 100
        @testset "Table V" begin
            for (ori, values) in (([0.0, 90.0, 0.0], (22.0925, 31.0885, 35.2337, 35.9241)),
                    ([0.0, 90.0, 90.0, 0.0], (23.2331, 31.5989, 35.3344, 35.9502)))
                for (ratio, value) in zip((10, 20, 50, 100), values)
                    @test critical(ori, (40.0, 1.0, 0.25, 0.6, 0.6, 0.5), a/ratio, 10, uniform) ≈ value atol=1e-4
                end
            end
        end

        # Pair of point loads on an isotropic plate, a/h = 100. No plane stress
        # supports, so that the load on the left edge is not taken by a support.
        @testset "Table VI" begin
            g = 1/2.6
            function midside(mesh)      # c/b = 0.25: mid-side nodes of element row 3
                load = zeros(length(mesh.xnode), 2)
                left, right = mesh.nelmat[21,8], mesh.nelmat[30,6]
                @test mesh.ynode[left] ≈ mesh.ynode[right] ≈ a/4
                load[left,1], load[right,1] = -1.0, 1.0
                return load
            end
            centre(mesh) = CompositeDyna.edgeload(mesh, 3, 6)[1]    # c/b = 0.5
            for (edge, value) in ((midside, 36.3069), (centre, 25.6478))
                pcr = critical([0.0], (1.0, 1.0, 0.3, g, g, g), a/100, 10, edge; supports=(0, 0, 0, 0))
                @test 12*(1-0.3^2)*pcr ≈ value atol=1e-4
            end
        end
    end
end

include("follower.jl")
