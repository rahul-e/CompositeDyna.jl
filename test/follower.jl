# Follower edge loads. Included by runtests.jl; can also be run on its own.
using Test
using LinearAlgebra
using CompositeDyna

@testset "Follower force" begin
    # Plate of equal plies under the load type ntype over npatch elements. Returns the
    # unloaded frequencies, the modal matrix and the inputs that buckling needs.
    function followerplate(ori, material, a, b, h, nx, ny, bc, ntype, npatch; supports=(0, 0, 0, 0),
        ratio=1.0, nmodes=40, radx=1.0E20, rady=1.0E20, isotropic=false)

        plies = length(ori)
        C = CompositeDyna.composit(plies, ori, [h*(0.5-i/plies) for i=0:plies], material...)
        gk, gm, nbig, nsky, cht, mesh = CompositeDyna.geo(C, a, b, h, nx, ny, bc..., supports...; radx=radx, rady=rady)
        load, _ = CompositeDyna.edgeload(mesh, ntype, npatch)
        c = isotropic ? CompositeDyna.pconstitutive(material[3], material[2]) : CompositeDyna.plaminate(C, h)
        stress, _ = CompositeDyna.planestress(mesh, load, h, c)
        gs = CompositeDyna.geostiffness(nbig, nsky, cht, mesh, stress, h)
        kf = CompositeDyna.followerstiffness(nbig, mesh, load; ratio=ratio)
        ω, κ = CompositeDyna.followermodal(gk, gm, gs, kf, nbig, nsky, cht; nmodes=nmodes)
        return ω, κ, (gk, gs, nbig, nsky, cht)
    end
    composite = (40.0, 1.0, 0.25, 0.6, 0.6, 0.5)

    # Slender cantilever beam: loads times L²/EI
    @testset "Beam" begin
        E, l, h = 1000.0, 10.0, 0.1
        scale = l^2/(E*h^3/12)
        beam(ratio) = followerplate([0.0], (E, E, 0.0, E/2, E/2, E/2), l, 1.0, h, 10, 2, (2, 0, 0, 0), 1, 2; ratio=ratio)

        # Fully following load (Beck's column): flutter only
        ω, κ, _ = beam(1.0)
        flutter, divergence = CompositeDyna.followercritical(ω, κ, 30/scale; nsteps=300)
        @test flutter[1]*scale ≈ 20.0509 rtol=2e-3
        @test flutter[2]/ω[1] ≈ 11.0156/3.51602 rtol=2e-3
        @test isinf(divergence[1])

        # Partly following load: divergence at cos(kL) = -η/(1-η) for η < 0.5
        ω, κ, _ = beam(0.4)
        _, divergence = CompositeDyna.followercritical(ω, κ, 10/scale; nsteps=100)
        @test divergence[1]*scale ≈ acos(-0.4/0.6)^2 rtol=2e-3

        # Load with a fixed direction: divergence is ordinary buckling
        ω, κ, plate = beam(0.0)
        flutter, divergence = CompositeDyna.followercritical(ω, κ, 10/scale; nsteps=100)
        pcr, _ = CompositeDyna.buckling(plate...; nmodes=1)
        @test divergence[1] ≈ pcr[1] rtol=1e-3
        @test isinf(flutter[1])
    end

    # Lowest four ω² (non-dimensional) from the matrices written by plane.f, computed by
    # follower.f, for 100×100 plates with a 10×10 mesh at loads below and beyond flutter.
    # SQK was cleared before the load terms were added, see NOTES.md.
    @testset "plane.f" begin
        cases = (
            # 0/90/0, C-F-S-S, load over 60% of the edge
            ((2, 0, 1, 1), 1, 6, 1.0E20,
                (0.10, [77.65746058, 384.2622057, 1466.304280, 1706.810564]),
                (0.42, [159.9856456, 612.8084139-127.5408326im, 612.8084139+127.5408326im])),
            # 0/90/0, C-F-F-F, load over the central 60%
            ((2, 0, 0, 0), 2, 3, 1.0E20,
                (0.10, [39.23839549, 49.39397668, 152.6328748, 824.8105097]),
                (0.47, [21.12059258, 53.88138845, 467.6537709-54.88007998im, 467.6537709+54.88007998im])),
            # Spherical panel, a/R = 0.1, C-F-S-S, load over 40%
            ((2, 0, 1, 1), 1, 4, 1000.0,
                (0.10, [518.8582572, 1102.441137, 2279.621670, 2400.417635]),
                (0.12, [528.1223731, 1106.393909, 2326.009523-55.29357532im, 2326.009523+55.29357532im])))
        factor = CompositeDyna.freqfactor(2, 100.0, 1.0, 1.0, 0.25)^2
        for (bc, ntype, npatch, radius, loads...) in cases
            ω, κ, _ = followerplate([0.0, 90.0, 0.0], composite, 100.0, 100.0, 1.0, 10, 10, bc, ntype, npatch;
                supports=(1, 0, 0, 0), radx=radius, rady=radius, isotropic=true)
            for (p, values) in loads
                λ = CompositeDyna.followerfrequencies(ω, κ, p)[1:length(values)]*factor
                @test maximum(abs.(λ-values)./abs.(values)) < 1e-4
            end
        end
    end

    # Ravi Kumar, Datta and Prabhakara (2003), Int. J. Mechanical Sciences 45, 1429-1448.
    # Flutter loads P*a²/(E22*b*h³) and frequencies, with a 10×10 mesh and b/h = 100
    @testset "Ravi Kumar et al. (2003)" begin
        function flutter(ori, material, a, b, bc, ntype, npatch, iatype, pmax)
            h = b/100
            ω, κ, _ = followerplate(ori, material, a, b, h, 10, 10, bc, ntype, npatch)
            scale = a^2/(material[2]*b*h^3)
            iatype==1 && (scale *= 12*(1-material[3]^2))
            (p, ωf), _ = CompositeDyna.followercritical(ω, κ, pmax/scale; nsteps=150)
            return p*scale, ωf*CompositeDyna.freqfactor(iatype, b, h, material[2], material[3])
        end

        # Table 2, isotropic C-F-S-S plates. Exact loads from Adali (1982): 51.650 and 27.11
        g = 1/2.6
        for (a, load, freq) in ((10.0, 51.651, 16.685), (5.0, 26.923, 49.567))
            p, f = flutter([0.0], (1.0, 1.0, 0.3, g, g, g), a, 10.0, (2, 0, 1, 1), 1, 10, 1, 75.0)
            @test p ≈ load rtol=2e-3
            @test f ≈ freq rtol=2e-3
        end

        # Tables 3 and 4: the paper raised the load in steps of 0.02
        symmetric3, symmetric4 = [0.0, 90.0, 0.0], [0.0, 90.0, 90.0, 0.0]
        for (ori, bc, ntype, npatch, load, freq) in (
                (symmetric3, (2, 0, 1, 1), 1, 4, 34.90, 25.996),
                (symmetric4, (2, 0, 1, 1), 4, 4, 65.10, 34.140),
                (symmetric3, (2, 0, 0, 0), 2, 5, 45.90, 30.408),    # modes 5 and 6
                (symmetric4, (2, 0, 0, 0), 2, 3, 36.34, 23.120))
            p, f = flutter(ori, composite, 10.0, 10.0, bc, ntype, npatch, 2, 75.0)
            @test p ≈ load rtol=2e-3
            @test f ≈ freq rtol=2e-3
        end
    end
end
