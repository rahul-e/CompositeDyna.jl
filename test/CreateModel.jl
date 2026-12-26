using CSV
using DataFrames
#using Plots
#using BendingStiff
using DelimitedFiles
#using LinearAlgebra
using CompositeDyna

data = readdlm(joinpath(@__DIR__, "data.in"), header=false)
df = DataFrame(data, :auto)


iatype::Int64 = df[1, "x1"]
nlayers::Int64 = df[2, "x1"]
E11::Float64 = df[2, "x2"]
E22::Float64 = df[2, "x3"]
PR12::Float64 = df[2, "x4"]
G12::Float64 = df[2, "x5"]
G13::Float64 = df[2, "x6"]
G23::Float64 = df[2, "x7"]

ori = Vector{Float64}(undef, nlayers)
zpos = Vector{Float64}(undef, nlayers+1)
for i=1:nlayers
    ori[i] = df[2+i, "x1"]
    zpos[i] = df[2+nlayers+i, "x1"]
end
zpos[nlayers+1] = df[2+2*nlayers+1, "x1"]

th::Float64=zpos[1]-zpos[nlayers+1]

# Length - ac, Width - bc, No. of elements along length - nx
# No. of elements along width - ny
ac::Float64=df[2+2*nlayers+2, "x1"]
bc::Float64=df[2+2*nlayers+2, "x2"]
nx::Int64=df[2+2*nlayers+2, "x3"]
ny::Int64=df[2+2*nlayers+2, "x4"]

# Read actual boundary conditions on left, right, top and bottom
kl::Int64=df[2+2*nlayers+3, "x1"]
kr::Int64=df[2+2*nlayers+3, "x2"]
kt::Int64=df[2+2*nlayers+3, "x3"]
kb::Int64=df[2+2*nlayers+3, "x4"]

# Read plane stress boundary conditions on left, right, top and bottom
klp::Int64=df[2+2*nlayers+4, "x1"]
krp::Int64=df[2+2*nlayers+4, "x2"]
ktp::Int64=df[2+2*nlayers+4, "x3"]
kbp::Int64=df[2+2*nlayers+4, "x4"]

# Read curvature ratios a/Rx and b/Ry (zero means flat)
ratiox::Float64=df[2+2*nlayers+5, "x1"]
ratioy::Float64=df[2+2*nlayers+5, "x2"]
radx::Float64 = ratiox==0.0 ? 1.0E20 : ac/ratiox
rady::Float64 = ratioy==0.0 ? 1.0E20 : bc/ratioy

# Read damaged elements (x start, x end, y start, y end) and damage along and across the fibres
damage = Tuple(Int64(df[2+2*nlayers+6, col]) for col in ("x1", "x2", "x3", "x4"))
omega1::Float64=df[2+2*nlayers+7, "x1"]
omega2::Float64=df[2+2*nlayers+7, "x2"]

# Read follower force parameter (0 = load keeps its direction, 1 = turns with the plate)
follower::Float64=df[2+2*nlayers+8, "x1"]

# Read loading type and patch size for the plane stress analysis
ntype::Int64=df[2+2*nlayers+9, "x1"]
npatch::Int64=df[2+2*nlayers+10, "x1"]

# Read static load factor and number of modes for the dynamic instability analysis
alpha::Float64=df[2+2*nlayers+11, "x1"]
nres::Int64=df[2+2*nlayers+12, "x1"]

# Read pairs of modes for the combination resonance analysis
ncomb::Int64=df[2+2*nlayers+13, "x1"]
modepairs = [(Int64(df[2+2*nlayers+13+i, "x1"]), Int64(df[2+2*nlayers+13+i, "x2"])) for i=1:ncomb]

CC = CompositeDyna.composit(nlayers, ori, zpos, E11, E22, PR12, G12, G13, G23)
CCD = CompositeDyna.composit(nlayers, ori, zpos, E11, E22, PR12, G12, G13, G23; Γ1=omega1, Γ2=omega2)

gk, gm, nbig, nsky, cht, mesh = CompositeDyna.geo(CC, ac, bc, th, nx, ny, kl, kr, kt, kb, klp, krp, ktp, kbp; radx=radx, rady=rady, ccd=CCD, damage=damage)

# Free vibration: natural frequencies and mode shapes
println("Computing free vibration characteristics")
ω, modes = CompositeDyna.freevibration(gk, gm, nbig, nsky, cht)
freqn = CompositeDyna.freqfactor(iatype, bc, th, E22, PR12)
println("Non-dimensional frequencies (first 10)")
for i=1:min(10, length(ω))
    println(i, "  ", ω[i]*freqn, "  ( ", ω[i], " )")
end

# Plane stress: in-plane stresses due to a unit edge load
println("Computing plane stress")
load, cbya = CompositeDyna.edgeload(mesh, ntype, npatch)
# To reproduce plane.f, use CompositeDyna.pconstitutive(PR12, E22) instead
cplane = CompositeDyna.plaminate(CC, th)
stress, disp = CompositeDyna.planestress(mesh, load, th, cplane; cd=CompositeDyna.plaminate(CCD, th))
println("Loading ratio (c/a) : ", cbya)
for (k, name) in enumerate(("sigma_x", "sigma_y", "tau_xy"))
    println(name, " min, max : ", extrema(stress[:,:,:,k]))
end

# Buckling: critical edge loads and mode shapes
println("Computing critical buckling loads")
gs = CompositeDyna.geostiffness(nbig, nsky, cht, mesh, stress, th)
pcr, bmodes = CompositeDyna.buckling(gk, gs, nbig, nsky, cht)
crit = CompositeDyna.critfactor(iatype, ac, th, E22, PR12)
println("Non-dimensional critical loads (first 10)")
for i=1:min(10, length(pcr))
    println(i, "  ", pcr[i]*crit, "  ( ", pcr[i], " )")
end

# Dynamic instability: bounds of the principal instability regions
betas = 0.0:0.1:1.0
if nres>0
    println("Computing dynamic instability regions for alpha = ", alpha)
    lower, upper = CompositeDyna.instability(gk, gm, gs, nbig, nsky, cht, pcr[1], alpha; βs=betas, nmodes=nres)
    for k=1:nres
        println("Non-dimensional excitation frequency, mode ", k, " (beta, lower, upper)")
        for i=1:length(betas)
            println(betas[i], "  ", lower[i,k]*freqn, "  ", upper[i,k]*freqn)
        end
    end
else
    println("Dynamic instability skipped: the number of Bolotin resonances in data.in is 0")
end

# Combination resonance: bounds of the instability region of each pair of modes
if ncomb>0
    println("Computing combination resonance for alpha = ", alpha)
    clower, cupper = CompositeDyna.combinationresonance(gk, gm, gs, nbig, nsky, cht, pcr[1], alpha, modepairs; βs=betas)
    for k=1:ncomb
        println("Non-dimensional excitation frequency, modes ", modepairs[k][1], " & ", modepairs[k][2], " (beta, lower, upper)")
        for i=1:length(betas)
            println(betas[i], "  ", clower[i,k]*freqn, "  ", cupper[i,k]*freqn)
        end
    end
else
    println("Combination resonance skipped: the number of combinations in data.in is 0")
end

# Follower force: edge loads that cause flutter and divergence
if follower!=0.0
    println("Computing follower force instability for parameter = ", follower)
    kf = CompositeDyna.followerstiffness(nbig, mesh, load; ratio=follower)
    if all(iszero, kf)
        println("The follower force has no effect: w is fixed along the loaded edges")
    end
    ωf, κf = CompositeDyna.followermodal(gk, gm, gs, kf, nbig, nsky, cht)
    # Beck's column flutters at about 8 times its buckling load, so search up to 20 times
    pmax = 20.0*pcr[1]
    flutter, divergence = CompositeDyna.followercritical(ωf, κf, pmax; nsteps=2000)
    if isfinite(flutter[1])
        println("Flutter load : ", flutter[1]*crit, "  ( ", flutter[1], " )  at frequency ", flutter[2]*freqn, "  ( ", flutter[2], " )")
    else
        println("No flutter up to ", pmax*crit, " (20 times the critical buckling load)")
    end
    if isfinite(divergence[1])
        println("Divergence load : ", divergence[1]*crit, "  ( ", divergence[1], " )")
    else
        println("No divergence up to ", pmax*crit, " (20 times the critical buckling load)")
    end
else
    println("Follower force skipped: the follower force parameter in data.in is 0")
end
