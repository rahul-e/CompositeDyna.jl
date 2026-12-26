# Combination resonance under the edge load P(t) = (α + β*cos(Ω*t))*Pcr
#
# First-order method of multiple scales, as in plane.f (eq. 3.84 in the thesis).
# Modes m and n are unstable together for Ω near ωm + ωn. A pair m = n gives the
# principal region of that mode, as a first-order estimate of Bolotin's bounds.

# Natural frequencies under the steady load α*Pcr, and the matrix κ that couples
# these modes through the dynamic load: κ = Pcr*X'*Kg*X, with X'*M*X = 1. In modal
# coordinates the plate obeys x″ + ω²x - β*cos(Ω*t)*κ*x = 0.
function modalload(gk::Vector{Float64}, gm::Vector{Float64}, gs::Vector{Float64}, nbig::Int64,
    nsky::Int64, cht::Vector{Int64}, pcr::Float64, α::Float64; nmodes::Int64=40)

    α<1.0 || error("The static load factor must be below 1: at $α the plate has already buckled")
    ω, X = freevibration(gk - α*pcr*gs, gm, nbig, nsky, cht; nmodes=nmodes)
    Kg = Symmetric(Sky2Mat(gs, nbig, nsky, cht))
    return ω, pcr*(X'*Kg*X)
end

# Bounds of the instability region of each pair of modes, such as [(1, 2), (1, 3)]
#
# Returns lower[i, pair] and upper[i, pair], the excitation frequencies Ω at βs[i]
function combinationresonance(gk::Vector{Float64}, gm::Vector{Float64}, gs::Vector{Float64}, nbig::Int64,
    nsky::Int64, cht::Vector{Int64}, pcr::Float64, α::Float64, pairs::Vector{Tuple{Int64,Int64}};
    βs=0.0:0.1:1.0)

    ω, κ = modalload(gk, gm, gs, nbig, nsky, cht, pcr, α; nmodes=maximum(maximum, pairs))
    lower = zeros(length(βs), length(pairs))
    upper = zeros(length(βs), length(pairs))
    for (k, (m, n)) in enumerate(pairs)
        halfwidth = abs(κ[m,n])/(2.0*sqrt(ω[m]*ω[n]))
        for (i, β) in enumerate(βs)
            lower[i,k] = ω[m]+ω[n]-β*halfwidth
            upper[i,k] = ω[m]+ω[n]+β*halfwidth
        end
    end
    return lower, upper
end
