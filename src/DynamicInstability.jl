# Dynamic instability under the edge load P(t) = (α + β*cos(Ω*t))*Pcr
#
# Bolotin's method, as in plane.f: the principal instability region of each mode is
# bounded by Ω = 2ω, where ω are the natural frequencies of the plate under the
# steady loads (α + β/2)*Pcr (lower bound) and (α - β/2)*Pcr (upper bound).

# Lowest natural frequencies under a steady push p on the edges:
# [K - p*Kg]{x} = ω²[M]{x}. Gives ω = 0 for modes that p has already buckled.
function loadedfrequencies(K::Symmetric, M::Symmetric, Kg::Symmetric, p::Float64, nmodes::Int64)
    n = size(K, 1)
    Kp = Symmetric(K - p*Kg)

    # Work with Kp + shift*M, which is positive definite even beyond buckling
    shift = 0.0
    F = cholesky(Kp; check=false)
    if !issuccess(F)
        shift = minimum(diag(K) ./ diag(M))
        F = cholesky(Symmetric(Kp + shift*M); check=false)
        tries = 0
        while !issuccess(F)
            tries += 1
            tries <= 30 || error("Could not find the frequencies under the load $p")
            shift *= 4.0
            F = cholesky(Symmetric(Kp + shift*M); check=false)
        end
    end

    # The largest μ of [M]{x} = μ[Kp + shift*M]{x} give the lowest ω² = 1/μ - shift
    A = Symmetric(F.L \ Matrix(M) / F.U)
    μ = reverse(eigvals(A, n-nmodes+1:n))
    return sqrt.(max.(1.0 ./ μ .- shift, 0.0))
end

# Bounds of the principal instability regions
#
# gs is given by geostiffness, pcr is the first critical load given by buckling, and
# βs are the dynamic load factors. Returns lower[i, mode] and upper[i, mode], the
# excitation frequencies Ω at βs[i].
function instability(gk::Vector{Float64}, gm::Vector{Float64}, gs::Vector{Float64}, nbig::Int64,
    nsky::Int64, cht::Vector{Int64}, pcr::Float64, α::Float64; βs=0.0:0.1:1.0, nmodes::Int64=1)

    K = Symmetric(Sky2Mat(gk, nbig, nsky, cht))
    M = Symmetric(Sky2Mat(gm, nbig, nsky, cht))
    Kg = Symmetric(Sky2Mat(gs, nbig, nsky, cht))
    checkstiffness(K)

    lower = zeros(length(βs), nmodes)
    upper = zeros(length(βs), nmodes)
    for (i, β) in enumerate(βs)
        lower[i,:] = 2.0*loadedfrequencies(K, M, Kg, (α+β/2.0)*pcr, nmodes)
        upper[i,:] = β==0.0 ? lower[i,:] : 2.0*loadedfrequencies(K, M, Kg, (α-β/2.0)*pcr, nmodes)
    end
    return lower, upper
end
