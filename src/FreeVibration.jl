# Stop if the supports leave the plate free to move as a rigid body
function checkstiffness(K::Symmetric)
    # Scale to a unit diagonal so the check does not depend on units
    s = 1.0 ./ sqrt.(diag(K))
    if !all(isfinite, s) || eigmin(Symmetric(s .* K .* s')) < size(K,1)*eps()
        error("Stiffness matrix is singular: the boundary conditions leave a rigid body motion free")
    end
end

# Free vibration analysis: solve [K]{x} = ω²[M]{x}
#
# Replaces the SUBSPACE call in plane.f with a dense LAPACK solve.
# gk, gm, nbig, nsky, cht are the values returned by geo().
#
# Returns the lowest nmodes circular frequencies ω in ascending order and the
# mode shapes, one per column, scaled so that x'*M*x = 1.
function freevibration(gk::Vector{Float64}, gm::Vector{Float64}, nbig::Int64, nsky::Int64,
    cht::Vector{Int64}; nmodes::Int64=40)

    # Sky2Mat fills the upper triangle, which is what Symmetric reads
    K = Symmetric(Sky2Mat(gk, nbig, nsky, cht))
    M = Symmetric(Sky2Mat(gm, nbig, nsky, cht))

    checkstiffness(K)

    # Solve [M]{x} = μ[K]{x} with μ = 1/ω². K is positive definite here, whereas
    # M can be singular because it is integrated with only 2×2 Gauss points.
    μ, X = eigen(M, K)
    n = min(nmodes, count(>(nbig*eps()*maximum(μ)), μ))
    keep = nbig:-1:nbig-n+1

    # eigen scales X so that x'*K*x = 1, hence x'*M*x = μ
    ω = 1.0 ./ sqrt.(μ[keep])
    modes = X[:, keep] ./ sqrt.(μ[keep])'
    return ω, modes
end

# Factor that makes ω non-dimensional (FREQN in plane.f)
function freqfactor(iatype::Int64, bc::Float64, th::Float64, e22::Float64, pr12::Float64;
    rho::Float64=DENSITY)

    if iatype==1
        dd = e22*th^3/(12.0*(1.0-pr12^2))
        return bc^2*sqrt(rho*th/dd)
    end
    return bc^2*sqrt(rho/(e22*th^2))
end
