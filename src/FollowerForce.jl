# Follower edge loads: a push P whose direction turns with the edge as the plate bends
#
# The turning part of the load is non-conservative, so the matrices are no longer
# symmetric (thesis eq. 3.63):
#   [M]{ẍ} + ([K] - P*([Kg] + [Kf])){x} = 0
# The plate can then become unstable in two ways as P grows:
#   flutter    - two natural frequencies merge and ω² becomes complex
#   divergence - ω² of a mode drops to zero (static, like buckling)

# Follower force matrix Kf for a unit push (SQK in plane.f)
#
# load holds the nodal loads given by edgeload. ratio is the follower force parameter
# (ALP in plane.f): 0 keeps the load in its original direction, 1 makes it turn fully
# with the plate. A push P*f on a node tilts by the slope ∂w/∂x = -θx (or ∂w/∂y = -θy)
# and so gives a transverse force P*f*θx, which couples row w to column θx.
function followerstiffness(nbig::Int64, mesh, load::Matrix{Float64}; ratio::Float64=1.0)
    kf = zeros(nbig, nbig)
    for num=1:mesh.nx*mesh.ny, i=1:8
        node = mesh.nelmat[num,i]
        w, θx, θy = mesh.nnd[num, 5*i-2:5*i]
        # Neighbouring elements share nodes, so set the entries instead of adding them
        if w!=0 && θx!=0
            kf[w,θx] = ratio*load[node,1]
        end
        if w!=0 && θy!=0
            kf[w,θy] = ratio*load[node,2]
        end
    end
    return kf
end

# Express the problem in the first natural modes of the unloaded plate, as plane.f does
# with 40 modes. Returns the natural frequencies ω and κ = X'*(Kg + Kf)*X, with X'*M*X = 1.
function followermodal(gk::Vector{Float64}, gm::Vector{Float64}, gs::Vector{Float64}, kf::Matrix{Float64},
    nbig::Int64, nsky::Int64, cht::Vector{Int64}; nmodes::Int64=40)

    ω, X = freevibration(gk, gm, nbig, nsky, cht; nmodes=nmodes)
    Kg = Symmetric(Sky2Mat(gs, nbig, nsky, cht))
    return ω, X'*(Kg*X) + X'*(kf*X)
end

# ω² of all modes under the push p, sorted by real part. Complex pairs mean flutter,
# negative real values divergence.
function followerfrequencies(ω::Vector{Float64}, κ::Matrix{Float64}, p::Float64)
    return sort(complex(eigvals(Diagonal(ω.^2) - p*κ)), by=x->(real(x), imag(x)))
end

# Lowest loads that cause flutter and divergence
#
# Raises the push from 0 to pmax in equal steps, then narrows down the first step in which
# the plate becomes unstable. An unstable range narrower than pmax/nsteps can be missed.
# Only flutter that involves the nlow lowest modes counts. Without damping, higher modes
# can flutter at much lower loads, so the result can depend on nlow. follower.f needs both
# merging modes among the lowest 4, and so misses flutter of modes 4 and 5, for example.
#
# Returns flutter = (load, ω) and divergence = (load, 0.0). The load is Inf for a type of
# instability that does not occur up to pmax.
function followercritical(ω::Vector{Float64}, κ::Matrix{Float64}, pmax::Float64;
    nsteps::Int64=1000, nlow::Int64=6)

    pmax>0.0 || error("The largest load must be positive")
    iscomplex(x) = abs(imag(x))>1e-6*abs(x)
    lowest(λ) = @view λ[1:min(nlow, length(λ))]
    flutters(λ) = any(iscomplex, lowest(λ))
    diverges(λ) = any(x->!iscomplex(x) && real(x)<=0.0, λ)

    # Halve the step until the load is known to about 1e-10 of its value
    function narrow(unstable, low, high)
        while high-low>1e-10*high
            mid = 0.5*(low+high)
            unstable(followerfrequencies(ω, κ, mid)) ? (high = mid) : (low = mid)
        end
        return high
    end

    flutter = (Inf, NaN)
    divergence = (Inf, NaN)
    low = 0.0
    for i=1:nsteps
        high = pmax*i/nsteps
        λ = followerfrequencies(ω, κ, high)
        if isinf(flutter[1]) && flutters(λ)
            p = narrow(flutters, low, high)
            λp = lowest(followerfrequencies(ω, κ, p))
            flutter = (p, real(sqrt(λp[findfirst(iscomplex, λp)])))
        end
        if isinf(divergence[1]) && diverges(λ)
            divergence = (narrow(diverges, low, high), 0.0)
        end
        isfinite(flutter[1]) && isfinite(divergence[1]) && break
        low = high
    end
    return (flutter=flutter, divergence=divergence)
end
