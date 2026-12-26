# Static stability: critical edge loads from [K]{x} = λ[Kg]{x}
#
# Kg is the geometric stiffness for the stresses of a unit pull on the edges, as
# given by planestress. A positive λ is therefore the total push (compression) on
# the edge that buckles the plate.

# Element geometric stiffness matrix (SSTIF in plane.f, eqs. 3.35 to 3.41 in the thesis)
#
# stress[ix, iy, k] holds σx, σy, τxy at the 2×2 Gauss points. As in plane.f, the
# curvature terms u/Rx and v/Ry of eq. 3.37 are not included.
function sstif(xl::Vector{Float64}, yl::Vector{Float64}, th::Float64, stress::AbstractArray{Float64,3})
    es = zeros(40, 40)
    # Weights for u, v, w, θx, θy after integrating over the thickness
    weight = (th, th, th, th^3/12.0, th^3/12.0)

    for ix=1:2, iy=1:2
        b, detj = pbmatrix(xl, yl, PGAUSS[ix], PGAUSS[iy])
        # Shape function derivatives along x and y
        dn = [b[1,1:2:end]'; b[2,2:2:end]']
        σx, σy, τxy = stress[ix,iy,:]
        kg = dn'*[σx τxy; τxy σy]*dn*detj
        for k=1:5
            es[k:5:end,k:5:end] .+= weight[k]*kg
        end
    end
    return es
end

# Global geometric stiffness matrix, in the same skyline form as gk and gm from geo
function geostiffness(nbig::Int64, nsky::Int64, cht::Vector{Int64}, mesh, stress::Array{Float64,4}, th::Float64)
    nds, _ = CadNum(cht, nbig, nsky)
    gs = zeros(nsky)
    for num=1:mesh.nx*mesh.ny
        es = sstif(mesh.xl, mesh.yl, th, stress[num,:,:,:])
        gs = passem(gs, es, nds, mesh.nnd[num,:], 40, nbig+1, nsky, 40)
    end
    return gs
end

# Lowest positive critical loads, in ascending order, and the buckling modes, one
# per column, scaled to a largest entry of 1. gs is given by geostiffness, the
# other inputs by geo.
function buckling(gk::Vector{Float64}, gs::Vector{Float64}, nbig::Int64, nsky::Int64,
    cht::Vector{Int64}; nmodes::Int64=40)

    K = Symmetric(Sky2Mat(gk, nbig, nsky, cht))
    Kg = Symmetric(Sky2Mat(gs, nbig, nsky, cht))
    checkstiffness(K)

    # Solve [Kg]{x} = μ[K]{x} with μ = 1/λ, because Kg need not be positive definite.
    # A negative μ is buckling under a pull instead of a push.
    μ, X = eigen(Kg, K)
    n = min(nmodes, count(>(nbig*eps()*maximum(abs.(μ))), μ))
    if n==0
        error("No buckling under a push on the edges for this load")
    end
    keep = nbig:-1:nbig-n+1
    modes = X[:,keep]
    return 1.0 ./ μ[keep], modes ./ maximum(abs.(modes), dims=1)
end

# Factor that makes the critical load non-dimensional (CRIT in plane.f)
function critfactor(iatype::Int64, ac::Float64, th::Float64, e22::Float64, pr12::Float64)
    if iatype==1
        return ac*12.0*(1.0-pr12^2)/(e22*th^3)
    end
    return ac/(e22*th^3)
end
