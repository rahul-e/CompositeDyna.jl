# Plane stress analysis: in-plane stresses caused by a unit load on the left and
# right edges. These stresses are the input for the geometric stiffness (buckling).
#
# The material is given by the 3×3 matrix c relating average in-plane stress to strain:
#   plaminate(cc, th)    - the laminate's own stiffness (use this for composites)
#   pconstitutive(pr, e) - isotropic; plane.f uses this with PR12 and E22 even for
#                          composites, so it is needed to reproduce plane.f

# Strain-displacement matrix (3×16) and det(J) at the natural coordinates (ξ, η)
function pbmatrix(xl::Vector{Float64}, yl::Vector{Float64}, ξ::Float64, η::Float64)
    # Natural coordinates of the eight nodes
    r = [-1.0, 1.0, 1.0, -1.0, 0.0, 1.0, 0.0, -1.0]
    s = [-1.0, -1.0, 1.0, 1.0, -1.0, 0.0, 1.0, 0.0]

    # Shape function derivatives
    sfd = zeros(2, 8)
    for i=1:8
        aa=1.0+r[i]*ξ
        bb=1.0+s[i]*η
        if(i<=4)
            sfd[1,i]=0.25*bb*(2.0*aa+bb-3.0)*r[i]
            sfd[2,i]=0.25*aa*(2.0*bb+aa-3.0)*s[i]
        else
            aa=aa+(r[i]^2-1.0)*ξ^2
            bb=bb+(s[i]^2-1.0)*η^2
            sfd[1,i]=0.5*(r[i]+2.0*(r[i]^2-1.0)*ξ)*bb
            sfd[2,i]=0.5*(s[i]+2.0*(s[i]^2-1.0)*η)*aa
        end
    end

    xjac = sfd*[xl yl]
    sfdj = xjac\sfd

    b = zeros(3, 16)
    for i=1:8
        b[1,2*i-1]=sfdj[1,i]
        b[2,2*i]=sfdj[2,i]
        b[3,2*i-1]=sfdj[2,i]
        b[3,2*i]=sfdj[1,i]
    end
    return b, det(xjac)
end

const PGAUSS = (-0.5773502691896, 0.5773502691896)

# Laminate in-plane stiffness averaged over the thickness, from the matrix given by
# composit. Stretching-bending coupling (unsymmetric layups) is not included.
plaminate(cc::Matrix{Float64}, th::Float64) = cc[1:3,1:3]/th

# Isotropic plane stress constitutive matrix
pconstitutive(pr::Float64, e::Float64) = e/(1.0-pr^2)*[1.0 pr 0.0; pr 1.0 0.0; 0.0 0.0 0.5*(1.0-pr)]

# Element stiffness matrix (PSTIF in plane.f)
function pstif(xl::Vector{Float64}, yl::Vector{Float64}, th::Float64, c::Matrix{Float64})
    ek = zeros(16, 16)
    for ξ in PGAUSS, η in PGAUSS
        b, detj = pbmatrix(xl, yl, ξ, η)
        ek .+= b'*c*b*(th*detj)
    end
    return ek
end

# Stresses at the 2×2 Gauss points of an element (PSTRESS in plane.f)
# Returns stress[ix, iy, k] with k = 1, 2, 3 for σx, σy, τxy
function pstress(xl::Vector{Float64}, yl::Vector{Float64}, c::Matrix{Float64}, disp::Vector{Float64})
    stress = zeros(2, 2, 3)
    for ix=1:2, iy=1:2
        b, _ = pbmatrix(xl, yl, PGAUSS[ix], PGAUSS[iy])
        stress[ix,iy,:] = c*b*disp
    end
    return stress
end

# Nodal loads for a unit force pulling on the left (-x) and right (+x) edges
#
# ntype: 1 = distributed over npatch elements from the bottom corner
#        2 = distributed over npatch elements on each side of mid-width
#        3 = concentrated at the bottom corner of element row npatch
#            (npatch = ny+1 for the top corner)
#        4 = split: distributed over npatch elements from both corners
#
# Returns load[node, direction] and the loading ratio c/a (CBYA in plane.f)
function edgeload(mesh, ntype::Int64, npatch::Int64)
    nx, ny = mesh.nx, mesh.ny
    limit = ntype==1 ? ny : ntype==3 ? ny+1 : ny÷2
    ntype in 1:4 || error("Unknown loading type $ntype (expected 1 to 4)")
    1<=npatch<=limit || error("NPATCH = $npatch is outside 1 to $limit for loading type $ntype with NY = $ny")

    load = zeros(length(mesh.xnode), 2)
    left(row) = mesh.nelmat[(row-1)*nx+1, :]
    right(row) = mesh.nelmat[row*nx, :]

    if(ntype==3)
        # Local nodes 1 and 2 are the bottom corners, 4 and 3 the top corners
        row = min(npatch, ny)
        nl, nr = npatch<=ny ? (1, 2) : (4, 3)
        load[left(row)[nl],1] -= 1.0
        load[right(row)[nr],1] += 1.0
        return load, (npatch-1)/ny
    end

    rows = ntype==1 ? collect(1:npatch) :
           ntype==2 ? collect(ny÷2-npatch+1:ny÷2+npatch) :
                      [1:npatch; ny-npatch+1:ny]
    pload = 1.0/length(rows)
    for row in rows
        # Uniform load on a quadratic edge: 1/6 to each corner, 2/3 to the midside
        for (nl, nr, w) in ((1, 2, 1/6), (4, 3, 1/6), (8, 6, 2/3))
            load[left(row)[nl],1] -= pload*w
            load[right(row)[nr],1] += pload*w
        end
    end
    return load, length(rows)/ny
end

# Fix just enough extra displacements to stop any rigid body motion that the
# supports leave free. A balanced load puts no reaction on them, so the stresses
# do not depend on which displacements are chosen.
function pinrigid(mesh, load::Matrix{Float64})
    nnode = length(mesh.xnode)
    fixed = vec(mesh.nddp').==0     # order: u1, v1, u2, v2, ...

    # Rigid body motions: two translations and a rotation
    len = max(maximum(mesh.xnode), maximum(mesh.ynode))
    rigid = zeros(2*nnode, 3)
    rigid[1:2:end,1] .= 1.0
    rigid[2:2:end,2] .= 1.0
    rigid[1:2:end,3] = -mesh.ynode/len
    rigid[2:2:end,3] = mesh.xnode/len

    # Combinations of these that the supports allow
    free = any(fixed) ? rigid*nullspace(rigid[fixed,:]; atol=1e-10) : rigid
    nfree = size(free, 2)
    if(nfree==0)
        return fixed
    end

    if(maximum(abs.(free'*vec(load'))) > 1e-9*sum(abs.(load)))
        error("Plane stress supports cannot carry this load: the plate is free to move")
    end
    fixed[qr(free', ColumnNorm()).p[1:nfree]] .= true
    return fixed
end

# Solve the plane stress problem for the nodal loads given by edgeload and the
# material matrix c (see the top of this file). cd is the material matrix of the
# damaged elements marked in mesh, such as plaminate(ccd, th).
#
# Returns stress[element, ix, iy, k] with k = 1, 2, 3 for σx, σy, τxy (STRES in
# plane.f), and disp[node, direction]. Where the supports leave a rigid body
# motion free, disp is relative to the displacements fixed by pinrigid.
function planestress(mesh, load::Matrix{Float64}, th::Float64, c::Matrix{Float64};
    cd::Matrix{Float64}=c)
    nnode = length(mesh.xnode)
    nelements = mesh.nx*mesh.ny
    fixed = pinrigid(mesh, load)

    # Equation numbers, zero where fixed
    neqp = count(.!fixed)
    eqn = zeros(Int64, 2*nnode)
    eqn[.!fixed] = 1:neqp

    # Global position of the 16 displacements of an element
    dofs(num) = vec([2*n-2+k for k=1:2, n in mesh.nelmat[num,:]])

    # Assemble in skyline form
    cht = zeros(Int64, neqp)
    for num=1:nelements
        cht = ColumnH(cht, eqn[dofs(num)], 16, neqp)
    end
    nds, nskyp = CadNum(cht, neqp, 0)
    gkp = zeros(nskyp)
    ekp = pstif(mesh.xl, mesh.yl, th, c)
    ekpd = pstif(mesh.xl, mesh.yl, th, cd)
    for num=1:nelements
        gkp = passem(gkp, mesh.damaged[num] ? ekpd : ekp, nds, eqn[dofs(num)], 16, neqp+1, nskyp, 16)
    end

    # Loads on fixed displacements go straight into the supports
    disp = zeros(2*nnode)
    disp[.!fixed] = pasolv(gkp, vec(load')[.!fixed], nds, neqp)

    stress = zeros(nelements, 2, 2, 3)
    for num=1:nelements
        stress[num,:,:,:] = pstress(mesh.xl, mesh.yl, mesh.damaged[num] ? cd : c, disp[dofs(num)])
    end
    return stress, permutedims(reshape(disp, 2, nnode))
end
