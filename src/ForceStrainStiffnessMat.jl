# Generate constitutive matrix for an orthotropic composite laminate
# with NLAYERS as number of plies
#
# Γ1 and Γ2 (from 0 up to, not including, 1) are the damage along and across the
# fibres, applied to every ply (COMPOSITD in plane.f, eq. 3.57 in the thesis). The
# default is no damage. In eq. 3.57 the shear term also has a factor 1/(1-ν12ν21),
# which is left out here, as in plane.f: without damage it must give back G12.
#
function composit(nlayers::Int64, ori::Vector{Float64}, zpos::Vector{Float64}, e11::Float64, 
    e22::Float64, pr12::Float64, g12::Float64, g13::Float64, g23::Float64;
    Γ1::Float64=0.0, Γ2::Float64=0.0)

    if !(0.0<=Γ1<1.0 && 0.0<=Γ2<1.0)
        error("Damage parameters must be at least 0 and below 1, got $Γ1 and $Γ2")
    end

    println("Laminate with number of plies = ", nlayers) #, ori, zpos, e11, e22, pr12, g12, g13, g23)

    a = zeros(3, 3)
    b = zeros(3, 3)
    d = zeros(3, 3)
    t = zeros(3, 3) #Transformation matrix
    c = zeros(5, 5)
    qbar = zeros(5, 5)
    qt = zeros(5, 5)
    ss = zeros(2, 2)
    
    # compliance matrix - this will be returned on function call
    cc = zeros(8, 8)

    pr21=e22*pr12/e11


    o1 = 1.0-Γ1
    o2 = 1.0-Γ2
    c[1,1] = e11*o1^2/(1.0-pr12*pr21)
    c[1,2] = e11*pr21*o1*o2/(1.0-pr12*pr21)
    c[2,2] = e22*o2^2/(1.0-pr12*pr21)
    c[2,1] = e22*pr12*o1*o2/(1.0-pr12*pr21)
    c[3,3] = g12*2.0*o1^2*o2^2/(o1^2+o2^2)
    c[4,4] = g13*2.0*o1^2/(1.0+o1^2)
    c[5,5] = g23*2.0*o2^2/(1.0+o2^2)

    #println(c)

    for l in 1:nlayers
        α=ori[l]*π/180.0
        t[1,1]=cos(α)^2
        t[1,2]=sin(α)^2
        t[1,3]=-sin(α)*cos(α)
        t[2,1]=sin(α)^2
        t[2,2]=t[1,1]
        t[2,3]=-t[1,3]
        t[3,1]=2*sin(α)*cos(α)
        t[3,2]=-t[3,1]
        t[3,3]=cos(α)^2-sin(α)^2

        # Calcuate QT=C*T
        for i = 1:3
            for j = 1:3
                qt[i,j]=0.
                for k = 1:3
                    qt[i,j]=qt[i,j]+c[i,k]*t[k,j]
                end    
            end
        end        
        #println(qt)   
        # Calcuate \bar{q} = t*qt for [1,1] to [3,3]
        for i = 1:3
            for j = 1:3
                qbar[i,j]=0.
                for k = 1:3
                    qbar[i,j]=qbar[i,j]+t[k,i]*qt[k,j]
                end
            end
        end
        qbar[4,4]=c[4,4]*cos(α)^2+c[5,5]*sin(α)^2
        qbar[4,5]=(c[4,4]-c[5,5])*cos(α)*sin(α)
        qbar[5,5]=c[4,4]*sin(α)^2+c[5,5]*cos(α)^2                 
        qbar[5,4]=qbar[4,5]

        # Compute a, b, d & ss matrix
        #println(qbar)
        for i = 1:3
            for j = 1:3
                a[i,j]=a[i,j]+qbar[i,j]*(zpos[l]-zpos[l+1])
            end
        end        

        for i = 1:3
            for j = 1:3
                b[i,j]=b[i,j]+qbar[i,j]*(zpos[l]^2-zpos[l+1]^2)
            end
        end

        for i = 1:3
            for j = 1:3
                d[i,j]=d[i,j]+qbar[i,j]*(zpos[l]^3-zpos[l+1]^3)
            end
        end

        ss[1,1]=ss[1,1]+qbar[4,4]*(zpos[l]-zpos[l+1])
        ss[1,2]=ss[1,2]+qbar[4,5]*(zpos[l]-zpos[l+1])
        ss[2,1]=ss[2,1]+qbar[5,4]*(zpos[l]-zpos[l+1])
        ss[2,2]=ss[2,2]+qbar[5,5]*(zpos[l]-zpos[l+1])

    end    
    #println(ss)
    for i = 1:3
        for j = 1:3
            cc[i,j]=a[i,j]
            cc[i,j+3]=b[i,j]/2.0
            cc[i+3,j]=b[i,j]/2.0
            cc[i+3,j+3]=d[i,j]/3.0
        end
    end
    
    cc[7,7]=5.0/6.0*ss[1,1]
    cc[7,8]=5.0/6.0*ss[1,2]        
    cc[8,7]=5.0/6.0*ss[2,1]
    cc[8,8]=5.0/6.0*ss[2,2]

    return cc
end
