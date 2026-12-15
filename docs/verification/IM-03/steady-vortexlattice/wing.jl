using VortexLattice
const VL = VortexLattice
@assert VERSION==v"1.10.14" && pkgversion(VL)==v"1.0.3"
const rho, speed, area, chord, span = 1.2,20.0,8.4,1.5,8.0
const ref = VL.Reference(area,chord,span,[0.375,0.,0.],speed)
const grid=zeros(3,3,5)
for (j,y) in enumerate(-4.:2.:4.), (i,x) in enumerate((0.,0.5,1.))
    grid[:,i,j]=[abs(y)*tand(35)+x*(1.5-0.225*abs(y)),y,0.]
end
function steady(alpha,finite)
    fs=VL.Freestream(speed,deg2rad(Float64(alpha)),0.,zeros(3))
    solve(;kw...)=VL.steady_analysis([grid],ref,fs; derivatives=false,symmetric=false,
        fcore=(c,w)->0.001, surface_id=[1],wake_finite_core=[false],kw...)
    sol=solve(trailing_vortices=true)
    if !finite
        return sol,0,0.0
    end
    for it in 1:200
        shed=sol.Γ[2:2:end]
        wake=[VL.WakePanel(grid[:,3,j],grid[:,3,j+1],
               grid[:,3,j]+[32.,0.,0.],grid[:,3,j+1]+[32.,0.,0.],
               0.001,shed[j]) for i in 1:1,j in 1:4]
        sol=solve(wakes=[wake],trailing_vortices=false)
        defect=maximum(abs.(sol.Γ[2:2:end]-shed))
        if defect < 1.e-13
            return sol,it,defect
        end
    end
    error("unconverged shed circulation")
end
open("vl.csv","w") do io
    println(io,"wake,alpha_deg,lift_N,drag_N,My_Nm,Fx_N,Fz_N,iterations,wake_defect_m2_s")
    for finite in (false,true),alpha in -2:2
        sol,it,defect=steady(alpha,finite)
        cf,cm=VL.body_forces(sol;frame=VL.Body())
        q=0.5*rho*speed^2*area
        fx,fz,my=q*cf[1],q*cf[3],q*chord*cm[2]
        sa,ca=sincos(deg2rad(Float64(alpha)))
        lift=ca*fz-sa*fx
        drag=ca*fx+sa*fz
        @assert all(isfinite,(lift,drag,my))
        println(io,join((finite ? "closed32" : "infinite",alpha,lift,drag,my,fx,fz,it,defect),","))
        if alpha==1 && finite
            open("vl_geometry.csv","w") do output
                println(output,"i,j,field,x,y,z")
                for i in 1:2,j in 1:4,field in (:rtl,:rtr,:rbl,:rbr,:rcp,:ncp)
                    println(output,join((i,j,field,getproperty(sol.surfaces[1][i,j],field)...),","))
                end
            end
        end
    end
end
