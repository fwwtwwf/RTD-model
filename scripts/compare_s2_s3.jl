# S3: compare a continuously injected single-energy channel with S2.
# Run: julia --project=. scripts/compare_s2_s3.jl
# This is a single-channel quasi-static check, NOT the Tsu-Esaki diode I-V.
# S2 bias convention: -U*clamp((x-L_lead)/L_active,0,1).
# The original S3 full-domain AC ramp and packet solver remain unchanged.
using RTD
using LinearAlgebra

function comparison_setup(base, E)
    # Longer leads and a modest spatial step for this separate driven test.
    p = RTD.RTDParams(m_eff=base.m_eff, V_b=base.V_b, w_b=base.w_b,
                     w_w=base.w_w, L_lead=100.0, E_F=base.E_F,
                     T=base.T, dx=0.1, W_abs=0.15)
    x = RTD.s3_grid(p)
    dx = x[2] - x[1]
    y = x[2:end-1]
    a = RTD.ħ2_over_2m0 / p.m_eff
    L = 2*p.w_b + p.w_w
    off = -a/dx^2

    # Cell-average rectangular barriers avoid shifting the interfaces by a node.
    V0 = zeros(length(y))
    for (left, right) in ((p.L_lead, p.L_lead+p.w_b),
                          (p.L_lead+p.w_b+p.w_w, p.L_lead+L))
        V0 .+= p.V_b .* max.(0.0, min.(y .+ dx/2, right) .-
                                   max.(y .- dx/2, left)) ./ dx
    end
    W = RTD.s3_absorber(x, p)[2:end-1]
    slope = clamp.((y .- p.L_lead) ./ L, 0.0, 1.0)

    # In a frame rotating as exp(-iEt/hbar), the injected wave is stationary.
    # Discrete free-particle dispersion: E = 2a*(1-cos(k*dx))/dx^2.
    k = acos(1 - E*dx^2/(2*a))/dx
    d0 = 2*a/dx^2 .+ V0 .- im .* W .- E
    # Source from a truncated incident plane wave. It injects a right-going
    # wave of unit amplitude, while the left absorber removes reflected waves.
    j = searchsortedfirst(y, 0.55*p.L_lead)
    b = zeros(ComplexF64, length(y))
    b[j-1] = off * exp(im*k*y[j])
    b[j] = -off * exp(im*k*y[j-1])
    probe = searchsortedfirst(y, p.L_lead+L+5.0)
    jin = 2*a/RTD.ħ_eVfs * sin(k*dx)/dx
    return (; d0, slope, off, b, probe, jin, dx, a)
end

# Discrete probability flux divided by the incoming flux: I_out/I_in.
function normalized_current(psi, s)
    j = s.probe
    return (2*s.a/(RTD.ħ_eVfs*s.dx)) * imag(conj(psi[j])*psi[j+1])/s.jin
end

function stationary_wave(s, U)
    M = length(s.d0)
    H = Tridiagonal(fill(ComplexF64(s.off), M-1), s.d0 .- U .* s.slope,
                    fill(ComplexF64(s.off), M-1))
    return H \ s.b
end

# Driven Crank-Nicolson for i*hbar*dpsi/dt = (H-E)*psi - b.
function driven_cn(s, Ufun, t)
    psi = stationary_wave(s, Ufun(t[1]))
    M = length(psi)
    output = zeros(length(t))
    output[1] = normalized_current(psi, s)
    rhs = similar(psi)
    dt = t[2]-t[1]
    c = im*dt/(2*RTD.ħ_eVfs)
    off = c*s.off
    dl = fill(off, M-1)
    du = fill(off, M-1)
    for n in 1:length(t)-1
        U = Ufun((t[n]+t[n+1])/2)
        d = s.d0 .- U .* s.slope
        for i in 1:M
            rhs[i] = (1-c*d[i])*psi[i] + 2*c*s.b[i]
            if i > 1
                rhs[i] -= off*psi[i-1]
            end
            if i < M
                rhs[i] -= off*psi[i+1]
            end
        end
        A = Tridiagonal(dl, 1 .+ c .* d, du)
        psi = A \ rhs
        output[n+1] = normalized_current(psi, s)
    end
    return output
end

function interpolate_reference(U, grid, values)
    U <= first(grid) && return first(values)
    U >= last(grid) && return last(values)
    j = searchsortedlast(grid, U)
    w = (U-grid[j])/(grid[j+1]-grid[j])
    return (1-w)*values[j] + w*values[j+1]
end

function main_comparison()
    base = RTD.default_params()
    E = base.E_F
    U0 = 0.10
    amplitude = 0.01
    s = comparison_setup(base, E)
    dir = mkpath(joinpath(@__DIR__, "..", "results", "task3"))

    println("S2-S3 comparison at E = ", E, " eV (single injected channel)")
    # Static limit: same spatial bias and incoming energy for both methods.
    open(joinpath(dir,"s2_s3_static.csv"), "w") do io
        println(io,"U_V,T_S2,T_S3_static,absolute_error")
        for U in (U0-amplitude, U0, U0+amplitude)
            ref = RTD.transmission_shooting(E, base, U)
            cn = normalized_current(stationary_wave(s,U),s)
            err = abs(cn-ref)
            println("U = ", U, " V: S2 = ", ref, ", S3 = ", cn, ", abs error = ", err)
            println(io,join((U,ref,cn,err),','))
            if err > 0.02
                @warn "Static transmission mismatch; check grid and absorber" U err
            end
        end
    end

    # S2 is expensive for every time step; tabulate its static transmission.
    grid = collect(range(U0-amplitude,U0+amplitude;length=301))
    values = [RTD.transmission_shooting(E,base,U) for U in grid]
    runs = []
    open(joinpath(dir,"s2_s3_dynamic.csv"), "w") do io
        println(io,"f_THz,t_fs,U_V,T_S2_quasistatic,Iout_over_Iin_S3,second_period")
        for f in (0.1,1.0)
            period = 1000/f       # fs
            t = collect(0.0:1.0:2*period)
            Ufun = time -> U0 + amplitude*sin(2*pi*time/period)
            U = Ufun.(t)
            ref = [interpolate_reference(u,grid,values) for u in U]
            cn = driven_cn(s,Ufun,t)
            # Compare during the second cycle, after the initial switch-on.
            idx = findall(time -> time >= period,t)
            rms = sqrt(sum(abs2,cn[idx] .- ref[idx])/length(idx))
            swing = maximum(ref[idx])-minimum(ref[idx])
            relative = rms/swing
            println("f = ",f," THz: RMS = ",rms,
                    ", RMS / reference peak-to-peak = ",100*relative," %")
            for i in eachindex(t)
                println(io,join((f,t[i],U[i],ref[i],cn[i],t[i]>=period),','))
            end
            push!(runs,(;f,period,t,U,ref,cn,idx,rms,relative))
        end
    end
    open(joinpath(dir,"s2_s3_summary.csv"),"w") do io
        println(io,"f_THz,rms_error,rms_over_reference_peak_to_peak")
        for r in runs
            println(io,join((r.f,r.rms,r.relative),','))
        end
    end
    if runs[1].rms >= runs[2].rms
        @warn "Slower drive did not improve agreement; inspect curves"
    end
    return dir,runs
end

function comparison_plots(dir,runs)
    plots = map(runs) do r
        t = (r.t[r.idx] .- r.period) ./ 1000
        fig = Plots.plot(t,r.ref[r.idx];label="S2: quasi-static T",
                        xlabel="Time in second cycle (ps)",ylabel="I_out / I_in",
                        title="$(r.f) THz",linewidth=2)
        Plots.plot!(fig,t,r.cn[r.idx];label="S3: driven CN",linestyle=:dash,linewidth=2)
        fig
    end
    Plots.savefig(Plots.plot(plots...;layout=(2,1),size=(850,750)),
                  joinpath(dir,"s2_s3_comparison.png"))
end

dir,runs = main_comparison()
if Base.find_package("Plots") !== nothing
    import Plots
    comparison_plots(dir,runs)
end
println("Results saved to ",dir)
println("Single-energy channel only; not the macroscopic Tsu-Esaki current.")
