using Test
using RTD

@testset "S3 time dependence" begin
    zeroV = t -> 0.0
    p = RTD.RTDParams(V_b=0.0, W_abs=0.0)
    x = RTD.s3_grid(p)
    dx = x[2] - x[1]
    a = RTD.ħ2_over_2m0 / p.m_eff
    h = RTD.ħ_eVfs
    psi0 = RTD.initial_packet(p)

    # Full-domain potential ramp and voltage generators.
    @test RTD.phi_ac(0.0, 0.0, p, t -> 0.2) == 0.0
    @test RTD.phi_ac(x[end], 0.0, p, t -> 0.2) ≈ 0.2
    @test RTD.step_voltage(0.2; t0=2.0)(1.0) == 0.0
    @test RTD.ramp_voltage(0.2, 10.0)(5.0) ≈ 0.1
    @test RTD.smooth_switch_on(t -> 0.2, 10.0)(10.0) ≈ 0.2
    @test RTD.sine_voltage(0.2, pi/2)(1.0) ≈ 0.2

    # Norm conservation and free-packet group velocity.
    t = collect(0.0:0.5:40.0)
    psi_t = RTD.propagate(psi0, p, zeroV, t)
    norms = [sum(abs2, psi_t[:,n]) * dx for n in eachindex(t)]
    @test maximum(abs.(norms .- 1)) < 1e-9
    @test all(iszero, psi_t[1,:]) && all(iszero, psi_t[end,:])
    x0 = sum(x .* abs2.(psi_t[:,1])) * dx
    x1 = sum(x .* abs2.(psi_t[:,end])) * dx
    v_num = (x1-x0) / (t[end]-t[1])
    v_exact = 2 * a * sqrt(p.E_F/a) / h
    @test isapprox(v_num, v_exact; rtol=0.02)
    @test length(RTD.current_out(psi_t, x, p)) == length(t)
    @test maximum(RTD.probability_current(psi0, x, p)) > 0

    # Static limit: exact CN evolution of a finite-difference eigenmode.
    # Also compare with the continuum eigenmode to test dt and dx convergence.
    function mode_error(dx_requested, dt; continuum=false)
        pp = RTD.RTDParams(V_b=0.0, W_abs=0.0, dx=dx_requested)
        xx = RTD.s3_grid(pp)
        dxx = xx[2]-xx[1]
        L = xx[end]
        mode = 30
        init = ComplexF64.(sin.(mode*pi .* xx ./ L))
        init[1] = init[end] = 0.0
        init ./= sqrt(sum(abs2,init)*dxx)
        times = collect(0.0:dt:20.0)
        evolved = RTD.propagate(init, pp, zeroV, times)[:,end]
        Ed = 4 * a / dxx^2 * sin(mode*pi/(2*(length(xx)-1)))^2
        E = continuum ? a*(mode*pi/L)^2 : Ed
        expected = continuum ? exp(-im*E*times[end]/h) : RTD.s3_z_factor(E,dt)^(length(times)-1)
        return sqrt(sum(abs2,evolved .- expected .* init)*dxx), Ed
    end
    err, Ed = mode_error(0.2, 0.5)
    @test err < 1e-9
    # Temporal convergence against the exact solution of the spatially discrete problem.
    function temporal_error(dt)
        z = RTD.s3_z_factor(Ed, dt)
        return abs(z^round(Int,20/dt) - exp(-im*Ed*20/h))
    end
    @test temporal_error(0.25) < temporal_error(0.5) / 3
    coarse, _ = mode_error(0.2, 0.05; continuum=true)
    fine, _ = mode_error(0.1, 0.05; continuum=true)
    @test fine < coarse

    # Z stability and a known input/output ratio.
    @test abs(RTD.s3_z_factor(0.05, 0.5)) ≈ 1.0
    @test abs(RTD.s3_z_factor(0.05-0.15im, 0.5)) < 1.0
    @test RTD.response_z([2.0, 4.0, 6.0], [1.0, 2.0, 3.0], 0.5, [0.0])[1] ≈ 2.0
    @test isnan(real(RTD.response_z([1.0], [0.0], 0.5, [0.0])[1]))

    # Absorber tuning: free packet, no physical barrier. Measure negative
    # midpoint flux at a probe before the absorber (backflow proxy).
    pa = RTD.RTDParams(V_b=0.0, W_abs=0.15)
    xa = RTD.s3_grid(pa)
    ta = 0.0:0.5:1500.0
    trace = RTD.s3_evolve(RTD.initial_packet(pa), pa, zeroV, ta;
                         save_history=false, probe=RTD.s3_probe(xa,pa))
    incident = sum(v -> max(v,0.0), trace.flux)*0.5
    reflected = sum(v -> max(-v,0.0), trace.flux)*0.5
    @test incident > 0.9
    @test reflected / incident < 1e-3
    @test trace.norms[end] < 0.05
    @test maximum(diff(trace.norms)) < 1e-9
    println("S3 absorber: backflow/incident = ", reflected/incident,
            ", remaining norm = ", trace.norms[end])
end
