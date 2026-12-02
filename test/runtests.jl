# Each student fills in their own testset. S4 checks that `] test` passes before every merge.
using Test
using RTD
using LinearAlgebra

@testset "S1 quantum" begin
    p = RTD.default_params()
    energies = collect(range(0.01, 0.3; length=70))
    spectrum = RTD.transmission(energies, p)
    @test all(t -> 0 <= t <= 1, spectrum)
    @test spectrum ≈ RTD.s1_transfer.(energies, Ref(p))
    @test RTD.transmission(0.1, RTD.RTDParams(V_b=0.0)) ≈ 1.0
    @test RTD.transmission(0.08, p; U_bias=0.1) ≈ RTD.transmission_shooting(0.08, p, 0.1)
    e, g = RTD.find_resonance(p)
    @test 0 < e < p.V_b
    @test g > 0
    for method in (RTD.galerkin_resonance, RTD.absorbing_layer_resonance)
        em, gm = method(p)
        @test em ≈ e rtol=0.01
        @test gm ≈ g rtol=0.01
    end
    @test RTD.shooting_resonance(RTD.s1_params(p; w_b=3.5))[2] < g
    well = RTD.RTDParams(w_b=0.0, L_lead=0.0, W_abs=0.0)
    energies_well = eigvals(Symmetric(Matrix(RTD.build_hamiltonian(well))))
    exact = RTD.ħ2_over_2m0 / well.m_eff * (π / well.w_w)^2
    @test first(energies_well) ≈ exact rtol=0.001
end

@testset "S2 transport" begin
    p = RTD.default_params()
    @test RTD.mock_I_rtd(0.0) == 0.0
    @test RTD.current_density(0.0, p) == 0.0
    @test RTD.current_density(0.15, p) > 0.0
    @test RTD.current_density(-0.15, p) ≈ -RTD.current_density(0.15, p) rtol=1e-4
    @test RTD.bias_potential(-1.0, p, 0.2) == 0.0
    @test RTD.bias_potential(20.0, p, 0.2) == -0.2
    for E in (0.03, 0.08, 0.16), U in (0.0, 0.1, 0.2)
        shooting = RTD.transmission_shooting(E, p, U)
        galerkin = RTD.transmission_galerkin(E, p, U)
        @test 0 <= shooting <= 1
        @test galerkin ≈ shooting atol=0.005
    end
    free = RTD.RTDParams(V_b=0.0)
    @test RTD.transmission_shooting(0.1, free, 0.0) ≈ 1.0
    @test RTD.transmission_galerkin(0.1, free, 0.0) ≈ 1.0 atol=1e-6
    U = range(0.0, 0.5; step=0.001)
    peak, valley, ndc, G = RTD.find_ndc(U, RTD.mock_I_rtd.(U))
    @test peak ≈ 0.15 atol=1e-5
    @test valley ≈ 0.35 atol=1e-5
    @test ndc ≈ 0.25 atol=1e-5
    @test G ≈ -0.03 * 1e-3 / 0.010125 rtol=1e-4
    U, I = RTD.iv_curve(p, 0.0:0.005:0.8)
    peak, valley, ndc, G = RTD.find_ndc(U, I)
    @test 0 < peak < ndc < valley < last(U)
    @test G < 0
    @test RTD.s2_interp(U, I)(U[23]) == I[23]
end

@testset "S3 time dependence" begin
    # TODO (S3): norm conservation without absorber, free-packet speed, static limit, |z| = 1
end

@testset "S4 circuit" begin
    # TODO (S4): linear RLC against the analytic solution, CN against library solver, thz_design round trip
    f = 1.5e12; C = 10e-15
    @test 1 / (2π * sqrt(RTD.thz_design(f, C) * C)) ≈ f
end
