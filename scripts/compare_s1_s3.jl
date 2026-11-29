# S3: compare the lifetime from the S1 resonance pole with time-domain decay.
# Run from the project root: julia --project=. scripts/compare_s1_s3.jl
using RTD

base = RTD.default_params()
Er, Gamma = RTD.find_resonance(base)  # HWHM, eV
isfinite(Er) && isfinite(Gamma) && Gamma > 0 || error("Invalid S1 resonance")

# E = Er - i*Gamma: amplitude decays as exp(-Gamma*t/hbar),
# probability decays as exp(-2*Gamma*t/hbar).
tau_amplitude = RTD.ħ_eVfs / Gamma
tau_probability = tau_amplitude / 2

# Preserve the active region; extend the leads only for the ring-down test.
p = RTD.RTDParams(m_eff=base.m_eff, V_b=base.V_b, w_b=base.w_b,
                  w_w=base.w_w, L_lead=3 * base.L_lead, E_F=base.E_F,
                  T=base.T, dx=base.dx, W_abs=0.15)
x = RTD.s3_grid(p)
dx = x[2] - x[1]
left = p.L_lead + p.w_b
right = left + p.w_w
well = findall(xi -> left <= xi < right, x)
center = (left + right) / 2

# Initially localize the electron in the well (no incident packet or drive).
psi0 = zeros(ComplexF64, length(x))
psi0[well] .= cos.(pi .* (x[well] .- center) ./ p.w_w)
psi0 ./= sqrt(sum(abs2, psi0) * dx)

t = collect(0.0:0.5:5 * tau_probability)
psi_t = RTD.propagate(psi0, p, time -> 0.0, t)
P = [sum(abs2, view(psi_t, well, j)) * dx for j in eachindex(t)]

# Fit log(P) = c + slope*t, after the initial transient.
fit = findall(i -> 2 * tau_probability <= t[i] <= 4 * tau_probability && P[i] > 0, eachindex(t))
length(fit) >= 3 || error("Not enough decay samples for fitting")
t_fit = t[fit]
y_fit = log.(P[fit])
t_mean = sum(t_fit) / length(t_fit)
y_mean = sum(y_fit) / length(y_fit)
slope = sum((t_fit .- t_mean) .* (y_fit .- y_mean)) / sum(abs2, t_fit .- t_mean)
slope < 0 || error("No exponential decay found in the selected interval")
tau_s3 = -1 / slope
relative_error = abs(tau_s3 / tau_probability - 1)

# Anchor the reference curve at the beginning of the fit, not at t=0.
i0 = first(fit)
P_ref = P[i0] .* exp.(-(t .- t[i0]) ./ tau_probability)

dir = mkpath(joinpath(@__DIR__, "..", "results", "task3"))
open(joinpath(dir, "resonance_comparison.csv"), "w") do io
    println(io, "t_fs,P_well,P_S1_reference,in_fit_window")
    for i in eachindex(t)
        in_fit = first(fit) <= i <= last(fit)
        println(io, join((t[i], P[i], P_ref[i], in_fit), ','))
    end
end

println("S1 resonance energy = ", Er, " eV")
println("S1 HWHM = ", Gamma, " eV")
println("S1 amplitude time = ", tau_amplitude, " fs")
println("S1 probability lifetime = ", tau_probability, " fs")
println("S3 probability lifetime = ", tau_s3, " fs")
println("Relative difference = ", 100 * relative_error, " %")
for f in (1.0, 2.0)
    period = 1000 / f  # THz -> fs
    println("f = ", f, " THz: period = ", period, " fs, omega*tau = ", 2pi * tau_probability / period)
end

if Base.find_package("Plots") !== nothing
    import Plots
    fig = Plots.plot(t ./ 1000, P; yscale=:log10, xlabel="t (ps)",
                    ylabel="Probability in well", label="S3: Crank-Nicolson")
    Plots.plot!(fig, t[fit] ./ 1000, P_ref[fit]; linestyle=:dash, label="S1: pole lifetime")
    Plots.savefig(fig, joinpath(dir, "resonance_comparison.png"))
end
