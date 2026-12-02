# Owner: S3. Task 3: time-dependent potential, Crank–Nicolson, output current.
# Units: eV, nm, fs; voltage in V, single-electron flux current in A.
# x = 0 at the left end of the simulation domain, L at the right end.
# V(t) is the signed electron potential-energy ramp in eV per volt, as in README.
# I_out is the positive charge magnitude times rightward probability flux.
# It is NOT a macroscopic steady-state diode current (requires reservoir injection).
# The supervisor's interpretation of I_out still needs confirmation.

const s3_charge = 1.602176634e-19  # C

s3_length(p) = 2 * p.L_lead + 2 * p.w_b + p.w_w

function s3_grid(p)
    L = s3_length(p)
    N = round(Int, L / p.dx) + 1
    N >= 3 || throw(ArgumentError("At least three grid nodes are needed"))
    return collect(range(0.0, L; length=N))
end

# Voltage generators (time in fs, angular frequency in rad/fs).
sine_voltage(V0, omega; phase=0.0) = t -> V0 * sin(omega * t + phase)
step_voltage(V0; t0=0.0) = t -> t >= t0 ? V0 : 0.0
function ramp_voltage(V0, duration; t0=0.0)
    duration > 0 || throw(ArgumentError("duration must be positive"))
    return t -> V0 * clamp((t - t0) / duration, 0.0, 1.0)
end
function smooth_switch_on(Vfun, duration; t0=0.0)
    duration > 0 || throw(ArgumentError("duration must be positive"))
    return t -> Vfun(t) * (1 - cos(pi * clamp((t - t0) / duration, 0.0, 1.0))) / 2
end

phi_ac(x, t, p, Vfun) = Vfun(t) .* x ./ s3_length(p)

# Standalone zero-bias profile, since S1.potential_profile is still a TODO.
# Same double-barrier geometry as RTDParams. No change to S1's file.
function s3_static_potential(x, p)
    a = p.L_lead
    b = a + p.w_b
    c = b + p.w_w
    d = c + p.w_b
    return [((a <= xi < b) || (c <= xi < d)) ? p.V_b : 0.0 for xi in x]
end

# Smooth imaginary potential -i W(x) at the ends of the leads.
s3_abs_width(p) = 0.4 * p.L_lead
function s3_absorber(x, p)
    p.W_abs >= 0 || throw(ArgumentError("W_abs must be nonnegative"))
    width = s3_abs_width(p)
    width > 0 || return zeros(length(x))
    L = s3_length(p)
    return [p.W_abs * max(0.0, 1 - xi / width, 1 - (L - xi) / width)^2 for xi in x]
end

# Normalized Gaussian packet, incident from the left at E_F.
function initial_packet(p; center=0.7 * p.L_lead, sigma=0.08 * p.L_lead)
    x = s3_grid(p)
    dx = x[2] - x[1]
    a = ħ2_over_2m0 / p.m_eff
    k_F = sqrt(p.E_F / a)
    psi = exp.(-((x .- center) ./ (2 * sigma)).^2 .+ im * k_F .* x)
    psi[1] = psi[end] = 0.0
    psi ./= sqrt(sum(abs2, psi) * dx)
    return psi
end

# Measure at the middle of the right lead, before the absorbing layer.
s3_probe(x, p) = clamp(searchsortedfirst(x, s3_length(p) - p.L_lead / 2), 2, length(x)-2)

# Shared CN integrator. Wavefunctions are stored by columns when requested.
# For diagnostics only, the probability flux through the probe bond is
# evaluated at the temporal midpoint; this is the discrete continuity flux.
function s3_evolve(psi0, p, Vfun, t; save_history=true, probe=nothing)
    x = s3_grid(p)
    N = length(x)
    length(psi0) == N || throw(DimensionMismatch("psi0 must match s3_grid(p)"))
    length(t) > 0 || throw(ArgumentError("Empty time grid"))
    all(diff(t) .> 0) || throw(ArgumentError("Time must increase"))
    dx = x[2] - x[1]
    a = ħ2_over_2m0 / p.m_eff
    off = -a / dx^2
    diagonal0 = ComplexF64.(2 * a / dx^2 .+ s3_static_potential(x, p) .- im .* s3_absorber(x, p))
    psi = ComplexF64.(psi0[2:end-1])
    M = N - 2
    history = save_history ? zeros(ComplexF64, N, length(t)) : nothing
    if save_history
        history[2:end-1, 1] .= psi
    end
    norms = zeros(length(t))
    norms[1] = sum(abs2, psi) * dx
    flux = zeros(max(0, length(t)-1))
    rhs = similar(psi)
    slope = x[2:end-1] ./ s3_length(p)
    for n in 1:length(t)-1
        dt = t[n+1] - t[n]
        tm = (t[n+1] + t[n]) / 2
        d = diagonal0[2:end-1] .+ Vfun(tm) .* slope
        c = im * dt / (2 * ħ_eVfs)
        # (I - i dt H / 2ħ) ψ^n
        for i in 1:M
            rhs[i] = (1 - c * d[i]) * psi[i]
            if i > 1
                rhs[i] -= c * off * psi[i-1]
            end
            if i < M
                rhs[i] -= c * off * psi[i+1]
            end
        end
        # (I + i dt H / 2ħ) ψ^(n+1) = rhs
        A = Tridiagonal(fill(c * off, M-1), 1 .+ c .* d, fill(c * off, M-1))
        next_psi = A \ rhs
        if probe !== nothing
            j = probe - 1  # full-grid index -> interior index
            left = (psi[j] + next_psi[j]) / 2
            right = (psi[j+1] + next_psi[j+1]) / 2
            flux[n] = (2 * a / ħ_eVfs) * imag(conj(left) * right) / dx
        end
        psi = next_psi
        norms[n+1] = sum(abs2, psi) * dx
        if save_history
            history[2:end-1, n+1] .= psi
        end
    end
    return (history=history, norms=norms, flux=flux)
end

# Public interface: psi_t[:, n] is the full wavefunction at t[n].
propagate(psi0, p, Vfun, t) = s3_evolve(psi0, p, Vfun, t).history

# j(x) = ħ/m* Im(conj(ψ) dψ/dx), probability per fs.
function probability_current(psi, x, p)
    length(psi) == length(x) || throw(DimensionMismatch("psi and x must match"))
    a = ħ2_over_2m0 / p.m_eff
    j = zeros(Float64, length(x))
    for i in 2:length(x)-1
        derivative = (psi[i+1] - psi[i-1]) / (x[i+1] - x[i-1])
        j[i] = (2 * a / ħ_eVfs) * imag(conj(psi[i]) * derivative)
    end
    return j
end

# Probability flux [1/fs] -> positive electron-flow current [A].
function current_out(psi_t, x, p)
    size(psi_t, 1) == length(x) || throw(DimensionMismatch("psi_t and x must match"))
    i = s3_probe(x, p)
    a = ħ2_over_2m0 / p.m_eff
    factor = s3_charge * 1e15 * 2 * a / ħ_eVfs
    return [factor * imag(conj(psi_t[i,n]) * (psi_t[i+1,n] - psi_t[i-1,n]) /
            (x[i+1] - x[i-1])) for n in axes(psi_t, 2)]
end

# Z-transform evaluated on the unit circle. dt in fs; omegas in rad/fs.
ztransform(f, z) = sum(f[n+1] * z^(-n) for n in 0:length(f)-1)
function response_z(I_out, V, dt, omegas)
    length(I_out) == length(V) || throw(DimensionMismatch("Signals must have equal length"))
    dt > 0 || throw(ArgumentError("dt must be positive"))
    scale = sum(abs, V)
    return map(omegas) do omega
        z = exp(im * omega * dt)
        input = ztransform(V, z)
        # No meaningful ratio at frequencies with negligible input spectrum.
        abs(input) > 1e-10 * scale ? ztransform(I_out, z) / input : complex(NaN, NaN)
    end
end

# Amplification factor for one eigenmode of a time-independent Hamiltonian.
s3_z_factor(E, dt) = (1 - im * E * dt / (2 * ħ_eVfs)) / (1 + im * E * dt / (2 * ħ_eVfs))

# Optional figures: Plots is installed by S4 according to README.
function s3_plots(dir, t, V, I, I0, norm, freqs, H)
    q1 = Plots.plot(t ./ 1000, V; xlabel="t (ps)", ylabel="V (V)", label="Drive")
    q2 = Plots.plot(t ./ 1000, I .* 1e6; xlabel="t (ps)", ylabel="I (μA)", label="Driven")
    Plots.plot!(q2, t ./ 1000, I0 .* 1e6; label="Zero drive")
    q3 = Plots.plot(t ./ 1000, norm; xlabel="t (ps)", ylabel="Remaining probability", label="Norm")
    Plots.savefig(Plots.plot(q1, q2, q3; layout=(3,1), size=(800,900)), joinpath(dir,"time_response.png"))
    q4 = Plots.plot(freqs, abs.(H); xlabel="f (THz)", ylabel="|H| (A/V)", label="Transient")
    q5 = Plots.plot(freqs, angle.(H); xlabel="f (THz)", ylabel="Phase (rad)", label="Transient")
    Plots.savefig(Plots.plot(q4, q5; layout=(2,1), size=(800,650)), joinpath(dir,"frequency_response.png"))
end

function main_task3()
    p = RTDParams(W_abs=0.15)  # S3 absorber tuning; other parameters remain defaults
    x = s3_grid(p)
    psi0 = initial_packet(p)
    t = collect(0.0:0.5:2000.0)
    # Small, broadband pulse: one packet is a transient, not a stationary AC source.
    Vfun = time -> 0.005 * exp(-0.5 * ((time - 220.0) / 100.0)^2)
    V = Vfun.(t)
    run = s3_evolve(psi0, p, Vfun, t)
    I = current_out(run.history, x, p)
    norms = run.norms
    # Zero-drive baseline, using the same initial state.
    baseline = propagate(psi0, p, time -> 0.0, t)
    I0 = current_out(baseline, x, p)
    freqs = collect(0.1:0.1:5.0)
    H = response_z(I .- I0, V, t[2]-t[1], 2 * pi .* freqs ./ 1000)
    dir = joinpath(@__DIR__, "..", "results", "task3")
    mkpath(dir)
    open(joinpath(dir,"time_response.csv"), "w") do io
        println(io,"t_fs,V_V,I_A,I_zero_A,delta_I_A,norm")
        for n in eachindex(t)
            println(io,join((t[n], V[n], I[n], I0[n], I[n]-I0[n], norms[n]), ','))
        end
    end
    open(joinpath(dir,"frequency_response.csv"), "w") do io
        println(io,"f_THz,abs_H_A_per_V,phase_rad")
        for n in eachindex(freqs)
            println(io,join((freqs[n], abs(H[n]), angle(H[n])), ','))
        end
    end
    if Base.find_package("Plots") !== nothing
        try
            @eval import Plots
            Base.invokelatest(s3_plots, dir, t, V, I, I0, norms, freqs, H)
        catch err
            @warn "Plotting unavailable; CSV results saved" exception=err
        end
    else
        @info "Plots not installed; CSV results saved"
    end
    println("S3: results saved to ", dir)
    println("Final probability = ", norms[end])
    println("Peak single-electron output current = ", maximum(I), " A")
    println("Frequency response is a finite-window transient estimate, not diode admittance.")
    return (t=t, V=V, I_out=I, I_zero=I0, norm=norms, freqs=freqs, response=H)
end
