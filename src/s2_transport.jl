# Owner: S2: Task 2. Bias potential, current-voltage characteristic, maximum of negative differential conductivity.
# Methods: method of weighted residuals (Galerkin) for the scattering problem, shooting method for T(E).
#
# TODO (S2)
# Setup
#   [ ] `mock_I_rtd(U)` is already below; check that it looks like an RTD and tell S4 it is ready
#   [ ] `bias_potential(x, p, U)`: linear drop across barrier-well-barrier, flat leads (agree the shape with S1)
#   [ ] decide and document where the emitter Fermi level sits at each bias
# Transmission under bias
#   [ ] T(E, U) by the shooting method: start with a pure transmitted wave on the right, integrate to the left, T = 1/|incident amplitude|²
#   [ ] T(E, U) by the Galerkin method (weighted residuals with hat functions and open boundary conditions); compare with shooting
#   [ ] check against S1's `transmission` at U = 0
# Current
#   [ ] Tsu-Esaki formula: derive the supply function and check the units
#   [ ] `current_density(U, p)`: integral over energy; the resonance is narrow, so refine the energy grid around the peak (use S1's E_r and Γ)
#   [ ] `iv_curve(p, U_grid)`: loop over bias, save CSV to results/task2/
# NDC
#   [ ] `find_ndc(U, I)`: dI/dU by finite differences, peak, valley, most negative slope (maximum of NDC), peak-to-valley ratio
#   [ ] compare the peak voltage with the 2·E_r/q estimate from S1
#   [ ] `I_rtd_interp(p)`: smooth spline for S4 (cover the full range used by the circuit), multiply by the device area (agree it with S4), report the recommended bias point in the NDC region and G_min
#   [ ] figures: I(U), dI/dU with the NDC window and maximum marked → results/task2/
# Tests and report
#   [ ] testset S2 in test/runtests.jl (I(0) = 0, I ≥ 0 for U > 0, NDC found on the mock curve at the known place)
#   [ ] report section 3 in report/report.md

const S2_AREA = 1e-12
const S2_Q = 1.602176634e-19
const S2_M0 = 9.1093837139e-31
const S2_HBAR = 1.054571817e-34

function mock_I_rtd(U)
    c = 1e-3 / 0.010125
    return c * (0.1575 * U - 0.75 * U^2 + U^3)
end

function bias_potential(x, p, U)
    L = 2 * p.w_b + p.w_w
    barrier = 0 <= x < p.w_b || p.w_b + p.w_w <= x < L
    return p.V_b * barrier - U * clamp(x / L, 0, 1)
end

function s2_layers(p)
    return ((0.0, p.w_b, p.V_b), (p.w_b, p.w_b + p.w_w, 0.0),
            (p.w_b + p.w_w, 2 * p.w_b + p.w_w, p.V_b))
end

function transmission_shooting(E, p, U)
    E > 0 && E + U > 0 || return 0.0
    a = ħ2_over_2m0 / p.m_eff
    kL, kR = sqrt(E / a), sqrt((E + U) / a)
    L = 2 * p.w_b + p.w_w
    ψ, dψ = 1.0 + 0im, im * kR
    for (left, right, barrier) in reverse(s2_layers(p))
        width = right - left
        width > 0 || continue
        n = iszero(U) ? 1 : ceil(Int, width / p.dx)
        h = width / n
        for j in n:-1:1
            x = left + (j - 0.5) * h
            k = sqrt(complex((E - barrier + U * x / L) / a))
            c = cos(k * h)
            s = iszero(k) ? h : sin(k * h) / k
            ψ, dψ = c * ψ - s * dψ, k^2 * s * ψ + c * dψ
        end
    end
    incident = (ψ + dψ / (im * kL)) / 2
    return clamp((kR / kL) / abs2(incident), 0.0, 1.0)
end

function transmission_galerkin(E, p, U)
    E > 0 && E + U > 0 || return 0.0
    a = ħ2_over_2m0 / p.m_eff
    kL, kR = sqrt(E / a), sqrt((E + U) / a)
    L = 2 * p.w_b + p.w_w
    diagonal = ComplexF64[0]
    off = ComplexF64[]
    for (left, right, barrier) in s2_layers(p)
        width = right - left
        width > 0 || continue
        n = ceil(Int, width / p.dx)
        h = width / n
        for j in 1:n
            v0 = barrier - U * (left + (j - 1) * h) / L - E
            v1 = barrier - U * (left + j * h) / L - E
            diagonal[end] += a / h + h * (3v0 + v1) / 12
            push!(diagonal, a / h + h * (v0 + 3v1) / 12)
            push!(off, -a / h + h * (v0 + v1) / 12)
        end
    end
    diagonal[1] -= im * a * kL
    diagonal[end] -= im * a * kR
    rhs = zeros(ComplexF64, length(diagonal))
    rhs[1] = -2im * a * kL
    ψ = Tridiagonal(copy(off), diagonal, off) \ rhs
    return clamp(kR / kL * abs2(ψ[end]), 0.0, 1.0)
end

function s2_extremum(f, left, right)
    ratio = (sqrt(5) - 1) / 2
    x = right - ratio * (right - left)
    y = left + ratio * (right - left)
    fx, fy = f(x), f(y)
    for _ in 1:36
        if fx < fy
            left, x, fx = x, y, fy
            y = left + ratio * (right - left)
            fy = f(y)
        else
            right, y, fy = y, x, fx
            x = right - ratio * (right - left)
            fx = f(x)
        end
    end
    return (left + right) / 2
end

function s2_maxima(f, grid)
    values = f.(grid)
    return [s2_extremum(f, grid[i-1], grid[i+1]) for i in 2:length(grid)-1
            if values[i-1] < values[i] && values[i] >= values[i+1]]
end

function s2_halfwidth(f, peak, left, right)
    half = f(peak) / 2
    widths = Float64[]
    for limit in (left, right)
        near, far = peak, limit
        f(far) < half || continue
        for _ in 1:40
            mid = (near + far) / 2
            if f(mid) > half
                near = mid
            else
                far = mid
            end
        end
        push!(widths, abs((near + far) / 2 - peak))
    end
    return isempty(widths) ? NaN : sum(widths) / length(widths)
end

function s2_resonance(p)
    try
        return find_resonance(p)
    catch err
        err isa ErrorException && err.msg == "TODO S1" || rethrow()
    end
    f(E) = transmission_shooting(E, p, 0.0)
    peaks = s2_maxima(f, range(0, max(p.V_b, 0.3); length=401))
    isempty(peaks) && return (NaN, NaN)
    E = first(peaks)
    return E, s2_halfwidth(f, E, 0.0, p.V_b)
end

s2_softplus(x) = max(x, 0) + log1p(exp(-abs(x)))

function s2_simpson(f, a, b, fa, fm, fb, whole, tol, depth)
    m = (a + b) / 2
    fl, fr = f((a + m) / 2), f((m + b) / 2)
    left = (m - a) * (fa + 4fl + fm) / 6
    right = (b - m) * (fm + 4fr + fb) / 6
    delta = left + right - whole
    if depth == 0 || abs(delta) <= 15tol
        return left + right + delta / 15
    end
    return s2_simpson(f, a, m, fa, fl, fm, left, tol / 2, depth - 1) +
           s2_simpson(f, m, b, fm, fr, fb, right, tol / 2, depth - 1)
end

function current_density(U, p; resonance=s2_resonance(p))
    iszero(U) && return 0.0
    thermal = k_B * p.T
    thermal >= 0 || throw(ArgumentError("Temperature must be nonnegative"))
    lower = max(0.0, -U)
    upper = max(p.E_F, p.E_F - U, lower) + 32thermal
    upper > lower || return 0.0
    supply(E) = iszero(thermal) ?
        max(p.E_F - E, 0) - max(p.E_F - E - U, 0) :
        thermal * (s2_softplus((p.E_F - E) / thermal) -
                   s2_softplus((p.E_F - E - U) / thermal))
    transmission_at_bias(E) = transmission_shooting(E, p, U)
    integrand(E) = supply(E) * transmission_at_bias(E)
    grid = collect(range(lower, upper; length=101))
    Er, Γ = resonance
    if isfinite(Er) && isfinite(Γ) && Γ > 0
        center = Er - U / 2
        append!(grid, filter(E -> lower < E < upper,
                            [center + j * Γ for j in -16:16]))
    end
    append!(grid, filter(E -> lower < E < upper, [p.E_F, p.E_F - U]))
    sort!(unique!(grid))
    peaks = s2_maxima(transmission_at_bias, grid)
    for peak in peaks
        ΓU = s2_halfwidth(transmission_at_bias, peak, lower, upper)
        push!(grid, peak)
        if isfinite(ΓU)
            append!(grid, filter(E -> lower < E < upper,
                                [peak + j * ΓU for j in (-8, -4, -2, -1, 1, 2, 4, 8)]))
        end
    end
    sort!(unique!(grid))
    values = integrand.(grid)
    integral = 0.0
    for i in 1:length(grid)-1
        a, b = grid[i], grid[i+1]
        fa, fb = values[i], values[i+1]
        fm = integrand((a + b) / 2)
        whole = (b - a) * (fa + 4fm + fb) / 6
        integral += s2_simpson(integrand, a, b, fa, fm, fb, whole,
                               1e-12 + 1e-6 * abs(whole), 14)
    end
    prefactor = S2_Q^3 * p.m_eff * S2_M0 / (2π^2 * S2_HBAR^3)
    return prefactor * integral
end

function iv_curve(p, U_grid)
    U = collect(Float64, U_grid)
    resonance = s2_resonance(p)
    return U, [S2_AREA * current_density(u, p; resonance) for u in U]
end

function s2_slopes(U, I)
    length(U) == length(I) >= 3 || throw(ArgumentError("At least three paired samples are required"))
    h = diff(U)
    all(>(0), h) || throw(ArgumentError("Voltages must increase strictly"))
    d = diff(I) ./ h
    interior = [(h[j] * d[j-1] + h[j-1] * d[j]) / (h[j-1] + h[j])
                for j in 2:length(U)-1]
    first_slope = d[1] + h[1] * (d[1] - d[2]) / (h[1] + h[2])
    last_slope = d[end] + h[end] * (d[end] - d[end-1]) / (h[end] + h[end-1])
    return [first_slope; interior; last_slope]
end

function s2_hermite(y0, y1, d0, d1, h, t)
    return (1 + 2t) * (1 - t)^2 * y0 + t * (1 - t)^2 * h * d0 +
           t^2 * (3 - 2t) * y1 + t^2 * (t - 1) * h * d1
end

function s2_interp(U, I, G=s2_slopes(U, I))
    return function (u)
        if u <= first(U)
            return first(I) + first(G) * (u - first(U))
        elseif u >= last(U)
            return last(I) + last(G) * (u - last(U))
        end
        j = searchsortedlast(U, u)
        h = U[j+1] - U[j]
        return s2_hermite(I[j], I[j+1], G[j], G[j+1], h, (u - U[j]) / h)
    end
end

function find_ndc(U, I)
    G = s2_slopes(U, I)
    k = argmin(G)
    G[k] < 0 || return (NaN, NaN, NaN, NaN)
    positive_left = findlast(>=(0), view(G, 1:k))
    positive_right = findfirst(>=(0), view(G, k:length(G)))
    crossing(j) = U[j] - G[j] * (U[j+1] - U[j]) / (G[j+1] - G[j])
    peak = isnothing(positive_left) ? NaN : crossing(positive_left)
    valley = isnothing(positive_right) ? NaN : crossing(k + positive_right - 2)
    if 1 < k < length(U)
        g = s2_interp(U, G)
        u = s2_extremum(x -> -g(x), U[k-1], U[k+1])
        if g(u) < G[k]
            return peak, valley, u, g(u)
        end
    end
    return peak, valley, U[k], G[k]
end

s2_voltage_grid() = range(0, 0.8; step=0.0025)

function I_rtd_interp(p)
    U, I = iv_curve(p, range(-0.8, 0.8; step=0.0025))
    return s2_interp(U, I)
end

function s2_csv(path, header, columns...)
    open(path, "w") do io
        println(io, header)
        for row in zip(columns...)
            println(io, join(row, ','))
        end
    end
end

function s2_plot(path, U, values, ylabel, title, peak, valley, ndc)
    xmin, xmax = extrema(U)
    ymin, ymax = extrema(values)
    pad = max((ymax - ymin) * 0.08, eps(Float64))
    ymin -= pad
    ymax += pad
    x(u) = 94 + 646 * (u - xmin) / (xmax - xmin)
    y(v) = 370 - 306 * (v - ymin) / (ymax - ymin)
    points = join(("$(round(x(u); digits=2)),$(round(y(v); digits=2))"
                   for (u, v) in zip(U, values)), " ")
    open(path, "w") do io
        println(io, """<svg xmlns="http://www.w3.org/2000/svg" width="780" height="444" viewBox="0 0 780 444">
        <rect width="780" height="444" fill="white"/>
        <g font-family="sans-serif" font-size="13" fill="#25324a">
        <text x="390" y="28" text-anchor="middle" font-size="19">$title</text>
        <text x="417" y="425" text-anchor="middle">U (V)</text>
        <text x="20" y="217" text-anchor="middle" transform="rotate(-90 20 217)">$ylabel</text>""")
        if isfinite(peak) && isfinite(valley)
            println(io, """<rect x="$(x(peak))" y="64" width="$(x(valley)-x(peak))" height="306" fill="#e8f2ff"/>""")
        end
        for u in range(xmin, xmax; length=9)
            println(io, """<path d="M $(x(u)) 64 V 370" stroke="#dbe1ea"/><text x="$(x(u))" y="391" text-anchor="middle">$(round(u; digits=3))</text>""")
        end
        for v in range(ymin, ymax; length=7)
            println(io, """<path d="M 94 $(y(v)) H 740" stroke="#dbe1ea"/><text x="86" y="$(y(v)+4)" text-anchor="end">$(round(v; sigdigits=3))</text>""")
        end
        println(io, """<path d="M 94 64 V 370 H 740" fill="none" stroke="#25324a"/>
        <polyline points="$points" fill="none" stroke="#1465ab" stroke-width="2"/>""")
        if isfinite(ndc)
            v = s2_interp(U, values)(ndc)
            println(io, """<path d="M $(x(ndc)) 64 V 370" stroke="#aa4522" stroke-dasharray="5 4"/>
            <circle cx="$(x(ndc))" cy="$(y(v))" r="4" fill="#aa4522"/>
            <text x="$(x(ndc)+7)" y="56" fill="#aa4522">Maximum NDC</text>""")
        end
        println(io, "</g></svg>")
    end
end

function s2_reference(E, p)
    try
        return transmission(E, p; U_bias=0.0)
    catch err
        err isa ErrorException && err.msg == "TODO S1" || rethrow()
        return missing
    end
end

function main_task2()
    p = default_params()
    U, I = iv_curve(p, s2_voltage_grid())
    G = s2_slopes(U, I)
    peak, valley, ndc, gmin = find_ndc(U, I)
    current = s2_interp(U, I, G)
    Ipeak = isfinite(peak) ? current(peak) : NaN
    Ivalley = isfinite(valley) ? current(valley) : NaN
    pvr = Ipeak / Ivalley
    Er, Γ = s2_resonance(p)
    E = sort!(unique!([collect(range(0.001, 0.35; length=351));
                       filter(e -> 0 < e <= 0.35, [Er + j * Γ / 8 for j in -48:48])]))
    dir = mkpath(joinpath(@__DIR__, "..", "results", "task2"))
    s2_csv(joinpath(dir, "task2_iv.csv"), "U_V,I_A,G_S,J_A_m2", U, I, G, I ./ S2_AREA)
    open(joinpath(dir, "task2_transmission.csv"), "w") do io
        println(io, "U_V,E_eV,T_shooting,T_galerkin,T_S1")
        for u in (0.0, 0.1, 0.2), e in E
            ref = iszero(u) ? s2_reference(e, p) : missing
            row = (u, e, transmission_shooting(e, p, u),
                   transmission_galerkin(e, p, u), ismissing(ref) ? "" : ref)
            println(io, join(row, ','))
        end
    end
    s2_plot(joinpath(dir, "task2_iv.svg"), U, 1000 .* I, "I (mA)",
            "RTD current-voltage characteristic", peak, valley, ndc)
    s2_plot(joinpath(dir, "task2_ndc.svg"), U, 1000 .* G, "dI/dU (mS)",
            "RTD differential conductance", peak, valley, ndc)
    summary = (U_peak_V=peak, U_valley_V=valley, U_ndc_V=ndc, G_min_S=gmin,
               I_peak_A=Ipeak, I_valley_A=Ivalley, PVR=pvr,
               E_r_eV=Er, HWHM_eV=Γ, U_peak_estimate_V=2Er,
               area_m2=S2_AREA)
    s2_csv(joinpath(dir, "task2_summary.csv"), join(keys(summary), ','), ((v,) for v in summary)...)
    println(summary)
    return summary
end
