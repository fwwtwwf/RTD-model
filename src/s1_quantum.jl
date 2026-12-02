# Owner: S1: Task 1. Single electron in the double barrier, resonance energy and half-width at half height.
# Methods: shooting method, Galerkin method, complex potential / ideally absorbing layer.
#
# TODO (S1)
# Setup
#   [ ] constants and `RTDParams` / `default_params()` as in README.md (stable early: everybody uses them)
#   [ ] `potential_profile(x, p; U_bias)`: flat leads, barrier, well, barrier; document the literature source of the parameters
#   [ ] `transmission_mock(E)`: Lorentzian peak, so S2 can start right away
# Resonance by three independent methods
#   [ ] Shooting method: integrate ψ'' = (2m*/ħ²)(V − E)ψ from the right with an outgoing wave; adjust complex E until the left condition (only outgoing wave) holds, giving E = E_r − iΓ
#   [ ] Galerkin method: expand ψ in a basis (sine functions or hat functions) inside the structure, weighted-residual integrals give a generalized eigenproblem H c = E S c
#   [ ] Complex potential / ideally absorbing layer: add −iW(x) at the ends of the leads (W smooth, grows towards the boundary), solve the eigenproblem for the sparse H, take the eigenvalue closest to the expected level
#   [ ] Transfer-matrix T(E) (piecewise-constant potential) as a reference; resonance is the maximum of T(E)
# Results
#   [ ] `find_resonance(p)` returns (E_r, Γ_hwhm); report FWHM = 2Γ_hwhm and HWHM = Γ_hwhm explicitly (the task says half-width at half height)
#   [ ] check that the methods agree: E_r and Γ within 1 %
#   [ ] `transmission(E, p; U_bias)` with bias support (S2 needs it) and a vectorised version for fast integration
#   [ ] absorbing layer tuning: show that results do not depend on W_abs and layer thickness
#   [ ] convergence in dx and in L_lead; E_r and Γ versus barrier width
#   [ ] figure T(E) with E_r and Γ marked, table of results → results/task1/
# Tests and report
#   [ ] testset S1 in test/runtests.jl (infinite-well limit, T ≤ 1, T → 1 without barriers, Γ > 0)
#   [ ] report section 2 in report/report.md

const ħ2_over_2m0 = 0.0380998
const ħ_eVfs = 0.658212
const k_B = 8.617333e-5

Base.@kwdef struct RTDParams
    m_eff::Float64 = 0.067
    V_b::Float64 = 0.3
    w_b::Float64 = 2.5
    w_w::Float64 = 4.5
    L_lead::Float64 = 50.0
    E_F::Float64 = 0.05
    T::Float64 = 300.0
    dx::Float64 = 0.05
    W_abs::Float64 = 0.05
end

default_params() = RTDParams()
s1_length(p) = 2 * p.w_b + p.w_w

function potential_profile(x, p::RTDParams; U_bias=0.0)
    L = s1_length(p)
    barrier = 0 <= x < p.w_b || p.w_b + p.w_w <= x < L
    return p.V_b * barrier - U_bias * clamp(x / L, 0, 1)
end

function s1_layers(p)
    return ((p.w_b, p.V_b), (p.w_w, 0.0), (p.w_b, p.V_b))
end

function s1_outgoing(E, p)
    a = ħ2_over_2m0 / p.m_eff
    k = sqrt(complex(E / a))
    ψ, derivative = 1.0 + 0im, im * k
    for (width, barrier) in reverse(s1_layers(p))
        κ = sqrt(complex((E - barrier) / a))
        c = cos(κ * width)
        s = iszero(κ) ? width : sin(κ * width) / κ
        ψ, derivative = c * ψ - s * derivative, κ^2 * s * ψ + c * derivative
    end
    return ψ + derivative / (im * k)
end

transmission_mock(E; E0=0.1, Γ=1e-3) = Γ^2 / ((E - E0)^2 + Γ^2)

function transmission(E, p::RTDParams; U_bias=0.0)
    iszero(U_bias) || return transmission_shooting(E, p, U_bias)
    E > 0 || return 0.0
    return clamp(4 / abs2(s1_outgoing(E, p)), 0.0, 1.0)
end

transmission(energies::AbstractArray, p::RTDParams; U_bias=0.0) =
    map(E -> transmission(E, p; U_bias), energies)

function s1_seed(p)
    p.V_b > 0 || throw(ArgumentError("A positive barrier is required"))
    f(E) = transmission(E, p)
    grid = range(max(1e-9, p.V_b * 1e-6), p.V_b; length=1201)
    peaks = s2_maxima(f, grid)
    isempty(peaks) && error("No sub-barrier transmission peak was found")
    E = first(peaks)
    Γ = s2_halfwidth(f, E, 0.0, length(peaks) > 1 ? (E + peaks[2]) / 2 : p.V_b)
    isfinite(Γ) && Γ > 0 || error("Could not estimate the resonance half-width")
    return complex(E, -Γ)
end

function s1_complex_root(f, E)
    for _ in 1:40
        δ = 1e-7 * max(abs(E), 0.01)
        derivative = (f(E + δ) - f(E - δ)) / (2δ)
        step = f(E) / derivative
        E -= step
        if abs(step) <= 1e-12
            imag(E) < 0 || error("Expected a decaying resonance")
            return E
        end
        isfinite(E) || break
    end
    error("Complex resonance search did not converge")
end

s1_pair(E) = (real(E), -imag(E))

function shooting_resonance(p::RTDParams)
    return s1_pair(s1_complex_root(E -> s1_outgoing(E, p), s1_seed(p)))
end

find_resonance(p::RTDParams) = shooting_resonance(p)

function s1_galerkin_matrices(p)
    a = ħ2_over_2m0 / p.m_eff
    hd, sd = [0.0], [0.0]
    ho, so = Float64[], Float64[]
    for (width, barrier) in s1_layers(p)
        width > 0 || continue
        n = ceil(Int, width / p.dx)
        h = width / n
        for _ in 1:n
            diagonal = a / h + barrier * h / 3
            hd[end] += diagonal
            sd[end] += h / 3
            push!(hd, diagonal)
            push!(sd, h / 3)
            push!(ho, -a / h + barrier * h / 6)
            push!(so, h / 6)
        end
    end
    return hd, sd, ho, so
end

function galerkin_resonance(p::RTDParams)
    a = ħ2_over_2m0 / p.m_eff
    hd, sd, ho, so = s1_galerkin_matrices(p)
    function outgoing_determinant(E)
        robin = im * a * sqrt(complex(E / a))
        previous, current = 1.0 + 0im, (hd[1] - E * sd[1] - robin) / abs(ho[1])
        for j in 2:length(hd)
            scale = abs(ho[min(j, length(ho))])
            last_scale = abs(ho[j-1])
            diagonal = hd[j] - E * sd[j] - (j == length(hd) ? robin : 0)
            coupling = ho[j-1] - E * so[j-1]
            previous, current = current,
                diagonal * current / scale - coupling^2 * previous / (last_scale * scale)
        end
        return current
    end
    return s1_pair(s1_complex_root(outgoing_determinant, s1_seed(p)))
end

function s1_grid(p)
    nbarrier = ceil(Int, p.w_b / p.dx)
    nwell = ceil(Int, p.w_w / p.dx)
    nlead = ceil(Int, p.L_lead / p.dx)
    L = s1_length(p)
    x = [-p.L_lead]
    edges = (-p.L_lead, 0.0, p.w_b, p.w_b + p.w_w, L, L + p.L_lead)
    for (j, n) in enumerate((nlead, nbarrier, nwell, nbarrier, nlead))
        n > 0 && append!(x, range(edges[j], edges[j+1]; length=n+1)[2:end])
    end
    return x
end

function s1_cap(x, p)
    distance = max(-x, x - s1_length(p), 0.0)
    (distance > 0 && p.W_abs > 0) || return 0.0
    t = distance / p.L_lead
    return p.W_abs * t^4 / (1 - t^2)^2
end

function build_hamiltonian(p::RTDParams; U_bias=0.0)
    x = s1_grid(p)
    h = diff(x)
    a = ħ2_over_2m0 / p.m_eff
    mass = (h[1:end-1] .+ h[2:end]) ./ 2
    U = [potential_profile((x[j] + x[j+1]) / 2, p; U_bias) for j in eachindex(h)]
    diagonal = [(a * (1 / h[j] + 1 / h[j+1]) +
                 (U[j] * h[j] + U[j+1] * h[j+1]) / 2) / mass[j]
                for j in eachindex(mass)]
    off = -a ./ (h[2:end-1] .* sqrt.(mass[1:end-1] .* mass[2:end]))
    if p.W_abs > 0
        diagonal = diagonal .- im .* s1_cap.(x[2:end-1], Ref(p))
    end
    return spdiagm(-1 => off, 0 => diagonal, 1 => off)
end

function absorbing_layer_resonance(p::RTDParams)
    p.W_abs > 0 && p.L_lead > 0 || throw(ArgumentError("The absorbing layer requires positive length and strength"))
    H = build_hamiltonian(p)
    shift = s1_seed(p)
    solver = lu(H - shift * I)
    x = s1_grid(p)[2:end-1]
    v = complex.(exp.(-((x .- s1_length(p) / 2) ./ max(p.w_w, p.dx)).^2))
    v /= norm(v)
    for _ in 1:100
        v = solver \ v
        v /= norm(v)
        Hv = H * v
        E = dot(v, Hv)
        if norm(Hv - E * v) <= 1e-9
            imag(E) < 0 || error("Expected a decaying absorbing-layer eigenmode")
            return s1_pair(E)
        end
    end
    error("Absorbing-layer eigenvalue search did not converge")
end

function s1_params(p; dx=p.dx, L_lead=p.L_lead, W_abs=p.W_abs, w_b=p.w_b)
    return RTDParams(m_eff=p.m_eff, V_b=p.V_b, w_b=w_b, w_w=p.w_w,
                     L_lead=L_lead, E_F=p.E_F, T=p.T, dx=dx, W_abs=W_abs)
end

function s1_transfer(E, p)
    a = ħ2_over_2m0 / p.m_eff
    k = sqrt(E / a)
    M = Matrix{Float64}(I, 2, 2)
    for (width, barrier) in s1_layers(p)
        κ = sqrt(complex((E - barrier) / a))
        c = real(cos(κ * width))
        s = iszero(κ) ? width : real(sin(κ * width) / κ)
        M = [c s; -real(κ^2) * s c] * M
    end
    return 4 / ((M[1,1] + M[2,2])^2 + (M[2,1] / k - k * M[1,2])^2)
end

function s1_plot(path, E, T, Er, Γ)
    xmin, xmax = extrema(E)
    x(e) = 85 + 640 * (e - xmin) / (xmax - xmin)
    y(t) = 365 - 300t
    points = join(("$(round(x(e); digits=2)),$(round(y(t); digits=2))"
                   for (e, t) in zip(E, T)), " ")
    open(path, "w") do io
        println(io, """<svg xmlns="http://www.w3.org/2000/svg" width="765" height="438">
        <rect width="765" height="438" fill="white"/>
        <g fill="#25324a" font-family="sans-serif" font-size="13">
        <text x="382" y="30" text-anchor="middle" font-size="20">Zero-bias transmission</text>
        <text x="405" y="424" text-anchor="middle">Energy (eV)</text>
        <text x="20" y="215" text-anchor="middle" transform="rotate(-90 20 215)">Transmission</text>
        <rect x="$(x(Er-Γ))" y="65" width="$(x(Er+Γ)-x(Er-Γ))" height="300" fill="#e8f2ff"/>""")
        for t in 0:0.25:1
            println(io, """<path d="M 85 $(y(t)) H 725" stroke="#dbe1ea"/><text x="74" y="$(y(t)+4)" text-anchor="end">$t</text>""")
        end
        for e in range(xmin, xmax; length=7)
            println(io, """<path d="M $(x(e)) 65 V 365" stroke="#dbe1ea"/><text x="$(x(e))" y="388" text-anchor="middle">$(round(e; digits=4))</text>""")
        end
        println(io, """<path d="M 85 65 V 365 H 725" fill="none" stroke="#25324a"/>
        <polyline points="$points" fill="none" stroke="#1465ab" stroke-width="2"/>
        <path d="M $(x(Er)) 65 V 365" stroke="#aa4522" stroke-dasharray="5 4"/>
        <text x="$(x(Er))" y="54" text-anchor="middle" fill="#aa4522">Pole energy and ±HWHM</text>
        </g></svg>""")
    end
end

function main_task1()
    p = default_params()
    Er, Γ = shooting_resonance(p)
    gal = galerkin_resonance(p)
    cap = absorbing_layer_resonance(p)
    dir = mkpath(joinpath(@__DIR__, "..", "results", "task1"))
    s2_csv(joinpath(dir, "task1_resonance.csv"),
           "method,E_r_eV,HWHM_eV,FWHM_eV,relative_E_error,relative_HWHM_error",
           ("shooting", "galerkin", "absorbing_layer"), (Er, gal[1], cap[1]),
           (Γ, gal[2], cap[2]), (2Γ, 2 * gal[2], 2 * cap[2]),
           (0.0, abs(gal[1] / Er - 1), abs(cap[1] / Er - 1)),
           (0.0, abs(gal[2] / Γ - 1), abs(cap[2] / Γ - 1)))
    E = range(max(1e-6, Er - 8Γ), Er + 8Γ; length=501)
    T = transmission(collect(E), p)
    s2_csv(joinpath(dir, "task1_transmission.csv"), "E_eV,T_shooting,T_transfer",
           E, T, s1_transfer.(E, Ref(p)))
    s1_plot(joinpath(dir, "task1_transmission.svg"), E, T, Er, Γ)
    open(joinpath(dir, "task1_convergence.csv"), "w") do io
        println(io, "scan,method,dx_nm,L_lead_nm,W_abs_eV,w_b_nm,E_r_eV,HWHM_eV,FWHM_eV")
        function write_case(scan, method, solver, params)
            e, g = solver(params)
            println(io, join((scan, method, params.dx, params.L_lead, params.W_abs,
                              params.w_b, e, g, 2g), ','))
        end
        for dx in (0.2, 0.1, 0.05, 0.025)
            params = s1_params(p; dx)
            write_case("mesh", "galerkin", galerkin_resonance, params)
            write_case("mesh", "absorbing_layer", absorbing_layer_resonance, params)
        end
        for L_lead in (50.0, 60.0, 75.0, 100.0), W_abs in (0.025, 0.05, 0.1)
            write_case("layer", "absorbing_layer", absorbing_layer_resonance,
                       s1_params(p; L_lead, W_abs))
        end
        for w_b in (2.0, 2.5, 3.0, 3.5)
            write_case("barrier", "shooting", shooting_resonance, s1_params(p; w_b))
        end
    end
    summary = (shooting=(Er, Γ), galerkin=gal, absorbing_layer=cap)
    println(summary)
    return summary
end
