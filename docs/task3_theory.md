## Task 3 (S3): implementation details

The coordinate origin is at the left edge of the simulation domain, x = 0;
L = 2 L_lead + 2 w_b + w_w. The AC term is V(t) x/L, numerically in eV
for V in volts, with the signed ramp convention of the assignment. The
zero-bias double barrier uses the RTDParams geometry. Unlike the S2 draft,
this ramp extends across the leads as well. For a quantitative comparison
with S2, the potential profile and sign convention must first be agreed.

In eV, nm and fs, write a = ħ²/(2m*) and use the central second difference:
H_ii = 2a/dx² + V_static(x_i) + V(t)x_i/L − iW(x_i),
H_i,i±1 = −a/dx². The endpoint values of ψ are zero. The CAP is quadratic
in the distance into each absorbing layer; the layer width is 0.4 L_lead.
The S3 demonstration uses W_abs = 0.15 eV (rather than changing S1 defaults).
The initial packet is exp[−(x−x0)²/(4σ²)+ik_F x], normalized with dx,
k_F = sqrt(E_F/a), x0 = 0.7 L_lead and σ = 0.08 L_lead.

The Crank–Nicolson step evaluates H at the temporal midpoint and solves a
complex tridiagonal system. For a static eigenmode with energy E, the
Z-factor is z = (1−i E dt/(2ħ))/(1+i E dt/(2ħ)). For real E, |z|=1;
for Im E<0, |z|<1. The norm is not renormalized after each step, because
its decrease describes loss into the absorber.

I_out means the rightward single-electron probability current multiplied
by the positive elementary charge: I_out = e j_out × 10^15 A when j is
in fs^-1. Conventional signed electron charge current has the opposite
sign. A reservoir injection model, Fermi occupations and device area are
needed for the macroscopic diode current; the supervisor's intended meaning
of I_out still needs confirmation. The output contact is the middle of the
right lead, before the absorber. The absorber test measures integrated
negative discrete midpoint flux divided by incident positive flux, a
backflow diagnostic, not an exact scattering reflection coefficient.

For sampled signals the Z-transform is evaluated at exp(iω dt), with
ω in rad/fs = 2π f_THz/1000. The demonstration divides the driven-minus-
zero-drive current transform by the voltage pulse transform. This is a
finite-window, single-packet transient diagnostic, not a stationary
small-signal admittance. A 2 ps window cannot independently resolve
0.1 THz periodic behavior; the requested grid is only a set of transform
evaluation points. Undefined ratios are represented by NaN. A slow-drive
comparison to S2 and a stationary 1–2 THz delay estimate require compatible
bias profiles and an injection model; ħ/Γ can be evaluated once S1 provides Γ.
