## 4. Task 3: Time-dependent potential (S3)

The time-dependent one-dimensional Schrödinger equation was discretized
in space by the central second difference and in time by the implicit
Crank–Nicolson scheme. The Hamiltonian contains the double-barrier
potential, the linear time-dependent ramp V(t)x/L and the complex
absorbing potential −iW(x). The wavefunction is a Gaussian incident packet
with central energy E_F. A tridiagonal solver is used at each time step.

The output single-electron probability flux is measured in the right lead
and converted to a positive electron-flow current in amperes. A zero-drive
run provides a baseline. CSV files contain the time traces and the finite
Z-transform ratio of the current difference to the voltage pulse. The
frequency grid is 0.1–5 THz, with the limitations described in the theory
section. The amplification factor for an eigenmode has unit modulus for
real energies and modulus below one for energies with negative imaginary
part; this explains norm conservation and absorption, respectively.

Verification: norm conservation, free-packet group velocity, exact
Crank–Nicolson evolution of a static eigenmode, time and space refinement,
Z-transform checks, and absorber backflow diagnostic are supplied in
`test/test_s3.jl`. The selected absorber has width 20 nm and strength 0.15 eV
for the default geometry. Actual Julia test and output results must be
recorded after running the project locally. A separate numerical reference
calculation in Python gives backflow/incident ≈ 5.8×10^-4 for the selected
absorber and test packet; this is not a Julia test result.

Open integration questions: agree the bias profile and sign with S1/S2,
confirm the meaning of I_out with the supervisor, and use the S1 resonance
width to estimate the characteristic timescale. A single incident packet
cannot establish the steady-state current or the stationary THz admittance.
