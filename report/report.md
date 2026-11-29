# Report

S4 owns the file and the merge. Each student writes their own section.

1. Introduction and model (S4, all review)
2. Task 1: single-electron resonance (S1): methods compared, T(E), E_r, Γ (HWHM and FWHM)
3. Task 2: bias and I–V curve (S2): Tsu-Esaki, I–V figure, maximum of NDC, peak-to-valley ratio
4. Task 3: time-dependent potential (S3): Crank–Nicolson with absorbing layer, I_out(t), Z-transform frequency response
5. Task 4: THz circuit (S4): L, C, R choice, stability, limit cycle, I(t) and U(t)
6. Conclusion and open questions (all, S4 merges)
7. References (each student adds their own)

## 2. Task 1. Single-electron resonance

Three discretisations determine the first outgoing pole E = Eᵣ − iΓ. Backward shooting propagates the wave through the constant-potential layers and zeros the incident amplitude. Linear Galerkin elements yield H − ES with outgoing boundary terms on the two end nodes. The third method uses a sparse Hamiltonian with an imaginary absorbing potential in the leads and finds the nearby eigenvalue by shifted inverse iteration.

The transmission curve and transfer-matrix comparison are saved in results/task1/task1_transmission.csv. The SVG marks Re(E) and ±Γ, and the resonance table gives Γ (HWHM) and 2Γ (FWHM) for all three methods. The convergence table varies the mesh step, absorber length and strength, and barrier width. The control calculation gives Eᵣ ≈ 0.09907 eV and Γ ≈ 0.00564 eV.

## 3. Task 2. Bias and I–V curve

The emitter band edge is the energy reference. Positive bias lowers the collector band edge and its Fermi level by U eV. The potential drops linearly across the two barriers and the well and is constant in both leads.

Transmission is computed by backward shooting with flux normalisation and checked with a linear Galerkin discretisation with outgoing boundary conditions. Adaptive Simpson quadrature of the Tsu–Esaki supply yields current density. Multiplication by the assumed area of 1 µm² gives current in amperes.

The voltage sweep and conductance are saved in results/task2/task2_iv.csv. The two SVG figures show the I–V curve and the differential conductance, with the negative-conductance interval shaded. The point of minimum conductance is the recommended circuit bias. The summary CSV gives the peak and valley, their current ratio, the minimum slope, and the estimate 2Eᵣ for comparison with the numerical peak voltage. When the Task 1 implementation is unavailable, the zero-bias shooting spectrum supplies the resonance and its half-width.
