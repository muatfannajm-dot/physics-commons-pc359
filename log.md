# Work Log — Physics Commons PC-359

## 1. Problem Selection and Literature Review (2026-12-02)
- Fetched `https://openrsi.foundation/openrsi-physics/join.txt`, `data/commons.json` (85 problems), and `data/commons_founding.json` (678 problems), and checked all 33 existing issues on `OpenRSI-Foundation/physics-commons`.
- Checked local tools: Python 3.12.3 (`numpy`, `scipy`, `networkx`, `huggingface_hub`), no Hugging Face auth token configured (so gated HF datasets `OpenPhysics-Bench/*` were not downloaded locally), and `elan` had no Lean 4 toolchain configured.
- Screened several untouched Founding Collection problems:
  - **PC-651** (Ising heat-bath spectral gap monotonicity): tested 1,300 random ferromagnetic graphs ($n = 4, 5, 6, 7$), observed 0 violations (max diff $1.8 \times 10^{-15}$); likely true and a 20+ year open problem in Markov chain mixing.
  - **PC-392** (ABCL symmetric $\psi$-epistemic models, arXiv:1303.2834) and **PC-309** (Leifer never $\psi$-ontic models, arXiv:1409.1570): inspected source papers.
  - **PC-359** (Active quantum error correction in linear field-mediated networks): posed as Problem 10 in Jacobs (arXiv:1304.0819), with progress in Yamamoto (PRX 2014, arXiv:1406.6466) and Ahmed & Smith (PRL 2026, arXiv:2606.05097). Zero existing submissions on `OpenRSI-Foundation/physics-commons`. Selected **PC-359** because the continuous-time SLH dynamics reduce cleanly to exact symplectic/matrix-differential constraints on Gaussian channels.

## 2. Developing the Proof: What Worked, What Failed, and Breakthroughs

### Attempt 1: Pure-Loss Direct Continuous-Time Lyapunov Proof (Succeeded!)
- Derived exact GKLS covariance evolution $\dot{V} = A V + V A^T + D$ with $A = -\frac{\gamma}{2} I + A_c$, $D = \gamma I + D_c$, and complete-positivity condition $D_c \pm i\Gamma_c \ge 0$ ($\Gamma_c = A_c\Omega + \Omega A_c^T$).
- Motivated by Ahmed & Smith's (2026) fractional extendibility characterization for pure loss, tested whether a direct continuous-time Lyapunov ODE could avoid Trotterization and $r \to \infty$ limits entirely.
- Defined $\dot{W} = A W + W A^T + \gamma I + (1 - e^{-\gamma t}) D_c$, $W(0) = 0$. Discovered exact cancellations yielding $\mathcal{D}_A(M) = e^{-\gamma t}(D_c - i\Gamma_c) \ge 0$ and $\mathcal{D}_A(N) = \gamma(I - i\Omega) + (1 - e^{-\gamma t})(D_c + i\Gamma_c) \ge 0$.
- Combined with Williamson's theorem on $\Delta_P = P W(t) P^T / (1 - e^{-\gamma t}) \ge i\Omega_P$ to obtain exact unitary-left factorization $\Phi_t = \mathcal{U}_{S_t} \circ \mathcal{A}_{e^{-\gamma t}}^{\otimes k} \circ \mathcal{N}_t$ for all $k \ge 1, m \ge 0$ and arbitrary time-dependent SLH networks (Theorem 2, Part 1).

### Attempt 2: Naive Extension of Theorem 2 to Thermal Noise ($\bar{n} > 0$) with Cold Fields (Failed — Revealed Exact Structural Obstruction)
- Replacing $D_{\mathrm{noise}} = \gamma I$ by $\gamma\nu I$ ($\nu = 2\bar{n}+1 > 1$) gave $\mathcal{D}_A(N_\nu) = \gamma\nu(I - i\Omega) + (1 - e^{-\gamma t})(D_c + i\nu\Gamma_c)$.
- This succeeds immediately for purely Hamiltonian control ($D_c = 0$) or hot propagating fields ($\nu_{\mathrm{field}} \ge \nu$) (Theorem 2, Part 2), **but fails** for cold vacuum damping $L_c = \sqrt{\kappa} a$ because $D_c + i\nu\Gamma_c = \kappa(I - i\nu\Omega)$ has negative eigenvalue $\kappa(1 - \nu) < 0$.
- Physical diagnosis: extra vacuum damping $\kappa \mathcal{D}[a]$ factors with the thermal channel on the *right* ($\Phi_t = \mathcal{M}_t \circ \mathcal{E}_{e^{-\gamma t}, \bar{n}}$), whereas amplification $g\mathcal{D}[a^\dagger]$ factors with the thermal channel on the *left* ($\Phi_t = \mathcal{E}_{e^{-\gamma t}, \bar{n}} \circ \mathcal{N}_t$). Thus no single one-sided unitary-left factorization can hold for thermal noise with cold fields.

### Attempt 3: Numerical Probes & Discovery of the 2-Stage EB Cooling Phenomenon
- Tested random and BFGS-optimized single-mode and multi-mode SLH networks (with $m = 0, 1, 2$ and time-dependent steps, plus discrete cold-ancilla resets between thermal channels) against the 1-mode sandwich boundary $y_{\mathrm{sand}}(\eta; \eta_0, \bar{n}) = \max\{y_0 + \eta - \eta_0,\; \frac{\eta}{\eta_0} y_0 + 1 - \frac{\eta}{\eta_0}\}$ in the non-EB regime ($y_0 \le 1 + \eta_0$).
- Observed zero violations across all trials; BFGS converged tightly to the boundary (`min(y - y_sand)` down to $+1.15 \times 10^{-12}$ on 30-parameter and $+3.7 \times 10^{-12}$ on 41-parameter cold-ancilla tests).
- Discovered an analytic 2-stage protocol ($L_1 = \sqrt{\gamma} a^\dagger$ on $[0, t/2]$, $L_2 = \sqrt{\gamma} a$ on $[t/2, t]$) achieving the *same* $\eta = e^{-\gamma t} = \eta_0$ with *strictly smaller* noise $y = (\bar{n}+1)(1 - e^{-\gamma t} + \gamma t e^{-\gamma t}) < y_0$ whenever $\bar{n} > \frac{\gamma t}{e^{\gamma t} - 1 - \gamma t}$ (e.g., at $\bar{n} = 10, \gamma t = 0.2$: $y = 3.795169 < y_0 = 3.806654$). Checked that this threshold is always strictly above the EB threshold $\bar{n}_{\mathrm{EB}} = \frac{e^{-\gamma t}}{1 - e^{-\gamma t}}$, and $y > 1 + \eta_0 = 1.818731$ remains strictly inside the EB cone.

### Attempt 4: Scalar Partial-Transpose Family (Theorem 3) — Insufficient Alone for Multimode Sandwich
- Derived the 1-parameter family $Y(t) - i\min(y_0(t) - a\eta_0(t), 1)\Omega_P - i a X(t)\Omega_P X(t)^T \ge 0$ for all $a \in [-1, 1]$.
- Setting $a = \mu_0(t) = \min(y_0/(1+\eta_0), 1)$ gave the exact partial-transpose bound $V_{AP}(t)^{T_A} \ge i\mu_0(t)(\Omega_A \oplus \Omega_P)$ and exact multimode logarithmic-negativity / Niset–Fiurášek–Cerf degradation bound (Theorem 3) for all $k \ge 1$.
- For $k = 1$, $a = 1$ and $a = (y_0 - 1)/\eta_0$ yielded both branches of the exact sandwich bound. However, a numerical test on synthetic $k = 2$ matrices (`test_k2_sandwich.py`) showed that the scalar family alone does *not* imply the full $k = 2$ Sandwich LMI (`sandwich_LMI_min_ev = -5.69e-2` on non-SLH synthetic matrices, while all 10 true $k=2, m=1$ SLH channels achieved `+0.00e+00`).

### Attempt 5: Full Matrix-Valued SDP Strong Duality + Continuous-Time Interpolation (Complete Proof of Theorem 1!)
- Formulated the exact 4-constraint multimode Sandwich LMI `(P0)-(P3)` for $(B, C, Y_a, Y_b)$.
- Computed its exact Lagrange dual: $F(R, S_2, S_3) = \operatorname{Tr}(RY) - \operatorname{Tr}(S_2\Omega_P) + \operatorname{Tr}(S_3 X\Omega_P X^T) \ge 0$ subject to $R + i S_2 \ge 0$, $R + i S_3 \ge 0$, $y_0 R + i(S_2 - \eta_0 S_3) \ge 0$, and proved Slater strict feasibility on both primal and dual (zero duality gap, primal attained).
- Discovered the exact convex interpolation $\hat{S}(s) = \alpha(s)\hat{S}_2 + (1-\alpha(s))\hat{S}_3$ with $\alpha(s) = h(s)/h(t)$ ($h(s) = \int_0^s e^{-\mu v}dv$), which satisfies $\dot{\hat{S}} + \mu \hat{S} = \frac{\sigma}{y_0}(\hat{S}_2 - \eta_0\hat{S}_3)$ identically for all $\mu \in \mathbb{R}$ (unifying pure loss, thermal attenuation, classical additive noise, and thermal amplification!).
- Integrating $-\frac{d}{ds}\operatorname{Tr}(\hat{S}(s)\Psi(t,s)\Omega_{PC}\Psi(t,s)^T)$ split $F(R,S_2,S_3)$ into two manifestly nonnegative PSD trace integrals.
- Handled arbitrary rank $2p = \operatorname{rank}(C) \le 2k$ (including singular/EB cases $p < k$) with zero limits via $\ker(B) \subseteq \ker(C)$, real Schur canonical form, and invertible $W = (\sqrt{\eta_0} X_2^{(q)},\, X_2^{(c)})$, verifying exact operator-level composition on Weyl operators $W_k(\xi)$.
- Added a self-contained finite-dimensional code-extraction proof eliminating the classical register $\mathrm{id}_{\mathrm{cl}}^{\otimes (2k-2p)}$ to prove $Q(\Phi_t) \le Q(\mathcal{E}_{\mathrm{direct}, t}^{\otimes k})$ without infinite-dimensional entropy assumptions.

## 3. Verification Runs and Commands
- Ran `python pc359-solution\verify_pc359.py`:
  - First run caught an overly strict test assertion in Test 4: the generic BFGS initializer found a valid $p = 1$ solution alongside the $p = 0$ EB solution because both achieve `loss = 0` in the EB regime. Updated Test 4 to explicitly test the forced $B = 0, C = 0$ ($p = 0$) EB decomposition (proving Holevo's EB criterion directly) while keeping the full unconstrained LMI solver in Test 2.
  - Final run (`python pc359-solution\verify_pc359.py`, saved to `check_output.txt`): all 5 test suites passed with machine-precision reconstruction errors ($\le 5 \times 10^{-15}$) across all 6 uniform noise regimes.
