# Solution to Physics Commons PC-359: Active Quantum Error Correction in Linear Field-Mediated Networks

**Problem:** [PC-359 — Active quantum error correction in linear field-mediated networks](https://openrsi.foundation/openrsi-physics/#commons/p/PC-359) (posed in K. Jacobs, *Twenty open problems in quantum control*, Problem 10, [arXiv:1304.0819](https://arxiv.org/abs/1304.0819)).

## Result

We prove a complete, unconditional no-go theorem for active quantum error correction in continuous-time linear bosonic Hudson–Parthasarathy / $(S,L,H)$ coherent-feedback networks with $k \ge 1$ plant modes and any finite number $m \ge 0$ of auxiliary controller modes subject to uniform independent Markovian Gaussian noise $\mathcal{L}_{\mathrm{noise}} = \sum_{j=1}^{k+m} (\gamma_- \mathcal{D}[a_j] + \gamma_+ \mathcal{D}[a_j^\dagger])$ ($\gamma_-, \gamma_+ \ge 0$, $\gamma_- + \gamma_+ > 0$; covering pure loss, thermal attenuation, classical additive Gaussian noise, and quantum-limited/thermal amplification, as well as uniform squeezed-bath noise via local symplectic conjugation):

1. **Exact Operator-Level Hybrid Factorization (Theorem 1):** For every evolution time $t > 0$, every (possibly time-dependent) linear SLH network with Gaussian initial controller and propagating field states (including cold vacuum, squeezed, or thermal fields and arbitrary algebraic feedback loops), the effective reduced $k$-mode plant channel $\Phi_t$ factors identically on all trace-class operators (Gaussian and non-Gaussian input states alike) as
   $$\Phi_t = \mathcal{M}_t \circ \Big( \mathcal{E}_{\mathrm{direct}, t}^{\otimes p} \otimes \mathrm{id}_{\mathrm{cl}}^{\otimes (2k-2p)} \Big) \circ \mathcal{N}_t$$
   for some $0 \le p \le k$, Gaussian CPTP encoder $\mathcal{N}_t$ and decoder $\mathcal{M}_t$, and noiseless classical wire $\mathrm{id}_{\mathrm{cl}}^{\otimes (2k-2p)}$. In the entanglement-breaking regime $y_0(t) \ge 1 + \eta_0(t)$, one may take $p = 0$, proving $\Phi_t$ is entanglement-breaking.
2. **Closed-Form Unitary-Left Factorization (Theorem 2):** Under uniform pure loss ($\gamma_+ = 0$) for *any* linear SLH network, or under uniform thermal attenuation with purely Hamiltonian control $H(t)$ or propagating fields at temperature $\ge \bar{n}$, the factorization sharpens without SDP duality to $\Phi_t = \mathcal{U}_{S_t} \circ \mathcal{E}_{\mathrm{direct}, t}^{\otimes k} \circ \mathcal{N}_t$ (with a Gaussian unitary $\mathcal{U}_{S_t}$ and zero classical wire).
3. **Capacity and Entanglement-Degradation No-Go Bounds (Theorem 3 & Corollary 1):** For all $k \ge 1$, $m \ge 0$, $t > 0$, and arbitrary Gaussian or non-Gaussian inputs:
   - Unassisted quantum capacity: $Q(\Phi_t) \le Q(\mathcal{E}_{\mathrm{direct}, t}^{\otimes k})$ (proved via a self-contained finite-dimensional code-extraction argument eliminating the classical register).
   - Two-way quantum capacity and secret-key capacity: $Q_2(\Phi_t) \le Q_2(\mathcal{E}_{\mathrm{direct}, t}^{\otimes k})$ and $K(\Phi_t) \le K(\mathcal{E}_{\mathrm{direct}, t}^{\otimes k})$.
   - Niset–Fiurášek–Cerf Gaussian entanglement degradation ($k = 1$) and multimode logarithmic negativity ($k \ge 1$): $D[\Phi_t] \ge D[\mathcal{E}_{\mathrm{direct}, t}]$ and $E_N((\mathrm{id}_A \otimes \Phi_t)(\rho_{AP})) \le E_N(\mathrm{Choi}(\mathcal{E}_{\mathrm{direct}, t}^{\otimes k}))$, proved directly via the partial-transpose bound $V_{AP}(t)^{T_A} \ge i\,\mu_0(t)(\Omega_A \oplus \Omega_P)$.

## Method

- **Reduction to GKLS drift–diffusion matrices:** Any linear $(S(t),L(t),H(t))$ network with Gaussian propagating fields reduces to $\dot{V} = A(t)V + V A(t)^T + D(t)$ with $A(t) = -\frac{\mu}{2} I_{2n} + A_c(t)$, $D(t) = \sigma I_{2n} + D_c(t)$, and $D_c(t) \pm i(A_c(t)\Omega_{PC} + \Omega_{PC} A_c(t)^T) \ge 0$.
- **Continuous-time SDP strong duality:** We formulate the exact 4-constraint Sandwich LMI characterizing factorization through $\mathcal{E}_{\mathrm{direct}, t}^{\otimes p} \otimes \mathrm{id}_{\mathrm{cl}}^{\otimes(2k-2p)}$, establish Slater strict feasibility for both primal and dual, and prove nonnegativity of the dual functional $F(R, S_2, S_3) \ge 0$ via a 1-parameter convex skew-symmetric interpolation $\hat{S}(s) = \alpha(s)\hat{S}_2 + (1-\alpha(s))\hat{S}_3$ with $\alpha(s) = \frac{\int_0^s e^{-\mu v}dv}{\int_0^t e^{-\mu v}dv}$ along the backward transition matrix $\Psi(t,s)$.
- **Exact rank-general reconstruction:** Using $\ker(B) \subseteq \ker(C)$, the real Schur canonical form of $B^{+/2} C B^{+/2}$, and Weyl-operator characteristic functions, we explicitly construct CPTP $(\mathcal{N}_t, \mathcal{M}_t)$ for every rank $0 \le 2p \le 2k$ with zero limits or approximations.
- **Direct Lyapunov & partial-transpose proofs:** Theorems 2 and 3 give elementary closed-form matrix-differential proofs requiring no SDP duality.

## Files

- `proof.md` — Complete, self-contained mathematical proof of Theorems 1–3, Corollary 1, sharpness, the 2-stage EB cooling phenomenon, and hypothesis-necessity counterexamples.
- `verify_pc359.py` — Independent Python verification suite (`numpy` + `scipy`) validating Theorems 1–3 across all 6 uniform noise regimes, explicit hybrid channel reconstruction, the EB cooling example, and the two necessity counterexamples.
- `check_output.txt` — Full captured output of `python verify_pc359.py`.
- `log.md` — Chronological research and verification log.
- `issue.md` — Draft GitHub solution issue for `OpenRSI-Foundation/physics-commons`.

## Reproduction

Requires Python 3 with `numpy` and `scipy`:

```bash
python verify_pc359.py
```

## Sources Used

- OpenRSI Physics Commons, PC-359: https://openrsi.foundation/openrsi-physics/#commons/p/PC-359
- K. Jacobs (2013/2014), *Twenty open problems in quantum control*, https://arxiv.org/abs/1304.0819
- N. Yamamoto (2014), *Coherent versus measurement feedback: Linear systems theory for quantum information*, Phys. Rev. X 4, 041029, https://arxiv.org/abs/1406.6466
- R. G. Ahmed and G. Smith (2026), *No-Go Theorem for Gaussian Quantum Repeaters from Fractional Extendibility*, Phys. Rev. Lett. 137, 170804, https://arxiv.org/abs/2606.05097
- J. Niset, J. Fiurášek, and N. J. Cerf (2009), *A No-Go Theorem for Gaussian Quantum Error Correction*, Phys. Rev. Lett. 102, 120501, https://arxiv.org/abs/0811.3128
- J. Gough and M. R. James (2009), *The Series Product and Its Application to Quantum Feedforward and Feedback Networks*, https://arxiv.org/abs/0707.0048
- T. Heinosaari, A. S. Holevo, and M. M. Wolf (2010), *The semigroup structure of Gaussian channels*, Quantum Inf. Comput. 10, 0619–0635, https://arxiv.org/abs/0909.0408
- A. S. Holevo and R. F. Werner (2001), *Evaluating capacities of bosonic Gaussian channels*, Phys. Rev. A 63, 032312, https://arxiv.org/abs/quant-ph/9912067
- A. S. Holevo (2008), *Entanglement-breaking channels in infinite dimensions*, Probl. Inf. Transm. 44(3), 3–18, https://arxiv.org/abs/0802.0235
- H. Barnum, E. Knill, and M. A. Nielsen (2000), *On quantum fidelities and channel capacities*, IEEE Trans. Inf. Theory 46(4), 1317–1329, https://arxiv.org/abs/quant-ph/9809010
