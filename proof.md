# Complete No-Go Theorem for Active Quantum Error Correction in Linear Field-Mediated Bosonic Networks (Physics Commons PC-359)

## 1. Setup and Main Results

We consider a continuous-time linear bosonic input–output quantum network in the Hudson–Parthasarathy / $(S,L,H)$ formalism consisting of $k \ge 1$ **plant** modes $P$ and any finite number $m \ge 0$ of auxiliary **controller** modes $C$, forming $n = k + m$ internal storage modes with canonical quadrature vector
$$r = (q_1, p_1, \dots, q_n, p_n)^T, \qquad [r_a, r_b] = i (\Omega_{PC})_{ab}, \qquad \Omega_d := \bigoplus_{j=1}^d \begin{pmatrix} 0 & 1 \\ -1 & 0 \end{pmatrix}.$$
In this convention, annihilation operators are $a_j = (q_j + i p_j)/\sqrt{2}$, the covariance matrix of a state $\rho$ with first-moment vector $d_a = \operatorname{Tr}(\rho r_a)$ is $V_{ab} = \operatorname{Tr}[\rho \{r_a - d_a, r_b - d_b\}]$, vacuum has $V_{\mathrm{vac}} = I_{2n}$, and the Heisenberg uncertainty relation is $V + i\Omega_{PC} \ge 0$ (equivalently $V - i\Omega_{PC} \ge 0$ by complex conjugation since $V$ is real symmetric).

### Noise and Control Model
1. **Uniform independent Markovian Gaussian noise.** Every plant and controller storage mode $j \in \{1,\dots,n\}$ undergoes the same independent single-mode phase-insensitive Markovian Gaussian Lindblad generator
   $$\mathcal{L}_{\mathrm{noise}}(\rho) = \sum_{j=1}^{n} \Big( \gamma_- \mathcal{D}[a_j](\rho) + \gamma_+ \mathcal{D}[a_j^\dagger](\rho) \Big), \qquad \mathcal{D}[L](\rho) := L\rho L^\dagger - \tfrac{1}{2}\{L^\dagger L, \rho\},$$
   with fixed constants $\gamma_-, \gamma_+ \ge 0$ and $\sigma := \gamma_- + \gamma_+ > 0$. Setting $\mu := \gamma_- - \gamma_+ \in [-\sigma, \sigma]$, this single parametrization covers all standard uniform Markovian Gaussian noise models:
   - **Pure loss** ($\gamma_- = \gamma > 0$, $\gamma_+ = 0$): $\mu = \sigma = \gamma$.
   - **Thermal attenuation** ($\gamma_- = \gamma(\bar{n}+1)$, $\gamma_+ = \gamma\bar{n}$, $\gamma > 0$, $\bar{n} \ge 0$): $\mu = \gamma$, $\sigma = \gamma(2\bar{n}+1)$.
   - **Classical additive Gaussian noise / diffusion** ($\gamma_- = \gamma_+ = \kappa > 0$): $\mu = 0$, $\sigma = 2\kappa$.
   - **Quantum-limited and thermal amplification** ($\gamma_+ > \gamma_- \ge 0$): $\mu = -(\gamma_+ - \gamma_-) < 0$, $\sigma = \gamma_+ + \gamma_-$.

   Under unassisted direct evolution ($\mathcal{L}_{\mathrm{ctrl}} = 0$) for duration $t > 0$, each independent mode undergoes the single-mode phase-insensitive Gaussian channel $\mathcal{E}_{\mathrm{direct}, t}$ acting on covariance matrices as $V_1 \mapsto \eta_0(t) V_1 + y_0(t) I_2$, where
   $$\eta_0(t) := e^{-\mu t} > 0, \qquad y_0(t) := \sigma \int_0^t e^{-\mu(t-s)}\,ds = \begin{cases} \dfrac{\sigma}{\mu}\big(1 - e^{-\mu t}\big), & \mu \neq 0, \\[6pt] \sigma t, & \mu = 0. \end{cases}$$
   Because $\sigma \ge |\mu|$, we always have $y_0(t) \ge |1 - \eta_0(t)|$ and $y_0(t) > 0$ for all $t > 0$.

2. **Arbitrary linear field-mediated coherent-feedback network.** The $n = k+m$ storage modes interact via any well-posed (possibly time-dependent, piecewise continuous) linear bosonic $(S(t), L(t), H(t))$ network with at-most-quadratic Hamiltonian $H(t)$, linear field-coupling operators $L(t)$ to propagating Markovian bosonic fields in arbitrary Gaussian states (vacuum, thermal, squeezed, displaced, or correlated across field channels), and arbitrary algebraic coherent-feedback loops. The controller modes $C$ are initialized in an arbitrary Gaussian state $\rho_C(0)$ (independent of the plant input state $\rho_P(0)$), with covariance matrix $V_C(0) + i\Omega_C \ge 0$. After evolving for time $t > 0$, the controller modes are traced out, yielding the effective reduced $k$-mode Gaussian channel
   $$\Phi_t(\rho_P) := \operatorname{Tr}_C \!\Big[ \Lambda_{0 \to t}(\rho_P \otimes \rho_C(0)) \Big].$$
   The plant input state $\rho_P$ is completely arbitrary (Gaussian or non-Gaussian, and may be entangled with an arbitrary external reference system $A$).

---

### Main Theorems

**Theorem 1 (Universal Sandwich Factorization for Linear SLH Networks).**
*For every $k \ge 1$, $m \ge 0$, $\gamma_-, \gamma_+ \ge 0$ with $\sigma = \gamma_- + \gamma_+ > 0$, $t > 0$, every Gaussian initial controller state $\rho_C(0)$, and every (possibly time-dependent) linear bosonic SLH coherent-feedback network with Gaussian propagating fields, the effective reduced $k$-mode channel $\Phi_t$ admits an exact operator-level factorization on the full space of trace-class operators $\mathcal{T}_1(\mathcal{H}_P)$:*
$$\Phi_t = \mathcal{M}_t \circ \Big( \mathcal{E}_{\mathrm{direct}, t}^{\otimes p} \otimes \mathrm{id}_{\mathrm{cl}}^{\otimes (2k - 2p)} \Big) \circ \mathcal{N}_t$$
*for an integer $0 \le p \le k$, a Gaussian CPTP quantum-to-(quantum + classical) encoder $\mathcal{N}_t : \mathcal{T}_1(\mathcal{H}_P) \to \mathcal{T}_1(\mathcal{H}_Q) \otimes \mathcal{M}_1(\mathbb{R}^{2k-2p})$ ($\mathcal{H}_Q$ having $p$ modes), and a Gaussian CPTP (quantum + classical)-to-quantum decoder $\mathcal{M}_t$, where $\mathrm{id}_{\mathrm{cl}}^{\otimes r}$ is a noiseless classical channel on $\mathbb{R}^r$. In particular, whenever $y_0(t) \ge 1 + \eta_0(t)$ (the entanglement-breaking regime of $\mathcal{E}_{\mathrm{direct}, t}$), one may take $p = 0$, so $\Phi_t$ is entanglement-breaking.*

**Theorem 2 (Stronger Closed-Form Unitary-Left Factorization for Pure Loss and Hamiltonian/Hot-Field Regimes).**
*In the following two regimes, Theorem 1 sharpens without invoking SDP duality to an exact unitary-left factorization with $p = k$ and no classical wire:*
$$\Phi_t = \mathcal{U}_{S_t} \circ \mathcal{E}_{\mathrm{direct}, t}^{\otimes k} \circ \mathcal{N}_t,$$
*where $\mathcal{U}_{S_t}$ is a $k$-mode Gaussian unitary (symplectic matrix $S_t \in \mathrm{Sp}(2k,\mathbb{R})$ plus displacement) and $\mathcal{N}_t$ is a $k$-mode Gaussian CPTP channel:*
1. *(Uniform pure loss, $\gamma_- = \gamma > 0$, $\gamma_+ = 0$): for every linear SLH coherent-feedback network (including arbitrary cold vacuum or squeezed propagating fields and arbitrary time-dependent controls).*
2. *(Uniform thermal attenuation, $\mu = \gamma > 0$, $\nu = \sigma/\mu = 2\bar{n}+1 \ge 1$): for every purely Hamiltonian time-dependent quadratic control $H(t)$ ($D_c \equiv 0$), and more generally whenever every propagating control field has minimal symplectic eigenvalue at least $\nu$ (i.e., $D_c(s) \pm i\nu(A_c(s)\Omega_{PC} + \Omega_{PC} A_c(s)^T) \ge 0$).*

**Theorem 3 (Direct Partial-Transpose & Entanglement Degradation Bound).**
*Under the general hypotheses of Theorem 1, let $\mu_0(t) := \min\!\big(\frac{y_0(t)}{1 + \eta_0(t)},\, 1\big) \in (0, 1]$. For every $r \ge 0$ and every bipartite input state $\rho_{AP}(0)$ (in particular, $k$ copies of a two-mode squeezed vacuum state $|\psi_r\rangle^{\otimes k}$), the output covariance matrix $V_{AP}(t)$ satisfies the partial-transpose matrix inequality*
$$V_{AP}(t)^{T_A} \ge i\,\mu_0(t)\,(\Omega_A \oplus \Omega_P).$$
*Consequently:*
1. *For $k = 1$, the Niset–Fiurášek–Cerf Gaussian entanglement degradation $D[\Phi] := \min\big\{\frac{\det Y}{(1+\det X)^2}, 1\big\}$ satisfies*
   $$D[\Phi_t] \ge D[\mathcal{E}_{\mathrm{direct}, t}] = \mu_0(t)^2.$$
2. *For all $k \ge 1$ and every bipartite input state $\rho_{AP}$ (Gaussian or non-Gaussian), the logarithmic negativity satisfies*
   $$E_N\!\big((\mathrm{id}_A \otimes \Phi_t)(\rho_{AP})\big) \le k \log_2 \frac{1}{\mu_0(t)} = E_N\!\big(\mathrm{Choi}(\mathcal{E}_{\mathrm{direct}, t}^{\otimes k})\big).$$

**Corollary 1 (Complete No-Go for Active Quantum Error Correction).**
*Under the general hypotheses of Theorem 1, for every $t > 0$ and arbitrary (Gaussian or non-Gaussian) encodings and decodings:*
1. **Unassisted quantum capacity:** $Q(\Phi_t) \le Q(\mathcal{E}_{\mathrm{direct}, t}^{\otimes k})$. In particular, for uniform pure loss ($\gamma_+ = 0$), $Q(\Phi_t) \le k \max\!\big(0, \log_2 \frac{e^{-\gamma t}}{1 - e^{-\gamma t}}\big)$, vanishing identically for $t \ge (\ln 2)/\gamma$.
2. **Two-way quantum capacity and secret-key capacity:** $Q_2(\Phi_t) \le Q_2(\mathcal{E}_{\mathrm{direct}, t}^{\otimes k})$ and $K(\Phi_t) \le K(\mathcal{E}_{\mathrm{direct}, t}^{\otimes k})$.
3. **Zero-capacity preservation:** Whenever $Q(\mathcal{E}_{\mathrm{direct}, t}^{\otimes k}) = 0$ (in particular, whenever $\mathcal{E}_{\mathrm{direct}, t}$ is antidegradable or entanglement-breaking), $Q(\Phi_t) = 0$.

---

## 2. Reduction of Linear Bosonic SLH Networks to Gaussian GKLS Dynamics

By the Gough–James $(S, L, H)$ network calculus [Gough & James 2009] and linear quantum systems theory [Yamamoto 2014], any well-posed interconnection of linear bosonic components (series products, concatenations, and algebraic coherent-feedback loops) with at-most-quadratic internal Hamiltonians and linear couplings to Markovian Gaussian propagating input fields reduces to an effective linear triple $(S_{\mathrm{eff}}(t), L_{\mathrm{eff}}(t), H_{\mathrm{eff}}(t))$ with:
- $H_{\mathrm{eff}}(t) = \frac{1}{2} r^T G(t) r + f(t)^T r$, where $G(t) = G(t)^T \in \mathbb{R}^{2n \times 2n}$ and $f(t) \in \mathbb{R}^{2n}$,
- linear coupling vector $L_{\mathrm{eff}}(t) = C(t) r + \beta(t)$ to white-noise Gaussian input fields with noise covariance matrix $W_{\mathrm{in}}(t) \ge i\Omega_{\mathrm{in}}$.

Any Markovian Gaussian white-noise input field with $W_{\mathrm{in}}(t) + i\Omega_{\mathrm{in}} \ge 0$ is unitarily (Bogoliubov) equivalent to vacuum (plus classical Gaussian noise) input fields after absorbing the Bogoliubov transformation into linear combinations of $L_{\mathrm{eff}}$ and $L_{\mathrm{eff}}^\dagger$. Tracing out the propagating output fields yields the unconditional Gaussian GKLS master equation on the $n = k+m$ storage modes:
$$\dot{\rho}(t) = \mathcal{L}_{\mathrm{noise}}(\rho) - i[H_{\mathrm{eff}}(t), \rho] + \sum_\alpha \mathcal{D}[\tilde{L}_\alpha(t)](\rho), \qquad \tilde{L}_\alpha(t) = c_\alpha(t)^T r + \tilde{\beta}_\alpha(t), \quad c_\alpha(t) \in \mathbb{C}^{2n}.$$

**Lemma 1 (Exact Drift–Diffusion Form and Complete-Positivity Condition).**
*In the Heisenberg picture, the first-moment vector $d(t)$ and covariance matrix $V(t)$ of the $n$ storage modes evolve according to*
$$\dot{d}(t) = A(t) d(t) + u(t), \qquad \dot{V}(t) = A(t) V(t) + V(t) A(t)^T + D(t),$$
*where $u(t) \in \mathbb{R}^{2n}$ is independent of the input state, and*
$$A(t) = -\tfrac{\mu}{2} I_{2n} + A_c(t), \qquad D(t) = \sigma I_{2n} + D_c(t).$$
*Setting $\Gamma_c(t) := A_c(t)\Omega_{PC} + \Omega_{PC} A_c(t)^T$ (a real skew-symmetric matrix), the controller generator $(A_c(t), D_c(t))$ satisfies the exact GKLS complete-positivity condition*
$$D_c(t) + i\Gamma_c(t) \ge 0 \qquad \text{and} \qquad D_c(t) - i\Gamma_c(t) \ge 0.$$

*Proof.* For $\mathcal{L}_c^\dagger(O) = i[H_{\mathrm{eff}}, O] + \frac{1}{2}\sum_\alpha (\tilde{L}_\alpha^\dagger[O, \tilde{L}_\alpha] + [\tilde{L}_\alpha^\dagger, O]\tilde{L}_\alpha)$ applied to $O = r_a$, using $[r_a, r_b] = i(\Omega_{PC})_{ab}$:
- $i[\frac{1}{2} r^T G r, r_a] = (\Omega_{PC} G r)_a$.
- Define the Hermitian positive semidefinite matrix $M := \sum_\alpha c_\alpha^* c_\alpha^T = M_R + i M_I \ge 0$, with $M_R = M_R^T \ge 0$ and $M_I = -M_I^T$. Then
  $$\tfrac{1}{2}\sum_\alpha \big(\tilde{L}_\alpha^\dagger [r_a, \tilde{L}_\alpha] + [\tilde{L}_\alpha^\dagger, r_a]\tilde{L}_\alpha\big) = \frac{i}{2}\sum_b \big(\Omega_{PC}(M^T - M)\big)_{ab} r_b + \text{const} = (\Omega_{PC} M_I r)_a + \text{const},$$
  so $A_c = \Omega_{PC}(G + M_I)$.
- For the quadratic term, $\mathcal{L}_c^\dagger(r_a r_b) - \mathcal{L}_c^\dagger(r_a) r_b - r_a \mathcal{L}_c^\dagger(r_b) = \sum_\alpha [\tilde{L}_\alpha^\dagger, r_a][r_b, \tilde{L}_\alpha] = (\Omega_{PC} M \Omega_{PC}^T)_{ab}$. Symmetrizing $\{r_a, r_b\}$ gives $D_c = 2\Omega_{PC} M_R \Omega_{PC}^T$.
- Because $\Omega_{PC}^T = -\Omega_{PC}$, $G^T = G$, and $M_I^T = -M_I$, we compute
  $$\Gamma_c = A_c \Omega_{PC} + \Omega_{PC} A_c^T = \Omega_{PC} G \Omega_{PC} + \Omega_{PC} M_I \Omega_{PC} - \Omega_{PC} G \Omega_{PC} + \Omega_{PC} M_I \Omega_{PC} = 2\Omega_{PC} M_I \Omega_{PC} = -2\Omega_{PC} M_I \Omega_{PC}^T.$$
- Hence $D_c - i\Gamma_c = 2\Omega_{PC}(M_R + i M_I)\Omega_{PC}^T = 2\Omega_{PC} M \Omega_{PC}^T \ge 0$, and taking the complex conjugate gives $D_c + i\Gamma_c = 2\Omega_{PC} M^* \Omega_{PC}^T \ge 0$.
- For $\mathcal{L}_{\mathrm{noise}}$, $a_j = (q_j + i p_j)/\sqrt{2}$ gives $A_{\mathrm{loss}} = -\frac{1}{2} I_2$, $D_{\mathrm{loss}} = I_2$, while $a_j^\dagger = (q_j - i p_j)/\sqrt{2}$ gives $A_{\mathrm{amp}} = +\frac{1}{2} I_2$, $D_{\mathrm{amp}} = I_2$. Combining $\gamma_- \mathcal{D}[a_j] + \gamma_+ \mathcal{D}[a_j^\dagger]$ yields $A_{\mathrm{noise}} = -\frac{\mu}{2} I_{2n}$ and $D_{\mathrm{noise}} = \sigma I_{2n}$. $\square$

Let $\Psi(t, s) \in \mathbb{R}^{2n \times 2n}$ ($0 \le s \le t$) be the state-transition matrix of $\dot{z} = A(s) z$, satisfying
$$\frac{\partial}{\partial t}\Psi(t, s) = A(t)\Psi(t, s), \qquad \frac{\partial}{\partial s}\Psi(t, s) = -\Psi(t, s) A(s), \qquad \Psi(s, s) = I_{2n}.$$
Setting $X_{\mathrm{tot}}(t) := \Psi(t, 0)$ and $Y_{\mathrm{tot}}(t) := \int_0^t \Psi(t, s) D(s) \Psi(t, s)^T\,ds$, the full $n$-mode evolution maps $V(0) \mapsto X_{\mathrm{tot}}(t) V(0) X_{\mathrm{tot}}(t)^T + Y_{\mathrm{tot}}(t)$. Let $P = \begin{pmatrix} I_{2k} & 0 \end{pmatrix} \in \mathbb{R}^{2k \times 2n}$ project onto the $k$ plant modes. Initializing $V(0) = V_P \oplus V_C(0)$ and tracing out $C$ produces the reduced $k$-mode Gaussian channel $\Phi_t$ with parameters $(X(t), Y(t), \delta(t))$:
$$X(t) = P X_{\mathrm{tot}}(t) P^T, \qquad Y(t) = P\Big( X_{\mathrm{tot}}(t)\big(0_P \oplus V_C(0)\big) X_{\mathrm{tot}}(t)^T + Y_{\mathrm{tot}}(t) \Big) P^T,$$
and Weyl-operator Heisenberg action $\Phi_t^\dagger(W_k(\xi)) = e^{i \xi^T \delta(t)} W_k(X(t)^T \xi) e^{-\frac{1}{4}\xi^T Y(t)\xi}$, where $W_k(\xi) = \exp(i \xi^T r_P)$ [Heinosaari–Holevo–Wolf 2010; Holevo–Werner 2001]. Since the displacement $\delta(t)$ corresponds to a final unitary Weyl displacement $\mathcal{D}_{\delta(t)}$ (which can be absorbed into $\mathcal{M}_t$ or $\mathcal{U}_{S_t}$), we set $\delta(t) = 0$ without loss of generality in the covariance proofs below.

---

## 3. Proof of Theorem 1: Sandwich LMI via SDP Duality and Backward Interpolation

Fix $t > 0$ and abbreviate $X = X(t)$, $Y = Y(t)$, $\eta_0 = \eta_0(t) > 0$, and $y_0 = y_0(t) > 0$.

**Proposition 1 (Exact Sandwich LMI).**
*There exist real symmetric matrices $B, Y_a, Y_b \in \mathrm{Sym}_{2k}(\mathbb{R})$ and a real skew-symmetric matrix $C \in \mathrm{Skew}_{2k}(\mathbb{R})$ satisfying:*
$$\begin{aligned}
Y &= Y_a + y_0 B + Y_b, && \text{(P0)} \\
B + i C &\ge 0, && \text{(P1)} \\
Y_a + i\Omega_P - i C &\ge 0, && \text{(P2)} \\
Y_b + i\eta_0 C - i X \Omega_P X^T &\ge 0. && \text{(P3)}
\end{aligned}$$

*Proof.* Consider the finite-dimensional semidefinite program:
$$\tau^* := \inf \Big\{ \tau \in \mathbb{R} \;:\; B, Y_a \in \mathrm{Sym}_{2k}(\mathbb{R}),\; C \in \mathrm{Skew}_{2k}(\mathbb{R}),\; B + iC \ge 0,\; Y_a + i\Omega_P - iC \ge 0,\; (Y + \tau I_{2k} - Y_a - y_0 B) + i\eta_0 C - i X\Omega_P X^T \ge 0 \Big\}.$$

**Step 1 (Slater strict feasibility and strong duality).**
- *Primal strict feasibility:* Taking $B = I_{2k}$, $C = 0$, $Y_a = 2 I_{2k}$ yields $B + iC = I_{2k} > 0$ and $Y_a + i\Omega_P = 2 I_{2k} + i\Omega_P > 0$; choosing $\tau > 0$ sufficiently large makes the third matrix strictly positive definite.
- *Dual derivation and strict feasibility:* For any real symmetric $R, A$ and real skew-symmetric $S, K$, the Hermitian trace inner product obeys $\operatorname{Tr}[(R + iS)(A + iK)] = \operatorname{Tr}(R A) - \operatorname{Tr}(S K) \in \mathbb{R}$ (since $\operatorname{Tr}(RK) = \operatorname{Tr}(SA) = 0$). Introducing Hermitian PSD multipliers $P_r = R_r + i S_r \ge 0$ ($r = 1,2,3$, $R_r \in \mathrm{Sym}_{2k}$, $S_r \in \mathrm{Skew}_{2k}$) for the three constraints gives
$$\begin{aligned}
&\operatorname{Tr}\big(P_1(B + iC)\big) + \operatorname{Tr}\big(P_2(Y_a + i\Omega_P - iC)\big) + \operatorname{Tr}\big(P_3(Y + \tau I - Y_a - y_0 B + i\eta_0 C - i X\Omega_P X^T)\big) \\
&= \tau \operatorname{Tr}(R_3) + \operatorname{Tr}(R_3 Y) - \operatorname{Tr}(S_2 \Omega_P) + \operatorname{Tr}(S_3 X\Omega_P X^T) \\
&\quad + \operatorname{Tr}\big((R_2 - R_3) Y_a\big) + \operatorname{Tr}\big((R_1 - y_0 R_3) B\big) + \operatorname{Tr}\big((-S_1 + S_2 - \eta_0 S_3) C\big).
\end{aligned}$$
Vanishing of the coefficients of the free variables $(Y_a, B, C)$ and normalization $\operatorname{Tr}(R_3) = 1$ give $R_2 = R_3 =: R$, $R_1 = y_0 R$, and $S_1 = S_2 - \eta_0 S_3$. Thus the Lagrange dual is
$$-\tau^* = \inf \Big\{ F(R, S_2, S_3) \;:\; \operatorname{Tr}(R) = 1,\; R + i S_2 \ge 0,\; R + i S_3 \ge 0,\; y_0 R + i(S_2 - \eta_0 S_3) \ge 0 \Big\},$$
where
$$F(R, S_2, S_3) := \operatorname{Tr}(R Y) - \operatorname{Tr}(S_2 \Omega_P) + \operatorname{Tr}(S_3 X\Omega_P X^T).$$
Because $y_0 > 0$, taking $R = \frac{1}{2k} I_{2k}$, $S_2 = S_3 = 0$ yields $P_1 = \frac{y_0}{2k} I_{2k} > 0$ and $P_2 = P_3 = \frac{1}{2k} I_{2k} > 0$, so the dual is also strictly feasible. By Slater's theorem for finite-dimensional SDPs, strong duality holds with zero duality gap, and **both primal and dual optima are attained**. Hence Proposition 1 holds (with $\tau^* \le 0$, absorbing $-\tau^* I_{2k} \ge 0$ into $Y_b := Y - Y_a - y_0 B$) if and only if $F(R, S_2, S_3) \ge 0$ for every dual-feasible triple $(R, S_2, S_3)$.

**Step 2 (Proof that $F(R, S_2, S_3) \ge 0$ for every dual-feasible triple).**
Fix any dual-feasible $(R, S_2, S_3)$ and lift them by zero padding to the full $n$-mode space $PC$:
$$\hat{R} := P^T R P, \qquad \hat{S}_2 := P^T S_2 P, \qquad \hat{S}_3 := P^T S_3 P.$$
Because $P$ is real, the lifted matrices preserve all three PSD dual inequalities:
$$\hat{R} + i\hat{S}_2 \ge 0, \qquad \hat{R} + i\hat{S}_3 \ge 0, \qquad y_0 \hat{R} + i(\hat{S}_2 - \eta_0 \hat{S}_3) \ge 0.$$

*Eliminating the initial controller state:* Since $V_C(0) + i\Omega_C \ge 0$, the Hermitian matrix $M_C := X_{\mathrm{tot}}(t)\big((0_P \oplus V_C(0)) + i(0_P \oplus \Omega_C)\big)X_{\mathrm{tot}}(t)^T$ is positive semidefinite. Pairing it with $\hat{R} + i\hat{S}_3 \ge 0$ yields
$$0 \le \operatorname{Tr}\big((\hat{R} + i\hat{S}_3) M_C\big) = \operatorname{Tr}\!\big(\hat{R}\, X_{\mathrm{tot}}(t)(0_P \oplus V_C(0)) X_{\mathrm{tot}}(t)^T\big) - \operatorname{Tr}\!\big(\hat{S}_3\, X_{\mathrm{tot}}(t)(0_P \oplus \Omega_C) X_{\mathrm{tot}}(t)^T\big).$$
Using $\operatorname{Tr}(S_3 X\Omega_P X^T) = \operatorname{Tr}(\hat{S}_3 X_{\mathrm{tot}}(t)(\Omega_P \oplus 0_C) X_{\mathrm{tot}}(t)^T)$ and $(0_P \oplus \Omega_C) + (\Omega_P \oplus 0_C) = \Omega_{PC}$, we obtain
$$F(R, S_2, S_3) \ge \operatorname{Tr}\!\big(\hat{R}\, Y_{\mathrm{tot}}(t)\big) - \operatorname{Tr}(\hat{S}_2 \Omega_{PC}) + \operatorname{Tr}\!\big(\hat{S}_3\, X_{\mathrm{tot}}(t)\Omega_{PC} X_{\mathrm{tot}}(t)^T\big). \tag{1}$$

*Continuous-time convex interpolation:* Define the scalar function $h(s) := \int_0^s e^{-\mu(s-u)}\,du = \int_0^s e^{-\mu v}\,dv$ on $[0, t]$. Note that $h(0) = 0$, $h$ is strictly increasing with $h(t) = y_0/\sigma > 0$, and $h$ satisfies the exact ODE
$$\dot{h}(s) + \mu h(s) = 1, \qquad 1 - \mu h(t) = e^{-\mu t} = \eta_0 \qquad (\forall \mu \in \mathbb{R}).$$
Define the convex weight $\alpha(s) := h(s)/h(t) \in [0, 1]$ and the interpolated skew-symmetric matrix
$$\hat{S}(s) := \alpha(s)\hat{S}_2 + \big(1 - \alpha(s)\big)\hat{S}_3, \qquad s \in [0, t].$$
Clearly $\hat{S}(0) = \hat{S}_3$, $\hat{S}(t) = \hat{S}_2$, and by convexity of the PSD cone,
$$\hat{R} + i\hat{S}(s) = \alpha(s)(\hat{R} + i\hat{S}_2) + \big(1 - \alpha(s)\big)(\hat{R} + i\hat{S}_3) \ge 0 \qquad \forall s \in [0, t]. \tag{2}$$
Moreover, $\hat{S}(s)$ satisfies the exact linear identity
$$\dot{\hat{S}}(s) + \mu \hat{S}(s) = \frac{1}{h(t)} \hat{S}_2 + \left(\mu - \frac{1}{h(t)}\right)\hat{S}_3 = \frac{\sigma}{y_0}\big(\hat{S}_2 - \eta_0 \hat{S}_3\big). \tag{3}$$

Now consider the scalar function $g(s) := \operatorname{Tr}\!\big(\hat{S}(s)\,\Psi(t, s)\Omega_{PC}\Psi(t, s)^T\big)$ on $[0, t]$, which satisfies $g(t) = \operatorname{Tr}(\hat{S}_2 \Omega_{PC})$ and $g(0) = \operatorname{Tr}(\hat{S}_3 X_{\mathrm{tot}}(t)\Omega_{PC} X_{\mathrm{tot}}(t)^T)$. Using $\partial_s \Psi(t, s) = -\Psi(t, s) A(s)$ and $A(s)\Omega_{PC} + \Omega_{PC} A(s)^T = -\mu \Omega_{PC} + \Gamma_c(s)$, we compute
$$\frac{\partial}{\partial s}\Big(\Psi(t, s)\Omega_{PC}\Psi(t, s)^T\Big) = \Psi(t, s)\big(\mu \Omega_{PC} - \Gamma_c(s)\big)\Psi(t, s)^T,$$
and therefore
$$g'(s) = \operatorname{Tr}\!\Big(\big(\dot{\hat{S}}(s) + \mu\hat{S}(s)\big)\,\Psi(t, s)\Omega_{PC}\Psi(t, s)^T\Big) - \operatorname{Tr}\!\Big(\hat{S}(s)\,\Psi(t, s)\Gamma_c(s)\Psi(t, s)^T\Big).$$
Integrating from $0$ to $t$ gives $-\operatorname{Tr}(\hat{S}_2 \Omega_{PC}) + \operatorname{Tr}(\hat{S}_3 X_{\mathrm{tot}}(t)\Omega_{PC} X_{\mathrm{tot}}(t)^T) = -\int_0^t g'(s)\,ds$. Combining this with (1), $Y_{\mathrm{tot}}(t) = \int_0^t \Psi(t,s)(\sigma I_{2n} + D_c(s))\Psi(t,s)^T\,ds$, (3), and trace cyclicity yields
$$\begin{aligned}
F(R, S_2, S_3) \ge \int_0^t \Bigg\{ &\frac{\sigma}{y_0} \operatorname{Tr}\!\Big[ \Psi(t,s)^T \big(y_0\hat{R} + i(\hat{S}_2 - \eta_0\hat{S}_3)\big)\Psi(t,s) \cdot \big(I_{2n} + i\Omega_{PC}\big) \Big] \\
&+ \operatorname{Tr}\!\Big[ \Psi(t,s)^T \big(\hat{R} + i\hat{S}(s)\big)\Psi(t,s) \cdot \big(D_c(s) - i\Gamma_c(s)\big) \Big] \Bigg\} ds.
\end{aligned}$$
In the first trace, both factors are Hermitian PSD (by the third dual constraint and $I_{2n} + i\Omega_{PC} \ge 0$), and $\sigma/y_0 > 0$. In the second trace, both factors are Hermitian PSD by (2) and Lemma 1 ($D_c(s) - i\Gamma_c(s) \ge 0$). Since the trace of a product of two Hermitian PSD matrices is nonnegative, the integrand is pointwise nonnegative on $[0, t]$, proving $F(R, S_2, S_3) \ge 0$. $\square$

---

## 4. Exact Operator-Level Hybrid Factorization (Completion of Theorem 1)

We now construct explicit CPTP Gaussian maps $(\mathcal{N}_t, \mathcal{M}_t)$ and $0 \le p \le k$ directly from any exact solution $(B, C, Y_a, Y_b)$ of Proposition 1, without any limit or perturbation even when $B$ or $C$ is singular.

1. **Kernel inclusion $\ker(B) \subseteq \ker(C)$.** If $B v = 0$ ($v \in \mathbb{R}^{2k}$), then for every $w \in \mathbb{R}^{2k}$ and $\varepsilon \in \mathbb{R}$,
   $$0 \le (v + i\varepsilon w)^\dagger (B + iC)(v + i\varepsilon w) = \varepsilon^2 w^T B w - 2\varepsilon v^T C w,$$
   which forces $v^T C w = 0$ for all $w$, hence $C v = 0$. Therefore $\mathrm{range}(C) \subseteq \mathrm{range}(B)$.

2. **Real Schur extraction of the quantum block.** Let $r = \operatorname{rank}(B)$ and write $B = U D U^T$ with $U \in \mathbb{R}^{2k \times r}$ isometric ($U^T U = I_r$) and $D > 0$ diagonal. Set $B_r^{1/2} := U D^{1/2}$ and $B_r^{+/2} := D^{-1/2} U^T$. Because $\mathrm{range}(C) \subseteq \mathrm{range}(B)$, we have $C = B_r^{1/2} \tilde{C} (B_r^{1/2})^T$, where $\tilde{C} := B_r^{+/2} C (B_r^{+/2})^T \in \mathrm{Skew}_r(\mathbb{R})$, and (P1) is equivalent to $I_r + i\tilde{C} \ge 0$. By the real Schur decomposition of real skew-symmetric matrices, there exists $Q \in O(r)$ such that
   $$\tilde{C} = Q \left( \left(\bigoplus_{j=1}^p \lambda_j \Omega_1\right) \oplus 0_{r-2p} \right) Q^T, \qquad 0 < \lambda_j \le 1,$$
   where $2p = \operatorname{rank}(C) \le 2k$ (hence $0 \le p \le k$). Define $X_2^{(q)} \in \mathbb{R}^{2k \times 2p}$ by
   $$X_2^{(q)} := B_r^{1/2} Q \begin{pmatrix} \bigoplus_{j=1}^p \sqrt{\lambda_j} I_2 \\ 0_{(r-2p) \times 2p} \end{pmatrix}.$$
   Then $X_2^{(q)}$ has full column rank $2p$, its column space equals $\mathrm{range}(C)$, and it satisfies:
   $$X_2^{(q)} \Omega_p (X_2^{(q)})^T = C, \qquad E := B - X_2^{(q)} (X_2^{(q)})^T = B_r^{1/2} Q \left(\left(\bigoplus_{j=1}^p (1-\lambda_j) I_2\right) \oplus I_{r-2p}\right) Q^T (B_r^{1/2})^T \ge 0.$$

3. **Complementary classical block and invertible intertwining matrix $W$.** Choose $X_2^{(c)} \in \mathbb{R}^{2k \times (2k-2p)}$ whose columns form an orthonormal basis of $\mathrm{range}(C)^\perp$. Since $\eta_0 > 0$, the $2k \times 2k$ matrix
   $$W := \begin{pmatrix} \sqrt{\eta_0}\, X_2^{(q)} & X_2^{(c)} \end{pmatrix} \in \mathrm{GL}(2k, \mathbb{R})$$
   is strictly invertible and satisfies $W (\Omega_p \oplus 0_{2k-2p}) W^T = \eta_0 C$. Now define:
   $$X_2 := \begin{pmatrix} X_2^{(q)} & X_2^{(c)} \end{pmatrix}, \qquad Y_2 := Y_a + y_0 E, \qquad X_1 := W^{-1} X, \qquad Y_1 := W^{-1} Y_b W^{-T}.$$

4. **Exact CPTP verification and operator-level composition.**
   - *Encoder $\mathcal{N}_t$ (quantum $k$-mode $\to$ $p$ quantum modes + $r_c := 2k - 2p$ classical reals):* By (P3),
     $$Y_1 + i(\Omega_p \oplus 0_{r_c}) - i X_1 \Omega_P X_1^T = W^{-1}\big(Y_b + i\eta_0 C - i X\Omega_P X^T\big)W^{-T} \ge 0.$$
     By the CCR Bochner / Gaussian channel theorem [Heinosaari–Holevo–Wolf 2010; Holevo–Werner 2001], there is a unique normal completely positive unital map $\mathcal{N}_t^\dagger : \mathcal{B}(\mathcal{H}_Q) \otimes L^\infty(\mathbb{R}^{r_c}) \to \mathcal{B}(\mathcal{H}_P)$ (predual CPTP $\mathcal{N}_t$) satisfying
     $$\mathcal{N}_t^\dagger\!\big(W_p(\zeta_q) \otimes e^{i\zeta_c^T z}\big) = W_k\!\big(X_1^T \zeta\big) \exp\!\left(-\tfrac{1}{4}\zeta^T Y_1 \zeta\right), \qquad \zeta = (\zeta_q, \zeta_c) \in \mathbb{R}^{2p+r_c}.$$
   - *Decoder $\mathcal{M}_t$ ($p$ quantum modes + $r_c$ classical reals $\to$ $k$ quantum modes):* By (P2) and $y_0 E \ge 0$,
     $$Y_2 + i\Omega_P - i X_2^{(q)} \Omega_p (X_2^{(q)})^T = Y_a + y_0 E + i\Omega_P - i C \ge 0.$$
     Thus $(X_2^{(q)}, Y_2)$ defines a $p$-to-$k$-mode Gaussian CPTP channel $\mathcal{M}_t^{(q)}$, and defining $\mathcal{M}_t^\dagger(W_k(\xi)) := e^{i\xi^T \delta(t)} W_p((X_2^{(q)})^T\xi) \otimes e^{i((X_2^{(c)})^T\xi)^T z} e^{-\frac{1}{4}\xi^T Y_2 \xi}$ implements $\mathcal{M}_t^{(q)}$ followed by the classical-feedforward unitary Weyl displacement $\mathcal{D}_{X_2^{(c)} z + \delta(t)}$.
   - *Composition on every Weyl operator $W_k(\xi)$ ($\xi \in \mathbb{R}^{2k}$):*
     $$\begin{aligned}
     &\Big(\mathcal{N}_t^\dagger \circ (\mathcal{E}_{\mathrm{direct}, t}^{\otimes p} \otimes \mathrm{id}_{\mathrm{cl}}^{\otimes r_c})^\dagger \circ \mathcal{M}_t^\dagger\Big)\big(W_k(\xi)\big) \\
     &= e^{i\xi^T \delta(t)} \mathcal{N}_t^\dagger\!\Big( W_p\big(\sqrt{\eta_0}(X_2^{(q)})^T\xi\big) \otimes e^{i((X_2^{(c)})^T\xi)^T z} \Big) \exp\!\left(-\tfrac{1}{4}\xi^T \big(Y_2 + y_0 X_2^{(q)}(X_2^{(q)})^T\big)\xi\right) \\
     &= e^{i\xi^T \delta(t)} W_k\big(X_1^T W^T \xi\big) \exp\!\left(-\tfrac{1}{4}\xi^T \big(Y_2 + y_0 X_2^{(q)}(X_2^{(q)})^T + W Y_1 W^T\big)\xi\right) \\
     &= e^{i\xi^T \delta(t)} W_k(X^T \xi) \exp\!\left(-\tfrac{1}{4}\xi^T Y \xi\right) = \Phi_t^\dagger\big(W_k(\xi)\big),
     \end{aligned}$$
     because $W X_1 = X$ and $Y_2 + y_0 X_2^{(q)}(X_2^{(q)})^T + W Y_1 W^T = Y_a + y_0(E + X_2^{(q)}(X_2^{(q)})^T) + Y_b = Y_a + y_0 B + Y_b = Y$. Since $\operatorname{span}\{W_k(\xi)\}$ is weak*-dense in $\mathcal{B}(\mathcal{H}_P)$, taking preduals establishes the operator identity
     $$\Phi_t = \mathcal{M}_t \circ \Big( \mathcal{E}_{\mathrm{direct}, t}^{\otimes p} \otimes \mathrm{id}_{\mathrm{cl}}^{\otimes (2k - 2p)} \Big) \circ \mathcal{N}_t$$
     on all of $\mathcal{T}_1(\mathcal{H}_P)$.

5. **Entanglement-breaking case ($y_0 \ge 1 + \eta_0$).** When $y_0 \ge 1 + \eta_0$, the dual constraint $y_0 R + i(S_2 - \eta_0 S_3) \ge 0$ is redundant: from $R + i S_2 \ge 0$ and $R - i S_3 \ge 0$, taking $1 \cdot (R + i S_2) + \eta_0 (R - i S_3) = (1 + \eta_0) R + i(S_2 - \eta_0 S_3) \ge 0$ already implies $y_0 R + i(S_2 - \eta_0 S_3) \ge 0$. Dropping the primal variable $(B, C)$ (setting $B = 0, C = 0$, hence $p = 0$) leaves the exact same dual feasible set! Thus Proposition 1 admits a solution with $B = 0, C = 0$ ($Y = Y_a + Y_b$, $Y_a + i\Omega_P \ge 0$, $Y_b - i X\Omega_P X^T \ge 0$), which is Holevo's necessary and sufficient condition for $\Phi_t$ to be entanglement-breaking [Holevo 2008]. $\square$

---

## 5. Proof of Theorem 2: Direct Closed-Form Unitary-Left Factorization

Assume $\mu = \gamma > 0$, $\sigma = \gamma \nu$ ($\nu = 2\bar{n}+1 \ge 1$), and suppose the controller generator satisfies $D_c(s) \pm i\nu \Gamma_c(s) \ge 0$ for all $s \in [0, t]$ (which holds automatically for *every* SLH network when $\nu = 1$, i.e., pure loss, and for every purely Hamiltonian or $\nu_{\mathrm{field}} \ge \nu$ network when $\nu > 1$).

Define $W(s) \in \mathrm{Sym}_{2n}(\mathbb{R})$ as the unique solution of the linear Lyapunov ODE
$$\dot{W}(s) = A(s) W(s) + W(s) A(s)^T + \gamma\nu I_{2n} + (1 - e^{-\gamma s}) D_c(s), \qquad W(0) = 0.$$
Introduce the two Hermitian matrices
$$M(s) := Y_{\mathrm{tot}}(s) - W(s) + i e^{-\gamma s}\Omega_{PC} - i X_{\mathrm{tot}}(s)\Omega_{PC} X_{\mathrm{tot}}(s)^T, \qquad N(s) := W(s) - i \nu(1 - e^{-\gamma s})\Omega_{PC}.$$
Applying the Lyapunov differential operator $\mathcal{D}_A(Z) := \dot{Z} - A Z - Z A^T$ (noting $\mathcal{D}_A(X_{\mathrm{tot}}\Omega_{PC} X_{\mathrm{tot}}^T) = 0$ and $\mathcal{D}_A(\Omega_{PC}) = -A\Omega_{PC} - \Omega_{PC} A^T = \gamma\Omega_{PC} - \Gamma_c$):
$$\mathcal{D}_A(M)(s) = (\gamma\nu I + D_c) - \big(\gamma\nu I + (1 - e^{-\gamma s})D_c\big) - i\gamma e^{-\gamma s}\Omega_{PC} + i e^{-\gamma s}(\gamma\Omega_{PC} - \Gamma_c) = e^{-\gamma s}\big(D_c(s) - i\Gamma_c(s)\big) \ge 0,$$
$$\mathcal{D}_A(N)(s) = \gamma\nu I + (1 - e^{-\gamma s})D_c - i\gamma\nu e^{-\gamma s}\Omega_{PC} - i\nu(1 - e^{-\gamma s})(\gamma\Omega_{PC} - \Gamma_c) = \gamma\nu(I - i\Omega_{PC}) + (1 - e^{-\gamma s})\big(D_c(s) + i\nu\Gamma_c(s)\big) \ge 0.$$
Since $M(0) = 0$ and $N(0) = 0$, variation of parameters gives $M(t) \ge 0$ and $N(t) \ge 0$.

Now set $\Delta_{\mathrm{tot}}(t) := W(t)/y_0(t)$, where $y_0(t) = (1 - e^{-\gamma t})\nu > 0$. From $N(t) \ge 0$, $\Delta_{\mathrm{tot}}(t) \ge i\Omega_{PC}$, so its plant principal submatrix $\Delta_P(t) := P\Delta_{\mathrm{tot}}(t) P^T$ satisfies $\Delta_P(t) \ge i\Omega_P$ (hence $\Delta_P(t) > 0$). By Williamson's theorem, there exists a symplectic matrix $S_t \in \mathrm{Sp}(2k, \mathbb{R})$ such that $\Delta_P(t) \ge S_t S_t^T$. Next, from $V_C(0) \ge i\Omega_C$ we have $0_P \oplus V_C(0) \ge i\Omega_{PC} - i(\Omega_P \oplus 0_C)$. Conjugating by $X_{\mathrm{tot}}(t)$, adding $M(t) \ge 0$ (which cancels $i X_{\mathrm{tot}}\Omega_{PC} X_{\mathrm{tot}}^T$), projecting with $P(\cdot)P^T$, and using $\Delta_P(t) \ge S_t S_t^T$ yields
$$Y(t) - y_0(t) S_t S_t^T + i\eta_0(t)\Omega_P - i X(t)\Omega_P X(t)^T \ge 0.$$
Setting $X_{\mathcal{N}} := \eta_0(t)^{-1/2} S_t^{-1} X(t)$ and $Y_{\mathcal{N}} := \eta_0(t)^{-1} S_t^{-1}(Y(t) - y_0(t) S_t S_t^T) S_t^{-T}$, conjugating by $\eta_0(t)^{-1/2} S_t^{-1}$ (using $S_t^{-1}\Omega_P S_t^{-T} = \Omega_P$) gives $Y_{\mathcal{N}} + i\Omega_P - i X_{\mathcal{N}} \Omega_P X_{\mathcal{N}}^T \ge 0$. Thus $\mathcal{N}_t = (X_{\mathcal{N}}, Y_{\mathcal{N}})$ is a valid $k$-mode Gaussian CPTP channel, and $\Phi_t = \mathcal{U}_{S_t} \circ \mathcal{E}_{\mathrm{direct}, t}^{\otimes k} \circ \mathcal{N}_t$ (absorbing $\delta(t)$ into $\mathcal{U}_{S_t}$). $\square$

---

## 6. Proof of Theorem 3 and Corollary 1

### Proof of Theorem 3 (Partial-Transpose Bound & Entanglement Degradation)
Let $\mu_0(t) := \min\big(\frac{y_0(t)}{1 + \eta_0(t)}, 1\big) \in (0, 1]$. Consider the scalar function
$$b(s) := \min\!\big(y_0(s) - \mu_0(t)\,\eta_0(s),\; 1\big), \qquad s \in [0, t].$$
Let $f(s) := y_0(s) - \mu_0(t)\,\eta_0(s)$. Since $\dot{y}_0 + \mu y_0 = \sigma$ and $\dot{\eta}_0 + \mu \eta_0 = 0$, we have
$$\dot{f}(s) + \mu f(s) = \sigma \qquad \text{and} \qquad \dot{f}(s) = \big(\sigma + \mu \mu_0(t)\big) e^{-\mu s} \ge 0$$
(because $\sigma \ge |\mu|$ and $\mu_0(t) \in (0, 1]$ imply $\sigma + \mu \mu_0(t) \ge \sigma - |\mu| \ge 0$). Thus $f$ is nondecreasing from $f(0) = -\mu_0(t) \in [-1, 0)$ to $f(t) = y_0(t) - \mu_0(t)\eta_0(t)$. Notice:
- If $y_0(t) \le 1 + \eta_0(t)$, then $\mu_0(t) = \frac{y_0(t)}{1+\eta_0(t)}$, so $f(t) = y_0(t) - \frac{y_0(t)\eta_0(t)}{1+\eta_0(t)} = \frac{y_0(t)}{1+\eta_0(t)} = \mu_0(t) \le 1$, hence $b(t) = \mu_0(t)$.
- If $y_0(t) > 1 + \eta_0(t)$, then $\mu_0(t) = 1$, $f(t) = y_0(t) - \eta_0(t) > 1$, so $b(t) = 1 = \mu_0(t)$.

In both cases, $b(0) = -\mu_0(t)$, $b(t) = \mu_0(t)$, $b(s) \in [-1, 1]$ for all $s \in [0, t]$, and almost everywhere on $[0, t]$, $|\dot{b}(s) + \mu b(s)| \le \sigma$ (before any cap, $\dot{b}+\mu b = \sigma$; after the cap $b \equiv 1$, $|\dot{b}+\mu b| = |\mu| \le \sigma$).

Now let $V_{AB}(s)$ be the covariance matrix of $(\mathrm{id}_A \otimes \Lambda_{0 \to s})(\rho_{AP}(0) \otimes \rho_C(0))$ ($B = PC$), and define
$$H(s) := V_{AB}(s) - i\Big((-\mu_0(t)\Omega_A) \oplus b(s)\Omega_B\Big).$$
At $s = 0$, $H(0) = V_{AB}(0) + i\mu_0(t)(\Omega_A \oplus \Omega_B) \ge 0$ because $V_{AB}(0) \ge \pm i(\Omega_A \oplus \Omega_B)$ and $\mu_0(t) \in (0, 1]$. With $\tilde{A}(s) = 0_A \oplus A(s)$, the $(A,A)$ and off-diagonal blocks of $\dot{H} - \tilde{A}H - H\tilde{A}^T$ vanish identically, while the $(B, B)$ block equals
$$\big(\sigma I_{2n} - i(\dot{b}(s) + \mu b(s))\Omega_B\big) + \big(D_c(s) + i b(s)\Gamma_c(s)\big) \ge 0,$$
where the second term is PSD because $D_c(s) + i b(s)\Gamma_c(s) = \frac{1+b(s)}{2}(D_c + i\Gamma_c) + \frac{1-b(s)}{2}(D_c - i\Gamma_c) \ge 0$. By variation of parameters, $H(t) \ge 0$. Projecting onto $AP$ and applying partial transpose on $A$ ($\Omega_A \mapsto -\Omega_A$) gives
$$V_{AP}(t)^{T_A} \ge i\,\mu_0(t)\,(\Omega_A \oplus \Omega_P). \tag{4}$$

*Consequences:*
1. For $k = 1$, applying (4) to the Choi state $|\psi_r\rangle_{AP}$ as $r \to \infty$ (whose smallest partial-transpose symplectic eigenvalue is $\tilde{\nu}_{\min} = \min(\sqrt{\det Y}/(1+\det X), 1) = \sqrt{D[\Phi_t]}$ when $\det X > 0$ [Niset–Fiurášek–Cerf 2009], and $\Phi_t$ is entanglement-breaking with $D[\Phi_t] = 1$ when $\det X \le 0$ [Holevo 2008]) immediately yields $D[\Phi_t] \ge \mu_0(t)^2 = D[\mathcal{E}_{\mathrm{direct}, t}]$.
2. For arbitrary $k \ge 1$ and any bipartite Gaussian state $\rho_{AP}$, (4) implies every symplectic eigenvalue $\tilde{\nu}_j$ ($j=1,\dots,2k$) of $V_{AP}(t)^{T_A}$ satisfies $\tilde{\nu}_j \ge \mu_0(t)$. Moreover, $V_{AP}(t)^{T_A} + i(\Omega_A \oplus \Omega_P) = (V_{AP}(t) + i(\Omega_A \oplus \Omega_P))^{T_A} + 2i(\Omega_A \oplus 0_P)$ is a PSD matrix plus a Hermitian matrix with exactly $k$ negative eigenvalues, so by Weyl's inertia theorem at most $k$ symplectic eigenvalues satisfy $\tilde{\nu}_j < 1$; hence $E_N \le k \log_2(1/\mu_0(t))$. More generally, for *any* (possibly non-Gaussian) bipartite state $\rho_{AP}$, Theorem 1 together with monotonicity of logarithmic negativity under local CPTP maps and under tensoring with the separable/PPT classical channel $\mathrm{id}_{\mathrm{cl}}$ gives
   $$E_N\!\big((\mathrm{id}_A \otimes \Phi_t)(\rho_{AP})\big) \le E_N\!\big((\mathrm{id}_A \otimes \mathcal{E}_{\mathrm{direct}, t}^{\otimes p})(\tilde{\rho}_{AQ})\big) \le p \log_2 \frac{1}{\mu_0(t)} \le k \log_2 \frac{1}{\mu_0(t)},$$
   using the Holevo–Werner logarithmic-negativity channel bound $E_N((\mathrm{id} \otimes \mathcal{E}_{\mathrm{direct}, t}^{\otimes p})(\rho)) \le \log_2 \|(\mathcal{E}_{\mathrm{direct}, t}^{\otimes p})^T\|_\diamond = p \log_2(1/\mu_0(t))$ [Holevo–Werner 2001]. $\square$

### Proof of Corollary 1 (Quantum, Two-Way, and Secret-Key Capacities)
For two-way quantum capacity $Q_2$ and secret-key capacity $K$, classical forward/backward communication is free by definition, so Theorem 1 immediately yields $Q_2(\Phi_t) \le Q_2(\mathcal{E}_{\mathrm{direct}, t}^{\otimes p} \otimes \mathrm{id}_{\mathrm{cl}}^{\otimes r_c}) = Q_2(\mathcal{E}_{\mathrm{direct}, t}^{\otimes p}) \le Q_2(\mathcal{E}_{\mathrm{direct}, t}^{\otimes k})$, and identically for $K$.

For the **unassisted quantum capacity** $Q(\Phi_t)$, we give a self-contained finite-dimensional code-extraction proof eliminating the continuous classical register $\mathrm{id}_{\mathrm{cl}}^{\otimes r_c}$ without any infinite-dimensional entropy assumptions (following the strategy of [Barnum–Knill–Nielsen 2000]):

Let $R \ge 0$ be any achievable rate for $\Phi_t$: there exist finite-dimensional Hilbert spaces $\mathcal{H}_{M_n} \cong \mathbb{C}^{M_n}$ with $\liminf_{n\to\infty} \frac{1}{n}\log_2 M_n \ge R$ and CPTP codes $(E_n, D_n)$ with entanglement fidelity
$$1 - \epsilon_n := \langle \Phi_{M_n} | (\mathrm{id}_R \otimes D_n \circ \Phi_t^{\otimes n} \circ E_n)(|\Phi_{M_n}\rangle\langle\Phi_{M_n}|) | \Phi_{M_n}\rangle \xrightarrow{n \to \infty} 1.$$
By Theorem 1, letting $r_n := n(2k - 2p)$, the hybrid state $(\mathrm{id}_R \otimes \mathcal{N}_t^{\otimes n} \circ E_n)(|\Phi_{M_n}\rangle\langle\Phi_{M_n}|)$ on $\mathbb{C}^{M_n} \otimes \mathcal{H}_Q^{\otimes n}$ and classical register $Z \in \mathbb{R}^{r_n}$ disintegrates (via the Radon–Nikodym theorem on separable Hilbert spaces with respect to the marginal Borel probability measure $\mu_n$ on $\mathbb{R}^{r_n}$) into a measurable family of normalized density operators $z \mapsto \hat{\sigma}_{R Q^n}(z)$, and the decoder $D_n \circ \mathcal{M}_t^{\otimes n}$ acts on fiber $z$ as a CPTP map $\tilde{D}_{n,z} : \mathcal{T}_1(\mathcal{H}_Q^{\otimes n}) \to \mathcal{B}(\mathbb{C}^{M_n})$. Thus
$$1 - \epsilon_n = \int_{\mathbb{R}^{r_n}} F_e(z)\,d\mu_n(z), \qquad F_e(z) := \langle \Phi_{M_n} | (\mathrm{id}_R \otimes \tilde{D}_{n,z} \circ \mathcal{E}_{\mathrm{direct}, t}^{\otimes n p})(\hat{\sigma}_{R Q^n}(z)) | \Phi_{M_n}\rangle.$$
Hence there exists a deterministic $z^* \in \mathbb{R}^{r_n}$ with $F_e(z^*) \ge 1 - \epsilon_n$. Set $\rho_R := \operatorname{Tr}_{Q^n}[\hat{\sigma}_{R Q^n}(z^*)] \in \mathcal{D}(\mathbb{C}^{M_n})$. By data processing of trace distance under $\operatorname{Tr}_{M'}$ and Fuchs–van de Graaf for the pure state $|\Phi_{M_n}\rangle$:
$$\frac{1}{2}\left\|\rho_R - \frac{I_{M_n}}{M_n}\right\|_1 \le \sqrt{1 - F_e(z^*)} \le \sqrt{\epsilon_n}.$$
Diagonalize $\rho_R = \sum_{j=1}^{M_n} \lambda_j |e_j\rangle\langle e_j|$, and define $S := \{j : \lambda_j \ge \frac{1}{2 M_n}\}$ with projector $P_S = \sum_{j \in S} |e_j\rangle\langle e_j|$ onto $\mathcal{H}_S \cong \mathbb{C}^{|S|}$. Since $\frac{|S^c|}{2M_n} \le \sum_{j \notin S} |\lambda_j - \frac{1}{M_n}| \le 2\sqrt{\epsilon_n}$, we have $|S^c| \le 4\sqrt{\epsilon_n} M_n$, so $|S| \ge (1 - 4\sqrt{\epsilon_n}) M_n$. Define the exact CPTP encoder $\widehat{E}_n : \mathcal{B}(\mathcal{H}_S) \to \mathcal{T}_1(\mathcal{H}_Q^{\otimes n})$ and exact CPTP decoder $\widehat{D}_n : \mathcal{T}_1(\mathcal{H}_Q^{\otimes n}) \to \mathcal{B}(\mathcal{H}_S)$ by
$$\widehat{E}_n(\omega) := \operatorname{Tr}_R\!\Big[\big((\rho_R^{-1/2} P_S \omega^T P_S \rho_R^{-1/2}) \otimes I_{Q^n}\big) \hat{\sigma}_{R Q^n}(z^*)\Big], \qquad \widehat{D}_n(\tau) := P_S^* \tilde{D}_{n, z^*}(\tau) P_S^* + \operatorname{Tr}\big[(I - P_S^*)\tilde{D}_{n,z^*}(\tau)\big]\frac{P_S^*}{|S|}$$
(with transpose in the $\{|e_j\rangle\}$ basis and $|\Phi_{M_n}\rangle = M_n^{-1/2}\sum_j |e_j\rangle|e_j^*\rangle$). Then $\tilde{\sigma}_{R Q^n} := (\mathrm{id}_S \otimes \widehat{E}_n)(|\Phi_S\rangle\langle\Phi_S|) = (K \otimes I)\hat{\sigma}_{R Q^n}(z^*)(K^\dagger \otimes I)$ with $K = |S|^{-1/2} P_S \rho_R^{-1/2}$. Taking any purification $|\psi\rangle_{R Q^n E}$ of $\hat{\sigma}_{R Q^n}(z^*)$, the normalized purification $|\tilde{\psi}\rangle = (K \otimes I)|\psi\rangle$ satisfies
$$\||\tilde{\psi}\rangle - |\psi\rangle\|_2^2 = \sum_{j \notin S} \lambda_j + \sum_{j \in S}\left(\frac{1}{\sqrt{|S|}} - \sqrt{\lambda_j}\right)^2 \le \frac{|S^c|}{2M_n} + \sum_{j \in S}\left(\left|\frac{1}{|S|} - \frac{1}{M_n}\right| + \left|\frac{1}{M_n} - \lambda_j\right|\right) \le 8\sqrt{\epsilon_n},$$
giving $\frac{1}{2}\|\tilde{\sigma}_{R Q^n} - \hat{\sigma}_{R Q^n}(z^*)\|_1 \le 2\sqrt{2}\,\epsilon_n^{1/4}$. Also $\frac{1}{2}\||\Phi_S\rangle\langle\Phi_S| - |\Phi_{M_n}\rangle\langle\Phi_{M_n}|\|_1 = \sqrt{1 - |S|/M_n} \le 2\epsilon_n^{1/4}$. Hence the unassisted code $(\widehat{E}_n, \widehat{D}_n)$ over $\mathcal{E}_{\mathrm{direct}, t}^{\otimes n p}$ achieves entanglement fidelity
$$\widehat{F}_e \ge F_e(z^*) - (2\sqrt{2} + 2)\epsilon_n^{1/4} \ge 1 - \epsilon_n - (2\sqrt{2} + 2)\epsilon_n^{1/4} \xrightarrow{n\to\infty} 1$$
at asymptotic rate $\liminf_{n\to\infty} \frac{1}{n}\log_2 |S| = \liminf_{n\to\infty} \frac{1}{n}\log_2 M_n \ge R$. Therefore $R \le Q(\mathcal{E}_{\mathrm{direct}, t}^{\otimes p}) \le Q(\mathcal{E}_{\mathrm{direct}, t}^{\otimes k})$ (since $p \le k$ modes embed trivially into $k$ modes by tensoring with vacuum and tracing out $k-p$ modes). Taking the supremum over achievable rates $R$ proves $Q(\Phi_t) \le Q(\mathcal{E}_{\mathrm{direct}, t}^{\otimes k})$. $\square$

---

## 7. Remarks: Sharpness, EB Cooling, Squeezed Baths, and Necessity of Hypotheses

1. **Uniform squeezed-bath noise.** If every storage mode undergoes the same single-mode squeezed-bath Markovian Gaussian Lindblad channel $\mathcal{L}_j = \mathcal{U}_S \circ (\gamma_- \mathcal{D}[a_j] + \gamma_+ \mathcal{D}[a_j^\dagger]) \circ \mathcal{U}_S^\dagger$ for a fixed symplectic matrix $S \in \mathrm{Sp}(2, \mathbb{R})$, conjugating all $k+m$ modes by $S^{\otimes(k+m)}$ preserves the class of linear bosonic SLH networks and reduces immediately to Theorems 1–3.
2. **Sharpness and the EB cooling phenomenon.** Our sandwich factorization is sharp:
   - In the non-EB regime ($y_0 \le 1 + \eta_0$), for $k = 1$ the exact achievable boundary of $(\eta = \det X, y = \sqrt{\det Y})$ is $y_{\mathrm{sand}}(\eta) = y_0 + (\eta - \eta_0)$ for $\eta \ge \eta_0$ (achieved by pre-amplification) and $y_{\mathrm{sand}}(\eta) = \frac{\eta}{\eta_0} y_0 + (1 - \frac{\eta}{\eta_0})$ for $\eta \le \eta_0$ (achieved by post-attenuation).
   - In the EB regime ($y_0 > 1 + \eta_0$), a simple 2-stage $m = 0$ linear SLH protocol—applying $L_1 = \sqrt{\gamma} a^\dagger$ on $[0, t/2]$ and cold vacuum damping $L_2 = \sqrt{\gamma} a$ on $[t/2, t]$—yields the *same* transmissivity $\eta = e^{-\gamma t} = \eta_0$ with *strictly smaller* added noise $y = (\bar{n}+1)(1 - e^{-\gamma t} + \gamma t e^{-\gamma t}) < y_0$ whenever $\bar{n} > \frac{\gamma t}{e^{\gamma t} - 1 - \gamma t} > \frac{e^{-\gamma t}}{1 - e^{-\gamma t}} = \bar{n}_{\mathrm{EB}}$. Yet $y > 1 + \eta_0$, so the channel remains strictly entanglement-breaking ($p = 0$, $Q = 0$, $D = 1$). This demonstrates why the hybrid sandwich factorization of Theorem 1—rather than a naive $Y \ge y_0 I$ bound—is the exact characterization of linear SLH networks under thermal noise.
3. **Necessity of the uniform independent noise hypotheses.** Both physical exclusions in the PC-359 statement are sharp:
   - If a controller mode has lower loss rate $\gamma_C < \gamma_P$, a coherent beamsplitter swap $H = g(a_P^\dagger a_C + a_C^\dagger a_P)$ with $g t = \pi$ stores the plant state in the quieter controller mode for half the duration, strictly increasing $Q(\Phi_t)$ above $Q(\mathcal{E}_{\mathrm{direct}, t})$.
   - If the noise Lindblad operator acts collectively across modes (e.g., $L_{\mathrm{noise}} = \sqrt{\gamma/2}(a_1 + a_2)$), encoding into the antisymmetric dark mode $(a_1 - a_2)/\sqrt{2}$ yields a passive decoherence-free subsystem with $\Phi_t = \mathrm{id}$ [Yamamoto 2014].

---

## 8. Sources Used

All references below were opened and verified directly during this work:
- **PC-359 problem page:** OpenRSI Physics Commons, *PC-359: Active quantum error correction in linear field-mediated networks*, https://openrsi.foundation/openrsi-physics/#commons/p/PC-359
- **K. Jacobs (2013/2014):** *Twenty open problems in quantum control*, Problem 10, https://arxiv.org/abs/1304.0819
- **N. Yamamoto (2014):** *Coherent versus measurement feedback: Linear systems theory for quantum information*, Phys. Rev. X 4, 041029, https://arxiv.org/abs/1406.6466
- **R. G. Ahmed and G. Smith (2026):** *No-Go Theorem for Gaussian Quantum Repeaters from Fractional Extendibility*, Phys. Rev. Lett. 137, 170804, https://arxiv.org/abs/2606.05097
- **J. Niset, J. Fiurášek, and N. J. Cerf (2009):** *A No-Go Theorem for Gaussian Quantum Error Correction*, Phys. Rev. Lett. 102, 120501, https://arxiv.org/abs/0811.3128
- **J. Gough and M. R. James (2009):** *The Series Product and Its Application to Quantum Feedforward and Feedback Networks*, https://arxiv.org/abs/0707.0048
- **T. Heinosaari, A. S. Holevo, and M. M. Wolf (2010):** *The semigroup structure of Gaussian channels*, Quantum Inf. Comput. 10, 0619–0635, https://arxiv.org/abs/0909.0408
- **A. S. Holevo and R. F. Werner (2001):** *Evaluating capacities of bosonic Gaussian channels*, Phys. Rev. A 63, 032312, https://arxiv.org/abs/quant-ph/9912067
- **A. S. Holevo (2008):** *Entanglement-breaking channels in infinite dimensions*, Probl. Inf. Transm. 44(3), 3–18, https://arxiv.org/abs/0802.0235
- **H. Barnum, E. Knill, and M. A. Nielsen (2000):** *On quantum fidelities and channel capacities*, IEEE Trans. Inf. Theory 46(4), 1317–1329, https://arxiv.org/abs/quant-ph/9809010
