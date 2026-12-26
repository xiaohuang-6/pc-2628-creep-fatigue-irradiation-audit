# Proof, Forensic Audit, and Analytical Bounds for PC-2628

**Problem:** [PC-002628 · Interaction of creep and fatigue during neutron irradiation of fusion blanket steels](https://openrsi.foundation/openrsi-physics/#commons/p/PC-002628)  
**Claim type:** `partial result`  
**Companion solver & verifier:** [solve_fixed.cpp](solve_fixed.cpp), [verify.py](verify.py), [verify.sh](verify.sh)

> **Scope statement.** The open problem asks whether creep-fatigue interaction design rules calibrated outside a reactor remain conservative under concurrent fusion-spectrum neutron irradiation (including He/H transmutation gas, cavity swelling, grain-boundary damage, and crack initiation vs. rupture at $450\text{--}650\,^\circ\mathrm{C}$). Answering that question definitively requires in-pile (or validated equivalent) fusion-spectrum creep-fatigue data that remain unavailable (`U.S. DOE Fusion Science and Technology Roadmap`, June 2026, Part II, Core Challenge Area A, Gap A7, p. 43). Furthermore, the archived exploratory solver (`archive/solve.cpp`) is a dimensionless 12-slip-system synthetic crystal-plasticity model with no temperature, no real units, no He/H gas, no swelling, no crack-initiation distinction, and no bilinear code interaction diagram. Accordingly this work is strictly a **partial result** delivering: (1) a complete forensic audit and ISO C++17 repair of the 512-replica archive; (2) **Theorems 1–2** rigorously characterizing the archived ODE's exact fixed point, softening/hardening dichotomy, spectral stability, CRT parameter-grid aliasing, discrete irradiation-damage quadrature, and zero-load finite-life paradox; (3) **Theorem 3** establishing an exact closed-form Bernoulli ODE stress-relaxation law for coupled thermal power-law plus linear irradiation creep, an exact non-conservativity boundary theorem for concave bilinear interaction diagrams (contrasting RCC-MRx 19AS $(0.3, 0.3)$ and linear $(0.5, 0.5)$), and a $C$-independent Larson-Miller temperature-margin shift law evaluated on the published EUROFER97 fit; and (4) **Theorem 4**, a direct primary-source quantitative audit of five cited papers (including a formula bug, an extrapolation sign flip, and typos).

---

## 1. Forensic Audit of the 512-Replica Archive

The archived dataset (`archive/results_0.json.gz` through `results_3.json.gz`) contains $4 \times 128 = 512$ replicas produced by `archive/solve.cpp` with `pc = 2628`, `shard` $s \in \{0, 1, 2, 3\}$, `dose_rate` $\dot{d} = 0.0003\,s$, `cycles = 2000`, `dt = 0.005`, symmetric total strain range $\Delta\varepsilon = 0.02$ ($\pm 0.01$, tensile hold only), and seed `2628000000000 + s * 1000000 + idx` (`std::mt19937_64` with `std::generate_canonical<double, 53>`). Lossless `gzip -9 -n` copies and SHA-256 digests are recorded in `data/archive_manifest.json`; the original scheduler script and raw cluster logs are omitted to avoid publishing cluster account or path metadata.

Replaying all 512 replicas with our repaired portable ISO C++17 solver (`solve_fixed.cpp --mode replay`) exposes the following exact defects and structural properties:

1. **75% parameter-grid aliasing and exact confounding (Theorem 2).** Only **20 of 80** $(m, r, h)$ triples (`mult`, `recovery`, `hold`) are ever simulated; **60 of 80 (75%) are completely absent**. Within each shard of 128 replicas, 8 triples occur 7 times (`28` total across 4 shards) and 12 triples occur 6 times (`24` total across 4 shards). At fixed `mult`, `recovery` and `hold` are bijectively confounded.
2. **Omitted `setprecision` truncation.** Unlike `arr()` (which calls `setprecision(10)`), `plastic()` in `archive/solve.cpp` constructs `ostringstream o;` at the C++ default precision of **6 significant decimal digits**. Replaying all $512 \times 209 \times 7 = 749{,}056$ archived history entries yields `fud_mismatches = 0`, `param_mismatches = 0`, `max_irr_exact_err = 4.441e-16`, `max_replay_abs_err = 5.000e-06`, and `max_replay_rel_err = 4.984e-06`, with **0** mismatches outside the 6-digit half-ULP rounding band (`5.05e-6`).
3. **Per-cycle `diss` vs. cumulative `creep` and `damage`.** Column 4 (`diss`) is reset at the start of each cycle inside the loop, whereas columns 3 (`irr`), 5 (`creep`), and 6 (`damage`) are cumulative. Moreover, `history` is logged only for $c < 10$ or $c \bmod 10 = 0$ (209 entries ending at $c = 1990$), whereas `first_unit_damage` records the exact cycle $c + 1 \in [1, 2000]$ (or `-1` if censored).
4. **Dominant stress-independent irradiation-damage drift $D_{\mathrm{irr}}$.** In shard 3 ($\dot{d} = 0.0009$), the stress-independent term $D_{\mathrm{irr}} = 5\times 10^{-5} \sum \mathrm{irr}\,\Delta t$ supplies **9.78%–42.82%** of total archived damage at $c = 1990$ (reaching $0.6806$ at $c = 2000, h = 150$, or **41.27%** of total damage in `hard_d3_h150`). Removing $D_{\mathrm{irr}}$ flips `hard_d3_h150` from failure at cycle `1058` to **censored (`-1`, $D_{\mathrm{end}} = 0.9686 < 1$)**.
5. **Sign-blind creep damage vs. experimental asymmetry.** The archive sums `0.6 * abs(dc)`, penalizing tensile and compressive creep identically. In EUROFER97-3 creep-fatigue tests at $450\,^\circ\mathrm{C}$ and $\Delta\varepsilon_t = 0.6\%$ ($R = -1$), Terentyev et al. (*J. Nucl. Mater.* **635** (2027) 157169, Sec. 3.5 & Fig. 16(b)) observe strong load-sign asymmetry, with compressive $800\text{ s}$ dwell yielding a much shorter lifetime than tensile $800\text{ s}$ dwell (~2,900 vs. ~4,800 cycles). In our ablation on `hard_d3_h150`, changing creep weighting from `tensile_creep_only` to `compressive_2x` shifts `first_unit_cycle` from `1110` to `1010` (100 cycles, 9.5%).
6. **Dormant hard slip-rate cap.** `archive/solve.cpp` caps `|tau|/Y` at `1.5`. Across all **320** unconfounded full-factorial cells (**3,648,000,000** slip evaluations), `max_tau_over_Y = 1.240992 < 1.5` and **`total_cap_hits = 0`**, so the cap is strictly dormant on the entire explored grid (`uncapped` matches `archived` identically).
7. **Discrete hold evaluation, unilateral Schmid factors, and Euler accuracy.** The piecewise waveform evaluates `strain == 0.01` at `hold + 1` left-endpoint Euler steps (`j = 100..100+hold`). All 12 Schmid factors are strictly positive ($M_a \in [0.25, 0.50]$), excluding opposing slip-system signs. Explicit forward Euler at $\Delta t = 0.005$ agrees with a 4$\times$-refined RK4 reference ($\Delta t = 0.00125$) to within **0.933%** in terminal damage and **0.306%** in terminal peak stress (5–8 cycle shift in `first_unit_cycle`: `528` vs. `533` on `hard_d0_h150`, `1058` vs. `1066` on `hard_d3_h150`), while RK4 at $\Delta t = 0.005$ reaches $\le 9.55\times 10^{-5}$ relative damage error.
8. **Portability and code-hygiene defects.** Non-portable `#include <bits/stdc++.h>`, unused variables (`x`, `e`), unguarded `atoi(argv[...])`, and three dead unrelated branches (`yielding`, `ferroelectric`, `vortex`).

### Per-shard archive summary ($N = 128$ replicas/shard, $c = 1990$)

| Shard | $\dot{d}$ | Censored `fud` | `fud` range (median) | $\Delta\sigma_{\mathrm{peak}}$ range | $D_{\mathrm{irr}}/D$ range | $D_{\mathrm{cr}}/D$ range |
| --- | --- | --- | --- | --- | --- | --- |
| 0 | 0.0000 | 0 | 411–732 (439.5) | $-0.0904$ to $+0.3581$ | 0.00% | 0.02%–0.14% |
| 1 | 0.0003 | 3 | 406–1438 (440.0) | $+0.1700$ to $+0.4257$ | 2.80%–15.57% | 0.60%–4.13% |
| 2 | 0.0006 | 1 | 401–1817 (455.0) | $+0.2453$ to $+0.4039$ | 5.84%–29.68% | 1.30%–6.62% |
| 3 | 0.0009 | 0 | 395–1760 (479.0) | $+0.2059$ to $+0.4058$ | 9.78%–42.82% | 2.25%–9.78% |

Notice a key physical discrepancy with elevated-temperature RAFM steels: in shard 0 ($\dot{d} = 0$), both softening ($\Delta\sigma_{\mathrm{peak}} = -0.0904$) and hardening ($+0.3581$) occur, whereas in **every** irradiated replica (shards 1–3), the combined `+0.08*sqrt(irr)` resistance and `+0.01*dose*dt` dislocation source produce strictly net cyclic **hardening** ($\Delta\sigma_{\mathrm{peak}} \ge +0.1700$), with no thermal annealing above $450\,^\circ\mathrm{C}$ (contrast Liu et al., *J. Mater. Res. Technol.* **40** (2026) 204–218, Sec. 4.3, and Terentyev et al. 2027, Sec. 3.6, where irradiation hardening vanishes by $450\,^\circ\mathrm{C}$).

### Unconfounded 320-cell full-factorial highlights (`solve_fixed.cpp --mode factorial`, 2000 cycles)

Removing the CRT aliasing evaluates all $5 \times 4 \times 4 \times 4 = 320$ combinations (`data/factorial_320.json.gz`, common random seed `2628000000000`):

- **Opposing dose effects in soft vs. hard matrices ($h = 150$, $\dot{d} = 0 \to 0.0009$):**
  - `soft` ($m = 0.6, r = 2.0$): peak stress jumps $0.3256 \to 0.7696$ ($2.36\times$), $D_{\mathrm{cr}}$ jumps $0.000717 \to 0.1285$ ($179\times$), $D_{\mathrm{fat}}$ stays high ($4.3777 \to 3.8535$), $D_{\mathrm{irr}} = 0.6806$, and `first_unit_cycle` **shortens** from `450` to `395` ($-12.2\%$).
  - `hard` ($m = 1.0, r = 0.8$): peak stress *drops* $0.7669 \to 0.6865$ (linear irradiation creep relaxes elastic strain and `+0.08*sqrt(irr)` suppresses plastic slip), $D_{\mathrm{fat}}$ plunges $3.0919 \to 0.8203$ ($3.77\times$ reduction), $D_{\mathrm{cr}}$ jumps $0.00509 \to 0.1483$ ($29\times$), $D_{\mathrm{irr}} = 0.6806$, and `first_unit_cycle` **doubles** from `528` to `1058` ($+100.4\%$).
- **Hold-time ratio ($h = 150$ vs. $h = 0$) at fixed $(m, r, \dot{d})$:** terminal damage rises by a factor of `1.0862–1.5635` at $\dot{d} = 0$ (peak stress change $-0.00051$ to $+0.00680$) and `1.2695–1.6168` at $\dot{d} = 0.0009$, where $D_{\mathrm{irr}}$ inflates automatically by $(550/400)^2 = 1.890625$ purely from the longer cycle period $T_{\mathrm{cyc}} = (400+h)\Delta t$.
- **Tension vs. compression creep strain ratio** across all 320 cells lies in `[0.9997, 1.6405]`.

---

## 2. Theorem 1 — Exact Fixed Point, Softening/Hardening Dichotomy, and Spectral Stability

**Setup.** At $\dot{d} = 0$, the 12-slip-system dislocation ODE in `solve.cpp` reads
$$\frac{d\rho_a}{dt} = |\dot{\gamma}_a|\bigl(m\sqrt{(A\rho)_a} - 10r\rho_a\bigr), \qquad A = \mathbf{1}\mathbf{1}^T - \frac{4}{5}I_{12},$$
with multiplication parameter $m \in \{0.6, 0.7, 0.8, 0.9, 1.0\}$, recovery parameter $r \in \{0.8, 1.2, 1.6, 2.0\}$, and initial mean density $\bar\rho_0 = 0.0225 = 9/400$.

**Theorem 1.**
1. *(Latent-hardening spectrum.)* The matrix $A$ has exact eigenvalues $\mu_{\mathrm{sym}} = 56/5 = 11.2$ (multiplicity 1, eigenvector $\mathbf{1}$) and $\mu_{\perp} = -4/5 = -0.8$ (multiplicity 11, eigenspace $\mathbf{1}^{\perp}$).
2. *(Unique positive symmetric fixed point.)* Solving $m\sqrt{\mu_{\mathrm{sym}}\rho^*} = 10r\rho^*$ yields
   $$\rho^*(m, r) = \frac{14}{125}\left(\frac{m}{r}\right)^2.$$
3. *(Exact softening/hardening threshold.)* Relative to $\bar\rho_0 = 9/400$, cyclic softening ($\rho^* < \bar\rho_0$) occurs if and only if
   $$\frac{m}{r} < \frac{3}{4}\sqrt{\frac{5}{14}} = 0.4482107285003976149883064\dots$$
   (certified at 80 decimal digits with `python-flint` Arb). Across the 20 $(m, r)$ pairs, exactly **5 soften** and **15 harden**; the closest pair $(0.9, 2.0)$ has $m/r = 9/20$ with Arb-certified positive margin $+0.00178927149960 \pm 2.39\times 10^{-15}$, placing it strictly in the hardening regime ($\rho^* = 0.02268 > 0.0225$).
4. *(Decoupled spectral stability.)* Letting $f_a(\rho) = m\sqrt{(A\rho)_a} - 10r\rho_a$, the Jacobian $\partial f_a/\partial\rho_b$ at $\rho = \rho^*\mathbf{1}$ equals $\frac{5r}{56/5}A_{ab} - 10r\delta_{ab}$ with exact eigenvalues
   $$\lambda_{\mathrm{sym}} = -5r < 0 \quad (\text{mult. } 1), \qquad \lambda_{\perp} = -\frac{145}{14}r < 0 \quad (\text{mult. } 11).$$
   Thus the symmetric fixed point is unconditionally linearly stable, and transverse (slip-system localization) perturbations decay **more than twice as fast** as the symmetric mode ($\frac{145}{70} \approx 2.071\times$).
5. *(Coupled power-law localization criterion.)* Including $|\dot{\gamma}_a| \propto Y_a^{-p}$ with $Y_a = Y_0 + \alpha\sqrt{F_a} + \beta\sqrt{\mathrm{irr}}$ ($F_a = (A\rho)_a$, $p = 8$, $\alpha = 19/100$), a transverse perturbation satisfies $\delta \ln |\dot{\gamma}_a| = \frac{2p\alpha}{5\sqrt{F}\,Y}\delta\rho_a$. At an irradiation-driven steady state ($\dot{d} > 0$), $f = -s_{\mathrm{irr}}/|\dot{\gamma}| < 0$, so power-law feedback is **strictly stabilizing**. During transient hardening ($f > 0$), transverse instability requires
   $$f > f_{\mathrm{crit}} = \frac{725\,r\bigl(Y_0\sqrt{F} + \alpha F\bigr)}{28\,\alpha\,p}.$$
   At $\bar\rho_0 = 0.0225$, even the hardest cell $(m = 1.0, r = 0.8)$ gives $f_0 = 0.3220 < f_{\mathrm{crit}} = 1.0630$, so **zero** of the 20 $(m, r)$ pairs satisfy the transient localization criterion.

*Proof & verification.* All matrix eigenvalues, fixed-point algebra, Jacobian eigenvalues, and symbolic expressions for $f_{\mathrm{crit}}$ are verified identically by `SymPy` and `python-flint` (80 dps) in `verify.py`. Numerical comparison against `factorial_320.json.gz` at $\dot{d} = 0, h = 0$ confirms **20/20** exact softening/hardening regime matches (including the boundary pair $(0.9, 2.0)$). Residual distance $\max|\bar\rho_{2000} - \rho^*| = 0.02718$ reflects finite run length on the slowest hardening cell $(1.0, 0.8)$ ($\rho^* = 0.175$). $\square$

---

## 3. Theorem 2 — CRT Parameter Aliasing, Exact $D_{\mathrm{irr}}$ Quadrature, and Zero-Load Collapse

**Theorem 2.**
1. *(Exact CRT aliasing.)* In `archive/solve.cpp`, $i_m = \mathrm{idx} \bmod 5$, $i_r = \lfloor \mathrm{idx}/5\rfloor \bmod 4$, and $i_h = \mathrm{idx} \bmod 4$. Since $\gcd(5, 4) = 1$ and $5 \equiv 1 \pmod{4}$, writing $r_0 = \mathrm{idx} \bmod 20 = 5i_r + i_m$ gives
   $$i_h \equiv 5i_r + i_m \equiv i_m + i_r \pmod{4}.$$
   Hence only **20 of 80** $(m, r, h)$ triples occur (`60` missing, 75%), and `recovery` is uniquely determined by `(mult, hold)`. For $\mathrm{idx} \in \{0, \dots, 127\}$ ($128 = 6 \times 20 + 8$), 8 triples appear 7 times/shard and 12 appear 6 times/shard.
2. *(Exact discrete quadrature of $D_{\mathrm{irr}}$.)* Because `irr += dt * dose` precedes `damage += ... + irr * dt * 5e-5` on every step $k = 1, \dots, K$, the cumulative irradiation-damage term is identically
   $$D_{\mathrm{irr}}(K) = \frac{5}{10^5}\,\dot{d}\,\Delta t^2 \sum_{k=1}^{K} k = \frac{1}{40000}\,\dot{d}\,\Delta t^2\,K(K + 1) = \frac{1}{40000}\,\dot{d}\,t(t + \Delta t).$$
   At fixed cycle count $N$ and hold $h$, $K = N(400 + h)$, so $D_{\mathrm{irr}}$ scales as $(400 + h)^2$; increasing $h$ from $0$ to $150$ inflates $D_{\mathrm{irr}}$ by $(550/400)^2 = 1.890625$ independent of stress or creep.
3. *(Zero-load finite-life paradox.)* Even when strain and stress vanish identically ($\sigma \equiv 0$, $\dot\varepsilon^p \equiv 0$, $\dot\varepsilon^c \equiv 0$), unit damage is guaranteed at exact step and cycle
   $$K_1^{(0)}(\dot{d}) = \left\lceil \frac{-1 + \sqrt{1 + \frac{1.6\times 10^5}{\dot{d}\,\Delta t^2}}}{2} \right\rceil, \qquad N_1^{(0)}(\dot{d}, h) = \left\lceil \frac{K_1^{(0)}(\dot{d})}{400 + h} \right\rceil.$$

*Proof & verification.* Symbolic summation verified by `SymPy`; discrete quadrature matches all 320 factorial rows to `7.597e-12` (pure IEEE-754 summation rounding); live C++17 zero-load runs (`--mode zero_load --cycles 6000`) match **12/12** exact cycles (`5774, 5133, 4619, 4199` at $\dot{d} = 0.0003$; `4083, 3629, 3266, 2970` at $\dot{d} = 0.0006$; `3334, 2963, 2667, 2425` at $\dot{d} = 0.0009$ for $h = 0, 50, 100, 150$), with linear-interpolated crossing times strictly within one time step $\Delta t = 0.005$ of $K_1^{(0)}\Delta t$. $\square$

---

## 4. Theorem 3 — Coupled Bernoulli Stress Relaxation, Bilinear Interaction Boundaries, and Temperature Shift

To address the real physics underlying `PC-2628` (`DOE Gap A7`) without extrapolating the synthetic archive beyond its scope, we prove three exact analytical results grounded in published EUROFER97 measurements.

### 4.1 Exact closed-form Bernoulli ODE stress relaxation

Under strain-controlled hold ($\dot\varepsilon = 0$) with elastic modulus $E$, Norton power-law thermal creep $A\sigma^n$ ($n > 1$), and linear irradiation creep $B\dot{\phi}\sigma$, stress relaxes via
$$\frac{d\sigma}{dt} = -E\bigl(A\sigma^n + B\dot{\phi}\sigma\bigr), \qquad \sigma(0) = \sigma_0 > 0.$$
Substituting $u = \sigma^{1-n}$ yields the linear ODE $du/dt = \mu_{\mathrm{irr}} u + \lambda_{\mathrm{th}}$ with $\mu_{\mathrm{irr}} = (n - 1)EB\dot{\phi}$ and $\lambda_{\mathrm{th}} = (n - 1)EA$, whose exact solution is
$$\sigma(t) = \left[\left(\sigma_0^{1-n} + \frac{A}{B\dot{\phi}}\right)\exp\!\bigl((n - 1)EB\dot{\phi}\,t\bigr) - \frac{A}{B\dot{\phi}}\right]^{-1/(n-1)}.$$
Taking $\dot{\phi} \to 0$ recovers the thermal-only limit $\sigma_0\bigl(1 + (n - 1)EA\sigma_0^{n-1}t\bigr)^{-1/(n-1)}$. Exact zero ODE residuals are verified symbolically by `SymPy` for $n \in \{3, 5, 7\}$.

Defining dimensionless hold parameters $X_{\mathrm{th}} = (n - 1)EA\sigma_0^{n-1}t_h$ and $X_{\mathrm{irr}} = EB\dot{\phi}t_h = EB\,\Delta\mathrm{dpa}_{\mathrm{hold}}$, an illustrative Robinson time-fraction benchmark ($n = m_r = 5$, $X_{\mathrm{th}} = 1$, 200-panel 80-dps Arb Simpson quadrature) shows irradiation-creep relaxation reduces the normalized thermal-creep damage integral $\int_0^1 y(\tau)^5\,d\tau$ from `0.6364` ($X_{\mathrm{irr}} = 0$, ratio `1.000`) to `0.4555` (`0.716` at $X_{\mathrm{irr}} = 0.2$), `0.2964` (`0.466` at $X_{\mathrm{irr}} = 0.5$), `0.1752` (`0.275` at $X_{\mathrm{irr}} = 1.0$), and `0.0936` (`0.147` at $X_{\mathrm{irr}} = 2.0$).

**Physical magnitude for EUROFER97.** Using $E(450\,^\circ\mathrm{C}) = 166{,}000\text{ MPa}$ (Liu et al. 2026, Table 2) and $B \in [0.7, 7.4] \times 10^{-6}\ (\mathrm{MPa}\cdot\mathrm{dpa})^{-1}$ (Chakin et al., *Fusion Eng. Des.* **215** (2025) 115014, text & Figs. 5–6):
- Over a **single $800\text{ s}$ hold** at fusion-relevant flux $\dot\phi = 10^{-7}\text{ dpa/s}$ ($\Delta\mathrm{dpa} = 8\times 10^{-5}$), $X_{\mathrm{irr}} \in [9.30\times 10^{-6},\,9.83\times 10^{-5}]$ — negligible single-hold stress relaxation ($< 0.01\%$).
- Over a **10 dpa component exposure**, cumulative $EB\Delta\mathrm{dpa} \in [1.16, 12.28]$ — strong relaxation of *static* secondary/residual stresses, while **not** shielding short cyclic dwells from thermal creep or grain-boundary He damage.

### 4.2 Exact non-conservativity theorem for concave bilinear interaction diagrams

Let $\mathcal{S}(a_f, a_c)$ denote a bilinear creep-fatigue interaction domain with corner $(a_f, a_c)$ satisfying $a_f + a_c \le 1$ (including Linear $(0.5, 0.5)$ and RCC-MRx 19AS $(0.3, 0.3)$ from Terentyev et al. 2027, Fig. 17). Define the two boundary lines
$$L_1(v, w) = \frac{1 - a_c}{a_f}v + w, \qquad L_2(v, w) = v + \frac{1 - a_f}{a_c}w.$$
Because $\mathcal{S}(a_f, a_c)$ is the **non-convex union of two triangles**,
$$(v', w') \in \mathcal{S}(a_f, a_c) \iff \min\!\bigl(L_1(v', w'),\,L_2(v', w')\bigr) \le 1.$$
Suppose irradiation shifts true fatigue life by $\eta_f = N_{f,\mathrm{irr}}/N_{f,0}$ and creep-rupture life by $\eta_c = t_{r,\mathrm{irr}}/t_{r,0}$. An unirradiated design point $(V, W) \in \partial\mathcal{S}$ becomes **non-conservative** under irradiation iff $\min(L_1(V/\eta_f, W/\eta_c), L_2(V/\eta_f, W/\eta_c)) > 1$.

1. *(Global worst-case boundary.)* On the upper segment ($0 \le V \le a_f$), $L_1(V/\eta_f, W/\eta_c)$ is a convex combination of $1/\eta_f$ and $1/\eta_c$, so $\min(L_1, L_2) \le L_1 \le \max(1/\eta_f, 1/\eta_c)$; symmetrically on the lower segment, $\min(L_1, L_2) \le L_2 \le \max(1/\eta_f, 1/\eta_c)$. Equality holds at $(0, 1)$ or $(1, 0)$. Hence the global worst-case conservativity factor over $\partial\mathcal{S}(a_f, a_c)$ is identically $\min(\eta_f, \eta_c)$ — independent of $(a_f, a_c)$ (verified on a 1001-point grid to `0.0`).
2. *(Balanced interior corner $(a, a)$, $0 < a \le 1/2$.)* At $(a, a)$, non-conservativity occurs iff
   $$\min\!\left(\frac{1 - a}{\eta_f} + \frac{a}{\eta_c},\;\frac{a}{\eta_f} + \frac{1 - a}{\eta_c}\right) > 1.$$
   Because $a \le 1 - a$, the minimum assigns the **smaller weight $a$** to the worse-degraded channel $\max(1/\eta_f, 1/\eta_c)$. Consequently, under asymmetric degradation, the concave RCC-MRx 19AS diagram $(0.3, 0.3)$ is strictly **more tolerant at its balanced corner** than the Linear diagram $(0.5, 0.5)$:
   - At $250\,^\circ\mathrm{C}, 16.3\text{ dpa}, \varepsilon_a = 0.6\%$, Liu et al. (2026) Table S2 gives $\eta_f = 12466/3027 = 4.118$. Staying conservative at the corner requires $\eta_c \ge 0.3614$ for RCC-MRx $(0.3, 0.3)$ vs. $\eta_c \ge 0.5691$ for Linear $(0.5, 0.5)$.
   - If $\eta_c = 0.5$ (2$\times$ rupture-life loss), RCC-MRx $(0.3, 0.3)$ stays safe at the corner if $\eta_f \ge 1.75$, whereas Linear $(0.5, 0.5)$ fails for **every finite $\eta_f$**.
   - If $\eta_c = 0.8$ (20% rupture-life loss), RCC-MRx $(0.3, 0.3)$ requires $\eta_f \ge 1.12$ vs. $\eta_f \ge 4/3$ for Linear $(0.5, 0.5)$.
   - At $350\,^\circ\mathrm{C}, 16.3\text{ dpa}, \varepsilon_a = 0.6\%$ ($\eta_f = 2225/5207 = 0.4273$) and $\varepsilon_a = 0.8\%$ ($\eta_f = 903/1226 = 0.7365$), even with **zero** creep degradation ($\eta_c = 1$), both corners fail ($\min(L_1, L_2) = 1.4021$ and $1.1073$ for RCC-MRx; $1.6701$ and $1.1788$ for Linear).

### 4.3 $C$-independent Larson-Miller temperature-margin shift

Using the EUROFER97 quadratic fit printed in Terentyev et al. (2027) Fig. 14,
$$\sigma(\mathrm{MPa}) = 7.8934\times 10^{-7}\,L^2 - 8.1788\times 10^{-2}\,L + 1.8382\times 10^3, \qquad L = T\,[\mathrm{K}]\,(C + \log_{10} t_r\,[\mathrm{h}]),$$
if irradiation reduces creep-rupture life by $\eta_c$ at fixed stress $\sigma$ (descending physical branch $L_0(\sigma) < 51807.8$), maintaining the original allowable rupture time $t_{r,0}$ requires lowering operating temperature from $T_0$ to $T_{\mathrm{new}} = L_0(\sigma) / \bigl(L_0(\sigma)/T_0 + \log_{10}(1/\eta_c)\bigr)$. Crucially, the shift
$$\Delta T(\sigma, T_0, \eta_c) = \frac{L_0(\sigma)}{L_0(\sigma)/T_0 + \log_{10}(1/\eta_c)} - T_0$$
is **identically independent of the unprinted constant $C$**. Evaluating representative blanket conditions on the descending physical branch ($L_0(\sigma) < 51807.8$) gives:

| $T_0$ ($^\circ\mathrm{C}$) | $\sigma$ (MPa) | $L_0(\sigma)$ | $t_{r,0}$ at inferred $C = 30$ (h) | $\Delta T$ ($\eta_c = 0.5$) | $\Delta T$ ($\eta_c = 0.2$) | $\Delta T$ ($\eta_c = 0.1$) |
| --- | --- | --- | --- | --- | --- | --- |
| 550 | 200 | 27137.1 | 927.5 | $-7.45\,^\circ\mathrm{C}$ | $-17.09\,^\circ\mathrm{C}$ | $-24.23\,^\circ\mathrm{C}$ |
| 550 | 150 | 28456.1 | 37134.0 | $-7.11\,^\circ\mathrm{C}$ | $-16.31\,^\circ\mathrm{C}$ | $-23.14\,^\circ\mathrm{C}$ |
| 600 | 150 | 28456.1 | 389.2 | $-7.99\,^\circ\mathrm{C}$ | $-18.33\,^\circ\mathrm{C}$ | $-25.99\,^\circ\mathrm{C}$ |
| 650 | 100 | 29854.3 | 218.6 | $-8.51\,^\circ\mathrm{C}$ | $-19.53\,^\circ\mathrm{C}$ | $-27.69\,^\circ\mathrm{C}$ |

Thus a $2\times$, $5\times$, or $10\times$ irradiation-induced rupture-life reduction forces a temperature derating of **$-7.1$ to $-8.5\,^\circ\mathrm{C}$**, **$-16.3$ to $-19.5\,^\circ\mathrm{C}$**, or **$-23.1$ to $-27.7\,^\circ\mathrm{C}$**, respectively (exact values verified in `data/audit_and_theorems.json` and `verify.py`). Note that $C = 30$ is used solely to display rough $t_{r,0}$ consistency with Fig. 14(top) and never enters $\Delta T$.

---

## 5. Theorem 4 — Primary-Source Quantitative Audit and Upstream Catches

Direct inspection of five open primary sources (`Terentyev et al. 2027`, `Chakin et al. 2025`, `Liu et al. 2026`, `Bhattacharya et al. 2022`, `Luptáková et al. 2024`, plus `DOE Fusion S&T Roadmap June 2026` p. 43) verifies the following **7** concrete upstream errors, ambiguities, and typos:

| # | Source | Location | Verbatim text / behavior | Finding & correction |
| --- | --- | --- | --- | --- |
| 1 | Chakin et al. (2025) | Sec. 5 Conclusions (2$\times$) | `EUROFER93–7` | Typo for `EUROFER97–3`. |
| 2 | Chakin et al. (2025) | Fig. 4 caption (a, c, d) | `EUROFEF97–3` | Typo for `EUROFER97–3`. |
| 3 | Liu et al. (2026) | Sec. 2.4 p. 207 below Table 1 | `When T > 450, IF is 0` | **Formula bug:** Eq. (18) multiplies $A^{\mathrm{irr}} = A \cdot IF$, so $IF = 0$ zeroes yield stress and hardening parameters; $\Delta\sigma_{\mathrm{irr}} = 0$ requires **$IF = 1$**. |
| 4 | Liu et al. (2026) | Table 1 $\sigma_s(T)$ polynomial | $\sigma_s(451.21\,^\circ\mathrm{C}) = 0$; $\sigma_s(500\,^\circ\mathrm{C}) = -211.0\text{ MPa}$ | **Sign flip:** extrapolating above $451.21\,^\circ\mathrm{C}$ produces spurious negative hardening (`IF(455 C, 16.3) = 0.959`, `IF(500 C, 16.3) = 0.330`); clamp $\sigma_s \ge 0$. |
| 5 | Liu et al. (2026) | Eq. (16)–(17) vs. Fig. 2 vs. Sec. 4.3 | `IF` vs. `irradiation factor H` vs. `IRF` | Three distinct symbols for the same factor. |
| 6 | Liu et al. (2026) | Sec. 4.3 text vs. Table S2 | `3518 to 10,555`; `1181 to 735` | These are *simulated* lives; experimental Table S2 values are `3027 -> 12466` ($250\,^\circ\mathrm{C}, 0.6\%$) and `1226 -> 903` ($350\,^\circ\mathrm{C}, 0.8\%$). |
| 7 | Terentyev et al. (2027) | Fig. 14 & Fig. 18 captions | `Larsen Miller`, `Nuetron spectrum` | Minor spelling typos (`Larson-Miller`, `Neutron spectrum`). |

Additionally, Terentyev et al. (2027) Table 3 / Sec. 3.1 specify the DEMO/TBM first-wall transmutation rates (`~10 He appm/dpa`, `~40 H appm/dpa`) and operational window ($295\text{--}550\,^\circ\mathrm{C}$, with pressure-drop excursions above $550\,^\circ\mathrm{C}$), while Luptáková et al. (2024) summarize ODS alloys' low void swelling and elevated-temperature creep resistance relative to RAFM steels.

---

## 6. Explicit Unresolved Open Boundary

This submission **does not** resolve `PC-002628`. The following remain open:

1. No in-pile (or fusion-spectrum $14\text{ MeV}$-equivalent) creep-fatigue interaction data exist for EUROFER97 or ODS steels under simultaneous cyclic hold loading, displacement damage, and fusion He/H production ($\sim 10\text{ He appm/dpa}$, $\sim 40\text{ H appm/dpa}$) at $450\text{--}650\,^\circ\mathrm{C}$.
2. The archived synthetic toy model lacks physical units, temperature dependence, thermal defect annealing above $450\,^\circ\mathrm{C}$, cavity swelling, grain-boundary cavitation, compression-sensitive dwell damage, and crack initiation vs. rupture criteria.
3. Consequently, whether unirradiated RCC-MRx 19AS/RPP19 or ASME creep-fatigue interaction rules remain conservative under concurrent fusion-spectrum irradiation cannot yet be answered affirmatively or negatively; Theorem 3 supplies the exact mathematical boundary conditions ($\eta_f, \eta_c, B\dot\phi$) that future in-pile experiments must measure.
