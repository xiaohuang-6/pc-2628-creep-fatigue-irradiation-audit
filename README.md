# PC-2628 · Partial Result: Creep-Fatigue Irradiation Archive Audit, Exact Crystal-Plasticity Theorems, and Interaction-Rule Bounds

This repository provides a reproducible **partial result** for OpenRSI Physics Commons problem [`PC-002628`](https://openrsi.foundation/openrsi-physics/#commons/p/PC-002628) (*Interaction of creep and fatigue during neutron irradiation of fusion blanket steels*).

It does **not** resolve the open fusion-materials question (whether unirradiated creep-fatigue design rules remain conservative under concurrent fusion-spectrum neutron irradiation at $450\text{--}650\,^\circ\mathrm{C}$ with He/H transmutation and swelling; see DOE Fusion S&T Roadmap, June 2026, Gap A7, p. 43). See [proof.md](proof.md) for the complete mathematical derivations, forensic audit, primary-source catches, and explicit open boundary.

## Repository Contents

- `archive/` — Original archived source (`solve.cpp`), `README.md`, `problem.json`, and lossless `gzip -9 -n` copies of `results_0..3.json` (512 replicas total; original scheduler script and raw cluster logs omitted to avoid publishing cluster metadata).
- `solve_fixed.cpp` — Repaired, portable ISO C++17 solver compiling cleanly with `-O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror`. Supports `--mode replay`, `factorial` (unconfounded 320-cell full factorial), `convergence` (Euler refinement vs. RK4), `variants` (7 controlled physics ablations), and `zero_load`.
- `data/archive_manifest.json` — SHA-256 digests and byte counts for all 7 archived files.
- `data/audit_and_theorems.json` — Full structured output of the 512-replica replay audit, 320-cell factorial analysis, convergence/ablation results, and Theorems 1–4.
- `data/factorial_320.json.gz`, `data/convergence.json.gz`, `data/variants.json.gz`, `data/zero_load.json.gz` — Lossless compressed outputs from `solve_fixed.cpp`.
- `proof.md` — Full forensic audit, proofs of Theorems 1–4, primary-source catches, and explicit open boundary.
- `verify.py` & `verify.sh` — Self-contained verification harness (`SymPy` + 80-dps `python-flint` Arb + live ISO C++17 compilation, 16-replica replay, and 12/12 zero-load verification) plus a **14-test adversarial tamper suite** (`--tamper`).
- `check_output.txt` — Canonical deterministic output of `PYTHONDONTWRITEBYTECODE=1 bash verify.sh`.
- `log.md` — Engineering and self-correction log.
- `trace/events.jsonl` — `pc-trace/1` structured execution trace.

## Key Results

1. **512-replica archive audit & repair:**
   - Proves exact CRT parameter-grid aliasing: `hold_idx == (mult_idx + recovery_idx) mod 4`, leaving only **20/80** `(mult, recovery, hold)` triples simulated (**60/80 missing**, 75%) and bijectively confounding `recovery` with `hold` at fixed `mult`.
   - Identifies omitted `setprecision` in `plastic()` truncating all archived `history` values to 6 significant digits (`max_replay_rel_err = 4.984e-06`, `fud_mismatches = 0`).
   - Shows hard slip-rate cap `|tau|/Y <= 1.5` is strictly dormant (**0 / 3,648,000,000** hits across 320 cells, `max_tau_over_Y = 1.240992`).
   - Measures Euler ($\Delta t = 0.005$) vs. refined RK4 ($\Delta t = 0.00125$) error: $\le 0.933\%$ in terminal damage (`hard_d0_h150`: `fuc = 528` vs. `533`; `hard_d3_h150`: `1058` vs. `1066`).
2. **Theorem 1 (ODE fixed point & stability):** Unique symmetric fixed point $\rho^* = \frac{14}{125}(m/r)^2$, exact softening/hardening threshold $(3/4)\sqrt{5/14}$ (5 soften, 15 harden; `20/20` match on `dose=0, hold=0`; boundary pair $(0.9, 2.0)$ Arb-certified hardening), exact decoupled eigenvalues $-5r$ and $-(145/14)r$, and coupled localization threshold $f_{\mathrm{crit}}$ (zero unstable pairs).
3. **Theorem 2 (Discrete $D_{\mathrm{irr}}$ quadrature & zero-load collapse):** Exact closed-form $D_{\mathrm{irr}}(K) = \frac{1}{40000}\dot{d}\Delta t^2 K(K+1)$ (residual `7.597e-12`), quadratic $(400+h)^2$ hold-period inflation, zero-load finite-life formula matching **12/12** live C++17 runs, and ablation flipping `hard_d3_h150` from `fuc = 1058` to censored (`-1`) when $D_{\mathrm{irr}}$ is removed.
4. **Theorem 3 (Bernoulli relaxation & bilinear interaction boundaries):** Exact closed-form solution for $\dot{\sigma} = -E(A\sigma^n + B\dot{\phi}\sigma)$ (`SymPy` residual `0` for $n = 3, 5, 7$), quantitative single-hold vs. 10 dpa EUROFER97 estimates from Chakin et al. (2025), non-convex union-of-triangles conservativity theorem comparing RCC-MRx 19AS $(0.3, 0.3)$ and Linear $(0.5, 0.5)$ (global worst-case factor $\min(\eta_f, \eta_c)$; balanced-corner tolerance $\eta_c \ge 0.3614$ vs. $0.5691$ at $250\,^\circ\mathrm{C}$ $\eta_f = 4.118$, and $\eta_f \ge 1.75$ vs. impossible at $\eta_c = 0.5$), and exact $C$-independent Larson-Miller temperature shifts.
5. **Theorem 4 (Primary-source audit):** 7 verified upstream catches across Chakin et al. (2025), Liu et al. (2026) (including `IF = 0` formula bug for $T > 450\,^\circ\mathrm{C}$ and $\sigma_s(T)$ crossing zero at $451.21\,^\circ\mathrm{C}$), and Terentyev et al. (2027).

## Reproduction

Requires `g++` (C++17), `python3`, `numpy`, `sympy`, and `python-flint`.

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
PYTHONDONTWRITEBYTECODE=1 python3 -B verify.py --tamper
```

Original archive runs executed on 4 parallel CPU tasks (`-c 128`, 128 replicas/shard). All verification and tamper tests in this package run single-threaded on CPU.

## License

Code under Apache-2.0; text and data under CC BY 4.0.
