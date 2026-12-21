# PC-001028 — Exact Phase Diagram, Crossover Scaling, Certified Quadrature Bounds, and 4-Shard Audit of the Sextic Reference Model (Partial Result)

**Problem:** `PC-001028` (*Phase diagram of strongly interacting QCD matter at high baryon density*, `grand_challenge`, `nuclear`).

**Status:** **Partial result** — does **not** resolve the equilibrium phase diagram of physical three-color QCD at high baryon density. This package rigorously solves, certifies, and audits the dimensionless single-mode sextic Landau-Ginzburg reference model
$$F(z; a, b, h) = \frac{a}{2} z^2 + \frac{b}{4} z^4 + \frac{1}{6} z^6 - h z, \qquad h = \frac{3}{200} = 0.015,$$
and harvests all four archived `512 x 512` shards (`results_0.json`–`results_3.json`; `130,819,828` raw bytes, `1,048,576` total rows).

## Main Results

1. **Theorem 1 — Exact catastrophe-theoretic phase diagram and coexistence curve.** Proves strict positivity ($M_V > 0$ and global minimizers $z^* > 0$ everywhere for $h > 0$), parameter-scan diffeomorphism ($\det = -18y/5 < 0$), unique $A_3$ wing critical point inside $(0,1)^2$ ($z_c \approx 0.354833410381$, $b_c \approx -0.419689163743$, $a_c \approx 0.079262547373$, $y_c \approx 0.783023696424$, $x_c \approx 0.504739511895$) with globally unique minimizer, exact closed-form coexistence curve $b_{\mathrm{coex}}(s) = 6h/s^3 - \tfrac{4}{3}s^2$, $a_{\mathrm{coex}}(s) = s^4/3 - h/s + 9h^2/s^6$ ($s > 2z_c$) satisfying the exact Clausius-Clapeyron slope $da/db = -(z_0^2+z_+^2)/2$, and exact spinodal parametrization.
2. **Theorem 2 — Crossover volume, Binder failure, kurtosis wedge, and spurious finite-$V$ peaks.** Proves the exact Ising-wing vs. tricritical crossover volume $V_\times(h) = (8/(3h))^{6/5} \in [501.0175833970,\, 501.0175833971]$ (`<= 501.017584`), so all four shards satisfy $V \le 256 < 0.510961\,V_\times$. Certifies the exact centered Binder limits ($U_4^{\mathrm{cent,Ising},*} \approx 0.270520128258$, $U_4^{\mathrm{cent,tri},*} = 1/3$, non-monotonic dip to `0.101729` at $V=256$) versus the uncentered `solve.cpp` Binder ($U_4^{\mathrm{raw}} \to 2/3$ everywhere off coexistence and finite two-well minimum $1 - (z_0^2+z_+^2)^2/(12 z_0^2 z_+^2)$). Proves the 0D kurtosis-zero wedge $3(F''')^2 = F'' F^{(4)}$ (34 certified roots; $\theta_{\mathrm{MF}} = 1/\sqrt{6}$ vs. Stephanov 2011 Eq. (10) root $\approx 0.32391$) and the metastable-gap peak crossover at `iy = 511`: $V_{\mathrm{cross}} \approx 93.596840 \in (93.5, 93.7)$, explaining why `512/512` slices peak at `ix = 0` for $V = 32, 64$ vs. `0/512` for $V = 128, 256$.
3. **Theorem 3 — Certified tail-truncation, Poisson-summation quadrature bounds, and `solve.cpp` audit.** Proves unconditionally for all $(a, b) \in [-3/5, 18/25] \times [-1, 1/2]$ and $V \in [32, 256]$ that the `solve.cpp` domain truncation error is `<= 8.659e-405` ($k=0$) / `<= 3.397e-403` ($k=4$) and total midpoint+tail error is `<= 2.704e-61` ($k=0$) / `<= 5.258e-60` ($k=4$). Documents six defects (D1–D6), including worst-case raw-moment `cumulant4` cancellation (`rel_err <= 1.147e-7` at `V=64, idx=218974`; 0 sign flips across all 1,048,576 rows) and the false-flattening witness at `V=256, (ix=0, iy=511)` (`U4_raw = +0.66583666` vs. `U4_cent = -526.353020`).
4. **Theorem 4 — SHA-256-certified 4-shard dataset audit.** Verifies all 4 raw shards (`130,819,828` bytes, `1,048,576` rows, zero NaN/Inf/`-0.0`, `94,082` rows with `U4_raw < 0`), full 512-row `slice_maxima`, 6 full 512-point transects, and the wing-critical nearest grid cell `idx = 205058`.

## Verification

Run:

```sh
sh verify.sh
```

Verified deterministically (~2.5 s runtime; byte-exact output matching [check_output.txt](check_output.txt); `8/8` genuine fail-closed tamper tests rejected).

## Package Contents

- [README.md](README.md) — overview and quickstart.
- [proof.md](proof.md) — complete proofs of Theorems 1–4, defect audit, honest limits, and verified references.
- [verify.py](verify.py), [verify.sh](verify.sh) — self-contained deterministic verifier (stdlib + `python-flint` + `mpmath`) with `8/8` tamper tests.
- [check_output.txt](check_output.txt) — exact deterministic output of `sh verify.sh`.
- [candidate.json](candidate.json) — machine-readable partial-result record.
- [log.md](log.md) — concise audit and verification log.
- `data/shard_audit_and_extrema.json.gz` (6,365 bytes gz / 24,406 bytes raw)
- `data/slices_and_coexistence.json.gz` (496,114 bytes gz / 1,205,948 bytes raw)
- `data/phase_diagram_exact.json.gz` (14,654 bytes gz / 37,712 bytes raw)

## Key Honest Limit

This contribution analyzes only the 0D single-mode sextic reference model in `solve.cpp`; it provides no physical QCD gauge-ensemble results, continuum limits, 3D Ising exponents, or color-superconductivity predictions.

## Reproduction and provenance

Run `sh verify.sh` in this directory. The recorded output is in [check_output.txt](check_output.txt). The derivation is in [proof.md](proof.md) and the research summary in [log.md](log.md).

[Timestamped research trajectory](trace/events.jsonl) includes the recoverable research tool calls, their outputs and final verification. Each row is one pair. Timestamps are in UTC. Earlier screening results need not be part of the proof. Event names beginning with A refer to Antigravity and C to Codex. The last row records a fresh run of the packaged check. Failed attempts are retained where logged. The source harness may have truncated output. External works may be represented by their locators. Private conversation, internal reasoning, unrelated operations, local identifiers and access details are excluded or redacted. Historical commands depend on session state and should not be executed.

Original text and data are offered under CC BY 4.0 and original code under Apache-2.0. External sources remain subject to their own terms.
