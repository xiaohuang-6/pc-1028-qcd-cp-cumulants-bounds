# PC-001028 — Exact Phase Diagram, Crossover Scaling, Certified Quadrature Bounds, and 4-Shard Audit of the Sextic Reference Model (Partial Result)

**Problem:** `PC-001028` (*Phase diagram of strongly interacting QCD matter at high baryon density*, `grand_challenge`, `nuclear`).

**Status:** **Partial result** — does **not** resolve the equilibrium phase diagram of physical three-color QCD at high baryon density. This package rigorously solves and certifies the dimensionless single-mode sextic Landau-Ginzburg reference model
$$F(z; a, b, h) = \frac{a}{2} z^2 + \frac{b}{4} z^4 + \frac{1}{6} z^6 - h z, \qquad h = \frac{3}{200} = 0.015,$$
bundles the exact solver source [solve.cpp](solve.cpp) and clean job files (`job_files/problem.json`, `job_files/README.md`, `job_files/stage.txt`), and packages compact deterministic summaries of the four `512 x 512` production shards (the `130,819,828`-byte raw shards `results_0.json`–`results_3.json` and private scheduler script `run.sbatch` remain unbundled).

## Main Results

1. **Theorem 1 — Exact catastrophe-theoretic phase diagram and coexistence curve.** Proves strict positivity ($M_V > 0$ and global minimizers $z^* > 0$ everywhere for $h > 0$), parameter-scan diffeomorphism ($\det = -18y/5 < 0$), unique $A_3$ wing critical point inside $(0,1)^2$ ($z_c \approx 0.354833410381$, $b_c \approx -0.419689163743$, $a_c \approx 0.079262547373$, $y_c \approx 0.783023696424$, $x_c \approx 0.504739511895$) with globally unique minimizer, exact closed-form coexistence curve $b_{\mathrm{coex}}(s) = 6h/s^3 - \tfrac{4}{3}s^2$, $a_{\mathrm{coex}}(s) = s^4/3 - h/s + 9h^2/s^6$ ($s > 2z_c$) satisfying the exact Clausius-Clapeyron slope $da/db = -(z_0^2+z_+^2)/2$, and exact spinodal parametrization.
2. **Theorem 2 — Crossover volume, Binder failure, kurtosis wedge, and spurious finite-$V$ peaks.** Proves the exact Ising-wing vs. tricritical crossover volume $V_\times(h) = (8/(3h))^{6/5} \in [501.0175833970,\, 501.0175833971]$ (`<= 501.017584`), so all four shards satisfy $V \le 256 < 0.510961\,V_\times$. Certifies the exact centered Binder limits ($U_4^{\mathrm{cent,Ising},*} \approx 0.270520128258$, Brézin and Zinn-Justin 1985, `doi:10.1016/0550-3213(85)90379-7`; $U_4^{\mathrm{cent,tri},*} = 1/3$, non-monotonic dip to `0.101729` at $V=256$) versus the uncentered `solve.cpp` Binder ($U_4^{\mathrm{raw}} \to 2/3$ everywhere off coexistence and finite two-well minimum $1 - (z_0^2+z_+^2)^2/(12 z_0^2 z_+^2)$). Proves the 0D kurtosis-zero wedge $3(F''')^2 = F'' F^{(4)}$ (34 certified roots; $\theta_{\mathrm{MF}} = 1/\sqrt{6}$ vs. Stephanov 2011 Eq. (10) root $\approx 0.32391$). Establishes the unconditional lower bound $2h|z_-| \le F(z_-) - F(z_+)$ and the restricted upper bound $F(z_-) - F(z_+) \le 2hz_+$ under $F(z_-) \le F(-z_+)$ (sufficiently $-z_+ \le z_{\mathrm{bar},-}$ or $|z_-| < z_+$), documenting all four counterexamples where $-z_+ > z_{\mathrm{bar},-}$ violates the unrestricted upper bound (`(ix=299..301, iy=511)` and `(a=0.8, b=-2.0)`) while confirming `(ix=0, iy=511)` satisfies $|z_-| < z_+$. Certifies the peak crossover at `iy = 511`: $V_{\mathrm{cross}} \approx 93.596840 \in (93.5, 93.7)$.
3. **Theorem 3 — Certified tail-truncation, Poisson-summation quadrature bounds, and `solve.cpp` audit.** Proves unconditionally for all $(a, b) \in [-3/5, 18/25] \times [-1, 1/2]$ and $V \in [32, 256]$ that the `solve.cpp` domain truncation error is `<= 8.659e-405` ($k=0$) / `<= 3.397e-403` ($k=4$) and total midpoint+tail error is `<= 2.704e-61` ($k=0$) / `<= 5.258e-60` ($k=4$). Documents six defects (D1–D6) verifiable directly from bundled [solve.cpp](solve.cpp) and analytic/80-digit `mpmath` checks (worst-case archived `cumulant4` row `rel_err <= 1.147e-7` at `V=64, idx=218974`; false-flattening witness at `V=256, (ix=0, iy=511)` with `U4_raw = +0.66583666` vs. `U4_cent = -526.353020`); full `1,048,576`-row aggregate statements (e.g., 0 sign flips) are author-side records from the unbundled raw shards.
4. **Theorem 4 — Bundled-file SHA-256 verification and author-side 4-shard summary.** Directly hashes on disk `solve.cpp`, `job_files/{problem.json,README.md,stage.txt}`, and the 3 `.json.gz` archives (`6×512` transects, `4×512` `slice_maxima`, `idx = 205058`). Explicitly separates the unbundled raw shards (`results_0.json`–`results_3.json`, `130,819,828` bytes, `1,048,576` rows, `94,082` rows with `U4_raw < 0`) and omitted private `run.sbatch`, whose hashes and aggregate counts are author-side records in `data/shard_audit_and_extrema.json.gz`.

## Verification

Run:

```sh
sh verify.sh
```

Verified deterministically (~7.4 s runtime; byte-exact output matching [check_output.txt](check_output.txt); `9/9` genuine fail-closed tamper tests rejected).

## Package Contents

- [README.md](README.md) — overview and quickstart.
- [proof.md](proof.md) — complete proofs of Theorems 1–4, defect audit, honest limits, and verified references (including Brézin and Zinn-Justin 1985).
- [solve.cpp](solve.cpp) — original solver source (2,628 bytes, SHA-256 `6d77fb3206ddf968890fa99f1f8fefff0b156981defed77dd4adabeee240349e`, hashed on disk).
- [job_files/problem.json](job_files/problem.json), [job_files/README.md](job_files/README.md), [job_files/stage.txt](job_files/stage.txt) — clean job metadata files (hashed on disk; private `run.sbatch` omitted).
- [verify.py](verify.py), [verify.sh](verify.sh) — self-contained deterministic verifier (stdlib + `python-flint` + `mpmath`) with `9/9` tamper tests.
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
