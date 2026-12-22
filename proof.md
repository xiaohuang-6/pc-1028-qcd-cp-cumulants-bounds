# PC-001028 — Exact Catastrophe-Theoretic Phase Diagram, Finite-Volume Crossover Scaling, Certified Quadrature Error Bounds, and 4-Shard Audit of the Sextic Landau-Ginzburg Reference Model

**Claim type:** Partial result (rigorous analysis of the dimensionless single-mode sextic reference model archived for `PC-001028`, together with bundled solver/job metadata verification and an author-side summary archive of the unbundled 4-shard production run; does **not** resolve the equilibrium phase diagram of physical three-color QCD at high baryon density in the thermodynamic and continuum limits).

**Scope note on indexing and rounding:** Grid coordinates are 0-based: `ix, iy in {0, ..., 511}`, linear row index `idx = 512 * iy + ix in {0, ..., 262143}`, cell centers `x = (ix + 1/2)/512`, `y = (iy + 1/2)/512`. Every reported `<=` upper bound is strictly rounded **up** (ceiling) and every reported `>=` lower bound is strictly rounded **down** (floor) via exact `fractions.Fraction` or FLINT `arb` endpoint arithmetic (`arf.man_exp()`), verified deterministically by [verify.py](verify.py) (`sh verify.sh`).

---

## 1. Model Definition and Connection to the QCD Critical-Point Literature

The `PC-1028` solver (`solve.cpp`, `case 1028`) evaluates moments of the dimensionless zero-dimensional Boltzmann measure
$$d\mu_V(z) = Z_V^{-1} \exp[-V F(z; a, b, h)]\,dz, \qquad Z_V(a, b, h) = \int_{\mathbb{R}} e^{-V F(z; a, b, h)}\,dz,$$
with sextic Landau-Ginzburg potential (at `c = 0`)
$$F(z; a, b, h) = \frac{a}{2} z^2 + \frac{b}{4} z^4 + \frac{1}{6} z^6 - h z, \qquad h = \frac{3}{200} = 0.015,$$
across four volumes $V \in \{32, 64, 128, 256\}$ on the $512 \times 512$ scan grid
$$a(x, y) = \frac{6}{5}\!\left(x - \frac{1}{2}\right) + \frac{3}{25} y^2, \qquad b(y) = \frac{1}{2} - \frac{3}{2} y^2, \qquad (x, y) \in (0, 1)^2.$$
The parameter scan spans $b \in \bigl[\tfrac{1}{2} - \tfrac{3}{2}(\tfrac{1023}{1024})^2,\, \tfrac{1}{2} - \tfrac{3}{2}(\tfrac{1}{1024})^2\bigr] \subset [-1, 0.5]$ (both endpoints attained at `iy = 511` and `iy = 0`) and $a \in [-0.6, 0.72]$.

In the QCD phase-diagram literature, a $\phi^6$ effective potential (Halasz et al. 1998, Phys. Rev. D 58, 096007, `hep-ph/9804290`, Sec. V, Eq. (14); Stephanov, Rajagopal, and Shuryak 1998, Phys. Rev. Lett. 81, 4816, `hep-ph/9806219`, Eq. (1)) captures the generic topology of a chiral tricritical point ($a = b = h = 0$) whose first-order triple line ($b < 0, a = \tfrac{3}{16}b^2, h = 0$) splits at nonzero explicit symmetry-breaking field ($h \neq 0$, analogous to finite light-quark mass) into two first-order wing surfaces terminating on Ising-class wing critical lines (Griffiths 1970, Phys. Rev. Lett. 24, 715; Blume, Emery, and Griffiths 1971, Phys. Rev. A 4, 1071; Griffiths 1973, Phys. Rev. B 7, 545). Near the critical point, the quartic cumulant $\kappa_4$ changes sign across a wedge flanking the crossover line (Stephanov 2011, Phys. Rev. Lett. 107, 052301, `arXiv:1104.1627`, Secs. II–III, Eqs. (1)–(10)).

However, the `PC-1028` model is strictly a zero-dimensional (single-mode) controlled testbed: it contains no spatial gradient term, no gauge fields, no $N_f = 2+1$ quark masses, no baryon/charge/strangeness chemical-potential coupling, no lattice continuum limit, and no color-superconducting (2SC/CFL) diquark order parameter (cf. Fukushima and Hatsuda 2011, Rept. Prog. Phys. 74, 014001, `arXiv:1005.4814`, Secs. 4.1, 6, and 9; Annala et al. 2020, Nature Physics 16, 907, `arXiv:1903.09121`; Borsanyi et al. 2020, Phys. Rev. Lett. 125, 052001, `arXiv:2002.02821`; Bazavov et al. 2020, Phys. Rev. D 101, 074502, `arXiv:2001.08530`; Fu, Pawlowski, and Rennecke 2020, `arXiv:1909.02991`; NSAC 2023 Long Range Plan, Sec. 3.3.1.5, p. 32). Theorems 1–3 apply analytically to the `PC-1028` sextic reference model and bundled solver `solve.cpp`; Theorem 4 distinguishes files directly hashed in this repository from author-side records summarizing unbundled raw shards.

For each grid point, `solve.cpp` outputs 11 columns: `x, y, a, b, c, h, mean, susceptibility, cumulant4, Binder, extra`, where
$$M_k = \langle z^k \rangle_V, \quad M = M_1, \quad \chi_V = V(M_2 - M_1^2), \quad \kappa_{4,V} = \mu_4 - 3\mu_2^2, \quad U_{4,V}^{\mathrm{raw}} = 1 - \frac{M_4}{3 M_2^2},$$
with centered moments $\mu_n = \langle (z - M)^n \rangle_V$. We contrast $U_{4,V}^{\mathrm{raw}}$ against the **centered** Binder parameter
$$U_{4,V}^{\mathrm{cent}} = 1 - \frac{\mu_4}{3 \mu_2^2} = -\frac{\kappa_{4,V}}{3 \mu_2^2}.$$

---

## 2. Theorem 1 — Exact Catastrophe-Theoretic Phase Diagram, Wing Critical Point, and Closed-Form First-Order Coexistence Curve

**Statement.** For every $(a, b) \in \mathbb{R}^2$, $h > 0$, and $V > 0$:

1. **Strict positivity and absence of negative-well thermodynamic transitions.**
   - $F(z) - F(-z) = -2 h z < 0$ for all $z > 0$, and $F'(0) = -h < 0$. Hence every global minimizer satisfies $z^* > 0$, and every negative local minimizer $z_- < 0$ is strictly metastable with $F(z_-) > F(-z_-) \ge \min_z F(z)$.
   - Pairing $z$ with $-z$ gives
     $$M_V(a, b, h) = \frac{\int_0^\infty z\,e^{-V F_{\mathrm{even}}(z)}\,\sinh(V h z)\,dz}{\int_0^\infty e^{-V F_{\mathrm{even}}(z)}\,\cosh(V h z)\,dz} > 0,$$
     where $F_{\mathrm{even}}(z) = \frac{a}{2} z^2 + \frac{b}{4} z^4 + \frac{1}{6} z^6$.
   - Super-exponential $e^{-V z^6/6}$ confinement makes $Z_V(a,b,h)$ entire on $\mathbb{C}^3$ and $f_V = -V^{-1}\ln Z_V$ real-analytic for every finite $V > 0$, with exact fluctuation-response identities $\partial M_V/\partial h = \chi_V = V\mu_2 > 0$, $\partial^3 M_V/\partial h^3 = V^3 \kappa_{4,V}$, and $\partial M_V/\partial a = -\tfrac{V}{2}\mathrm{Cov}_V(z, z^2)$.

2. **Diffeomorphism of the parameter scan.** The map $(x, y) \mapsto (a, b)$ has Jacobian
   $$\det \frac{\partial(a, b)}{\partial(x, y)} = \det \begin{pmatrix} 6/5 & (6/25)y \\ 0 & -3y \end{pmatrix} = -\frac{18}{5} y < 0 \qquad \forall\, y \in (0, 1),$$
   so it is a smooth diffeomorphism from $(0, 1)^2$ onto its image in the $(a, b)$ plane.

3. **Unique wing critical point ($A_3$ cusp) and global uniqueness of its minimizer.** For fixed $h > 0$, the cusp system $F'(z) = F''(z) = F'''(z) = 0$ has a unique real solution:
   $$z_c = \left(\frac{3h}{8}\right)^{1/5}, \qquad b_c = -\frac{10}{3} z_c^2, \qquad a_c = 5 z_c^4,$$
   with $F^{(4)}(z_c) = 40 z_c^2 > 0$ and $F^{(5)}(z_c) = 120 z_c > 0$. Setting $u = z - z_c$ yields the exact polynomial identity
   $$F(z_c + u; a_c, b_c, h) - F(z_c; a_c, b_c, h) = \frac{u^4}{6}\bigl[(u + 3 z_c)^2 + z_c^2\bigr] > 0 \qquad \forall\, u \neq 0,$$
   proving that $z_c$ is the unique strict global minimizer at $(a_c, b_c, h)$. For $h = 3/200$, certified FLINT `arb` (80-digit) enclosures place the cusp strictly inside $(0, 1)^2$:
   - $z_c \in [0.354833410381,\, 0.354833410382]$,
   - $b_c \in [-0.419689163743,\, -0.419689163742]$,
   - $a_c \in [0.079262547373,\, 0.079262547374]$,
   - $y_c \in [0.783023696424,\, 0.783023696425]$,
   - $x_c \in [0.504739511894,\, 0.504739511895]$.

4. **Exact closed-form first-order coexistence curve and spinodals.** For $b < b_c$ ($y > y_c$), global coexistence between two positive non-degenerate minima $0 < z_0 < z_+$ with $s = z_0 + z_+ > 2 z_c$ and $m = z_0 z_+ = 3h/s^3 > 0$ is parameterized bijectively by
   $$b_{\mathrm{coex}}(s) = 2m - \frac{4}{3} s^2 = \frac{6h}{s^3} - \frac{4}{3} s^2, \qquad a_{\mathrm{coex}}(s) = \frac{s^4 - s^2 m + 3 m^2}{3} = \frac{s^4}{3} - \frac{h}{s} + \frac{9 h^2}{s^6},$$
   with exact factorization
   $$F(z; a_{\mathrm{coex}}, b_{\mathrm{coex}}, h) - F(z_0; a_{\mathrm{coex}}, b_{\mathrm{coex}}, h) = \frac{1}{6}(z - z_0)^2 (z - z_+)^2 \bigl[(z + s)^2 + m\bigr] \ge 0.$$
   Since $(z + s)^2 + m \ge m > 0$ everywhere, $z_0$ and $z_+$ are the unique global minimizers. Moreover, $b_{\mathrm{coex}}'(s) = -18h/s^4 - \tfrac{8}{3} s < 0$ strictly for all $s > 0$, mapping $(2z_c, \infty)$ bijectively onto $(-\infty, b_c)$, and the coexistence slope obeys the exact Clausius-Clapeyron relation
   $$\frac{da_{\mathrm{coex}}}{db} = \frac{a_{\mathrm{coex}}'(s)}{b_{\mathrm{coex}}'(s)} = -\frac{s^2 - 2m}{2} = -\frac{z_0^2 + z_+^2}{2}.$$
   As $h \to 0^+$ ($m \to 0^+$), this reduces to the triple line $a = \tfrac{3}{16} b^2$; as $b \to b_c^-$, $\Delta z = z_+ - z_0 = \sqrt{\tfrac{6}{5}(b_c - b)}\bigl(1 + O(b_c - b)\bigr)$ (mean-field $\beta = 1/2$). The spinodal locus $F'(z) = F''(z) = 0$ is parameterized exactly by
   $$b_{\mathrm{sp}}(z) = -2 z^2 - \frac{h}{2 z^3}, \qquad a_{\mathrm{sp}}(z) = z^4 + \frac{3 h}{2 z}, \qquad z \in \mathbb{R} \setminus \{0\},$$
   whose two positive branches $z \in (0, z_c)$ and $z \in (z_c, \infty)$ meet at the cusp $z_c$, while $z < 0$ traces the metastable negative-well spinodal.

**Proof sketch.** Part (1) follows immediately from odd/even decomposition of $F(z)$ and differentiation under the integral sign (justified by dominated convergence via $e^{-V z^6/6}$). Part (2) is direct computation of the upper-triangular Jacobian. Part (3): $F'''(z) = 20 z^3 + 6 b z = 0$ gives $z = 0$ (excluded since $F'(0) = -h \neq 0$) or $b = -\tfrac{10}{3} z^2$; substituting into $F''(z) = 5 z^4 + 3 b z^2 + a = 0$ yields $a = 5 z^4$, and $F'(z) = \tfrac{8}{3} z^5 - h = 0$ uniquely fixes $z_c = (3h/8)^{1/5}$. The shifted potential identity is verified identically in $\mathbb{Q}[u, z_c]$ inside [verify.py](verify.py). Part (4): any sextic with two double roots $z_0, z_+$ satisfies $P(z) = \tfrac{1}{6}(z^2 - sz + m)^2(z^2 + pz + q)$; vanishing of the $z^5$ coefficient forces $p = 2s$, and vanishing of the $z^3$ coefficient gives $2s(s^2 + m - q) = 0$, hence $q = s^2 + m$ (since $s > 0$). Matching the $z^4, z^2, z^1$ terms produces $b_{\mathrm{coex}}, a_{\mathrm{coex}}, h$, verified identically in $\mathbb{Q}[z, s, m]$ inside [verify.py](verify.py). Uniqueness of $a_{\mathrm{coex}}$ at fixed $b < b_c$ follows from strict monotonicity $b_{\mathrm{coex}}'(s) < 0$ and the positivity $(z+s)^2 + m \ge m > 0$ (no third global minimum can exist). The Clausius-Clapeyron relation follows from differentiating $F(z_0) = F(z_+)$ along coexistence using $F'(z_0) = F'(z_+) = 0$: $\tfrac{1}{2}(z_+^2 - z_0^2)\,da + \tfrac{1}{4}(z_+^4 - z_0^4)\,db = 0$. Direct substitution verifies $F'(z) = F''(z) = 0$ on $(a_{\mathrm{sp}}(z), b_{\mathrm{sp}}(z))$. $\square$

**Certified benchmark values ($h = 3/200$):**
- At $b = -1$ ($y = 1$): $a_{\mathrm{coex}} \approx 0.221132165175$, $x_{\mathrm{coex}} \approx 0.584276804313$, $z_0 \approx 0.0693326600$, $z_+ \approx 0.8460864438$.
- At `iy = 511` ($b = \tfrac{1}{2} - \tfrac{3}{2}(\tfrac{1023}{1024})^2 \approx -0.9970717430$): $a_{\mathrm{coex}} \approx 0.220078693533$, $x_{\mathrm{coex}} \approx 0.583594128410$, barrier height $\Delta F_{\mathrm{bar}} = F(z_{\mathrm{bar}}) - F(z_0) \approx 0.0075578708$ (so $256\,\Delta F_{\mathrm{bar}} \approx 1.934815$, still shallow at $V = 256$).
- Across all 60 sampled coexistence points plus 4 special points (`b=-1`, `iy=511, 480, 448`), max residual in $(a, b)$ is `<= 3.425e-16`; across all three spinodal branches, max residual in $(F', F'')$ is `<= 2.304e-16`.

---

## 3. Theorem 2 — Crossover Volume $V_\times(h)$, Failure of the Uncentered Binder Estimator, Kurtosis Sign Wedge, and Spurious Finite-Volume Peaks

**Statement.**

1. **Exact Ising-wing versus tricritical crossover volume.** Writing $u = z_c w$ at $(a_c, b_c, h)$ yields
   $$V\bigl[F(z_c + u) - F(z_c)\bigr] = \Lambda\!\left(\frac{5}{3} w^4 + w^5 + \frac{1}{6} w^6\right), \qquad \Lambda \equiv V z_c^6 = \frac{V}{V_\times(h)}, \qquad V_\times(h) = \left(\frac{8}{3h}\right)^{6/5}.$$
   For $h = 3/200$, $V_\times(3/200) \in [501.0175833970,\, 501.0175833971]$ (`<= 501.017584`), so all four simulated volumes obey $V \le 256$ with $256 / V_\times \le 0.510961 < 1$: **none** enters the asymptotic Ising wing-critical regime $\Lambda \gg 1$.
   - As $\Lambda \to \infty$ (Ising wing limit): $M_V \to z_c$, $\chi_V V^{-1/2} \to c_\chi^{\mathrm{Ising}} = \sqrt{\frac{3}{5 z_c^2}}\,\frac{\Gamma(3/4)}{\Gamma(1/4)} \in [0.7378258048,\, 0.7378258049]$,
     $$U_{4,V}^{\mathrm{cent}} \to U_4^{\mathrm{cent,Ising},*} = 1 - \frac{\Gamma(5/4)\Gamma(1/4)}{3\Gamma(3/4)^2} \in [0.270520128257,\, 0.270520128258]$$
     (the universal zero-mode mean-field Ising Binder cumulant constant of Brézin and Zinn-Justin 1985, Nucl. Phys. B **257**, 867–893, `doi:10.1016/0550-3213(85)90379-7`), whereas $U_{4,V}^{\mathrm{raw}} \to 2/3$.
   - As $\Lambda \to 0^+$ (tricritical $z^6/6$ limit): $\chi_V V^{-2/3} \to c_\chi^{\mathrm{tri}} = \frac{\Gamma(1/2)}{\Gamma(1/6)}\,6^{1/3} \in [0.5786165196,\, 0.5786165197]$ and
     $$U_{4,V}^{\mathrm{cent}} \to U_4^{\mathrm{cent,tri},*} = 1 - \frac{\Gamma(5/6)\Gamma(1/6)}{3\Gamma(1/2)^2} = 1 - \frac{2\pi}{3\pi} = \frac{1}{3} \quad \text{exact.}$$
   - Between these limits, `U4_cent` exhibits a non-monotonic dip reaching `0.101729` at $V = 256$ ($\Lambda \approx 0.511$) before climbing back to `0.269774` at $V = 2^{20}$, while `U4_raw` rises monotonically from `0.306350` ($V=128$) to `0.659064` ($V=2^{20}$) toward $2/3$.

2. **Pathology of the uncentered Binder parameter $U_{4,V}^{\mathrm{raw}}$ at $h > 0$.**
   - *False flattening everywhere off coexistence:* Whenever $(a, b)$ has a unique non-degenerate global minimizer $z^* > 0$ with $k = F''(z^*) > 0$, Laplace expansion gives $z = z^* + \epsilon$ with $\mathbb{E}[\epsilon^2] = (Vk)^{-1} + O(V^{-2})$ and $\mathbb{E}[\epsilon] = O(V^{-1})$. Expanding $M_4/M_2^2 = 1 + 4\mathbb{E}[\epsilon^2]/(z^*)^2 + O(V^{-2})$ cancels $\mathbb{E}[\epsilon]$ identically and yields
     $$U_{4,V}^{\mathrm{raw}} = \frac{2}{3} - \frac{4}{3 V (z^*)^2 F''(z^*)} + O(V^{-2}) \xrightarrow{V \to \infty} \frac{2}{3}.$$
     Thus `solve.cpp`'s Binder flattens to $2/3$ in the ordered phase, throughout the smooth crossover, and even at the wing critical point—not merely at first-order coexistence.
   - *Two-well coexistence contrast:* For a two-point mixture $(1-p)\delta_{z_0} + p\delta_{z_+}$ ($0 < z_0 < z_+$, $p \in (0, 1)$), the centered Binder obeys the exact identity
     $$U_4^{\mathrm{cent}}(p) = 2 - \frac{1}{3 p (1 - p)},$$
     which attains $2/3$ only at $p = 1/2$, vanishes at $p = \tfrac{1}{2}(1 \pm 1/\sqrt{3})$, and diverges to $-\infty$ as $p \to 0^+$ or $1^-$ (regularized by finite well widths to the classic $-O(V)$ dip of Challa, Landau, and Binder 1986, Phys. Rev. B 34, 1841; cf. Binder 1981, Z. Phys. B 43, 119). By contrast, $U_4^{\mathrm{raw}}(p) = 1 - \frac{(1-p)z_0^4 + p z_+^4}{3[(1-p)z_0^2 + p z_+^2]^2}$ attains a **finite** global minimum at $p^* = \frac{z_0^2}{z_0^2 + z_+^2} \in (0, 1/2)$ equal to
     $$U_{4,\min}^{\mathrm{raw}}(z_0, z_+) = 1 - \frac{(z_0^2 + z_+^2)^2}{12 z_0^2 z_+^2}.$$
     At $b = -1$, $U_{4,\min}^{\mathrm{raw}} \approx -11.57724684$ (and is negative iff $z_+/z_0 > \sqrt{2} + \sqrt{3}$).

3. **Tree-level kurtosis sign wedge (realizing Stephanov 2011 in 0D).** Around a unique non-degenerate minimum $z^*$ with derivatives $k = F''(z^*)$, $g_3 = F'''(z^*)$, $g_4 = F^{(4)}(z^*)$, perturbative expansion in $1/V$ yields
   $$\kappa_{4,V} = \frac{3 g_3^2 - k g_4}{V^3 k^5} + O(V^{-4}),$$
   matching Stephanov (2011, `arXiv:1104.1627`, Eq. (3)) upon identifying $\lambda_3 = g_3/2$, $\lambda_4 = g_4/6$, $\xi = k^{-1/2}$. Thus $\kappa_{4,V} < 0$ (equivalently $U_{4,V}^{\mathrm{cent}} > 0$) whenever $3(F''')^2 < F'' F^{(4)}$. Near $(z_c, b_c)$ for $b = b_c + \delta b$ ($\delta b > 0$), setting $z - z_c = w\sqrt{\delta b}$ gives the leading-order boundary $80 z_c^4(50 w^2 - 1) = 0$, i.e., $w = \pm 1/(5\sqrt{2})$, corresponding in mean-field Ising linear parametric coordinates ($M = R^{1/2}\theta$, $t = R(1-\theta^2)$, $H \propto R^{3/2}\theta(1 - \tfrac{2}{3}\theta^2)$) to
   $$|\theta_{\mathrm{MF}}| = \frac{1}{\sqrt{6}} \in [0.40824829,\, 0.40824830],$$
   compared to the linear parametric model root of $81 - 783\theta^2 + 105\theta^4 - 5\theta^6 + 2\theta^8 = 0$ ($\beta = 1/3, \delta = 5$; Stephanov 2011, Eq. (10)), $|\theta_0| \in [0.323909,\, 0.323910]$. Globally for $b > b_c$, note that $b_{\mathrm{sp}}'(z) = (3h - 8z^5)/(2z^4)$ is positive on $(0, z_c)$ and negative on $(z_c, \infty)$, so $\max_{z > 0} b_{\mathrm{sp}}(z) = b_{\mathrm{sp}}(z_c) = b_c$, whence $F''(z) = 2z^2(b - b_{\mathrm{sp}}(z)) > 0$ for all $z > 0$ on $F'(z) = 0$. Consequently, $F'(z) = 0$ determines $a(z) = (h - z^5 - b z^3)/z$ with $da/dz = -F''(z)/z < 0$, giving a bijection between $z \in (0, \infty)$ and $a \in (-\infty, \infty)$ (and a unique positive global minimizer for every $(a, b)$ with $b > b_c$). Clearing $z > 0$ from $3(F''')^2 - F''F^{(4)} = 0$ yields the polynomial equation
   $$P(z; b) \equiv 6\bigl[16 z^3(10 z^4 + 6 b z^2 + b^2) - h(10 z^2 + b)\bigr] = 960 z^7 + 576 b z^5 + 96 b^2 z^3 - 60 h z^2 - 6 b h = 0.$$
   - At $b = 0$: $P(z; 0) = 60 z^2(16 z^5 - h)$ has the unique positive root $z = (h/16)^{1/5}$.
   - For $b > 0$: the coefficients of $P(z; b)$ in descending degree have sign pattern `(+, +, +, -, -)` (one sign change), with $P(0) = -6bh < 0$ and $P(+\infty) = +\infty$, so by Descartes' rule of signs there is **exactly one** positive root (and $\kappa_{4,V} < 0$ for all larger $a > a_{\mathrm{zero}}(b)$).
   - For $b \in (b_c, 0)$: set $c := -b/10 > 0$ and $z^2 = c t$ ($t > 0$). Then $P/(60 c) = 16 c^{5/2} t^{3/2}(t^2 - 6t + 10) - h(t - 1)$. Because $t^2 - 6t + 10 = (t - 3)^2 + 1 \ge 1 > 0$, any positive root requires $t > 1$ and satisfies
     $$g(t) \equiv \frac{t^{3/2}(t^2 - 6t + 10)}{t - 1} = \frac{h}{16 c^{5/2}}.$$
     Differentiating gives the exact logarithmic derivative
     $$\frac{g'(t)}{g(t)} = \frac{5(t - 3)(t^2 - 2t + 2)}{2 t (t - 1)(t^2 - 6t + 10)}.$$
     Since $t^2 - 2t + 2 = (t - 1)^2 + 1 > 0$, $g$ decreases strictly on $(1, 3)$ and increases strictly on $(3, \infty)$, with $g(1^+) = g(+\infty) = +\infty$ and unique global minimum $g(3) = 3\sqrt{3}/2$. Since $16(-b_c/10)^{5/2} g(3) = h$, the condition $b > b_c$ is equivalent to $h/(16 c^{5/2}) > g(3)$, proving **exactly two** positive roots (with the smaller-$z$ root tending to $0^+$ and $a \to +\infty$ as $b \to 0^-$).
   The exact identities for $P(z; b)$, the numerator of $g'(t)/g(t)$, the threshold at $b_c$, the $b = 0$ root, and all 34 numerical roots in `data/phase_diagram_exact.json.gz` (2 roots for each of 10 sampled $b \in (b_c, 0)$, 1 root for each of 14 sampled $b > 0$) are certified in [verify.py](verify.py).

4. **Metastable gap bounds (restricted upper bound) and spurious $V = 32, 64$ susceptibility peaks.** Whenever $F$ possesses a positive global minimum $z_+ > 0$ and a negative local minimum $z_- < 0$, the exact oddness relation $F(z) - F(-z) = -2 h z$ gives:
   - *Unconditional lower bound:* Because $z_+$ is a global minimizer, $F(z_+) \le F(-z_-) = F(z_-) - 2 h |z_-|$, so
     $$2 h |z_-| \le F(z_-) - F(z_+)$$
     holds without further assumption.
   - *Restricted upper bound:* Because $F(-z_+) = F(z_+) + 2 h z_+$, the upper bound
     $$F(z_-) - F(z_+) \le 2 h z_+$$
     holds **if and only if** $F(z_-) \le F(-z_+)$. In particular, let $z_{\mathrm{bar},-} \in (z_-, 0)$ be the negative local maximum (barrier), which exists because $F'(0) = -h < 0$ while $F'$ becomes positive immediately to the right of $z_-$. By Descartes' rule of signs on $-F'(-u) = u^5 + b u^3 + a u + h$ ($u > 0$, $h > 0$), the coefficient pattern $(+, \operatorname{sgn}(b), \operatorname{sgn}(a), +)$ has at most two sign changes, so $F'$ has at most two negative real roots counted with multiplicity. Hence $z_-$ and $z_{\mathrm{bar},-}$ are the unique (simple) negative roots of $F'$, with $F' < 0$ on $(-\infty, z_-)$ and $F' > 0$ on $(z_-, z_{\mathrm{bar},-})$, making $z_-$ the unique global minimizer of $F$ on $(-\infty, z_{\mathrm{bar},-}]$. Therefore, the sufficient barrier condition **$-z_+ \le z_{\mathrm{bar},-}$** implies $F(z_-) \le F(-z_+)$ and hence $F(z_-) - F(z_+) \le 2 h z_+$. The stronger sufficient condition **$|z_-| < z_+$** (equivalently $-z_+ < z_-$; note $|z_-| = z_+$ is impossible for $h > 0$ since $F'(z_+) + F'(-z_+) = -2h < 0$) implies $-z_+ < z_- < z_{\mathrm{bar},-}$, yielding the strict inequality $F(z_-) - F(z_+) < 2 h z_+$.
   - *Failure without the hypothesis:* When $-z_+ > z_{\mathrm{bar},-}$ (so $-z_+$ lies on the right side of the negative barrier), the unrestricted upper bound fails both inside the scan grid (just past coexistence along `iy = 511`) and outside it, while the lower bound continues to hold (all intervals verified in 80-digit FLINT `arb` inside [verify.py](verify.py)):
     - `(ix = 299, iy = 511)`: $\Delta F_{\mathrm{neg}} \in [0.02489949,\, 0.02489950]$ vs. $2 h z_+ \in [0.00207395,\, 0.00207396]$;
     - `(ix = 300, iy = 511)`: $\Delta F_{\mathrm{neg}} \in [0.02556772,\, 0.02556773]$ vs. $2 h z_+ \in [0.00205081,\, 0.00205082]$;
     - `(ix = 301, iy = 511)`: $\Delta F_{\mathrm{neg}} \in [0.02621177,\, 0.02621178]$ vs. $2 h z_+ \in [0.00202821,\, 0.00202822]$;
     - `(a = 0.8, b = -2.0)` (outside the scan grid): $\Delta F_{\mathrm{neg}} \in [0.05499400,\, 0.05499401]$ vs. $2 h z_+ \in [0.00056299,\, 0.00056300]$.
   - *Witness `(ix = 0, iy = 511)`:* At `(ix = 0, iy = 511)` ($a \approx -0.47906239$, $b \approx -0.99707174$), $z_- \approx -1.15927230$, $z_{\mathrm{bar},-} \approx -0.03124772$, and $z_+ \approx 1.16577871$, so $|z_-| < z_+$ (and hence $-z_+ < z_- < z_{\mathrm{bar},-}$ and $F(z_-) \le F(-z_+)$) holds. Therefore $0.03477816 \le \Delta F_{\mathrm{neg}} \le 0.03497337$ (exact $\Delta F_{\mathrm{neg}} \in [0.03487632,\, 0.03487633]$) remains valid. Thus at $V = 32$ and $V = 64$, $V \Delta F_{\mathrm{neg}} \approx 1.12$ and $2.23$ leave substantial metastable weight in $z_-$, producing huge pseudo-coexistence susceptibility peaks (`chi = 31.5958` and `30.4555`) that exceed the true $z_0 \leftrightarrow z_+$ coexistence peak and force all `512/512` fixed-$y$ slices (in the author-side shard summary) to peak at the left boundary `ix = 0`. Direct 80-digit `mpmath` integration along `iy = 511` proves that $\chi_V(a_{\mathrm{coex}})$ overtakes $\chi_V(a(0, y_{511}))$ at $V_{\mathrm{cross}} \approx 93.596840 \in (93.5, 93.7)$, explaining the transition between $V = 64$ and $V = 128$.

**Proof.** All algebraic identities (`Q[p, z_0, z_+]`, exact Gamma-function evaluations, Stephanov Eq. (10) sign-change bracket, 34 kurtosis-wedge roots, restricted $\Delta F_{\mathrm{neg}}$ bracket plus all four counterexamples where $-z_+ > z_{\mathrm{bar},-}$, `V_cross` bracket, and all 10 volumes of the wing critical trajectory with max discrepancy `<= 1.011e-16`) are verified directly in [verify.py](verify.py). $\square$

---

## 4. Theorem 3 — Certified Domain-Truncation and Poisson-Summation Quadrature Bounds, plus Forensic Audit of `solve.cpp`

**Statement.** For every $(a, b) \in [-3/5,\, 18/25] \times [-1,\, 1/2]$, $h = 3/200$, $V \in [32, 256]$, and moment index $k \in \{0, 1, 2, 3, 4\}$, let $I_k = \int_{\mathbb{R}} z^k e^{-V F(z)}\,dz$ and let $I_k^{\mathrm{mid}} = \Delta z \sum_{j=0}^{2047} z_j^k e^{-V F(z_j)}$ be the `solve.cpp` composite midpoint sum on $[-5/2,\, 5/2]$ with $\Delta z = 5/2048$ and $z_j = (j + \tfrac{1}{2})\Delta z - \tfrac{5}{2}$. Then:

1. **Exact tail-truncation bound ($|z| \ge 5/2$, all $V \ge 32$).**
   - On $|z| \ge 5/2$, $F(z)/z^6 \ge c_{\min} = \tfrac{1}{6} - \tfrac{1}{4}(2/5)^2 - \tfrac{3}{10}(2/5)^4 - \tfrac{3}{200}(2/5)^5 = \tfrac{55703}{468750} > 0.118833$. Setting $\alpha = 32 c_{\min} (5/2)^5$, we have $F(z) \ge c_{\min}(5/2)^5 |z|$, and $\alpha (5/2) > 928 > 2k$ implies $z^k e^{-\alpha z}$ is strictly decreasing and convex on $[5/2, \infty)$. By Hermite-Hadamard, both the continuous tail and the omitted discrete midpoint tail satisfy
     $$T_k^{\mathrm{disc}} \le 2 \int_{5/2}^{\infty} z^k e^{-\alpha z}\,dz = 2 e^{-\frac{5}{2}\alpha} \sum_{j=0}^{k} \frac{k!}{j!} \frac{(5/2)^j}{\alpha^{k-j+1}}.$$
   - On $[0, 1/25]$, $F(z)/z \le \tfrac{9}{25} z + \tfrac{1}{8} z^3 + \tfrac{1}{6} z^5 - \tfrac{3}{200} \le -0.00059198 < 0$, so $Z_V \ge 1/25 = 0.04$ for all $V > 0$.
   - Hence the normalized tail satisfies $T_k^{\mathrm{disc}}/Z_V \le 8.659 \times 10^{-405}$ ($k = 0$) and $\le 3.397 \times 10^{-403}$ ($k = 4$).

2. **Certified all-parameter Poisson-summation quadrature bound ($V \in [32, 256]$).**
   - Since $g_k(z) = z^k e^{-V F(z)}$ is entire and decays super-exponentially in horizontal strips, shifting the Fourier contour to $\mathrm{Im}(z) = \pm \eta$ with $\eta = 1/10$ in the midpoint Poisson summation formula $S_m(g_k) = \sum_{n \in \mathbb{Z}} (-1)^n \hat g_k(2\pi n/\Delta z)$ gives
     $$\frac{|S_m(g_k) - I_k|}{Z_V} \le \frac{2 e^{-2\pi\eta/\Delta z}}{1 - e^{-2\pi\eta/\Delta z}} \cdot \frac{\int_{\mathbb{R}} |x + i\eta|^k e^{-V[\mathrm{Re}\,F(x+i\eta) - F_{\min}]}\,dx}{Z_V e^{V F_{\min}}}.$$
   - On $|x| \ge 2$, $F(x)/x^6 \ge \tfrac{1631}{19200} > 0$, so every global minimizer $z^*$ lies in $(0, 2)$. On $|z| \le 41/20$, $|F''(z)| \le 5(41/20)^4 + 3(41/20)^2 + 18/25 \le 102$. Choosing half-width $d = (51 V)^{-1/2} \le (51 \cdot 32)^{-1/2} < 1/20$ guarantees $[z^* - d, z^* + d] \subset [-41/20, 41/20]$ and $Z_V e^{V F_{\min}} \ge 2/(e\sqrt{51 \cdot 256}) \ge 0.00643917$.
   - Globally, splitting $\tfrac{1}{6} x^6 = \tfrac{1}{12} x^6 + \tfrac{1}{12} x^6$ with $\tfrac{1}{12} x^6 - \tfrac{1}{4} x^4 + \tfrac{1}{3} = \tfrac{(x^2-2)^2(x^2+1)}{12} \ge 0$ and AM-GM bounds on $x^2$ and $|x|$ yields $F(x) \ge -179/240$ for all $x \in \mathbb{R}$.
   - For $\eta = 1/10$, $P_{\mathrm{diff}}(x) = F(x) - \mathrm{Re}\,F(x+i\eta) \le \eta^2\bigl(\tfrac{5}{2} x^4 + \tfrac{29}{40} x^2 + \tfrac{37}{100}\bigr)$. Splitting $\mathbb{R}$ into $|x| \le 2$ (where $F(x) - F_{\min} \ge 0$ and $V \le 256$ bounds the exponential) and $|x| > 2$ (where $F_{\min} \le F(0) = 0$ and $\mathrm{Re}\,F(x+i\eta)/x^6 \ge c_{\eta,2} \approx 0.07818698 > 0$, using $V \ge 32$) produces the strictly rounded-up total error bounds (`mid + tail`):
     $$\frac{|I_0^{\mathrm{mid}} - I_0|}{Z_V} \le 2.704 \times 10^{-61} \;(\log_{10} \le -60.56), \qquad \frac{|I_4^{\mathrm{mid}} - I_4|}{Z_V} \le 5.258 \times 10^{-60} \;(\log_{10} \le -59.27).$$
   Thus **all** discrepancies between `solve.cpp` output and the exact integral arise from IEEE-754 floating-point evaluation (specifically raw-moment subtraction) and `setprecision(11)` formatting—not from domain truncation or quadrature resolution.

3. **Forensic classification of `solve.cpp` defects vs. verified-correct components.** Source-level claims are directly verifiable against the bundled [solve.cpp](solve.cpp) (2,628 bytes, SHA-256 `6d77fb3206ddf968890fa99f1f8fefff0b156981defed77dd4adabeee240349e`, hashed on disk by [verify.py](verify.py)). The 4 worst-case row values archived in `data/shard_audit_and_extrema.json.gz` are checked directly against 80-digit `mpmath`, while full `1,048,576`-row aggregate claims (`0` sign flips, global maximality of those 4 rows, dead columns on every row, `max|da|, |db| < 5e-12`, and zero NaN/Inf/`-0.0`) are author-side records derived from the unbundled raw shards `results_0.json`–`results_3.json` (see Theorem 4):
   - **D1 (Raw-moment catastrophic cancellation in `cumulant4`):** Directly visible in `solve.cpp` line 37: `k4=M4-4*M3*M+6*M2*M*M-3*pow(M,4)-3*var*var` uses raw moments instead of centered moments $\mu_4 - 3\mu_2^2$. In the author-side full-grid sweep across all `1,048,576` unbundled rows, there are **0 sign flips**; at the 4 archived worst-case rows (checked directly by [verify.py](verify.py) against 80-digit `mpmath`, $L = 3.5$, 4096 bins; max quadrature diff $\le 2.01 \times 10^{-73}$, attained at `V = 64` with `2.00026e-73`, while `V = 256` has `4.36529e-75` and `V = 32, 128` give `0`):
     - `V = 32`, `idx = 216030` (`ix=478, iy=421`): `rel_err <= 8.386e-10`
     - `V = 64`, `idx = 218974` (`ix=350, iy=427`): `rel_err <= 1.147e-7` (loss of ~4 digits beyond output truncation)
     - `V = 128`, `idx = 171490` (`ix=482, iy=334`): `rel_err <= 6.046e-9`
     - `V = 256`, `idx = 164287` (`ix=447, iy=320`): `rel_err <= 3.003e-9`
   - **D2 (Invalid Binder estimator for $h \neq 0$):** Directly visible in `solve.cpp` line 57: `1-M4/(3*M2*M2)` is uncentered despite `h = 0.015` (line 19). Independently reproduced by 80-digit `mpmath` at `V = 256`, `(ix = 0, iy = 511)`: `U4_raw = +0.66583666` (mimicking a `2/3` first-order plateau) while the true centered Binder is `U4_cent = -526.353020` (driven by the exponentially rare metastable $z_-$ tail).
   - **D3 (Inconsistent volume scaling):** Directly visible in `solve.cpp` line 57: `susceptibility` is scaled by $V$ (`var*V`), whereas `cumulant4` outputs bare $\kappa_{4,V} = O(V^{-3})$ instead of $V^3\kappa_{4,V}$ or kurtosis $\kappa_{4,V}/\mu_2^2$.
   - **D4 (Dead columns and one-sided $y$ scan):** Directly visible in `solve.cpp` lines 9–10 and 19: `c = 0` and `extra = 0` are never modified for `case 1028`, and `y = (i/N+.5)/N` spans `(0, 1)` only, so evenness in $y$ is structural rather than empirically tested (confirmed on all `1,048,576` rows in the author-side shard record).
   - **D5 (Coupled coordinates, pre-asymptotic volumes, and finite-grid FWHM limit):** Directly visible in `solve.cpp` lines 9–10 and 19: $a(x, y)$ couples $x$ and $y$ via $+0.12 y^2$; for $t \in \{0, 1, 2, 3\}$, all $V = 32 \cdot 2^t \le 256 < V_\times \approx 501.02$. At `iy = 511`, the asymptotic coexistence peak FWHM $= \frac{4\ln(3+2\sqrt{2})}{V(z_+^2 - z_0^2)} \in [0.03886610,\, 0.03886611]$ at $V = 256$ spans `>= 16.58` grid spacings $\Delta a = 3/1280 = 0.00234375$, so the peak is well-resolved on the $512 \times 512$ grid at $V = 256$ (it would become under-resolved below one bin for $V \ge 4245.3$).
   - **D6 (Physical QCD modeling gap):** Directly visible in `solve.cpp` lines 19 and 28: zero-dimensional single-mode potential; no spatial gradients, gauge dynamics, quark masses, chemical potentials, or color-superconducting diquark fields.
   - **Verified correct (source/analytic vs. author-side full-shard records):** Directly from bundled `solve.cpp` and Theorems 1–3: exact log-sum-exp shift (`phi(z) - maxl`, lines 29–31), certified tail/quadrature error `<= 5.258e-60`, and strict positivity $M_V > 0, \chi_V > 0$ of the exact integral. As author-side records from the unbundled raw shards (`data/shard_audit_and_extrema.json.gz`): `max|da|, |db| < 5e-12`, empirical positivity `M > 0, chi > 0`, and zero NaN/Inf/`-0.0` across all `1,048,576` rows.

**Proof.** Every rational constant and polynomial identity is checked in `fractions.Fraction`, every transcendental inequality in 80-digit FLINT `arb`, and every worst-case row against 80-digit `mpmath` in [verify.py](verify.py). $\square$

---

## 5. Theorem 4 — Bundled-File SHA-256 Verification and Author-Side Summary of the Unbundled 4-Shard Run

**Scope narrowing.** Because the four raw shard outputs (`results_0.json`–`results_3.json`, `130,819,828` bytes total) are too large to bundle in this repository and `run.sbatch` (`661` bytes) contains private cluster/account/filesystem-path metadata, Theorem 4 is explicitly split into two layers:

1. **Directly verifiable on disk in this repository (re-hashed by [verify.py](verify.py)):**
   - Solver source [solve.cpp](solve.cpp) (`2,628` bytes, SHA-256 `6d77fb3206ddf968890fa99f1f8fefff0b156981defed77dd4adabeee240349e`).
   - Clean job metadata files [job_files/problem.json](job_files/problem.json) (`4,345` bytes, `91fc1f48...8f7069`), [job_files/README.md](job_files/README.md) (`822` bytes, `b52c2093...d8cd3`), and [job_files/stage.txt](job_files/stage.txt) (`21` bytes, `f002764c...996e`).
   - All three deterministic `.json.gz` archives (`data/shard_audit_and_extrema.json.gz`, `data/slices_and_coexistence.json.gz`, `data/phase_diagram_exact.json.gz`; `517,133` gz bytes / `1,268,066` raw bytes), including internal consistency of all `4 × 512` `slice_maxima` rows, all `6 × 512` fixed-`y` transects, the `idx = 205058` entries, and the 4 archived `worst_k4_cancellation` rows cross-checked against 80-digit `mpmath`.

2. **Author-side records depending on unbundled archived files (recorded only in `data/shard_audit_and_extrema.json.gz`; not independently re-hashable from this repository alone):**
   - The four raw shard outputs `results_0.json`–`results_3.json` (`32,649,467 + 32,726,715 + 32,670,037 + 32,773,609 = 130,819,828` bytes) and omitted batch script `run.sbatch` (`661` bytes, recorded SHA-256 `f6e2a7aa...13f293`).
   - All full `1,048,576`-row aggregate counts (`262,144` rows $\times$ `11` columns per shard): zero NaN/Inf/`-0.0`, zero `M < 0`, zero `chi <= 0`, zero `U4_raw > 2/3`, `0` `k4` sign flips, `94,082` rows with `U4_raw < 0`, `c = 0`/`extra = 0`/`h = 0.015` on every row, `max|da|, |db| < 5e-12`, and the global `left_bnd` slice counts below:

| Shard (unbundled) | `V` | Recorded bytes | Recorded SHA-256 | Left-bnd `argmax(chi)` | `U4_raw < 0` | `k4 > 0` (`U4_cent < 0`) | `argmax(chi)` (`ix, iy, chi`) | `min(U4_raw)` | `max(U4_raw)` |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `results_0.json` | 32 | 32,649,467 | `59e19336...26bb82d3` | 512/512 | 9,411 | 9,421 | `(0, 511, 31.5958)` | `-0.10862` | `+0.65896` |
| `results_1.json` | 64 | 32,726,715 | `1dac7a1b...8254a9e7` | 512/512 | 22,180 | 76,205 | `(0, 511, 30.4555)` | `-0.23897` | `+0.66315` |
| `results_2.json` | 128 | 32,670,037 | `e4e002ef...9093c91b` | 0/512 | 31,553 | 147,256 | `(287, 511, 24.8195)` | `-0.54079` | `+0.66498` |
| `results_3.json` | 256 | 32,773,609 | `dee0ed3b...7bc03d67` | 0/512 | 30,938 | 171,058 | `(295, 511, 37.1616)` | `-1.22127` | `+0.66584` |

*(Full 64-hex SHA-256 digests for the 4 bundled job files are pinned and re-hashed on disk in [verify.py](verify.py); full recorded digests for the unbundled raw shards and omitted `run.sbatch` appear in [verify.py](verify.py) and `data/shard_audit_and_extrema.json.gz`. Note the exact row-count identity `k4 > 0` $\iff$ `U4_cent < 0`.)*

At the grid cell closest to the wing critical point, `idx = 205058` (`ix = 258, iy = 400`), the archived rows from `data/slices_and_coexistence.json.gz` (from the unbundled raw shards) match the non-monotonic crossover predicted by Theorem 2:

| `V` | `M` (archived row) | `chi` (archived row) | `k4` (archived row) | `U4_raw` (archived row) | `U4_cent` (80-digit ref) |
| --- | --- | --- | --- | --- | --- |
| 32 | 0.102668 | 6.7385 | `-3.9063e-02` | 0.324877 | 0.293639 |
| 64 | 0.155478 | 9.9346 | `-1.6405e-02` | 0.311553 | 0.226947 |
| 128 | 0.217207 | 13.2162 | `-4.0636e-03` | 0.305406 | 0.127056 |
| 256 | 0.269789 | 16.0275 | `-1.1970e-03` | 0.329761 | 0.101798 |

---

## 6. Honest Limits and Open Grand Challenge

This package resolves the exact mathematics, error bounds, estimator pathologies, and full 4-shard audit of the `PC-1028` sextic reference model. It does **not**:
- simulate physical 3-color QCD with dynamical $u, d, s$ quarks at finite $\mu_B$, nor bypass the fermion sign problem;
- establish the existence, location, or absence of a physical QCD critical endpoint beyond existing lattice bounds ($\mu_B/T \lesssim 2\text{--}3$);
- derive finite-volume 3D Ising scaling (the 0D model omits spatial gradients and has upper critical dimension mismatch vs. $d = 3$);
- describe nuclear matter saturation, 2SC/CFL color superconductivity, or intermediate dense quark/hadronic phases;
- bundle the `130,819,828`-byte raw shards (`results_0.json`–`results_3.json`) or the private scheduler script (`run.sbatch`), so full `1,048,576`-row aggregate counts and unbundled file digests in Theorem 4 and D1–D6 are author-side records stored in `data/shard_audit_and_extrema.json.gz` (whereas [solve.cpp](solve.cpp), `job_files/{problem.json,README.md,stage.txt}`, the 3 compact `.json.gz` archives, and all analytic/numerical bounds in Theorems 1–3 are independently reproducible directly from this repository).

---

## References

1. M. A. Halasz, A. D. Jackson, R. E. Shrock, M. A. Stephanov, and J. J. M. Verbaarschot, *Phase diagram of QCD*, Phys. Rev. D **58**, 096007 (1998), [hep-ph/9804290](https://arxiv.org/abs/hep-ph/9804290) (Sec. IV, Eq. (12); Sec. V, Eqs. (14)–(18)).
2. M. Stephanov, K. Rajagopal, and E. Shuryak, *Signatures of the Tricritical Point in QCD*, Phys. Rev. Lett. **81**, 4816 (1998), [hep-ph/9806219](https://arxiv.org/abs/hep-ph/9806219) (Eq. (1)).
3. M. A. Stephanov, *Sign of Kurtosis near the QCD Critical Point*, Phys. Rev. Lett. **107**, 052301 (2011), [arXiv:1104.1627](https://arxiv.org/abs/1104.1627) (Secs. II–III, Eqs. (1)–(10)).
4. K. Fukushima and T. Hatsuda, *The phase diagram of dense QCD*, Rept. Prog. Phys. **74**, 014001 (2011), [arXiv:1005.4814](https://arxiv.org/abs/1005.4814) (Secs. 4.1, 6, 9).
5. E. Annala, T. Gorda, A. Kurkela, J. Nättilä, and A. Vuorinen, *Evidence for quark-matter cores in massive neutron stars*, Nature Physics **16**, 907–910 (2020), [arXiv:1903.09121](https://arxiv.org/abs/1903.09121), [doi:10.1038/s41567-020-0914-9](https://doi.org/10.1038/s41567-020-0914-9).
6. S. Borsanyi et al., *QCD Crossover at Finite Chemical Potential from Lattice Simulations*, Phys. Rev. Lett. **125**, 052001 (2020), [arXiv:2002.02821](https://arxiv.org/abs/2002.02821).
7. A. Bazavov et al., *Skewness, kurtosis, and the fifth and sixth order cumulants of net baryon-number distributions from lattice QCD confront high-statistics STAR data*, Phys. Rev. D **101**, 074502 (2020), [arXiv:2001.08530](https://arxiv.org/abs/2001.08530).
8. W.-j. Fu, J. M. Pawlowski, and F. Rennecke, *The QCD phase structure at finite temperature and density* (2020), [arXiv:1909.02991](https://arxiv.org/abs/1909.02991).
9. R. B. Griffiths, *Thermodynamics Near the Two-Fluid Critical Mixing Point in $\mathrm{He}^3\text{--}\mathrm{He}^4$*, Phys. Rev. Lett. **24**, 715–717 (1970), [doi:10.1103/PhysRevLett.24.715](https://doi.org/10.1103/PhysRevLett.24.715).
10. M. Blume, V. J. Emery, and R. B. Griffiths, *Ising Model for the $\lambda$ Transition and Phase Separation in $\mathrm{He}^3\text{--}\mathrm{He}^4$ Mixtures*, Phys. Rev. A **4**, 1071–1077 (1971), [doi:10.1103/PhysRevA.4.1071](https://doi.org/10.1103/PhysRevA.4.1071).
11. R. B. Griffiths, *Proposal for Notation at Tricritical Points*, Phys. Rev. B **7**, 545–551 (1973), [doi:10.1103/PhysRevB.7.545](https://doi.org/10.1103/PhysRevB.7.545).
12. K. Binder, *Finite size scaling analysis of Ising model block distribution functions*, Z. Phys. B **43**, 119–140 (1981), [doi:10.1007/BF01293604](https://doi.org/10.1007/BF01293604).
13. M. S. S. Challa, D. P. Landau, and K. Binder, *Finite-size effects at temperature-driven first-order transitions*, Phys. Rev. B **34**, 1841–1852 (1986), [doi:10.1103/PhysRevB.34.1841](https://doi.org/10.1103/PhysRevB.34.1841).
14. DOE/NSF Nuclear Science Advisory Committee, *A New Era of Discovery: The 2023 Long Range Plan for Nuclear Science* (2023), Sec. 3.3.1.5, p. 32.
15. E. Brézin and J. Zinn-Justin, *Finite size effects in phase transitions*, Nucl. Phys. B **257**, 867–893 (1985), [doi:10.1016/0550-3213(85)90379-7](https://doi.org/10.1016/0550-3213(85)90379-7).
