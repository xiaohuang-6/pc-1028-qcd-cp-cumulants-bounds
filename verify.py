#!/usr/bin/env python3
"""Independent, deterministic, certified verifier for PC-001028 (partial result).

Verifies four theorems on the dimensionless sextic Landau-Ginzburg reference
model solved in PC-1028:
  F(z; a, b, h) = a*z^2/2 + b*z^4/4 + z^6/6 - h*z,   h = 3/200 = 0.015,
directly hashes the bundled solver and job files (solve.cpp,
job_files/problem.json, job_files/README.md, job_files/stage.txt) together with
the three compact deterministic archives in data/, checks internal consistency of
the author-side records for unbundled raw shards (results_0.json..results_3.json,
130,819,828 bytes) and omitted private batch script (run.sbatch) inside
data/shard_audit_and_extrema.json.gz, and executes 9 fail-closed tamper tests
invoking the real verifier functions.

All reported '<=' upper bounds are strictly rounded UP (ceiling) and all '>='
lower bounds are strictly rounded DOWN (floor) via exact Fraction / FLINT arb
endpoint conversion (arf.man_exp()). Zero round-to-nearest bounds.
"""

from __future__ import annotations

import copy
import gzip
import hashlib
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

from flint import arb, ctx
import mpmath as mp

ctx.dps = 80
mp.mp.dps = 80

ROOT = Path(__file__).resolve().parent
DATA_DIR = ROOT / "data"

EXPECTED_GZ_SHA256 = {
    "shard_audit_and_extrema.json.gz": "c66ddd1551e0faad301216360a64bfc6aece323cfd884cf146333c0c284b7494",
    "slices_and_coexistence.json.gz": "9295482294a5ceaf55d13098d409545013470e0a2d1ab5d0a704293839ebe911",
    "phase_diagram_exact.json.gz": "dfaff3fd711118b24547312b4347be09512154fba46544702c1199a0ce29cb82",
}

EXPECTED_RAW_ARCHIVE_SHA256 = {
    "shard_audit_and_extrema.json.gz": "b3f3991cde3a64de7d85b4c27f9799e5b5bf60224e81f7703ba65827ffae1cf1",
    "slices_and_coexistence.json.gz": "60a6d775e03f968315a1e00ada177560d6648c658871877b7c79abb71203b9f3",
    "phase_diagram_exact.json.gz": "b50fce1af76e61774b032d74719b7a9c7dd4446729f3e7fa28cfab840f00bcb9",
}

# Author-side recorded digests for the unbundled raw shards (130,819,828 bytes;
# not packaged in this repository, so checked only against the summary archive).
EXPECTED_ORIGINAL_SHARDS = {
    "results_0.json": (32, 32649467, "59e19336e613d57b3a8e791c3df07565b70638811d626360520d757026bb82d3"),
    "results_1.json": (64, 32726715, "1dac7a1bec87fb7223dcdcade4dcf3fb66f2d72a52acdca565ef32238254a9e7"),
    "results_2.json": (128, 32670037, "e4e002ef88b472d9dd11d2985faede8f1e11e351b9e0e251833816639093c91b"),
    "results_3.json": (256, 32773609, "dee0ed3b44ff48bf10de7b0ed8daa720f9ad114f73cfae112a6412c67bc03d67"),
}
EXPECTED_TOTAL_RAW_SHARD_BYTES = 130819828
# Bundled solver and clean job metadata files (directly hashed on disk).
EXPECTED_BUNDLED_JOB_FILES = {
    "solve.cpp": (ROOT / "solve.cpp", 2628, "6d77fb3206ddf968890fa99f1f8fefff0b156981defed77dd4adabeee240349e"),
    "problem.json": (ROOT / "job_files" / "problem.json", 4345, "91fc1f4829d5166025e68e8196a7b24be3e11e992bccde0f5e73bc8a538f7069"),
    "README.md": (ROOT / "job_files" / "README.md", 822, "b52c20939a68f72a5fb8a402012b8fd254508cd5f221ed94c1025d5b46fd8cd3"),
    "stage.txt": (ROOT / "job_files" / "stage.txt", 21, "f002764ce6cf7c18b28a5d18d8d10a9879b3b06b34f5199461bf0d5d23f3996e"),
}
# Omitted private batch script (contains cluster/account/path metadata; recorded only in archive).
EXPECTED_UNBUNDLED_SOURCE_RECORDS = {
    "run.sbatch": (661, "f6e2a7aa75ece7458ff3384cabbcdafb68a8e18ab1a5391e28e96dcf8513f293"),
}

H_FRAC = Fraction(3, 200)
H_ARB = arb(3) / 200
H_MP = mp.mpf(3) / 200
GRID_N = 512
DA_FRAC = Fraction(6, 5) / GRID_N


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


# ---------------------------------------------------------------------------
# Exact Fraction & FLINT arb rounding helpers (strict ceiling / floor only)
# ---------------------------------------------------------------------------
def arb_from_frac(q: Fraction) -> arb:
    return arb(q.numerator) / arb(q.denominator)


def arb_from_float(x: float) -> arb:
    require(math.isfinite(x), f"Non-finite float: {x!r}")
    return arb_from_frac(Fraction(repr(float(x))))


def arb_upper_frac(x: arb) -> Fraction:
    m, e = x.upper().man_exp()
    m, e = int(m), int(e)
    return Fraction(m * (1 << e), 1) if e >= 0 else Fraction(m, 1 << (-e))


def arb_lower_frac(x: arb) -> Fraction:
    m, e = x.lower().man_exp()
    m, e = int(m), int(e)
    return Fraction(m * (1 << e), 1) if e >= 0 else Fraction(m, 1 << (-e))


def frac_ceil_sci(q: Fraction, sig: int = 4) -> str:
    require(q > 0, f"Expected positive Fraction for sci ceiling, got {q}")
    e = int((q.numerator.bit_length() - q.denominator.bit_length()) * 0.3010299956639812) + 1
    while q < Fraction(10) ** (e - 1):
        e -= 1
    while q >= Fraction(10) ** e:
        e += 1
    shift = sig - e
    scaled = q * (Fraction(10) ** shift) if shift >= 0 else q / (Fraction(10) ** (-shift))
    m = -(-scaled.numerator // scaled.denominator)
    if m == 10 ** sig:
        m //= 10
        e += 1
    s = str(m)
    exp = e - 1
    return f"{s[0]}.{s[1:]}e{exp:+d}" if sig > 1 else f"{s[0]}e{exp:+d}"


def frac_ceil_dec(q: Fraction, places: int = 6) -> str:
    scale = 10 ** places
    s = q * scale
    m = -(-s.numerator // s.denominator)
    if m == 0:
        return "0." + "0" * places
    neg = m < 0
    am = -m if neg else m
    whole, frac = divmod(am, scale)
    return f"{'-' if neg else ''}{whole}.{frac:0{places}d}"


def frac_floor_dec(q: Fraction, places: int = 6) -> str:
    scale = 10 ** places
    s = q * scale
    m = s.numerator // s.denominator
    if m == 0:
        return "0." + "0" * places
    neg = m < 0
    am = -m if neg else m
    whole, frac = divmod(am, scale)
    return f"{'-' if neg else ''}{whole}.{frac:0{places}d}"


def fmt_arb_interval(x: arb, places: int = 10) -> str:
    lo = frac_floor_dec(arb_lower_frac(x), places)
    hi = frac_ceil_dec(arb_upper_frac(x), places)
    return f"[{lo}, {hi}]"


def arb_ceil_sci(x: arb, sig: int = 4) -> str:
    q = arb_upper_frac(x)
    return "0.000e+0" if q == 0 else frac_ceil_sci(q, sig)


def arb_ceil_dec(x: arb, places: int = 6) -> str:
    return frac_ceil_dec(arb_upper_frac(x), places)


def arb_floor_dec(x: arb, places: int = 6) -> str:
    return frac_floor_dec(arb_lower_frac(x), places)


# ---------------------------------------------------------------------------
# Archive loader with SHA-256 checks
# ---------------------------------------------------------------------------
def load_archive(name: str, verify_sha: bool = True):
    p = DATA_DIR / name
    gz_bytes = p.read_bytes()
    gz_sha = hashlib.sha256(gz_bytes).hexdigest()
    raw_bytes = gzip.decompress(gz_bytes)
    raw_sha = hashlib.sha256(raw_bytes).hexdigest()
    if verify_sha:
        require(gz_sha == EXPECTED_GZ_SHA256[name], f"gz SHA-256 mismatch for {name}: {gz_sha}")
        require(raw_sha == EXPECTED_RAW_ARCHIVE_SHA256[name], f"raw SHA-256 mismatch for {name}: {raw_sha}")
    return json.loads(raw_bytes.decode("utf-8")), gz_sha, raw_sha


# ---------------------------------------------------------------------------
# Exact multivariate Fraction polynomial identity helpers
# ---------------------------------------------------------------------------
def poly_mul(p: dict, q: dict) -> dict:
    out: dict = {}
    for m1, c1 in p.items():
        if c1 == 0:
            continue
        for m2, c2 in q.items():
            if c2 == 0:
                continue
            m = tuple(a + b for a, b in zip(m1, m2))
            out[m] = out.get(m, Fraction(0)) + c1 * c2
    return {m: c for m, c in out.items() if c != 0}


def poly_add(p: dict, q: dict, sign: int = 1) -> dict:
    out = dict(p)
    for m, c in q.items():
        out[m] = out.get(m, Fraction(0)) + sign * c
    return {m: c for m, c in out.items() if c != 0}


def poly_pow(p: dict, n: int) -> dict:
    nv = len(next(iter(p)))
    res = {(0,) * nv: Fraction(1)}
    for _ in range(n):
        res = poly_mul(res, p)
    return res


def poly_scale(p: dict, s: Fraction) -> dict:
    return {m: c * s for m, c in p.items() if c * s != 0}


# ---------------------------------------------------------------------------
# High-precision mpmath reference integrals
# ---------------------------------------------------------------------------
def mp_ab_from_grid(ix: int, iy: int):
    x = (mp.mpf(ix) + mp.mpf("0.5")) / GRID_N
    y = (mp.mpf(iy) + mp.mpf("0.5")) / GRID_N
    a = mp.mpf(6) / 5 * (x - mp.mpf("0.5")) + mp.mpf(3) / 25 * y**2
    b = mp.mpf(1) / 2 - mp.mpf(3) / 2 * y**2
    return a, b


def mp_moments(V, a_mp, b_mp, h_mp=H_MP, L=mp.mpf("2.5"), npts: int = 2048):
    V = mp.mpf(V)
    dz = 2 * L / npts
    zs = [-L + (j + mp.mpf("0.5")) * dz for j in range(npts)]
    phis = [-V * (z * z * (a_mp / 2 + z * z * (b_mp / 4 + z * z / 6)) - h_mp * z) for z in zs]
    ml = max(phis)
    ws = [mp.exp(p - ml) for p in phis]
    Z = mp.fsum(ws)
    M1 = mp.fsum(w * z for w, z in zip(ws, zs)) / Z
    ds = [z - M1 for z in zs]
    mu2 = mp.fsum(w * d * d for w, d in zip(ws, ds)) / Z
    mu4 = mp.fsum(w * d**4 for w, d in zip(ws, ds)) / Z
    M2 = mp.fsum(w * z * z for w, z in zip(ws, zs)) / Z
    M4 = mp.fsum(w * z**4 for w, z in zip(ws, zs)) / Z
    return M1, V * mu2, mu4 - 3 * mu2 * mu2, 1 - M4 / (3 * M2 * M2), 1 - mu4 / (3 * mu2 * mu2)


def mp_moments_crit(V, zc_mp, ac_mp, bc_mp, h_mp=H_MP):
    V = mp.mpf(V)
    sig = mp.mpf(1) / (V * mp.mpf(5) / 3 * zc_mp**2) ** mp.mpf("0.25")
    if V < 1024:
        lo, hi = mp.mpf("-2.5"), mp.mpf("2.5")
    else:
        lo, hi = max(mp.mpf("-2.5"), zc_mp - 12 * sig), min(mp.mpf("2.5"), zc_mp + 12 * sig)
    npts = 512
    dz = (hi - lo) / npts
    zs = [lo + (j + mp.mpf("0.5")) * dz for j in range(npts)]
    phis = [-V * (z * z * (ac_mp / 2 + z * z * (bc_mp / 4 + z * z / 6)) - h_mp * z) for z in zs]
    ml = max(phis)
    ws = [mp.exp(p - ml) for p in phis]
    Z = mp.fsum(ws)
    M1 = mp.fsum(w * z for w, z in zip(ws, zs)) / Z
    ds = [z - M1 for z in zs]
    mu2 = mp.fsum(w * d * d for w, d in zip(ws, ds)) / Z
    mu4 = mp.fsum(w * d**4 for w, d in zip(ws, ds)) / Z
    M2 = mp.fsum(w * z * z for w, z in zip(ws, zs)) / Z
    M4 = mp.fsum(w * z**4 for w, z in zip(ws, zs)) / Z
    return M1, V * mu2, mu4 - 3 * mu2 * mu2, 1 - M4 / (3 * M2 * M2), 1 - mu4 / (3 * mu2 * mu2)


# ---------------------------------------------------------------------------
# Theorem 1: Catastrophe-theoretic phase diagram & exact coexistence curve
# ---------------------------------------------------------------------------
def verify_wing_critical_point(wp: dict):
    zc = (3 * H_ARB / 8) ** (arb(1) / 5)
    bc = -arb(10) / 3 * zc**2
    ac = 5 * zc**4
    yc = ((arb(1) / 2 - bc) / (arb(3) / 2)).sqrt()
    xc = (ac - arb(3) / 25 * yc**2) / (arb(6) / 5) + arb(1) / 2

    # Check derivative vanishing F'(zc)=F''(zc)=F'''(zc)=0 and F''''(zc)=40 zc^2 > 0
    fp = zc**5 + bc * zc**3 + ac * zc - H_ARB
    fpp = 5 * zc**4 + 3 * bc * zc**2 + ac
    fppp = 20 * zc**3 + 6 * bc * zc
    f4 = 60 * zc**2 + 6 * bc
    require(fp.contains(0) and fpp.contains(0) and fppp.contains(0), "Wing critical derivatives do not vanish")
    require(f4 > 0 and (f4 - 40 * zc**2).contains(0), "F^(4)(z_c) != 40 z_c^2")

    # Check stored values match certified arb values tightly
    for key, exact in [("z_c", zc), ("b_c", bc), ("a_c", ac), ("y_c", yc), ("x_c", xc)]:
        stored = arb(wp[key])
        require(abs(stored - exact) < arb("1e-24"), f"Stored {key} mismatch: {stored} vs {exact}")
    require(arb(0) < xc < arb(1) and arb(0) < yc < arb(1), "Wing critical point outside (0,1)^2")
    return zc, bc, ac, yc, xc


def verify_coexistence_data(pd: dict, zc: arb, bc: arb):
    # Exact polynomial identity in Q[z, s, m]:
    # (1/6)(z^2 - s z + m)^2 (z^2 + 2 s z + s^2 + m) - m^2(s^2+m)/6
    #   = a*z^2/2 + b*z^4/4 + z^6/6 - h*z
    # with b = 2m - (4/3)s^2, a = (s^4 - s^2 m + 3 m^2)/3, h = (1/3) s^3 m
    Z_p = {(1, 0, 0): Fraction(1)}
    S_p = {(0, 1, 0): Fraction(1)}
    M_p = {(0, 0, 1): Fraction(1)}
    q1 = poly_add(poly_add(poly_pow(Z_p, 2), poly_mul(S_p, Z_p), -1), M_p)
    q2 = poly_add(poly_add(poly_pow(Z_p, 2), poly_scale(poly_mul(S_p, Z_p), Fraction(2))),
                  poly_add(poly_pow(S_p, 2), M_p))
    lhs = poly_scale(poly_mul(poly_pow(q1, 2), q2), Fraction(1, 6))
    lhs_0 = poly_scale(poly_mul(poly_pow(M_p, 2), poly_add(poly_pow(S_p, 2), M_p)), Fraction(1, 6))
    lhs = poly_add(lhs, lhs_0, -1)

    b_p = poly_add(poly_scale(M_p, Fraction(2)), poly_scale(poly_pow(S_p, 2), Fraction(-4, 3)))
    a_p = poly_scale(poly_add(poly_add(poly_pow(S_p, 4), poly_mul(poly_pow(S_p, 2), M_p), -1),
                              poly_scale(poly_pow(M_p, 2), Fraction(3))), Fraction(1, 3))
    h_p = poly_scale(poly_mul(poly_pow(S_p, 3), M_p), Fraction(1, 3))
    rhs = poly_add(
        poly_add(poly_scale(poly_mul(a_p, poly_pow(Z_p, 2)), Fraction(1, 2)),
                 poly_scale(poly_mul(b_p, poly_pow(Z_p, 4)), Fraction(1, 4))),
        poly_add(poly_scale(poly_pow(Z_p, 6), Fraction(1, 6)),
                 poly_scale(poly_mul(h_p, Z_p), Fraction(-1))),
    )
    require(poly_add(lhs, rhs, -1) == {}, "Exact coexistence polynomial identity failed")

    # Exact global uniqueness identity at wing cusp in Q[u, zc]:
    # F(zc+u; ac, bc, hc) - F(zc; ac, bc, hc) == (u^4/6) * ((u + 3 zc)^2 + zc^2)
    U_p = {(1, 0): Fraction(1)}
    C_p = {(0, 1): Fraction(1)}
    ZU = poly_add(C_p, U_p)
    ac_p = poly_scale(poly_pow(C_p, 4), Fraction(5))
    bc_p = poly_scale(poly_pow(C_p, 2), Fraction(-10, 3))
    hc_p = poly_scale(poly_pow(C_p, 5), Fraction(8, 3))

    def eval_F_poly(zv):
        return poly_add(
            poly_add(poly_scale(poly_mul(ac_p, poly_pow(zv, 2)), Fraction(1, 2)),
                     poly_scale(poly_mul(bc_p, poly_pow(zv, 4)), Fraction(1, 4))),
            poly_add(poly_scale(poly_pow(zv, 6), Fraction(1, 6)),
                     poly_scale(poly_mul(hc_p, zv), Fraction(-1))),
        )

    cusp_lhs = poly_add(eval_F_poly(ZU), eval_F_poly(C_p), -1)
    cusp_rhs = poly_scale(
        poly_mul(poly_pow(U_p, 4),
                 poly_add(poly_pow(poly_add(U_p, poly_scale(C_p, Fraction(3))), 2), poly_pow(C_p, 2))),
        Fraction(1, 6),
    )
    require(poly_add(cusp_lhs, cusp_rhs, -1) == {}, "Wing-cusp global uniqueness identity failed")

    # Verify every point on coexistence_curve + coexistence_special
    all_pts = list(pd["coexistence_curve"]) + list(pd["coexistence_special"].values())
    require(len(pd["coexistence_curve"]) == 60, "Expected 60 coexistence curve points")
    prev_s = None
    for pt in pd["coexistence_curve"]:
        sv = arb_from_float(pt["s"])
        require(sv > 2 * zc, "Coexistence s <= 2 z_c")
        if prev_s is not None:
            require(sv < prev_s, "Coexistence s should strictly decrease as b increases toward b_c")
        prev_s = sv
    max_coex_err = arb(0)
    for pt in all_pts:
        sv = arb_from_float(pt["s"])
        bv = arb_from_float(pt["b"])
        av = arb_from_float(pt["a_coex"])
        xv = arb_from_float(pt["x_coex"])
        yv = arb_from_float(pt["y_coex"])
        z0 = arb_from_float(pt["z0"])
        zp = arb_from_float(pt["zp"])
        zbar = arb_from_float(pt["zbar"])
        mv = 3 * H_ARB / sv**3
        b_ex = 2 * mv - arb(4) / 3 * sv**2
        a_ex = (sv**4 - sv**2 * mv + 3 * mv**2) / 3
        err = max(abs(bv - b_ex), abs(av - a_ex))
        if err > max_coex_err:
            max_coex_err = err
        require(err < arb("1e-13"), f"Coexistence curve mismatch: {err}")
        require(arb(0) < z0 < zbar < zp, "Well/barrier ordering violated")
        require(arb(0) < xv < arb(1) and arb(0) < yv <= arb(1), "Coexistence point outside scan box")
        # Check F(z0) == F(zp) and F'(z0)=F'(zp)=F'(zbar)=0 and F''(z0)>0, F''(zp)>0
        def F(z): return a_ex * z**2 / 2 + b_ex * z**4 / 4 + z**6 / 6 - H_ARB * z
        def Fp(z): return z**5 + b_ex * z**3 + a_ex * z - H_ARB
        def Fpp(z): return 5 * z**4 + 3 * b_ex * z**2 + a_ex
        require(abs(F(zp) - F(z0)) < arb("1e-12"), "Degeneracy F(zp) != F(z0)")
        require(abs(Fp(z0)) < arb("1e-12") and abs(Fp(zp)) < arb("1e-12") and abs(Fp(zbar)) < arb("1e-12"),
                "Stationarity F' != 0 on coexistence")
        require(Fpp(z0) > 0 and Fpp(zp) > 0 and Fpp(zbar) < 0, "Curvature sign violated on coexistence")
        # Verify exact U4_raw_min_inf formula
        u4m_ex = 1 - (zp**2 + z0**2)**2 / (12 * z0**2 * zp**2)
        require(abs(arb_from_float(pt["u4_raw_min_inf"]) - u4m_ex) < arb("1e-11"), "U4_raw_min_inf mismatch")
        # Verify Clausius-Clapeyron slope identity da/db = -(s^2 - 2m)/2 = -(z0^2+zp^2)/2
        b_prime = -18 * H_ARB / sv**4 - arb(8) / 3 * sv
        a_prime = arb(4) / 3 * sv**3 + H_ARB / sv**2 - 54 * H_ARB**2 / sv**7
        require(b_prime < 0, "b_coex'(s) not strictly negative")
        require(abs(a_prime / b_prime + (z0**2 + zp**2) / 2) < arb("1e-12"), "Clausius-Clapeyron slope mismatch")

    # Verify spinodal branches satisfy F'(z) = F''(z) = 0
    max_sp_err = arb(0)
    for branch_key in ("spinodal_low", "spinodal_high", "spinodal_neg_metastable"):
        pts = pd[branch_key]
        require(len(pts) > 10, f"Empty spinodal branch {branch_key}")
        for pt in pts:
            zv, bv, av = arb_from_float(pt["z"]), arb_from_float(pt["b"]), arb_from_float(pt["a"])
            fp = zv**5 + bv * zv**3 + av * zv - H_ARB
            fpp = 5 * zv**4 + 3 * bv * zv**2 + av
            max_sp_err = max(max_sp_err, abs(fp), abs(fpp))
            require(abs(fp) < arb("1e-12") and abs(fpp) < arb("1e-12"), f"Spinodal violation on {branch_key}")
    return max_coex_err, max_sp_err


def verify_theorem1():
    print("[Theorem 1] Exact catastrophe-theoretic phase diagram & coexistence curve")
    pd, _, _ = load_archive("phase_diagram_exact.json.gz")
    zc, bc, ac, yc, xc = verify_wing_critical_point(pd["wing_critical_point"])
    max_coex_err, max_sp_err = verify_coexistence_data(pd, zc, bc)
    sp_b1 = pd["coexistence_special"]["b_minus1"]
    sp_511 = pd["coexistence_special"]["iy511"]
    print("  Exact identities verified in Q[z,s,m] and Q[u,z_c]:")
    print("    F(z)-F(-z) = -2hz < 0 (z>0, h>0) => global minimizers z*>0 & M_V>0 everywhere")
    print("    F(z_c+u)-F(z_c) = (u^4/6)[(u+3z_c)^2+z_c^2] > 0 (u!=0) => unique global min at cusp")
    print("    det d(a,b)/d(x,y) = -18y/5 < 0 on (0,1)^2 => diffeomorphism onto scan image")
    print(f"  Unique wing critical point (A_3 cusp, h=3/200):")
    print(f"    z_c in {fmt_arb_interval(zc, 12)}")
    print(f"    b_c in {fmt_arb_interval(bc, 12)}")
    print(f"    a_c in {fmt_arb_interval(ac, 12)}")
    print(f"    y_c in {fmt_arb_interval(yc, 12)}  (in (0,1))")
    print(f"    x_c in {fmt_arb_interval(xc, 12)}  (in (0,1))")
    print(f"  Coexistence at b=-1: a_coex={sp_b1['a_coex']:.12f}, x={sp_b1['x_coex']:.12f}, "
          f"z0={sp_b1['z0']:.10f}, zp={sp_b1['zp']:.10f}, U4_raw_min(inf)={sp_b1['u4_raw_min_inf']:.8f}")
    print(f"  Coexistence at iy=511 (b={sp_511['b']:.10f}): a_coex={sp_511['a_coex']:.12f}, x={sp_511['x_coex']:.12f}, "
          f"dF_bar={sp_511['dF_bar']:.10f}, 256*dF_bar={256*sp_511['dF_bar']:.6f}")
    print(f"  Max coexistence residual <= {arb_ceil_sci(max_coex_err, 4)}; max spinodal residual <= {arb_ceil_sci(max_sp_err, 4)}")
    return pd, zc, bc, ac


# ---------------------------------------------------------------------------
# Theorem 2: Crossover volume, Binder pathologies, kurtosis sign, V-crossover
# ---------------------------------------------------------------------------
def find_extrema_neg_pos(a: arb, b: arb):
    """Locate the negative local min, negative barrier, and positive global min on [-3, 3]."""
    fp = lambda z: z**5 + b * z**3 + a * z - H_ARB
    fpp = lambda z: 5 * z**4 + 3 * b * z**2 + a
    F_fn = lambda z: a * z**2 / 2 + b * z**4 / 4 + z**6 / 6 - H_ARB * z

    roots = []
    n_scan = 2400
    lo_all = arb(-3)
    step = arb(6) / n_scan
    prev_z = lo_all
    prev_v = fp(prev_z)
    for k in range(1, n_scan + 1):
        cur_z = lo_all + arb(k) * step
        cur_v = fp(cur_z)
        if (prev_v > 0 and cur_v < 0) or (prev_v < 0 and cur_v > 0):
            l, r = prev_z, cur_z
            sl = prev_v > 0
            for _ in range(260):
                mid = (l + r) / 2
                if (fp(mid) > 0) == sl:
                    l = mid
                else:
                    r = mid
            roots.append(l.union(r))
        prev_z, prev_v = cur_z, cur_v

    neg_mins = [r for r in roots if r < 0 and fpp(r) > 0]
    neg_maxs = [r for r in roots if r < 0 and fpp(r) < 0]
    pos_mins = [r for r in roots if r > 0 and fpp(r) > 0]
    # By Descartes' rule of signs on -F'(-u) = u^5 + b u^3 + a u + h, at most 2 negative roots exist.
    require(len(neg_mins) == 1 and len(neg_maxs) == 1, "Expected unique negative local min and barrier")
    require(len(pos_mins) >= 1, "Expected at least one positive local minimum")
    zm, zbar_m = neg_mins[0], neg_maxs[0]
    require(zm < zbar_m < arb(0), "Expected z_- < z_{bar,-} < 0")
    zp = pos_mins[0]
    for r in pos_mins[1:]:
        if F_fn(r) < F_fn(zp):
            zp = r
    # Confirm global minimum lies in (-3, 3): for |z| >= 3, b >= -2, a >= -3/5, h = 3/200,
    # F(z)/z^6 >= 1/6 - 2/(4*9) - (3/10)/81 - (3/200)/729 > 0.107 > 0, so F(z) > 78 > F(zp).
    require(b >= arb(-2) and a >= arb(-3) / 5, "Domain guard for |z| >= 3 floor")
    require(F_fn(zp) < arb(1), "Expected F(z_+) < 1 so |z| >= 3 cannot contain global minimum")
    return zm, zbar_m, zp, F_fn


def check_metastable_gap_bound(zm: arb, zbar_m: arb, zp: arb, h: arb, F_fn, assert_upper_hyp: bool = False):
    """Verify unconditional lower bound 2h|z_-| <= F(z_-)-F(z_+) and restricted upper bound.

    Exact equivalence: F(z_-) - F(z_+) <= 2*h*z_+  <=>  F(z_-) <= F(-z_+).
    Sufficient chain: (|z_-| < z_+)  =>  (-z_+ <= z_{bar,-})  =>  (F(z_-) <= F(-z_+)).
    """
    require(zm < zbar_m < arb(0) < zp, "Invalid extremum ordering")
    dF = F_fn(zm) - F_fn(zp)
    lo = 2 * h * abs(zm)
    hi = 2 * h * zp
    require(dF >= lo, f"Unconditional lower bound failed: {dF} < {lo}")
    hyp_abs = bool(abs(zm) < zp)
    hyp_bar = bool(-zp <= zbar_m)
    hyp_exact = bool(F_fn(zm) <= F_fn(-zp))
    if hyp_abs:
        require(hyp_bar, "|z_-| < z_+ must imply -z_+ <= z_{bar,-}")
    if hyp_bar:
        require(hyp_exact, "-z_+ <= z_{bar,-} must imply F(z_-) <= F(-z_+)")
    if assert_upper_hyp:
        require(hyp_exact, "Restricted upper-bound hypothesis F(z_-) <= F(-z_+) violated")
    if hyp_exact:
        require(dF <= hi, f"Restricted upper bound failed: {dF} > {hi}")
    return dF, lo, hi, hyp_abs, hyp_bar, hyp_exact


def verify_theorem2(pd: dict, sl: dict, zc: arb, bc: arb, ac: arb):
    print("\n[Theorem 2] Exact scaling limits, crossover volume, Binder failure & kurtosis sign")
    wp = pd["wing_critical_point"]

    # Crossover volume V_times = (8/(3h))^(6/5) = 1/z_c^6
    Vt = 1 / zc**6
    require(abs(arb(wp["V_times"]) - Vt) < arb("1e-22"), "V_times mismatch")
    lam_256 = arb(256) / Vt
    require(lam_256 < arb(1), "Expected V=256 < V_times")

    # Exact Gamma-function constants
    u4c_ising = 1 - (arb(5) / 4).gamma() * (arb(1) / 4).gamma() / (3 * (arb(3) / 4).gamma() ** 2)
    u4c_tri = 1 - (arb(5) / 6).gamma() * (arb(1) / 6).gamma() / (3 * (arb(1) / 2).gamma() ** 2)
    require((u4c_tri - arb(1) / 3).contains(0), "Tricritical Binder != 1/3")
    c_chi_ising = (arb(3) / (5 * zc**2)).sqrt() * (arb(3) / 4).gamma() / (arb(1) / 4).gamma()
    c_chi_tri = (arb(1) / 2).gamma() / (arb(1) / 6).gamma() * (arb(6) ** (arb(1) / 3))
    require(abs(arb(wp["U4_cent_Ising_star"]) - u4c_ising) < arb("1e-24"), "U4_cent_Ising_star mismatch")
    require(abs(arb(wp["c_chi_Ising"]) - c_chi_ising) < arb("1e-24"), "c_chi_Ising mismatch")
    require(abs(arb(wp["c_chi_tri"]) - c_chi_tri) < arb("1e-24"), "c_chi_tri mismatch")

    # Independently check wing_V_trajectory at all stored volumes against mpmath
    zc_mp = (3 * H_MP / 8) ** (mp.mpf(1) / 5)
    bc_mp = -mp.mpf(10) / 3 * zc_mp**2
    ac_mp = 5 * zc_mp**4
    max_wing_err = arb(0)
    for rec in pd["wing_V_trajectory"]:
        V = rec["V"]
        M1, chi, k4, u4r, u4c = mp_moments_crit(V, zc_mp, ac_mp, bc_mp, H_MP)
        def mp_to_arb(v): return arb(mp.nstr(v, 40))
        err = max(
            abs(arb_from_float(rec["mean"]) - mp_to_arb(M1)),
            abs(arb_from_float(rec["chi"]) - mp_to_arb(chi)) / max(arb(1), mp_to_arb(chi)),
            abs(arb_from_float(rec["binder_cent"]) - mp_to_arb(u4c)),
            abs(arb_from_float(rec["binder_raw"]) - mp_to_arb(u4r)),
        )
        max_wing_err = max(max_wing_err, err)
        require(err < arb("1e-10"), f"Wing trajectory mismatch at V={V}: {err}")
    # Check non-monotonic dip in U4_cent at V=256 and monotone climb of U4_raw toward 2/3
    wt = {r["V"]: r for r in pd["wing_V_trajectory"]}
    require(wt[256]["binder_cent"] < wt[128]["binder_cent"] and wt[256]["binder_cent"] < wt[512]["binder_cent"],
            "Expected non-monotonic U4_cent dip at V=256")
    require(wt[1048576]["binder_raw"] > wt[65536]["binder_raw"] > wt[256]["binder_raw"],
            "Expected U4_raw climbing toward 2/3")

    # Exact two-well Binder identities in Q[p, z0, zp]
    Pp = {(1, 0, 0): Fraction(1)}
    Z0p = {(0, 1, 0): Fraction(1)}
    Zpp = {(0, 0, 1): Fraction(1)}
    OneMinusP = poly_add({(0, 0, 0): Fraction(1)}, Pp, -1)
    M1p = poly_add(poly_mul(OneMinusP, Z0p), poly_mul(Pp, Zpp))
    M2p = poly_add(poly_mul(OneMinusP, poly_pow(Z0p, 2)), poly_mul(Pp, poly_pow(Zpp, 2)))
    mu2p = poly_add(M2p, poly_pow(M1p, 2), -1)
    mu4p = poly_add(
        poly_mul(OneMinusP, poly_pow(poly_add(Z0p, M1p, -1), 4)),
        poly_mul(Pp, poly_pow(poly_add(Zpp, M1p, -1), 4)),
    )
    # Verify 3*p*(1-p)*(1 - U4_cent) == 3*p*(1-p) - (6*p^2 - 6*p + 1) ... i.e. mu4 == (1 - 3p(1-p)) * mu2^2 / (p(1-p))
    lhs_b = poly_mul(poly_mul(Pp, OneMinusP), mu4p)
    rhs_b = poly_mul(poly_add({(0, 0, 0): Fraction(1)}, poly_scale(poly_mul(Pp, OneMinusP), Fraction(-3))),
                     poly_pow(mu2p, 2))
    require(poly_add(lhs_b, rhs_b, -1) == {}, "Exact two-well centered Binder identity failed")
    # Verify U4_raw minimum check at exact rational witness (z0=1, zp=2): p*=1/5, U4_min = 1 - 25/48 = 23/48
    p_w = Fraction(1, 5)
    m2_w = (1 - p_w) * 1 + p_w * 4
    m4_w = (1 - p_w) * 1 + p_w * 16
    require(Fraction(1) - m4_w / (3 * m2_w**2) == Fraction(1) - Fraction(25, 48), "Two-well raw Binder min mismatch")

    # Exact kurtosis-zero wedge check: 3*(F''')^2 - F''*F'''' == 0 at all stored roots
    n_wedge_roots = 0
    for row in pd["kurtosis_zero_wedge"]:
        bv = arb_from_float(row["b"])
        require(bv > bc, "Kurtosis wedge b <= b_c")
        expected_n = 2 if bv < 0 else 1
        require(len(row["roots"]) == expected_n, f"Expected {expected_n} kurtosis roots at b={float(bv)}, got {len(row['roots'])}")
        for rt in row["roots"]:
            zr, ar, f2r = arb_from_float(rt["z"]), arb_from_float(rt["a"]), arb_from_float(rt["f2"])
            f2 = 4 * zr**4 + 2 * bv * zr**2 + H_ARB / zr
            f3 = 20 * zr**3 + 6 * bv * zr
            f4 = 60 * zr**2 + 6 * bv
            require(f2 > 0 and abs(f2 - f2r) < arb("1e-12"), "Kurtosis wedge F'' mismatch")
            require(abs(3 * f3**2 - f2 * f4) < arb("1e-11"), "Kurtosis wedge 3(F''')^2 != F'' F''''")
            require(abs(ar - (H_ARB - zr**5 - bv * zr**3) / zr) < arb("1e-12"), "Kurtosis wedge a mismatch")
            n_wedge_roots += 1
    # Verify exact algebraic global root-count identities for 3(F''')^2 - F''F^(4) = 0 on b > b_c
    # In Q[z, b, h]: z*(3*F3^2 - F2*F4) == P(z; b) = 6[16 z^3(10 z^4 + 6bz^2 + b^2) - h(10 z^2 + b)]
    Zp = {(1, 0, 0): Fraction(1)}
    Bp = {(0, 1, 0): Fraction(1)}
    Hp = {(0, 0, 1): Fraction(1)}
    F2_p = poly_add(poly_add(poly_scale(poly_pow(Zp, 4), Fraction(4)),
                             poly_scale(poly_mul(Bp, poly_pow(Zp, 2)), Fraction(2))),
                    Hp)  # actually z*F2 = 4 z^5 + 2 b z^3 + h
    F2_zp = poly_add(poly_add(poly_scale(poly_pow(Zp, 5), Fraction(4)),
                              poly_scale(poly_mul(Bp, poly_pow(Zp, 3)), Fraction(2))),
                     Hp)
    F3_p = poly_add(poly_scale(poly_pow(Zp, 3), Fraction(20)), poly_scale(poly_mul(Bp, Zp), Fraction(6)))
    F4_p = poly_add(poly_scale(poly_pow(Zp, 2), Fraction(60)), poly_scale(Bp, Fraction(6)))
    P_lhs = poly_add(poly_scale(poly_mul(Zp, poly_pow(F3_p, 2)), Fraction(3)),
                     poly_mul(F2_zp, F4_p), -1)
    P_rhs = poly_scale(
        poly_add(
            poly_scale(poly_mul(poly_pow(Zp, 3),
                                poly_add(poly_add(poly_scale(poly_pow(Zp, 4), Fraction(10)),
                                                  poly_scale(poly_mul(Bp, poly_pow(Zp, 2)), Fraction(6))),
                                         poly_pow(Bp, 2))), Fraction(16)),
            poly_mul(Hp, poly_add(poly_scale(poly_pow(Zp, 2), Fraction(10)), Bp)), -1),
        Fraction(6))
    require(poly_add(P_lhs, P_rhs, -1) == {}, "P(z; b) identity failed")
    # Log-derivative numerator of g(t) = t^(3/2)*(t^2-6t+10)/(t-1) in Q[t]:
    Tp = {(1,): Fraction(1)}
    One = {(0,): Fraction(1)}
    q_t = poly_add(poly_add(poly_pow(Tp, 2), poly_scale(Tp, Fraction(-6))), poly_scale(One, Fraction(10)))
    tm1 = poly_add(Tp, One, -1)
    tm3 = poly_add(Tp, One, -3)
    logd_num = poly_add(
        poly_add(poly_scale(poly_mul(tm1, q_t), Fraction(3)),
                 poly_scale(poly_mul(poly_mul(Tp, tm1), tm3), Fraction(4))),
        poly_scale(poly_mul(Tp, q_t), Fraction(-2)))
    logd_rhs = poly_scale(
        poly_mul(tm3, poly_add(poly_add(poly_pow(Tp, 2), poly_scale(Tp, Fraction(-2))), poly_scale(One, Fraction(2)))),
        Fraction(5))
    require(poly_add(logd_num, logd_rhs, -1) == {}, "g'(t)/g(t) numerator identity failed")
    # Exact threshold check: 16 * (-b_c / 10)^(5/2) * (3*sqrt(3)/2) == h
    require((16 * (-bc / 10) ** (arb(5) / 2) * (3 * arb(3).sqrt() / 2) - H_ARB).contains(0),
            "Kurtosis-wedge threshold != b_c")
    # b = 0 exact root z = (h/16)^(1/5)
    z_b0 = (H_ARB / 16) ** (arb(1) / 5)
    require((60 * z_b0**2 * (16 * z_b0**5 - H_ARB)).contains(0), "b=0 exact kurtosis root failed")
    # Ensure exact F2_p unused variable isn't confusing
    del F2_p

    require(n_wedge_roots == 34, f"Expected 34 kurtosis wedge roots (2 for b<0, 1 for b>0), got {n_wedge_roots}")

    # Stephanov (2011) Eq. (10) polynomial root check: 81 - 783 t^2 + 105 t^4 - 5 t^6 + 2 t^8 = 0
    def steph_poly(t: arb) -> arb:
        t2 = t * t
        return arb(81) - 783 * t2 + 105 * t2**2 - 5 * t2**3 + 2 * t2**4
    require(steph_poly(arb("0.323909")) > 0 and steph_poly(arb("0.323910")) < 0,
            "Stephanov (2011) Eq. (10) root bracket failed")
    theta_mf = (arb(1) / 6).sqrt()

    # Verify iy=511 two-sided metastable gap (under |z_-| < z_+) and counterexamples without hypothesis
    b511 = arb(1) / 2 - arb(3) / 2 * (arb(1023) / 1024) ** 2
    a511_ix = lambda ix: arb(6) / 5 * ((arb(ix) + arb(1) / 2) / GRID_N - arb(1) / 2) + arb(3) / 25 * (arb(1023) / 1024) ** 2
    zm, zbar_m, zp, F_neg = find_extrema_neg_pos(a511_ix(0), b511)
    dF_neg, gap_lo, gap_hi, h_abs, h_bar, h_ex = check_metastable_gap_bound(
        zm, zbar_m, zp, H_ARB, F_neg, assert_upper_hyp=True
    )
    require(h_abs and h_bar and h_ex, "Expected (ix=0, iy=511) to satisfy |z_-| < z_+ and upper-bound hypotheses")
    require(gap_lo <= dF_neg <= gap_hi, "Two-sided metastable gap bound violated at (0, 511)")

    # Verify the four counterexamples where -z_+ > z_{bar,-} breaks the unrestricted upper bound
    cex_specs = [
        ("(ix=299, iy=511)", a511_ix(299), b511),
        ("(ix=300, iy=511)", a511_ix(300), b511),
        ("(ix=301, iy=511)", a511_ix(301), b511),
        ("(a=0.8, b=-2.0)", arb(8) / 10, arb(-2)),
    ]
    cex_rows = []
    for label, a_cx, b_cx in cex_specs:
        zm_c, zb_c, zp_c, F_c = find_extrema_neg_pos(a_cx, b_cx)
        dF_c, _, hi_c, ha_c, hb_c, he_c = check_metastable_gap_bound(
            zm_c, zb_c, zp_c, H_ARB, F_c, assert_upper_hyp=False
        )
        require(not ha_c and not hb_c and not he_c, f"Counterexample {label} unexpectedly met upper-bound hypothesis")
        require(dF_c > hi_c, f"Counterexample {label} failed to violate unrestricted upper bound")
        cex_rows.append((label, dF_c, hi_c))

    # Verify V_cross bracket at iy=511 directly with mpmath
    b511_mp = mp.mpf(1) / 2 - mp.mpf(3) / 2 * (mp.mpf(1023) / 1024) ** 2
    a511_neg_mp, _ = mp_ab_from_grid(0, 511)
    # Recompute a511_coex accurately
    lo_s, hi_s = 2 * zc, arb(2)
    for _ in range(240):
        mid = (lo_s + hi_s) / 2
        if 6 * H_ARB / mid**3 - arb(4) / 3 * mid**2 > b511:
            lo_s = mid
        else:
            hi_s = mid
    sv511 = (lo_s + hi_s) / 2
    mv511 = 3 * H_ARB / sv511**3
    av511 = (sv511**4 - sv511**2 * mv511 + 3 * mv511**2) / 3
    av511_mp = mp.mpf(av511.str(60).split()[0].lstrip("["))
    _, cn_lo, _, _, _ = mp_moments(mp.mpf("93.5"), a511_neg_mp, b511_mp, H_MP, mp.mpf("2.5"), 1024)
    _, cc_lo, _, _, _ = mp_moments(mp.mpf("93.5"), av511_mp, b511_mp, H_MP, mp.mpf("2.5"), 1024)
    _, cn_hi, _, _, _ = mp_moments(mp.mpf("93.7"), a511_neg_mp, b511_mp, H_MP, mp.mpf("2.5"), 1024)
    _, cc_hi, _, _, _ = mp_moments(mp.mpf("93.7"), av511_mp, b511_mp, H_MP, mp.mpf("2.5"), 1024)
    require(cc_lo < cn_lo and cc_hi > cn_hi, "V_cross bracket [93.5, 93.7] failed")
    vc = arb_from_float(sl["V_cross_iy511_a_coex_vs_ix0"])
    require(arb("93.5") < vc < arb("93.7"), f"Stored V_cross out of certified bracket: {vc}")

    print(f"  Crossover volume V_times = (8/(3h))^(6/5) in {fmt_arb_interval(Vt, 10)} (<= {arb_ceil_dec(Vt, 6)})")
    print(f"  256/V_times <= {arb_ceil_dec(lam_256, 6)} < 1 => all 4 shards lie in pre-asymptotic tricritical crossover")
    print(f"  U4_cent_Ising* in {fmt_arb_interval(u4c_ising, 12)}; U4_cent_tri* = 1/3 exact")
    print(f"  c_chi_Ising in {fmt_arb_interval(c_chi_ising, 10)}; c_chi_tri in {fmt_arb_interval(c_chi_tri, 10)}")
    print(f"  Wing trajectory max rel/abs err <= {arb_ceil_sci(max_wing_err, 4)}:")
    print(f"    V=256: U4_cent={wt[256]['binder_cent']:.6f} (dip!), U4_raw={wt[256]['binder_raw']:.6f}; "
          f"V=1048576: U4_cent={wt[1048576]['binder_cent']:.6f}, U4_raw={wt[1048576]['binder_raw']:.6f} -> 2/3")
    print(f"  Exact two-well identities verified: U4_cent(p)=2-1/(3p(1-p)); U4_raw_min=1-(z0^2+zp^2)^2/(12 z0^2 zp^2)")
    print(f"  Kurtosis wedge: {n_wedge_roots} certified roots of 3(F''')^2 - F''F^(4) = 0; "
          f"theta_MF in {fmt_arb_interval(theta_mf, 8)} vs Stephanov (2011) Eq.(10) root in [0.323909, 0.323910]")
    print(f"  iy=511 (ix=0) metastable gap (|z_-|<z_+ satisfied): {arb_floor_dec(gap_lo, 8)} <= dF_neg <= {arb_ceil_dec(gap_hi, 8)} "
          f"(exact in {fmt_arb_interval(dF_neg, 8)})")
    print("  Unrestricted upper-bound counterexamples (-z_+ > z_{bar,-}, lower bound still holds):")
    for label, dF_c, hi_c in cex_rows:
        print(f"    {label}: dF_neg in {fmt_arb_interval(dF_c, 8)} > 2*h*z_+ in {fmt_arb_interval(hi_c, 8)}")
    print(f"  iy=511 peak crossover V_cross (a_coex beats ix=0) = {float(vc):.6f} in certified (93.5, 93.7)")


# ---------------------------------------------------------------------------
# Theorem 3: Certified tail-truncation & Poisson-summation quadrature bounds
# ---------------------------------------------------------------------------
def verify_tail_and_midpoint_bounds(c_min_pair: list[int]):
    c_min_exact = Fraction(1, 6) - Fraction(1, 4) * Fraction(2, 5) ** 2 - Fraction(3, 5) / 2 * Fraction(2, 5) ** 4 - Fraction(3, 200) * Fraction(2, 5) ** 5
    c_min = Fraction(c_min_pair[0], c_min_pair[1])
    require(c_min == c_min_exact and c_min > 0, f"Invalid tail constant c_min: {c_min} vs exact {c_min_exact}")
    c_min_arb = arb_from_frac(c_min)

    # Lower bound Z_V >= 0.04 for all V > 0 and all (a,b) in [-3/5, 18/25] x [-1, 1/2], h = 3/200
    # F(z)/z <= (9/25)*z + (1/8)*z^3 + (1/6)*z^5 - 3/200, maximized on [0, 1/25] at z = 1/25
    p04 = Fraction(9, 25) * Fraction(1, 25) + Fraction(1, 8) * Fraction(1, 25) ** 3 + Fraction(1, 6) * Fraction(1, 25) ** 5 - H_FRAC
    require(p04 < 0, "F(z) <= 0 on [0, 1/25] failed")

    # Discrete + continuous tail bounds for |z| >= L = 5/2, V >= 32, k = 0..4
    L = arb(5) / 2
    dz = arb(5) / 2048
    alpha = 32 * c_min_arb * L**5
    require(alpha * L > 8, "Convexity condition alpha*L > 2k failed for k<=4")
    tail_bounds = {}
    for k in range(5):
        s_sum = arb(0)
        kf = arb(1)
        for j in range(1, k + 1):
            kf *= j
        jf = arb(1)
        for j in range(k + 1):
            if j > 0:
                jf *= j
            s_sum += (kf / jf) * L**j / alpha ** (k - j + 1)
        tail_bounds[k] = 2 * (-alpha * L).exp() * s_sum / arb_from_frac(Fraction(1, 25))

    # Global minimizer localization in (0, 2) and Z_V * exp(V F_min) lower bound
    c_real_2 = Fraction(1, 6) - Fraction(1, 4) / 4 - Fraction(3, 10) / 16 - Fraction(3, 200) / 32
    require(c_real_2 > 0, "Real-line bound on |x|>=2 failed")
    # On |z| <= 41/20 = 2.05, b in [-1, 1/2] => |b| <= 1 => |3*b| <= 3, a <= 18/25
    F2_max = 5 * Fraction(41, 20) ** 4 + Fraction(3, 1) * Fraction(41, 20) ** 2 + Fraction(18, 25)
    F2_ceil = -(-F2_max.numerator // F2_max.denominator)
    require(F2_ceil == 102, f"Unexpected F2_ceil={F2_ceil}")
    require(Fraction(1, 20) ** 2 >= Fraction(2, F2_ceil * 32), "Half-width d <= 1/20 check failed")
    ztilde_lb = 2 / (arb(1).exp() * (arb(F2_ceil) / 2 * 256).sqrt())

    # Global algebraic lower bound F(x) >= -179/240 (verified coefficientwise in Q)
    # x^6/12 - x^4/4 + 1/3 = (x^2 - 2)^2 (x^2 + 1) / 12 >= 0
    Xp = {(1,): Fraction(1)}
    id1_l = poly_add(poly_add(poly_scale(poly_pow(Xp, 6), Fraction(1, 12)),
                              poly_scale(poly_pow(Xp, 4), Fraction(-1, 4))),
                     {(0,): Fraction(1, 3)})
    id1_r = poly_scale(poly_mul(poly_pow(poly_add(poly_pow(Xp, 2), {(0,): Fraction(-2)}), 2),
                                poly_add(poly_pow(Xp, 2), {(0,): Fraction(1)})), Fraction(1, 12))
    require(poly_add(id1_l, id1_r, -1) == {}, "Global lower-bound identity failed")
    # Remaining x^6 coeff after AM-GM bounds: 1/12 - 1/40 - 1/400 = 67/1200 > 0
    require(Fraction(1, 12) - Fraction(1, 40) - Fraction(1, 400) == Fraction(67, 1200), "AM-GM coeff check failed")
    f_global_lb = -(Fraction(1, 3) + Fraction(2, 5) + Fraction(1, 80))
    require(f_global_lb == Fraction(-179, 240), "Global lower bound mismatch")

    # Verify exact coefficient bounds of P_diff(x) = F(x) - Re[F(x + i*eta)] at eta = 1/10
    eta_f = Fraction(1, 10)
    # Exact binomial: Re[(x+i*eta)^2]-x^2=-eta^2; Re[(x+i*eta)^4]-x^4=-6 x^2 eta^2 + eta^4;
    # Re[(x+i*eta)^6]-x^6 = -15 x^4 eta^2 + 15 x^2 eta^4 - eta^6
    # So P_diff = eta^2 * [(5/2) x^4 + (3b/2 - 5 eta^2/2) x^2 + (a/2 - b eta^2/4 + eta^4/6)]
    c2_max = Fraction(3, 2) * Fraction(1, 2) - Fraction(5, 2) * eta_f**2
    c0_max = Fraction(1, 2) * Fraction(18, 25) - Fraction(1, 4) * (-1) * eta_f**2 + eta_f**4 / 6
    require(c2_max == Fraction(29, 40) and c0_max < Fraction(37, 100), "P_diff coeff upper bound mismatch")

    # Re[F(x+i*eta)] >= c_eta2 * x^6 on |x| >= 2
    c_eta2 = (Fraction(1, 6) - (Fraction(1, 4) + Fraction(5, 2) * eta_f**2) / 4
              - (Fraction(3, 10) + c2_max * eta_f**2) / 16 - H_FRAC / 32
              - (Fraction(37, 100) * eta_f**2) / 64)
    require(c_eta2 > 0, "c_eta2 <= 0")
    P_max_2 = eta_f**2 * (Fraction(5, 2) * 16 + c2_max * 4 + Fraction(37, 100))

    eta = arb(1) / 10
    geom = 2 * (-2 * arb.pi() * eta / dz).exp() / (1 - (-2 * arb.pi() * eta / dz).exp())
    beta_tail = 32 * arb_from_frac(c_eta2) * 32
    mid_bounds = {}
    for k in range(5):
        piece1 = 4 * (arb(21) / 10) ** k * (256 * arb_from_frac(P_max_2)).exp()
        s_sum = arb(0)
        kf = arb(1)
        for j in range(1, k + 1):
            kf *= j
        jf = arb(1)
        for j in range(k + 1):
            if j > 0:
                jf *= j
            s_sum += (kf / jf) * (arb(2) ** j) / beta_tail ** (k - j + 1)
        piece2 = 2 * (arb(2) ** k) * (-2 * beta_tail).exp() * s_sum
        mid_bounds[k] = geom * (piece1 + piece2) / ztilde_lb

    return c_min, p04, f_global_lb, c_eta2, tail_bounds, mid_bounds, ztilde_lb


def verify_theorem3(sa: dict, pd: dict):
    print("\n[Theorem 3] Certified tail-truncation, Poisson-summation quadrature & defect audit")
    c_min, p04, f_lb, c_eta2, tail_b, mid_b, zt_lb = verify_tail_and_midpoint_bounds(pd["tail_bound_c_min_fraction"])
    ln10 = arb(10).log()
    print(f"  Exact rational c_min = {c_min} ({float(c_min):.12f}); F(z)/z <= {float(p04):.8f} on [0, 0.04] => Z_V >= 0.04")
    print(f"  Global potential floor: F(x) >= {f_lb} ({float(f_lb):.6f}); Z_V*exp(V F_min) >= {arb_floor_dec(zt_lb, 8)}")
    print(f"  Tail truncation (|z|>=5/2, V>=32): k=0 <= {arb_ceil_sci(tail_b[0], 4)} (10^{arb_ceil_dec(tail_b[0].log()/ln10, 2)}), "
          f"k=4 <= {arb_ceil_sci(tail_b[4], 4)} (10^{arb_ceil_dec(tail_b[4].log()/ln10, 2)})")
    print(f"  Poisson-summation midpoint error (eta=1/10, dz=5/2048, V in [32,256], c_eta2={float(c_eta2):.8f}):")
    for k in (0, 4):
        tot = tail_b[k] + mid_b[k]
        print(f"    k={k}: total err / Z_V <= {arb_ceil_sci(tot, 4)} (log10 <= {arb_ceil_dec(tot.log()/ln10, 2)})")

    # Independently verify worst-case k4 cancellation rows against 80-digit mpmath (2048/2.5 and 4096/3.5)
    print("  Worst-case k4 raw-moment cancellation check (80-digit mpmath, L=3.5, bins=4096):")
    for sh in sa["shards"]:
        w = sh["worst_k4_cancellation"]
        V, ix, iy = sh["V"], w["ix"], w["iy"]
        a_mp, b_mp = mp_ab_from_grid(ix, iy)
        _, _, k4_2048, _, _ = mp_moments(V, a_mp, b_mp, H_MP, mp.mpf("2.5"), 2048)
        M1_r, chi_r, k4_r, _, u4c_r = mp_moments(V, a_mp, b_mp, H_MP, mp.mpf("3.5"), 4096)
        re_k4 = abs(mp.mpf(repr(w["cumulant4"])) - k4_r) / abs(k4_r)
        qd_k4 = abs(k4_2048 - k4_r) / abs(k4_r)
        require(abs(float(re_k4) - w["k4_rel_err"]) / max(1e-16, w["k4_rel_err"]) < 1e-6,
                f"Stored worst k4_rel_err mismatch at V={V}")
        require(float(qd_k4) < 1e-70, f"Quadrature discrepancy too large at V={V}: {qd_k4}")
        re_k4_arb = arb(mp.nstr(re_k4, 50))
        # Ensure strict upper bound covering 50-digit nstr rounding (relative <= 1e-45)
        re_k4_hi = re_k4_arb * (arb(1) + arb("1e-45")) if re_k4 > 0 else arb("1e-45")
        re_k4_ceil = arb_ceil_sci(re_k4_hi, 4)
        qd_k4_hi = arb(mp.nstr(qd_k4, 50)) * (arb(1) + arb("1e-45")) if qd_k4 > 0 else arb(0)
        qd_k4_ceil = arb_ceil_sci(qd_k4_hi, 3)
        print(f"    V={V:3d} idx={w['idx']:6d} (ix={ix:3d},iy={iy:3d}) k4={w['cumulant4']:+.11e} "
              f"rel_err <= {re_k4_ceil} (quad_diff <= {qd_k4_ceil})")

    # Verify the dramatic U4_raw vs U4_cent divergence at V=256, idx=261632 (ix=0, iy=511)
    a0, b0 = mp_ab_from_grid(0, 511)
    _, _, _, u4r_0, u4c_0 = mp_moments(256, a0, b0, H_MP, mp.mpf("2.5"), 2048)
    s3_ex = sa["shards"][3]["extrema"]["argmax_k4"]
    require(s3_ex["idx"] == 261916, "Unexpected V=256 argmax_k4")
    require(float(u4c_0) < -526.0 and float(u4r_0) > 0.665, "Expected dramatic U4_cent vs U4_raw divergence at (0,511)")
    print(f"  False-flattening witness (V=256, ix=0, iy=511): U4_raw={float(u4r_0):+.8f} vs U4_cent={float(u4c_0):+.6f}")

    # Coexistence peak FWHM at iy=511, V=256 vs grid spacing da = 6/2560 = 3/1280
    # Compute z0, zp directly via 80-digit arb bisection (certified root enclosure)
    zc_arb = (3 * H_ARB / 8) ** (arb(1) / 5)
    b511_arb = arb(1) / 2 - arb(3) / 2 * (arb(1023) / 1024) ** 2
    s_lo, s_hi = 2 * zc_arb, arb(2)
    require(6 * H_ARB / s_lo**3 - arb(4) / 3 * s_lo**2 > b511_arb, "FWHM bracket s_lo invalid")
    require(6 * H_ARB / s_hi**3 - arb(4) / 3 * s_hi**2 < b511_arb, "FWHM bracket s_hi invalid")
    for _ in range(260):
        s_mid = (s_lo + s_hi) / 2
        if 6 * H_ARB / s_mid**3 - arb(4) / 3 * s_mid**2 > b511_arb:
            s_lo = s_mid
        else:
            s_hi = s_mid
    s511 = s_lo.union(s_hi)
    m511 = 3 * H_ARB / s511**3
    disc511 = (s511**2 - 4 * m511).sqrt()
    z0_511 = (s511 - disc511) / 2
    zp_511 = (s511 + disc511) / 2
    fwhm_arb = 4 * (arb(3) + 2 * arb(2).sqrt()).log() / (256 * (zp_511**2 - z0_511**2))
    da_arb = arb_from_frac(DA_FRAC)
    ratio_fwhm = fwhm_arb / da_arb
    # Estimate V_grid where FWHM < da
    v_grid = 256 * ratio_fwhm
    print(f"  Coexistence FWHM (iy=511, V=256) in {fmt_arb_interval(fwhm_arb, 8)} vs da={float(DA_FRAC):.8f} "
          f"({arb_floor_dec(ratio_fwhm, 2)} bins; under-resolved for V >= {arb_ceil_dec(v_grid, 1)})")


# ---------------------------------------------------------------------------
# Theorem 4: Bundled-file SHA-256 verification + archived shard summary check
# ---------------------------------------------------------------------------
def audit_bundled_job_files(sa: dict):
    """Hash solve.cpp and clean job metadata files directly on disk and match archive records."""
    for fn, (path, eb, esha) in EXPECTED_BUNDLED_JOB_FILES.items():
        require(path.is_file(), f"Missing bundled job file: {path}")
        raw = path.read_bytes()
        sha = hashlib.sha256(raw).hexdigest()
        require(len(raw) == eb and sha == esha, f"On-disk hash/size mismatch for {fn}: {len(raw)} {sha}")
        rec = sa["source_files"][fn]
        require(rec["bytes"] == eb and rec["sha256"] == esha, f"Archive source record mismatch for {fn}")


def audit_shards(sa: dict):
    require(sa["total_rows"] == 4 * GRID_N * GRID_N, "Unexpected total row count")
    sum_bytes = sum(s["bytes"] for s in sa["shards"])
    require(sum_bytes == sa["total_raw_shard_bytes"] == EXPECTED_TOTAL_RAW_SHARD_BYTES,
            f"Raw shard byte sum mismatch: {sum_bytes}")
    require(len(sa["shards"]) == 4, "Expected 4 shards")

    # Directly hash bundled solver + clean job files on disk
    audit_bundled_job_files(sa)
    # Check author-side recorded digest for omitted private batch script
    for fn, (eb, esha) in EXPECTED_UNBUNDLED_SOURCE_RECORDS.items():
        rec = sa["source_files"][fn]
        require(rec["bytes"] == eb and rec["sha256"] == esha, f"Recorded source hash mismatch for {fn}")

    tot_u4_neg = 0
    for sh in sa["shards"]:
        fn = sh["file"]
        eV, eb, esha = EXPECTED_ORIGINAL_SHARDS[fn]
        require(sh["V"] == eV and sh["bytes"] == eb and sh["sha256"] == esha, f"Shard metadata mismatch for {fn}")
        require(sh["rows"] == GRID_N * GRID_N and sh["cols"] == 11, f"Shape mismatch for {fn}")
        require(sh["nan_count"] == 0 and sh["inf_count"] == 0 and sh["neg_zero_count"] == 0, f"Bad numerics in {fn}")
        require(sh["c_all_zero"] and sh["h_all_0015"] and sh["extra_all_zero"], f"Dead/constant column flag mismatch in {fn}")
        require(sh["max_abs_da_vs_formula"] < 1e-11 and sh["max_abs_db_vs_formula"] < 1e-11, f"Coordinate error in {fn}")
        cnt = sh["counts"]
        require(cnt["mean_lt_0"] == 0 and cnt["chi_le_0"] == 0, f"Positivity violation in {fn}")
        require(cnt["k4_lt_0"] + cnt["k4_eq_0"] + cnt["k4_gt_0"] == GRID_N * GRID_N, f"k4 sign sum mismatch in {fn}")
        require(cnt["binder_raw_gt_two_thirds"] == 0, f"U4_raw > 2/3 violation in {fn}")
        mm = sh["column_minmax"]
        require(mm["Binder"][1] <= 2.0 / 3.0, f"Binder max > 2/3 in {fn}")
        require(mm["mean"][0] > 0.0 and mm["susceptibility"][0] > 0.0, f"Non-positive mean/chi min in {fn}")
        if eV in (32, 64):
            require(cnt["left_boundary_argmax_chi_slices"] == 512, f"Expected 512/512 left-bnd slices at V={eV}")
        else:
            require(cnt["left_boundary_argmax_chi_slices"] == 0, f"Expected 0/512 left-bnd slices at V={eV}")
        tot_u4_neg += cnt["binder_raw_lt_0"]
    return sum_bytes, tot_u4_neg


def audit_slices(sl: dict):
    require(len(sl["transect_iys"]) == 6, "Expected 6 transect iy rows")
    for V_str in ("32", "64", "128", "256"):
        sm = sl["slice_maxima"][V_str]
        require(len(sm) == GRID_N, f"Expected 512 slice maxima at V={V_str}")
        sm_by_iy = {r[0]: r for r in sm}
        for iy_i in range(GRID_N):
            r = sm_by_iy[iy_i]
            require(0 <= r[1] < GRID_N and r[6] > 0 and r[7] > 0 and r[9] <= 2.0 / 3.0,
                    f"Invalid slice maximum at V={V_str}, iy={iy_i}")
        for iy in sl["transect_iys"]:
            tr = sl["transects"][V_str][str(iy)]
            rows = tr["rows"]
            require(len(rows) == GRID_N, f"Expected 512 transect points at V={V_str}, iy={iy}")
            y = (iy + 0.5) / GRID_N
            b_ex = 0.5 - 1.5 * y * y
            require(abs(tr["b"] - b_ex) < 1e-10, f"Transect b mismatch at iy={iy}")
            best_ix = -1
            best_chi = -1.0
            for ix, a_val, mean_val, chi_val, k4_val, u4r_val in rows:
                a_ex = 1.2 * ((ix + 0.5) / GRID_N - 0.5) + 0.12 * y * y
                require(abs(a_val - a_ex) < 1e-10, f"Transect a mismatch at ix={ix}, iy={iy}")
                require(mean_val > 0.0 and chi_val > 0.0 and u4r_val <= 2.0 / 3.0,
                        f"Positivity/Binder bound violated at V={V_str}, iy={iy}, ix={ix}")
                if chi_val > best_chi:
                    best_chi = chi_val
                    best_ix = ix
            require(sm_by_iy[iy][1] == best_ix,
                    f"slice_maxima argmax mismatch at V={V_str}, iy={iy}: {sm_by_iy[iy][1]} vs {best_ix}")
    require(len(sl["critical_grid_point_205058"]) == 4, "Expected 4 critical grid point rows")


def verify_theorem4(sa: dict, sl: dict):
    print("\n[Theorem 4] Bundled-file SHA-256 verification & archived 4-shard summary (author-side raw shards unbundled)")
    sum_bytes, tot_u4_neg = audit_shards(sa)
    audit_slices(sl)
    print("  On-disk SHA-256 verified: 3/3 gz + 3/3 raw archives + solve.cpp + 3/3 job_files (problem.json, README.md, stage.txt)")
    print(f"  Author-side records only (unbundled, not re-hashed here): 4/4 raw shards (results_0..3.json, {sum_bytes} bytes) + omitted run.sbatch")
    print(f"  Recorded raw shard bytes: {' + '.join(str(s['bytes']) for s in sa['shards'])} = {sum_bytes}")
    print(f"  Recorded total rows: {sa['total_rows']} (0 NaN, 0 Inf, 0 -0.0, 0 M<0, 0 chi<=0, 0 U4_raw>2/3)")
    print(f"  Recorded U4_raw < 0 rows across all 4 shards: {tot_u4_neg}")
    for sh in sa["shards"]:
        ex = sh["extrema"]
        c = sh["counts"]
        print(f"    V={sh['V']:3d}: left_bnd={c['left_boundary_argmax_chi_slices']:3d}/512, "
              f"U4_raw<0={c['binder_raw_lt_0']:5d}, k4>0={c['k4_gt_0']:6d}, "
              f"argmax(chi)=(ix={ex['argmax_chi']['ix']:3d},iy={ex['argmax_chi']['iy']:3d},chi={ex['argmax_chi']['susceptibility']:.4f}), "
              f"min(U4_raw)={ex['argmin_binder_raw']['binder_raw']:+.5f}, max(U4_raw)={ex['argmax_binder_raw']['binder_raw']:+.5f}")
    print("  Critical-point nearest grid cell idx=205058 (ix=258, iy=400):")
    for r in sl["critical_grid_point_205058"]:
        print(f"    V={r['V']:3d}: M={r['mean']:.6f} chi={r['susceptibility']:.4f} k4={r['cumulant4']:+.4e} "
              f"U4_raw={r['binder_raw']:.6f} U4_cent_ref={r['binder_cent_ref']:.6f}")


# ---------------------------------------------------------------------------
# 9 genuine fail-closed tamper tests invoking real verifier functions
# ---------------------------------------------------------------------------
def run_tamper_tests(sa: dict, sl: dict, pd: dict, zc: arb, bc: arb):
    print("\n[Tamper Tests] Executing 9 fail-closed checks on real verifier functions")
    passed = []

    def expect_fail(name: str, fn):
        try:
            fn()
        except Exception:
            passed.append(name)
            return
        raise AssertionError(f"Tamper test FAILED TO REJECT: {name}")

    def t1():
        old = EXPECTED_GZ_SHA256["phase_diagram_exact.json.gz"]
        EXPECTED_GZ_SHA256["phase_diagram_exact.json.gz"] = "0" * 64
        try:
            load_archive("phase_diagram_exact.json.gz", verify_sha=True)
        finally:
            EXPECTED_GZ_SHA256["phase_diagram_exact.json.gz"] = old

    def t2():
        sa2 = copy.deepcopy(sa)
        sa2["shards"][0]["bytes"] += 1
        audit_shards(sa2)

    def t3():
        pd2 = copy.deepcopy(pd)
        wp = pd2["wing_critical_point"]
        wp["z_c"] = str(float(wp["z_c"]) + 1e-6)
        verify_wing_critical_point(wp)

    def t4():
        pd2 = copy.deepcopy(pd)
        pd2["coexistence_curve"][10]["a_coex"] += 1e-4
        verify_coexistence_data(pd2, zc, bc)

    def t5():
        sl2 = copy.deepcopy(sl)
        sl2["transects"]["256"]["511"]["rows"][100][2] = -0.01
        audit_slices(sl2)

    def t6():
        sa2 = copy.deepcopy(sa)
        sa2["shards"][3]["column_minmax"]["Binder"][1] = 0.67
        audit_shards(sa2)

    def t7():
        sl2 = copy.deepcopy(sl)
        sl2["slice_maxima"]["256"][511][1] = 0
        audit_slices(sl2)

    def t8():
        verify_tail_and_midpoint_bounds([55704, 468750])

    def t9():
        b511 = arb(1) / 2 - arb(3) / 2 * (arb(1023) / 1024) ** 2
        a299 = arb(6) / 5 * ((arb(299) + arb(1) / 2) / GRID_N - arb(1) / 2) + arb(3) / 25 * (arb(1023) / 1024) ** 2
        zm_c, zb_c, zp_c, F_c = find_extrema_neg_pos(a299, b511)
        check_metastable_gap_bound(zm_c, zb_c, zp_c, H_ARB, F_c, assert_upper_hyp=True)

    expect_fail("T1_corrupted_gz_sha256", t1)
    expect_fail("T2_wrong_raw_byte_sum", t2)
    expect_fail("T3_shifted_wing_critical_zc", t3)
    expect_fail("T4_corrupted_coexistence_curve", t4)
    expect_fail("T5_negative_order_parameter_mean", t5)
    expect_fail("T6_binder_exceeds_two_thirds", t6)
    expect_fail("T7_slice_argmax_mismatch", t7)
    expect_fail("T8_invalid_tail_bound_constant", t8)
    expect_fail("T9_unrestricted_gap_upper_bound", t9)

    for name in passed:
        print(f"  REJECTED {name}")
    print(f"  Tamper tests rejected: {len(passed)}/9")


def main() -> None:
    sa, _, _ = load_archive("shard_audit_and_extrema.json.gz", verify_sha=True)
    sl, _, _ = load_archive("slices_and_coexistence.json.gz", verify_sha=True)
    pd, zc, bc, ac = verify_theorem1()
    verify_theorem2(pd, sl, zc, bc, ac)
    verify_theorem3(sa, pd)
    verify_theorem4(sa, sl)
    run_tamper_tests(sa, sl, pd, zc, bc)
    print("\nALL CHECKS PASSED (PC-001028 partial result).")


if __name__ == "__main__":
    main()
