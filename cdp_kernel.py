# -*- coding: utf-8 -*-
"""
CDP kernel v4.4.1
=================
Abaqus/CAE plug-in kernel for Concrete Damaged Plasticity (CDP) material generation.
Tailored for Concrete-Filled Steel Tube (CFST) core concrete.

What is new in v4.4.0 (relative to v4.2.0)
-----------------------------------------
CONFINEMENT MODELS (parameter: confinementModel)
  JT2001     – Jiang & Teng (2007) legacy token; NSC/HSC branches (backward-compatible)
  MANDER1988 – Mander, Priestley & Park (1988) confined peak strength + strain
  TAOET2013  – Tao, Wang & Yu (2013) JCSR; fcc as Mander; eps_cc calibrated from 160+ CFST tests
  HAN2007    – Han Linhai (2007) full sigma-eps model via confinement factor xi (circular only)
  EC4_CIR    – EN 1994-1-1:2004 Annex C circular-section enhancement (lambda_bar <= 0.5 only)

FRACTURE ENERGY FORMULA (parameter: GfFormula)
  MC90       – CEB-FIP Model Code 1990  Gf = Gf0(dmax)*(fcm/10)^0.7   [aggregate-size dependent]
  MC2010     – fib Model Code 2010      Gf = 0.073*fcm^0.18 N/mm       [aggregate-size independent]

SOFTENING SHAPE (parameter: softeningShape)
  LINEAR     – Hillerborg et al. (1976) linear crack-opening, w0 = 2Gf/ft
  BILINEAR   – Petersson (1981) bilinear; kink at (w1=3Gf/4ft, ft/3); end at (wc=15Gf/4ft, 0)

Hotfixes in v4.2.0
------------------
- Tightens strain/displacement abscissae to remain strictly increasing after rounding and downsampling, preventing Abaqus regularization failures.
- Rebuilds tension/compression damage after downsampling using Abaqus-safe minimum plastic-strain increments.
- Keeps strain and displacement softening paths synchronized so tension damage is capped consistently in both modes.
- Fixes the legacy CFST confinement dispatcher call in LEGACY mode.

All v4.0.0 parameters remain backward-compatible; JT2001 is retained as a legacy token for the Jiang & Teng 2007 branch.

References
----------
Jiang T, Teng JG (2007) Analysis-oriented stress-strain models for FRP-confined concrete. Eng Struct 29(11).
Mander JB, Priestley MJN, Park R (1988) Theoretical stress-strain model for confined concrete. J Struct Eng ASCE 114(8).
Tao Z, Wang Z-B, Yu Q (2013) FEM of CFST stub columns under axial compression. JCSR 89:121-131.
Han LH (2007) Concrete-Filled Steel Tubular Structures. Science Press, Beijing.
EN 1994-1-1:2004 Eurocode 4 – Design of composite steel and concrete structures.
Hillerborg A, Modeer M, Petersson PE (1976) Analysis of crack formation in concrete. Cem Concr Res 6(6).
Petersson PE (1981) Crack growth and development of fracture zones in plain concrete. Lund Inst Tech, Report TVBM-1006.
fib (2013) Model Code for Concrete Structures 2010. Ernst & Sohn.
CEB-FIP Model Code 1990. Comite Euro-International du Beton.
GB 50010-2010 Code for Design of Concrete Structures (with 2015 revision). MOHURD China.
"""

from math import exp, sqrt, pi, log
from abaqus import mdb
from abaqusConstants import OFF

__version__ = '4.7.0-auto-lshape-confinement'

KEEP_RATIO_DEFAULT = 0.8
COMPRESSION_DAMAGE_TAIL_DEFAULT = 0.98
MIN_CONFINEMENT_RATIO_DEFAULT = 0.05  # fl_eff floor = 5% of current concrete strength in CFST mode
LSHAPE_AUTO_ALPHA_DEFAULT = 0.09  # auto L-zone target fl = alpha * xi * fco
LSHAPE_AUTO_MAX_RATIO_DEFAULT = 0.30  # cap automatic L-zone target at 30% of fco

# ===========================================================================
# General-purpose numeric helpers
# ===========================================================================

def _clip(x, lo, hi):
    if x < lo: return lo
    if x > hi: return hi
    return x

def _as_float(x, default):
    try:
        return float(x)
    except Exception:
        return float(default)

def roundList(lst, precision):
    return [round(float(x), precision) for x in lst]

def _lin_interp(x, xs, ys):
    x = float(x)
    if x <= xs[0]: return float(ys[0])
    if x >= xs[-1]: return float(ys[-1])
    for i in range(1, len(xs)):
        if x <= xs[i]:
            x0, x1 = float(xs[i-1]), float(xs[i])
            y0, y1 = float(ys[i-1]), float(ys[i])
            if abs(x1-x0) < 1e-12: return y0
            return y0 + (y1-y0)*(x-x0)/(x1-x0)
    return float(ys[-1])

def _interp1(x, y, xq):
    """Simple linear interpolation (x must be nondecreasing)."""
    n = len(x)
    if n == 0: return 0.0
    if n == 1: return float(y[0])
    if xq <= x[0]: return float(y[0])
    if xq >= x[-1]: return float(y[-1])
    for i in range(1, n):
        if xq <= x[i]:
            x0, x1 = float(x[i-1]), float(x[i])
            y0, y1 = float(y[i-1]), float(y[i])
            if abs(x1-x0) < 1e-30: return y1
            return y0 + (xq-x0)/(x1-x0)*(y1-y0)
    return float(y[-1])

def _last_argmax(vals, tol=1e-12):
    mx, imx = None, 0
    for i in range(len(vals)):
        v = float(vals[i])
        if mx is None or v > mx + tol:
            mx = v; imx = i
        elif abs(v - mx) <= tol:
            imx = i
    return imx, (mx if mx is not None else 0.0)

def _monotonic_nondec(arr):
    out = list(arr)
    last = out[0]
    for i in range(1, len(out)):
        if out[i] < last: out[i] = last
        last = out[i]
    return out

def _strict_increasing(arr, min_step):
    out = list(arr)
    if not out: return out
    last = float(out[0])
    for i in range(1, len(out)):
        v = float(out[i])
        if v <= last: v = last + float(min_step)
        out[i] = v; last = v
    return out


def _abaqus_regularization_limit(n_intervals):
    """Approximate Abaqus/Explicit regularization interval budget from the manual."""
    n = max(1, int(n_intervals))
    if n <= 50:
        return 100 * n
    return 5000 + 10 * (n - 50)


def _abaqus_safe_min_step(arr, precision=12):
    """
    Build a conservative minimum abscissa increment that is both:
      1) safe after rounding to the chosen precision, and
      2) not excessively small compared with the total range, which helps
         Abaqus material-data regularization.
    """
    p = int(precision)
    base = max(5.0 * (10.0 ** (-p)), 1e-12)
    vals = [float(v) for v in arr]
    if len(vals) < 2:
        return base
    rng = max(vals) - min(vals)
    if rng <= 0.0:
        return base
    lim = float(_abaqus_regularization_limit(len(vals) - 1))
    return max(base, rng / lim)


def _tighten_abscissa_for_abaqus(abscissa, precision=12, anchor_zero=True):
    """
    Make the independent variable strictly increasing in both floating-point and
    rounded form. This prevents duplicated zeros / tiny first intervals from
    causing Abaqus regularization failures after export.
    """
    xs = [float(v) for v in abscissa]
    if not xs:
        return []
    if anchor_zero:
        xs[0] = 0.0
    xs = _monotonic_nondec(xs)
    xs = _strict_increasing(xs, _abaqus_safe_min_step(xs, precision))
    if anchor_zero:
        xs[0] = 0.0
    xs = [round(v, int(precision)) for v in xs]
    xs = _strict_increasing(xs, max(2.0 * (10.0 ** (-int(precision))),
                                   _abaqus_safe_min_step(xs, precision)))
    if anchor_zero:
        xs[0] = 0.0
    return xs


def _rebuild_compression_damage(stress, inel, E0, min_pl_step=None):
    return _rebuild_compression_damage_target(
        stress, inel, E0,
        target_tail=COMPRESSION_DAMAGE_TAIL_DEFAULT,
        min_pl_step=min_pl_step
    )

# ===========================================================================
# Downsampling helpers
# ===========================================================================

def _downsample_indices(n, keep_ratio):
    n = int(n)
    if n <= 1: return [0]
    if n == 2: return [0, 1]
    k = max(2, int(round(n * keep_ratio)))
    idx = [0]
    if k > 2:
        step = float(n-1) / float(k-1)
        for i in range(1, k-1):
            idx.append(int(round(i*step)))
    idx.append(n-1)
    return sorted(list(set(idx)))

def _downsample_pairs_by_idx(pairs, idx):
    pairs = list(pairs)
    return tuple([pairs[i] for i in idx])

# ===========================================================================
# Onset / scale helpers (identical to v3.5 — preserved for compatibility)
# ===========================================================================

def _apply_onset_abscissa(stress, abscissa, onset_ratio, ramp_factor, Ec,
                          abscissa_scale=1.0, min_pre_pts=6):
    """Onset: preserve original pre-peak shape, ramp from onset_ratio*peak."""
    r = _clip(_as_float(onset_ratio, 1.0), 0.0, 1.0)
    if r >= 0.999: return list(stress), list(abscissa)
    rf = _clip(_as_float(ramp_factor, 0.20), 0.0, 1.0)
    s = [float(v) for v in stress]
    x = [float(v) for v in abscissa]
    if len(s) < 2 or len(x) < 2: return s, x
    ip, speak = _last_argmax(s)
    if speak <= 0.0: return s, x
    xpeak_old = float(x[ip])
    xmin = 0.0
    if Ec and float(Ec) > 0.0 and rf > 0.0:
        xmin = rf * (speak / float(Ec)) * float(abscissa_scale)
    xpeak_new = max(xpeak_old, xmin, 1e-12)
    dx = xpeak_new - xpeak_old
    n_pre = max(ip+1, int(min_pre_pts))
    s0_old = float(s[0])
    denom = speak - s0_old
    use_shape = (ip >= 2 and abs(denom) > 1e-12 and xpeak_old > 1e-16)
    if use_shape:
        xo = [float(x[j])/xpeak_old for j in range(ip+1)]
        so = [(float(s[j])-s0_old)/denom for j in range(ip+1)]
    x_pre, s_pre = [], []
    for i in range(n_pre):
        t = 0.0 if n_pre == 1 else float(i)/float(n_pre-1)
        x_i = t * xpeak_new
        x_pre.append(x_i)
        if use_shape:
            xnorm = x_i/xpeak_new if xpeak_new > 0.0 else t
            sh = _clip(_interp1(xo, so, xnorm), 0.0, 1.0)
        else:
            sh = t ** 1.2
        s_pre.append(r*speak + sh*(speak - r*speak))
    x_post = [float(x[j])+dx for j in range(ip+1, len(s))]
    s_post = [float(s[j]) for j in range(ip+1, len(s))]
    return s_pre + s_post, x_pre + x_post


def _apply_onset_abscissa_smooth(stress, abscissa, onset_ratio, ramp_factor, Ec,
                                 abscissa_scale=1.0, min_pre_pts=10, exponent=2.0):
    """Onset: build a clean power-law ramp (ignores original pre-peak shape)."""
    r = _clip(_as_float(onset_ratio, 1.0), 0.0, 1.0)
    if r >= 0.999: return list(stress), list(abscissa)
    rf = _clip(_as_float(ramp_factor, 0.20), 0.0, 1.0)
    p = _clip(_as_float(exponent, 2.0), 0.5, 6.0)
    s = [float(v) for v in stress]
    x = [float(v) for v in abscissa]
    if len(s) < 2 or len(x) < 2: return s, x
    ip, speak = _last_argmax(s)
    if speak <= 0.0: return s, x
    xpeak_old = float(x[ip])
    xmin = 0.0
    if Ec and float(Ec) > 0.0 and rf > 0.0:
        xmin = rf * (speak / float(Ec)) * float(abscissa_scale)
    xpeak_new = max(xpeak_old, xmin, 1e-12)
    dx = xpeak_new - xpeak_old
    n_pre = max(ip+1, int(min_pre_pts))
    x_pre, s_pre = [], []
    for i in range(n_pre):
        t = 0.0 if n_pre == 1 else float(i)/float(n_pre-1)
        x_pre.append(t * xpeak_new)
        s_pre.append(r*speak + (t**p)*(speak - r*speak))
    x_post = [float(x[j])+dx for j in range(ip+1, len(s))]
    s_post = [float(s[j]) for j in range(ip+1, len(s))]
    return s_pre + s_post, x_pre + x_post


def _apply_scale_abscissa(abscissa, scale):
    sc = _as_float(scale, 1.0)
    if sc <= 0.0: sc = 1.0
    out = [float(abscissa[0])]
    for i in range(1, len(abscissa)):
        out.append(float(abscissa[i]) * sc)
    return _monotonic_nondec(out)

# ===========================================================================
# Damage consistency helpers
# ===========================================================================

def _compression_damage_from_stress(stress):
    """Scalar compression damage: d=0 up to peak, then 1 - sigma/sigma_peak."""
    s = [float(v) for v in stress]
    if not s: return []
    smax = max(s)
    ip = next((i for i, v in enumerate(s) if v == smax), 0)
    dc = []; last = 0.0
    for i, v in enumerate(s):
        d = 0.0 if i <= ip else _clip(1.0 - v/smax, 0.0, 0.9999) if smax > 0.0 else 0.0
        d = max(d, last)
        dc.append(d); last = d
    return dc



def _apply_compression_residual_floor(stress, residual_ratio=0.10):
    """
    Enforce a residual post-peak compression stress floor as a fraction of the
    peak compressive stress. This extends the compression softening branch so
    it tails to residual_ratio * peak instead of dropping toward zero.
    """
    s = [float(v) for v in stress]
    if not s:
        return []
    rr = _clip(_as_float(residual_ratio, 0.10), 0.0, 0.95)
    ip, smax = _last_argmax(s)
    sres = rr * smax
    out = []
    for i, v in enumerate(s):
        if i <= ip:
            out.append(v)
        else:
            out.append(max(v, sres))
    return out


def _reshape_compression_postpeak_to_ratio(stress, residual_ratio=0.10):
    """
    Reshape the post-peak compression branch so the final stress reaches
    residual_ratio * peak stress exactly while preserving the overall
    normalized softening shape of the original branch.
    """
    s = [float(v) for v in stress]
    if len(s) < 3:
        return s
    rr = _clip(_as_float(residual_ratio, 0.10), 0.0, 0.95)
    ip, smax = _last_argmax(s)
    if ip >= len(s) - 1 or smax <= 0.0:
        return s
    send = max(float(s[-1]), 1e-12)
    starget = max(rr * smax, 1e-12)
    if abs(send - starget) <= 1e-12:
        return s
    out = list(s[:ip+1])
    denom = max(smax - send, 1e-12)
    last = smax
    for i in range(ip+1, len(s)):
        u = _clip((smax - float(s[i])) / denom, 0.0, 1.0)
        si = smax - (smax - starget) * u
        if si > last:
            si = last
        out.append(si)
        last = si
    out[-1] = starget
    return out


def _rebuild_compression_damage_target(stress, inel, E0, target_tail=COMPRESSION_DAMAGE_TAIL_DEFAULT, min_pl_step=None):
    """
    Rebuild compression damage so the tail tends toward a target final damage
    while remaining Abaqus-safe under the internal plastic-strain conversion.
    """
    if min_pl_step is None:
        min_pl_step = _abaqus_safe_min_step(inel, 12)
    dc = _build_damage_via_monotone_plastic(
        E0, inel, stress,
        target_tail=_clip(_as_float(target_tail, COMPRESSION_DAMAGE_TAIL_DEFAULT), 0.0, 0.999),
        alpha_lo=0.02, alpha_hi=0.98,
        min_inc=max(float(min_pl_step), 1e-10),
        max_iter=40
    )
    dc = _fix_damage_for_monotonic_plastic(stress, inel, dc, E0, min_pl_step=min_pl_step)
    dc = _monotonic_nondec(dc)
    dc = _fix_damage_for_monotonic_plastic(stress, inel, dc, E0, min_pl_step=min_pl_step)
    if dc:
        dc[0] = 0.0
    return dc

def _tension_damage_from_stress(stress, ft, abscissa=None):
    """
    Scalar tension damage consistent with CDP semantics: zero up to the last
    peak-stress point, then 1 - sigma/ft on the softening branch.
    """
    s = [float(v) for v in stress]
    if not s: return []
    ip, smax = _last_argmax(s)
    ft = float(ft) if float(ft) > 0.0 else float(smax)
    out = []; last = 0.0
    for i, v in enumerate(s):
        if i <= ip:
            d = 0.0
        else:
            d = _clip(1.0 - v/ft, 0.0, 0.9999)
            if abscissa is not None and float(abscissa[i]) <= 0.0:
                d = 0.0
            d = max(d, last)
        out.append(d)
        if i > ip:
            last = d
    return out


def _fix_damage_for_monotonic_plastic(stress, inel, dc, E0, min_pl_step=1e-12):
    """
    Adjust d so Abaqus internal plastic-strain conversion
       eps_pl = eps_in - (d/(1-d))*(sigma/E0)
    remains non-decreasing.
    """
    out = []; pl_prev = 0.0
    E0 = float(E0) if float(E0) > 0.0 else 1.0
    for i in range(len(stress)):
        s = float(stress[i]); e_in = float(inel[i]); d = _clip(float(dc[i]), 0.0, 0.9999)
        if i == 0:
            d = 0.0; pl = 0.0
        else:
            A = s / E0
            pl_min = max(0.0, min(e_in, pl_prev + float(min_pl_step)))
            if A <= 0.0:
                d = 0.0; pl = pl_min
            else:
                r_max = (e_in - pl_min) / A
                if r_max <= 0.0:
                    d = 0.0
                else:
                    d_max = r_max / (1.0 + r_max)
                    if d > d_max: d = d_max
                d = _clip(d, 0.0, 0.9999)
                r = d/(1.0-d) if d < 0.9999 else 1e12
                pl = e_in - r*A
                if pl < pl_min:
                    d = max(0.0, d-1e-8)
                    r = d/(1.0-d) if d < 0.9999 else 1e12
                    pl = e_in - r*A
                    if pl < pl_min:
                        d = 0.0; pl = e_in
        out.append(d); pl_prev = pl
    return out


def _cap_tension_damage(stresst, crack_t, dt, E0, min_pl_step=1e-12):
    """
    Enforce Abaqus tension plastic-strain monotonicity constraint.

    Abaqus converts cracking strain to tensile plastic strain internally:

        eps_pl_t = eps_ck  -  [dt/(1-dt)] * (sigma/E0)

    For this to be >= 0 AND non-decreasing, the damage at each row must satisfy:

        dt[i]  <=  eps_ck[i] / (eps_ck[i] + sigma[i]/E0)        [non-negativity cap]

    This function applies two passes:
      Pass 1 — point-wise non-negativity cap (ceiling from first principles).
      Pass 2 — delegates to _fix_damage_for_monotonic_plastic for the
                monotone-non-decreasing plastic strain guarantee.

    This is the correct routine for the tension table; do NOT use
    _build_damage_via_monotone_plastic for tension because that bisection
    routine was calibrated for the compression inelastic-strain scale and
    drives damage to a target_tail regardless of the available cracking-strain
    range, producing far too high damage at early cracking rows.
    """
    E0 = float(E0) if float(E0) > 0.0 else 1.0
    eps = float(min_pl_step)
    # Pass 1 — non-negativity cap: d[i] <= eck/(eck + s/E0)
    out = []
    for i in range(len(stresst)):
        eck = float(crack_t[i])
        sig = max(float(stresst[i]), 1e-9)
        d   = float(dt[i])
        if i == 0 or eck <= 0.0:
            d = 0.0
        else:
            d_max = eck / (eck + sig / E0)   # exact non-negativity ceiling
            if d > d_max - eps:
                d = max(0.0, d_max - eps)
        out.append(_clip(d, 0.0, 0.9999))
    out[0] = 0.0
    out = _monotonic_nondec(out)
    # Pass 2 — monotone plastic-strain guarantee (same logic as compression)
    out = _fix_damage_for_monotonic_plastic(stresst, crack_t, out, E0, min_pl_step)
    out = _monotonic_nondec(out)
    out = _fix_damage_for_monotonic_plastic(stresst, crack_t, out, E0, min_pl_step)
    out[0] = 0.0
    return out


def _build_damage_via_monotone_plastic(E0, ein_list, sig_list, target_tail=0.99,
                                       alpha_lo=0.10, alpha_hi=0.95,
                                       min_inc=1e-8, max_iter=25):
    """
    Bisection routine: build damage d consistent with CDP internal plastic-strain
    conversion such that d[-1] ≈ target_tail and d is monotone nondecreasing.
    """
    eps = 1e-12
    ein = [float(x) for x in ein_list]
    sig = [max(float(s), eps) for s in sig_list]
    n = len(ein)
    if n == 0: return []
    for i in range(1, n):
        if ein[i] <= ein[i-1]: ein[i] = ein[i-1] + eps

    def compute(alpha):
        d = [0.0]*n; epl_prev = 0.0
        for i in range(1, n):
            de = max(ein[i]-ein[i-1], 0.0)
            epl = min(ein[i]-eps, epl_prev + max(min_inc, alpha*de))
            numer = E0*(ein[i]-epl); denom = numer + sig[i]
            di = numer/denom if denom > eps else 0.0
            di = min(0.999, max(d[i-1]+1e-6, di))
            d[i] = di; epl_prev = epl
        d[0] = 0.0; return d

    a, b = alpha_lo, alpha_hi
    for _ in range(max_iter):
        mid = 0.5*(a+b)
        d_mid = compute(mid)
        tail = d_mid[-1]
        if abs(tail - target_tail) < 5e-3: return d_mid
        if tail < target_tail: b = mid
        else: a = mid
    return compute(a)


def _sanitize_table(stress, xvals, damage, min_stress=1e-4, min_step=1e-12,
                    allow_zero_damage=True):
    """Remove invalid rows; enforce Abaqus first-row anchoring (x=0, d=0)."""
    s2, x2, d2 = [], [], []
    for s, x, d in zip(stress, xvals, damage):
        try:
            sf, xf, df = float(s), float(x), float(d)
        except Exception:
            continue
        if xf < 0.0 or sf < float(min_stress): continue
        s2.append(sf); x2.append(xf); d2.append(_clip(df, 0.0, 0.9999))
    if len(s2) < 2:
        if len(stress) >= 2:
            mx = max(float(v) for v in stress)
            s2 = [mx, max(float(min_stress), 0.5*mx)]
            x2 = [0.0, float(min_step)]; d2 = [0.0, 0.5]
        else:
            s2 = [float(min_stress), float(min_stress)*1.1]
            x2 = [0.0, float(min_step)]; d2 = [0.0, 0.0]
    x2[0] = 0.0
    if allow_zero_damage: d2[0] = 0.0
    x2 = _strict_increasing(x2, min_step)
    return s2, x2, d2

# ===========================================================================
# GB 50010-2010 tables (C15–C80)
# ===========================================================================

_GB_GRADES  = [15,  20,   25,   30,   35,   40,   45,   50,   55,   60,   65,   70,   75,   80]
_GB_fck     = [10.0,13.4, 16.7, 20.1, 23.4, 26.8, 29.6, 32.4, 35.5, 38.5, 41.5, 44.5, 47.4, 50.2]
_GB_ftk     = [1.27,1.54, 1.78, 2.01, 2.20, 2.39, 2.51, 2.64, 2.74, 2.85, 2.93, 2.99, 3.05, 3.11]
_GB_Ec1e4   = [2.20,2.55, 2.80, 3.00, 3.15, 3.25, 3.35, 3.45, 3.55, 3.60, 3.65, 3.70, 3.75, 3.80]

# Appendix C: tension parameters (ft in MPa)
_T_FT     = [1.0,  1.5,  2.0,  2.5,  3.0,  3.5,  4.0]
_T_EPS_TR = [65e-6,81e-6,95e-6,107e-6,118e-6,128e-6,137e-6]
_T_AT     = [0.31, 0.70, 1.25, 1.95, 2.81, 3.82, 5.00]

# Appendix C: compression parameters (fc in MPa)
_C_FC   = [20,   25,   30,   35,   40,   45,   50,   55,   60,   65,   70,   75,   80]
_C_EPS_CR = [1470e-6,1560e-6,1640e-6,1720e-6,1790e-6,1850e-6,1920e-6,
             1980e-6,2030e-6,2080e-6,2130e-6,2190e-6,2240e-6]
_C_AC   = [0.74, 1.06, 1.36, 1.65, 1.94, 2.21, 2.48, 2.74, 3.00, 3.25, 3.50, 3.75, 3.99]

def _gb_prop(grade, vec):
    return _lin_interp(grade, _GB_GRADES, vec)


def _gb_props_from_input(fc_input):
    """
    Return (fck/fco, ftk, Ec) for the GB input field.

    Standard GB grades C20 and above keep the original v4.4.0 grade-table
    mapping. For low custom values below 20 MPa, treat the entry as the actual
    concrete compressive strength, then interpolate ft and Ec from the GB table
    using fck as the x-axis. This makes Fc = 10, 15, and 19 MPa produce distinct
    curves instead of collapsing to the C15 table value.
    """
    fc_input = _as_float(fc_input, 30.0)
    if fc_input < 20.0:
        fcr = max(1.0, fc_input)
        ft = _lin_interp(fcr, _GB_fck, _GB_ftk)
        Ec = _lin_interp(fcr, _GB_fck, _GB_Ec1e4) * 1e4
        return fcr, ft, Ec
    return (_gb_prop(fc_input, _GB_fck),
            _gb_prop(fc_input, _GB_ftk),
            _gb_prop(fc_input, _GB_Ec1e4) * 1e4)

# ===========================================================================
# GB Appendix C stress-strain curves (returns total strain, stress, damage)
# ===========================================================================

def gb_tension_appendixC(ft, Ec, nPts, xMax):
    ft = float(ft); Ec = float(Ec)
    eps_tr = _lin_interp(ft, _T_FT, _T_EPS_TR)
    a_t    = _lin_interp(ft, _T_FT, _T_AT)
    rho_t  = ft / (Ec * eps_tr)
    eps = []; sig = []; dt = []
    for i in range(int(nPts)):
        x = float(i) / float(int(nPts)-1) * xMax
        if x < 1e-9:
            eps.append(0.0); sig.append(0.0); dt.append(0.0)
        else:
            et = x * eps_tr
            if x <= 1.0:
                dti = 1.0 - rho_t*(1.2 - 0.2*(x**5.0))*x
            else:
                dti = 1.0 - rho_t/(a_t*((x-1.0)**1.7) + x)
            dti = _clip(dti, 0.0, 0.9999)
            eps.append(et); sig.append((1.0-dti)*Ec*et); dt.append(dti)
    return eps, sig, dt


def gb_compression_appendixC(fc, Ec, nPts, xMax):
    fc = float(fc); Ec = float(Ec)
    eps_cr = _lin_interp(fc, _C_FC, _C_EPS_CR)
    a_c    = _lin_interp(fc, _C_FC, _C_AC)
    rho_c  = fc / (Ec * eps_cr)
    denom  = Ec*eps_cr - fc
    n      = (Ec*eps_cr)/denom if abs(denom) > 1e-12 else 2.0
    eps = []; sig = []; dc = []
    for i in range(int(nPts)):
        x = float(i) / float(int(nPts)-1) * xMax
        if x < 1e-9:
            eps.append(0.0); sig.append(0.0); dc.append(0.0)
        else:
            ec = x * eps_cr
            if x <= 1.0:
                dci = 1.0 - rho_c*n/(n - 1.0 + x**n)
            else:
                dci = 1.0 - rho_c/(a_c*((x-1.0)**2.0) + x)
            dci = _clip(dci, 0.0, 0.9999)
            eps.append(ec); sig.append((1.0-dci)*Ec*ec); dc.append(dci)
    return eps, sig, dc

# ===========================================================================
# Fracture energy estimation  (NEW: MC90 and MC2010 branches)
# ===========================================================================

def _gf0_from_dmax(dmax):
    """CEB-FIP MC90 base fracture energy vs. maximum aggregate size (N/mm)."""
    xs = [8.0,  16.0,  32.0]
    ys = [0.025, 0.030, 0.058]
    d = _clip(float(dmax), xs[0], xs[-1])
    return _lin_interp(d, xs, ys)


def estimate_Gf(fc_mpa, dmax, formula='MC90'):
    """
    Estimate fracture energy Gf (N/mm).

    Parameters
    ----------
    fc_mpa  : float  Characteristic cylinder compressive strength (MPa).
    dmax    : float  Maximum aggregate size (mm) — used only by MC90.
    formula : str    'MC90' (CEB-FIP 1990) or 'MC2010' (fib Model Code 2010).

    MC90  : Gf = Gf0(dmax) * (fcm/10)^0.7          [CEB-FIP 1990 Eq. 2.1-7]
    MC2010: Gf = 0.073 * fcm^0.18  N/mm             [fib MC2010 Eq. 5.1-9]
    where  fcm = fck + 8 MPa  (mean cylinder strength, fib convention)
    """
    fcm = float(fc_mpa) + 8.0
    if str(formula).startswith('MC2010'):
        return 0.073 * (fcm ** 0.18)
    else:  # MC90 (default)
        gf0 = _gf0_from_dmax(dmax)
        return gf0 * ((fcm / 10.0) ** 0.7)

# ===========================================================================
# Tension softening from fracture energy  (NEW: BILINEAR shape)
# ===========================================================================

def tension_from_Gf(ft, Gf, lch, nPts, residual_ratio, softening_shape='LINEAR'):
    """
    Build crack-opening (w, sigma) softening curve mesh-objectively.

    Parameters
    ----------
    ft              : float  Tensile strength (MPa).
    Gf              : float  Fracture energy (N/mm).
    lch             : float  Characteristic mesh length (mm); used for eps_ck = w / lch.
    nPts            : int    Number of discretisation points.
    residual_ratio  : float  Residual stress as fraction of ft (0 = no residual, RCC ~0.1).
    softening_shape : str    'LINEAR' or 'BILINEAR'.

    LINEAR (Hillerborg 1976)
        w0 = 2*Gf/ft  (crack-opening at zero stress)
        sigma(w) = ft*(1 - w/w0)

    BILINEAR (Petersson 1981)
        Segment 1: (0, ft) -> (w1, ft/3)    where w1 = 3*Gf/(4*ft)
        Segment 2: (w1, ft/3) -> (wc, 0)   where wc = 15*Gf/(4*ft)
        Area verification: integral = Gf exactly.
    """
    ft  = max(float(ft),  1e-6)
    Gf  = max(float(Gf),  1e-6)
    lch = max(float(lch), 1.0)
    rr  = _clip(float(residual_ratio), 0.0, 0.95)
    nPts = max(int(nPts), 10)

    shape = str(softening_shape).upper()

    if shape == 'BILINEAR':
        # Petersson (1981) bilinear — energy-consistent
        w1 = 3.0 * Gf / (4.0 * ft)     # kink abscissa
        s1 = ft / 3.0                   # kink ordinate
        wc = 15.0 * Gf / (4.0 * ft)    # zero-stress abscissa
        # Apply residual floor
        s_res = ft * rr
        # Build discretisation: first half to kink, second half to wc
        n1 = max(2, nPts // 2)
        n2 = max(2, nPts - n1)
        w_pts, s_pts = [0.0], [ft]
        for i in range(1, n1):
            wi = w1 * float(i) / float(n1-1)
            si = ft + (s1 - ft) * float(i) / float(n1-1)
            si = max(si, s_res)
            w_pts.append(wi); s_pts.append(si)
        for i in range(1, n2):
            wi = w1 + (wc - w1) * float(i) / float(n2-1)
            si = s1 * (1.0 - float(i)/float(n2-1))
            si = max(si, s_res)
            w_pts.append(wi); s_pts.append(si)
    else:
        # LINEAR (Hillerborg 1976)
        w0 = 2.0 * Gf / ft
        s_res = ft * rr
        w_pts = [w0 * float(i) / float(nPts-1) for i in range(nPts)]
        s_pts = [max(ft*(1.0 - wi/w0), s_res) for wi in w_pts]

    # Minimum stress floor (Abaqus rejects zero rows)
    smin = 1e-4
    w_out, s_out, d_out = [], [], []
    for wi, si in zip(w_pts, s_pts):
        si = max(si, smin)
        di = _clip(1.0 - si/ft, 0.0, 0.9999)
        w_out.append(wi); s_out.append(si); d_out.append(di)

    eps_ck = _monotonic_nondec([wi/lch for wi in w_out])
    return w_out, eps_ck, s_out, d_out

# ===========================================================================
# Legacy tensile strength laws
# ===========================================================================

def tensile_strength_from(fc, law, ft_custom):
    fc = float(fc); law = str(law)
    if law in ('EC2', 'fib2010'):
        fcm = fc + 8.0
        return 0.30 * (fcm ** (2.0/3.0))
    elif law == 'ACI_SPLIT':
        return 0.56 * sqrt(fc)
    elif law == 'ACI_RUPTURE':
        return 0.62 * sqrt(fc)
    elif law == 'CUSTOM':
        return float(ft_custom)
    else:
        fcm = fc + 8.0
        return 0.30 * (fcm ** (2.0/3.0))

# ===========================================================================
# CFST confinement geometry (used by all models)
# ===========================================================================

def _parse_float_list(text):
    """
    Parse a comma/semicolon/newline separated list of positive floats.
    Invalid tokens are ignored.
    """
    vals = []
    if text is None:
        return vals
    try:
        txt = str(text)
    except Exception:
        return vals
    for sep in [';', '\\n', '|', '\\t']:
        txt = txt.replace(sep, ',')
    for token in txt.split(','):
        token = token.strip()
        if not token:
            continue
        try:
            v = float(token)
        except Exception:
            continue
        if v > 0.0:
            vals.append(v)
    return vals


def _compute_ke(Ac, P, ke_override=0.0):
    """
    Shape effectiveness factor ke = 4*pi*Ac/P^2 (isoperimetric quotient).
    ke = 1.0 for a circle; ke < 1 for non-circular sections.
    Override via ke_override if test-calibrated value is available.
    """
    if ke_override and float(ke_override) > 0.0:
        return _clip(float(ke_override), 0.05, 1.0)
    Ac = float(Ac); P = float(P)
    if Ac <= 0.0 or P <= 0.0:
        return 1.0
    return _clip(4.0*pi*Ac/(P*P), 0.05, 1.0)


def _has_irregular_geometry(irregularMode, cellAreas, cellPerimeters):
    areas = _parse_float_list(cellAreas)
    peris = _parse_float_list(cellPerimeters)
    return (str(irregularMode).upper().startswith('MULTICELL') and
            len(areas) > 0 and len(areas) == len(peris))


def _is_lshape_zone_mode(irregularMode):
    """Return True when the dedicated L-shaped zone law is selected."""
    return str(irregularMode).upper().startswith('L_SHAPE')


def _as_positive(x, default=0.0):
    v = _as_float(x, default)
    return v if v > 0.0 else float(default)


def _compute_lshape_zone_state(Ac, As, P, fy, fl_override=0.0, ke_override=0.0,
                               lShapeD=0.0, lShapeB=0.0, lShapeT=0.0,
                               lShapeStiffenerLength=0.0,
                               lShapeStiffenerThickness=0.0,
                               lShapeStiffenerMode='NONE',
                               lShapeCornerDepthRatio=0.30,
                               lShapeReentrantDepthRatio=0.40,
                               lShapeStiffenerBandWidth=0.0,
                               lShapeEtaCorner=0.08,
                               lShapeEtaStiffener=0.05,
                               lShapeEtaReentrant=0.01,
                               lShapeEtaFlat=0.02,
                               cornerPenalty=1.0):
    """
    L-shaped CFST zone confinement law.

    The law returns one equivalent fl_eff for one concrete material by
    area-averaging four local zones:
      Zone 1 outer corners     fl1 = eta1 * 2*t*fy/B
      Zone 2 stiffener region  fl2 = eta2 * 2*t*fy/Ls
      Zone 3 re-entrant corner fl3 = eta3 * 2*t*fy/D
      Zone 4 flat plates       fl4 = eta4 * 2*t*fy/D
    """
    D = _as_positive(lShapeD, 0.0)
    B = _as_positive(lShapeB, 0.0)
    t = _as_positive(lShapeT, 0.0)
    fy = _as_positive(fy, 0.0)
    penalty = _clip(_as_float(cornerPenalty, 1.0), 0.20, 1.20)

    if fl_override and float(fl_override) > 0.0:
        Ac_eff = _as_positive(Ac, 0.0)
        P_eff = _as_positive(P, 0.0)
        As_eff = _as_positive(As, 0.0)
        De = 4.0*Ac_eff/P_eff if (Ac_eff > 0.0 and P_eff > 0.0) else 0.0
        t_eq = As_eff/P_eff if (As_eff > 0.0 and P_eff > 0.0) else 0.0
        ke = _compute_ke(Ac_eff, P_eff, ke_override) if (Ac_eff > 0.0 and P_eff > 0.0) else 1.0
        return {'fl_eff': max(0.0, float(fl_override)), 'ke': ke, 'De': De, 't_eq': t_eq,
                'mode': 'L_SHAPE_ZONES', 'n_cells': 1, 'Ac_eff': Ac_eff, 'P_eff': P_eff,
                'As_eff': As_eff, 'ke_base': ke, 'zone_areas': '', 'zone_fls': '',
                'zone_etas': '', 'stiffener_mode': str(lShapeStiffenerMode)}

    notch = max(D - B, 0.0)
    Ag = D*D - notch*notch if (D > 0.0 and B > 0.0) else 0.0
    stiff_len = _as_positive(lShapeStiffenerLength, 0.0)
    stiff_t = _as_positive(lShapeStiffenerThickness, 0.0)
    stiff_mode = str(lShapeStiffenerMode).upper()
    stiff_area = stiff_len * stiff_t if (stiff_len > 0.0 and stiff_t > 0.0 and not stiff_mode.startswith('NONE')) else 0.0

    Ac_eff = _as_positive(Ac, 0.0)
    if Ac_eff <= 0.0 and D > 0.0 and B > 0.0 and t > 0.0:
        Di = max(D - 2.0*t, 0.0)
        Ac_eff = max(0.0, Di*Di - notch*notch - stiff_area)

    As_eff = _as_positive(As, 0.0)
    if As_eff <= 0.0 and Ag > 0.0 and Ac_eff > 0.0:
        As_eff = max(0.0, Ag - Ac_eff)

    P_eff = _as_positive(P, 0.0)
    if P_eff <= 0.0 and D > 0.0 and B > 0.0 and t > 0.0:
        P_eff = max(0.0, 6.0*D - 2.0*B - 8.0*t)

    if D <= 0.0 or B <= 0.0 or t <= 0.0 or fy <= 0.0 or Ac_eff <= 0.0:
        return {'fl_eff': 0.0, 'ke': 1.0, 'De': 0.0, 't_eq': 0.0,
                'mode': 'L_SHAPE_ZONES', 'n_cells': 1, 'Ac_eff': Ac_eff, 'P_eff': P_eff,
                'As_eff': As_eff, 'ke_base': 1.0, 'zone_areas': '', 'zone_fls': '',
                'zone_etas': '', 'stiffener_mode': stiff_mode}

    scale = Ac_eff / Ag if Ag > 0.0 else 1.0
    a1 = _clip(_as_float(lShapeCornerDepthRatio, 0.30), 0.05, 0.60) * B
    a3 = _clip(_as_float(lShapeReentrantDepthRatio, 0.40), 0.05, 0.80) * B
    band = _as_positive(lShapeStiffenerBandWidth, 0.20*B)

    A1 = max(0.0, scale * 5.0 * a1 * a1)
    A3 = max(0.0, scale * a3 * a3)
    if stiff_mode.startswith('NONE') or stiff_len <= 0.0:
        A2 = 0.0
    elif stiff_mode.startswith('EXTENDED'):
        A2 = max(0.0, scale * 0.5 * stiff_len * stiff_len)
    else:
        A2 = max(0.0, scale * stiff_len * band)

    A_pre = A1 + A2 + A3
    if A_pre > 0.92*Ac_eff:
        fac = 0.92*Ac_eff/A_pre
        A1 *= fac; A2 *= fac; A3 *= fac
    A4 = max(0.0, Ac_eff - A1 - A2 - A3)

    eta1 = _clip(_as_float(lShapeEtaCorner, 0.08), 0.0, 2.0)
    eta2_default = 0.10 if stiff_mode.startswith('EXTENDED') else 0.05
    eta2 = _clip(_as_float(lShapeEtaStiffener, eta2_default), 0.0, 2.0)
    eta3 = _clip(_as_float(lShapeEtaReentrant, 0.01), 0.0, 2.0)
    eta4 = _clip(_as_float(lShapeEtaFlat, 0.02), 0.0, 2.0)

    base = 2.0 * t * fy
    fl1 = eta1 * base / max(B, 1e-9)
    fl2 = eta2 * base / max(stiff_len if stiff_len > 0.0 else B, 1e-9) if A2 > 0.0 else 0.0
    fl3 = eta3 * base / max(D, 1e-9)
    fl4 = eta4 * base / max(D, 1e-9)
    fl_eff = penalty * (A1*fl1 + A2*fl2 + A3*fl3 + A4*fl4) / max(Ac_eff, 1e-9)

    De = 4.0*Ac_eff/P_eff if P_eff > 0.0 else 0.0
    t_eq = As_eff/P_eff if P_eff > 0.0 and As_eff > 0.0 else 0.0
    ke_base = _compute_ke(Ac_eff, P_eff, 0.0) if (Ac_eff > 0.0 and P_eff > 0.0) else 1.0
    ke_rep = _compute_ke(Ac_eff, P_eff, ke_override) if (Ac_eff > 0.0 and P_eff > 0.0) else 1.0

    return {
        'fl_eff': max(0.0, fl_eff),
        'ke': ke_rep,
        'De': De,
        't_eq': t_eq,
        'mode': 'L_SHAPE_ZONES',
        'n_cells': 1,
        'Ac_eff': Ac_eff,
        'P_eff': P_eff,
        'As_eff': As_eff,
        'ke_base': ke_base,
        'zone_areas': 'A1=%.3f,A2=%.3f,A3=%.3f,A4=%.3f' % (A1, A2, A3, A4),
        'zone_fls': 'fl1=%.6f,fl2=%.6f,fl3=%.6f,fl4=%.6f' % (fl1, fl2, fl3, fl4),
        'zone_etas': 'eta1=%.4f,eta2=%.4f,eta3=%.4f,eta4=%.4f' % (eta1, eta2, eta3, eta4),
        'stiffener_mode': stiff_mode,
    }


def _compute_conf_state(Ac, As, P, fy, phi, fl_override=0.0, ke_override=0.0,
                        irregularMode='AUTO', cellAreas='', cellPerimeters='',
                        stiffenerSteelArea=0.0, stiffenerEfficiency=0.75,
                        cornerPenalty=1.0,
                        lShapeD=0.0, lShapeB=0.0, lShapeT=0.0,
                        lShapeStiffenerLength=0.0, lShapeStiffenerThickness=0.0,
                        lShapeStiffenerMode='NONE',
                        lShapeCornerDepthRatio=0.30, lShapeReentrantDepthRatio=0.40,
                        lShapeStiffenerBandWidth=0.0,
                        lShapeEtaCorner=0.08, lShapeEtaStiffener=0.05,
                        lShapeEtaReentrant=0.01, lShapeEtaFlat=0.02,
                        lShapeAutoAlpha=LSHAPE_AUTO_ALPHA_DEFAULT):
    """
    Dedicated confinement calculator for regular and irregular CFST sections.

    Modes
    -----
    AUTO / GLOBAL_ISO
        Uses the global isoperimetric quotient ke = 4*pi*Ac/P^2.

    MULTICELL_STIFFENED
        Chamber-based irregular-section calculator intended for L/T/cross or
        stiffened closed sections.  The user supplies:
            - cellAreas:       comma-separated chamber areas (mm^2)
            - cellPerimeters:  comma-separated chamber perimeters (mm)
            - stiffenerSteelArea: steel area inside internal stiffeners (mm^2)
            - stiffenerEfficiency: activated fraction of stiffener steel area
            - cornerPenalty:   optional reduction for concave/open-corner effects

        The calculator distributes the effective steel area across chambers in
        proportion to chamber perimeter, computes chamber-level hydraulic
        diameters and shape quotients, then area-averages the resulting
        confinement effectiveness. This is an engineering chamber model for
        irregular/stiffened sections; it is more appropriate than the single
        global ke = 4*pi*Ac/P^2 reduction, but it is still not a substitute for
        test-based calibration when a section has severe concavity or unusual
        stiffener layouts.
    """
    Ac = float(Ac); As = float(As); P = float(P)
    fy = float(fy)
    phi = _clip(float(phi), 0.0, 1.0)
    stiffenerSteelArea = max(0.0, float(stiffenerSteelArea))
    stiffenerEfficiency = _clip(float(stiffenerEfficiency), 0.0, 1.50)
    cornerPenalty = _clip(float(cornerPenalty), 0.20, 1.20)

    use_multicell = _has_irregular_geometry(irregularMode, cellAreas, cellPerimeters)
    areas = _parse_float_list(cellAreas)
    peris = _parse_float_list(cellPerimeters)

    if _is_lshape_zone_mode(irregularMode):
        return _compute_lshape_zone_state(
            Ac, As, P, fy, fl_override, ke_override,
            lShapeD, lShapeB, lShapeT,
            lShapeStiffenerLength, lShapeStiffenerThickness,
            lShapeStiffenerMode, lShapeCornerDepthRatio,
            lShapeReentrantDepthRatio, lShapeStiffenerBandWidth,
            lShapeEtaCorner, lShapeEtaStiffener,
            lShapeEtaReentrant, lShapeEtaFlat, cornerPenalty)

    # User-supplied effective confining pressure overrides the internal calculator.
    if use_multicell:
        Ac_eff = sum(areas)
        P_eff = sum(peris)
        De_eq = 0.0
        ke_base = 1.0
        if Ac_eff > 0.0 and len(areas) == len(peris):
            ke_ws = 0.0
            De_ws = 0.0
            for Ai, Pi in zip(areas, peris):
                wi = Ai / Ac_eff if Ac_eff > 0.0 else 0.0
                ke_i = _compute_ke(Ai, Pi, 0.0)
                De_i = 4.0*Ai/Pi if Pi > 0.0 else 0.0
                ke_ws += wi * ke_i
                De_ws += wi * De_i
            ke_base = _clip(cornerPenalty * ke_ws, 0.05, 1.0)
            De_eq = De_ws

        if fl_override and float(fl_override) > 0.0:
            return {
                'fl_eff': max(0.0, float(fl_override)),
                'ke': _compute_ke(Ac_eff if Ac_eff > 0.0 else Ac, P_eff if P_eff > 0.0 else P, ke_override) if float(ke_override) > 0.0 else ke_base,
                'De': De_eq,
                't_eq': (float(As)/P_eff if P_eff > 0.0 and float(As) > 0.0 else 0.0),
                'mode': 'MULTICELL_STIFFENED',
                'n_cells': len(areas),
                'Ac_eff': Ac_eff,
                'P_eff': P_eff,
                'As_eff': float(As),
                'ke_base': ke_base,
            }

        if Ac_eff <= 0.0 or P_eff <= 0.0 or float(As) <= 0.0 or fy <= 0.0:
            return {
                'fl_eff': 0.0, 'ke': ke_base, 'De': De_eq, 't_eq': 0.0,
                'mode': 'MULTICELL_STIFFENED', 'n_cells': len(areas),
                'Ac_eff': Ac_eff, 'P_eff': P_eff, 'As_eff': 0.0, 'ke_base': ke_base,
            }

        As_stiff = min(stiffenerSteelArea, float(As))
        As_shell = max(0.0, float(As) - As_stiff)
        As_eff = As_shell + stiffenerEfficiency * As_stiff
        if As_eff <= 0.0:
            return {
                'fl_eff': 0.0, 'ke': ke_base, 'De': De_eq, 't_eq': 0.0,
                'mode': 'MULTICELL_STIFFENED', 'n_cells': len(areas),
                'Ac_eff': Ac_eff, 'P_eff': P_eff, 'As_eff': As_eff, 'ke_base': ke_base,
            }

        # Equivalent thickness along chamber boundaries; distributing As_eff in
        # proportion to chamber perimeter makes t_eq identical in each chamber.
        t_eq = As_eff / P_eff
        fl_eff_ws = 0.0
        fl_raw_ws = 0.0
        De_ws = 0.0
        ke_ws = 0.0
        for Ai, Pi in zip(areas, peris):
            wi = Ai / Ac_eff if Ac_eff > 0.0 else 0.0
            De_i = 4.0*Ai/Pi if Pi > 0.0 else 0.0
            if De_i <= 1e-12:
                continue
            ke_i = _compute_ke(Ai, Pi, 0.0)
            fl_i = 2.0*t_eq*phi*fy/De_i
            fl_eff_i = cornerPenalty * ke_i * fl_i
            fl_eff_ws += wi * fl_eff_i
            fl_raw_ws += wi * fl_i
            De_ws += wi * De_i
            ke_ws += wi * ke_i

        ke_base = _clip(cornerPenalty * ke_ws, 0.05, 1.0)
        if ke_override and float(ke_override) > 0.0:
            ke_rep = _clip(float(ke_override), 0.05, 1.0)
            fl_eff = fl_raw_ws * ke_rep
        else:
            ke_rep = ke_base
            fl_eff = fl_eff_ws

        return {
            'fl_eff': max(0.0, fl_eff),
            'ke': ke_rep,
            'De': De_ws,
            't_eq': t_eq,
            'mode': 'MULTICELL_STIFFENED',
            'n_cells': len(areas),
            'Ac_eff': Ac_eff,
            'P_eff': P_eff,
            'As_eff': As_eff,
            'ke_base': ke_base,
        }

    # Regular/global calculator
    if Ac <= 0.0 or P <= 0.0:
        return {
            'fl_eff': max(0.0, float(fl_override)) if (fl_override and float(fl_override) > 0.0) else 0.0,
            'ke': 1.0, 'De': 0.0, 't_eq': 0.0,
            'mode': 'GLOBAL_ISO', 'n_cells': 1,
            'Ac_eff': Ac, 'P_eff': P, 'As_eff': As, 'ke_base': 1.0,
        }
    De = 4.0*Ac/P
    if De <= 1e-12:
        return {
            'fl_eff': max(0.0, float(fl_override)) if (fl_override and float(fl_override) > 0.0) else 0.0,
            'ke': 1.0, 'De': De, 't_eq': 0.0,
            'mode': 'GLOBAL_ISO', 'n_cells': 1,
            'Ac_eff': Ac, 'P_eff': P, 'As_eff': As, 'ke_base': 1.0,
        }
    t_eq = As/P if As > 0.0 else 0.0
    ke_base = _compute_ke(Ac, P, 0.0)
    if fl_override and float(fl_override) > 0.0:
        return {
            'fl_eff': max(0.0, float(fl_override)),
            'ke': _compute_ke(Ac, P, ke_override),
            'De': De, 't_eq': t_eq,
            'mode': 'GLOBAL_ISO', 'n_cells': 1,
            'Ac_eff': Ac, 'P_eff': P, 'As_eff': As, 'ke_base': ke_base,
        }
    fl = 2.0*t_eq*phi*fy/De if (t_eq > 0.0 and fy > 0.0) else 0.0
    ke_rep = _compute_ke(Ac, P, ke_override)
    fl_eff = max(0.0, fl * ke_rep)
    return {
        'fl_eff': fl_eff,
        'ke': ke_rep,
        'De': De,
        't_eq': t_eq,
        'mode': 'GLOBAL_ISO',
        'n_cells': 1,
        'Ac_eff': Ac,
        'P_eff': P,
        'As_eff': As,
        'ke_base': ke_base,
    }


def _compute_fl_eff(Ac, As, P, fy, phi, fl_override=0.0, ke_override=0.0,
                    irregularMode='AUTO', cellAreas='', cellPerimeters='',
                    stiffenerSteelArea=0.0, stiffenerEfficiency=0.75,
                    cornerPenalty=1.0,
                    lShapeD=0.0, lShapeB=0.0, lShapeT=0.0,
                    lShapeStiffenerLength=0.0, lShapeStiffenerThickness=0.0,
                    lShapeStiffenerMode='NONE',
                    lShapeCornerDepthRatio=0.30, lShapeReentrantDepthRatio=0.40,
                    lShapeStiffenerBandWidth=0.0,
                    lShapeEtaCorner=0.08, lShapeEtaStiffener=0.05,
                    lShapeEtaReentrant=0.01, lShapeEtaFlat=0.02,
                    lShapeAutoAlpha=LSHAPE_AUTO_ALPHA_DEFAULT):
    """
    Backward-compatible wrapper returning (fl_eff, ke, De, t_eq).
    """
    s = _compute_conf_state(Ac, As, P, fy, phi, fl_override, ke_override,
                            irregularMode, cellAreas, cellPerimeters,
                            stiffenerSteelArea, stiffenerEfficiency,
                            cornerPenalty,
                            lShapeD, lShapeB, lShapeT,
                            lShapeStiffenerLength, lShapeStiffenerThickness,
                            lShapeStiffenerMode,
                            lShapeCornerDepthRatio, lShapeReentrantDepthRatio,
                            lShapeStiffenerBandWidth,
                            lShapeEtaCorner, lShapeEtaStiffener,
                            lShapeEtaReentrant, lShapeEtaFlat)
    return s['fl_eff'], s['ke'], s['De'], s['t_eq']


def _apply_min_confinement_floor(fl_eff, fco, fl_override=0.0,
                                 min_ratio=MIN_CONFINEMENT_RATIO_DEFAULT):
    """
    Calibration/numerical floor for CFST confinement at low concrete strengths.

    In v4.4.0, fl_eff came only from tube geometry and steel properties. That is
    physically clean, but it can make low-Fc studies such as 10, 15, and 19 MPa
    look almost unchanged when the geometry-based fl_eff is very small. This
    floor makes the effective lateral pressure at least min_ratio*fco while
    preserving any larger geometry-based value.

    A user-specified fl_override is still respected exactly because it is already
    an effective confining pressure.
    """
    try:
        if fl_override and float(fl_override) > 0.0:
            return max(0.0, float(fl_eff))
    except Exception:
        pass
    rr = _clip(_as_float(min_ratio, MIN_CONFINEMENT_RATIO_DEFAULT), 0.0, 0.50)
    f = max(0.0, _as_float(fco, 0.0))
    fl = max(0.0, _as_float(fl_eff, 0.0))
    return max(fl, rr * f)


def _apply_auto_confinement_adjustment(fl_eff, fco, fy, fl_override=0.0,
                                       state=None,
                                       min_ratio=MIN_CONFINEMENT_RATIO_DEFAULT,
                                       lshape_auto_alpha=LSHAPE_AUTO_ALPHA_DEFAULT,
                                       lshape_auto_max_ratio=LSHAPE_AUTO_MAX_RATIO_DEFAULT):
    """Automatic effective confinement adjustment.

    Regular/global sections keep the old low-Fc floor: max(fl_raw, 0.05*fco).
    L_SHAPE_ZONES uses a steel-confinement-index based automatic target:
        fl_auto = alpha_L * xi * fco
    where xi = As*fy/(Ac*fco). Set alpha_L = 0 to disable the automatic
    L-shape target and recover the old floor behaviour.
    """
    try:
        if fl_override and float(fl_override) > 0.0:
            return max(0.0, float(fl_eff))
    except Exception:
        pass

    f = max(0.0, _as_float(fco, 0.0))
    fl = max(0.0, _as_float(fl_eff, 0.0))
    st = state or {}
    mode = str(st.get('mode', '')).upper()

    if mode == 'L_SHAPE_ZONES':
        alpha = _clip(_as_float(lshape_auto_alpha, LSHAPE_AUTO_ALPHA_DEFAULT), 0.0, 0.50)
        if alpha > 0.0 and f > 0.0:
            xi = _compute_xi(st.get('Ac_eff', 0.0), st.get('As_eff', 0.0), fy, f)
            max_ratio = _clip(_as_float(lshape_auto_max_ratio, LSHAPE_AUTO_MAX_RATIO_DEFAULT), 0.05, 1.00)
            fl_auto = min(alpha * xi * f, max_ratio * f)
            return max(fl, fl_auto)

    return _apply_min_confinement_floor(fl, f, fl_override, min_ratio=min_ratio)


def _auto_confinement_note(fl_raw, fl_eff, fco, fy, state=None,
                           fl_override=0.0,
                           lshape_auto_alpha=LSHAPE_AUTO_ALPHA_DEFAULT):
    """Return a short diagnostic note explaining automatic confinement changes."""
    try:
        if fl_override and float(fl_override) > 0.0:
            return ''
    except Exception:
        pass
    st = state or {}
    mode = str(st.get('mode', '')).upper()
    if fl_eff <= fl_raw + 1e-12:
        return ''
    if mode == 'L_SHAPE_ZONES':
        alpha = _clip(_as_float(lshape_auto_alpha, LSHAPE_AUTO_ALPHA_DEFAULT), 0.0, 0.50)
        xi = _compute_xi(st.get('Ac_eff', 0.0), st.get('As_eff', 0.0), fy, fco)
        return 'AUTO L-shape active: raw=%.3f MPa, auto=%.3f MPa (alpha=%.3f, xi=%.3f)' % (
            fl_raw, fl_eff, alpha, xi)
    return 'fl_eff floor active: raw=%.3f MPa, minimum=%.3f MPa (%.1f%% of fco)' % (
        fl_raw, MIN_CONFINEMENT_RATIO_DEFAULT*float(fco), 100.0*MIN_CONFINEMENT_RATIO_DEFAULT)


def _section_model_warnings(confinement_mode, confinement_model, Ac, As, P, fy, phi,
                            fl_override, ke_override,
                            irregularMode='AUTO', cellAreas='', cellPerimeters='',
                            stiffenerSteelArea=0.0, stiffenerEfficiency=0.75,
                            cornerPenalty=1.0,
                            lShapeD=0.0, lShapeB=0.0, lShapeT=0.0,
                            lShapeStiffenerLength=0.0, lShapeStiffenerThickness=0.0,
                            lShapeStiffenerMode='NONE',
                            lShapeCornerDepthRatio=0.30, lShapeReentrantDepthRatio=0.40,
                            lShapeStiffenerBandWidth=0.0,
                            lShapeEtaCorner=0.08, lShapeEtaStiffener=0.05,
                            lShapeEtaReentrant=0.01, lShapeEtaFlat=0.02):
    """Return human-readable warnings for geometry/model mismatches."""
    warnings = []
    if not str(confinement_mode).startswith('CFST'):
        return warnings
    cm = str(confinement_model).upper()
    use_multicell = _has_irregular_geometry(irregularMode, cellAreas, cellPerimeters)
    use_lshape = _is_lshape_zone_mode(irregularMode)
    state = _compute_conf_state(Ac, As, P, fy, phi, fl_override, ke_override,
                                irregularMode, cellAreas, cellPerimeters,
                                stiffenerSteelArea, stiffenerEfficiency,
                                cornerPenalty,
                                lShapeD, lShapeB, lShapeT,
                                lShapeStiffenerLength, lShapeStiffenerThickness,
                                lShapeStiffenerMode,
                                lShapeCornerDepthRatio, lShapeReentrantDepthRatio,
                                lShapeStiffenerBandWidth,
                                lShapeEtaCorner, lShapeEtaStiffener,
                                lShapeEtaReentrant, lShapeEtaFlat)
    ke = state['ke']
    if float(fl_override) > 0.0 and float(ke_override) <= 0.0:
        warnings.append('fl_eff override is treated as effective confining pressure; it is not multiplied by ke again.')
    if use_multicell and len(_parse_float_list(cellAreas)) != len(_parse_float_list(cellPerimeters)):
        warnings.append('In MULTICELL_STIFFENED mode, chamber area/perimeter lists must have the same number of entries.')
    if use_lshape and float(fl_override) <= 0.0:
        if float(lShapeD) <= 0.0 or float(lShapeB) <= 0.0 or float(lShapeT) <= 0.0 or float(fy) <= 0.0:
            warnings.append('L_SHAPE_ZONES needs L-shape D, B, tube thickness t and fy > 0 unless fl_eff override is supplied.')
        if str(lShapeStiffenerMode).upper().startswith('NON') and float(lShapeStiffenerLength) <= 0.0:
            warnings.append('L_SHAPE_ZONES with NON_EXTENDED stiffener needs stiffener length > 0.')
    if float(fl_override) <= 0.0:
        if use_multicell:
            if float(As) <= 0.0 or float(fy) <= 0.0:
                warnings.append('MULTICELL_STIFFENED mode needs total As > 0 and fy > 0 unless fl_eff override is supplied.')
        elif use_lshape:
            pass
        else:
            if float(Ac) <= 0.0 or float(As) <= 0.0 or float(P) <= 0.0 or float(fy) <= 0.0:
                warnings.append('CFST mode needs Ac, As, P and fy > 0 unless fl_eff override is supplied.')
    if cm == 'HAN2007' and (ke < 0.95 or use_multicell or use_lshape):
        warnings.append('HAN2007 is calibrated for circular sections only; for non-circular/L-shaped sections prefer TAOET2013 with the irregular calculator.')
    if cm == 'EC4_CIR' and (ke < 0.95 or use_multicell or use_lshape):
        warnings.append('EC4_CIR is intended for circular sections only; for non-circular/L-shaped sections prefer TAOET2013.')
    if (ke < 0.70 or use_multicell or use_lshape) and float(ke_override) <= 0.0:
        warnings.append('Irregular/stiffened section detected; use L_SHAPE_ZONES or chamber-based confinement instead of a single global ke; calibration against tests is still recommended.')
    if float(phi) < 0.0 or float(phi) > 1.0:
        warnings.append('phi should remain in [0,1].')
    if use_multicell and float(cornerPenalty) < 1.0:
        warnings.append('cornerPenalty < 1.0 reduces confinement to account for concave/open-corner inefficiency.')
    return warnings


def _compute_xi(Ac, As, fy, fck):
    """
    Han Linhai (2007) confinement factor xi = As*fy/(Ac*fck).
    Typical range: 0.5–2.5 for well-designed CFST sections.
    """
    Ac = float(Ac); As = float(As); fy = float(fy); fck = float(fck)
    if Ac <= 0.0 or fck <= 0.0: return 0.0
    return (As*fy)/(Ac*fck)


def _compute_dt_ratio(Ac, As, P):
    """
    D/t ratio for circular CFST: D/t = 4*Ac/As (from De=4Ac/P, t_eq=As/P -> D/t=De/t_eq=4Ac/As).
    Used as a quick check against local buckling limits (EC4: D/t <= 90*235/fy).
    """
    Ac = float(Ac); As = float(As)
    if As <= 0.0: return 0.0
    return 4.0*Ac/As

# ===========================================================================
# Popovics / Mander base curve (used by JT2001, MANDER1988, TAOET2013, EC4_CIR)
# ===========================================================================

def _popovics_curve(fcc, eps_cc, Ec, nPts, xMax):
    """
    Popovics (1973) / Mander et al. (1988) normalised curve.
        sigma = fcc * r*x / (r - 1 + x^r)
    where  x = eps/eps_cc,  r = Ec / (Ec - fcc/eps_cc).
    """
    fcc   = float(fcc);  eps_cc = float(eps_cc);  Ec = float(Ec)
    nPts  = max(20, int(nPts))
    if eps_cc <= 0.0: eps_cc = 0.002
    if Ec <= 1e-9:    Ec = 1.0
    denom = Ec - fcc/eps_cc
    r     = Ec/denom if abs(denom) > 1e-9 else 1000.0
    r     = _clip(r, 1.1, 200.0)
    eps_out = []; sig_out = []
    for i in range(nPts):
        x = float(i)/float(nPts-1) * float(xMax)
        e = x * eps_cc
        if x <= 1e-12:
            s = 0.0
        else:
            try:
                xr = exp(r*log(x))
            except Exception:
                xr = x**r
            s = max(0.0, fcc*(r*x)/(r - 1.0 + xr))
        eps_out.append(e); sig_out.append(s)
    return eps_out, sig_out

# ===========================================================================
# CONFINEMENT MODELS  (NEW in v4.0.0)
# ===========================================================================

def _confined_peak_JT2001(fco, eps_co, fl_eff):
    """
    Jiang & Teng (2001/2007) peak confined strength and strain.

    NSC  (fco <= 60 MPa):
        fcc    = fco*(1 + 3.5*(fl_eff/fco))
        eps_cc = eps_co*(1 + 17.5*(fl_eff/fco)^1.2)

    HSC  (fco > 60 MPa)  — Xiao et al. (2010) style branch used in CFST literature:
        fcc    = fco*(1 + 3.24*(fl_eff/fco)^0.8)
        eps_cc = eps_co*(1 + 17.5*(fl_eff/fco)^1.06)
    """
    fco = float(fco); eps_co = float(eps_co); fl_eff = float(fl_eff)
    if fl_eff <= 0.0: return fco, eps_co
    ratio = fl_eff/fco
    if fco <= 60.0:
        fcc    = fco*(1.0 + 3.5*ratio)
        eps_cc = eps_co*(1.0 + 17.5*(ratio**1.2))
    else:
        fcc    = fco*(1.0 + 3.24*(ratio**0.8))
        eps_cc = eps_co*(1.0 + 17.5*(ratio**1.06))
    fcc    = _clip(fcc,    fco,    3.0*fco)
    eps_cc = _clip(eps_cc, eps_co, 0.20)
    return fcc, eps_cc


def _confined_peak_MANDER1988(fco, eps_co, fl_eff):
    """
    Mander, Priestley & Park (1988) confined peak strength and strain.

    fcc    = fco*(-1.254 + 2.254*sqrt(1 + 7.94*fl/fco) - 2*fl/fco)
    eps_cc = eps_co*(1 + 5*(fcc/fco - 1))

    Originally derived for RC spirally-reinforced columns; widely extended to CFST.
    Valid for moderate confinement (fl/fco < 0.6 recommended).
    """
    fco = float(fco); eps_co = float(eps_co); fl_eff = float(fl_eff)
    if fl_eff <= 0.0: return fco, eps_co
    ratio = fl_eff/fco
    fcc   = fco*(-1.254 + 2.254*sqrt(1.0 + 7.94*ratio) - 2.0*ratio)
    fcc   = _clip(fcc, fco, 3.5*fco)
    eps_cc = eps_co*(1.0 + 5.0*(fcc/fco - 1.0))
    eps_cc = _clip(eps_cc, eps_co, 0.20)
    return fcc, eps_cc


def _confined_peak_TAOET2013(fco, eps_co, fl_eff):
    """
    Tao, Wang & Yu (2013) CFST-calibrated model (JCSR Vol. 89).
    Calibrated against 160+ CFST stub column tests (circular, square, rectangular).

    fcc    = fco*(-1.254 + 2.254*sqrt(1 + 7.94*fl/fco) - 2*fl/fco)   [same as Mander 1988]
    eps_cc = eps_co*(1 + 35*(fl/fco)^1.35)

    The peak-strain formula departs substantially from Mander, reflecting the
    passive (gradual) confinement mobilisation in steel tubes vs. RC spiral confinement.
    Recommended default for general CFST FEM calibration.
    """
    fco = float(fco); eps_co = float(eps_co); fl_eff = float(fl_eff)
    if fl_eff <= 0.0: return fco, eps_co
    ratio = fl_eff/fco
    fcc   = fco*(-1.254 + 2.254*sqrt(1.0 + 7.94*ratio) - 2.0*ratio)
    fcc   = _clip(fcc, fco, 3.5*fco)
    eps_cc = eps_co*(1.0 + 35.0*(ratio**1.35))
    eps_cc = _clip(eps_cc, eps_co, 0.20)
    return fcc, eps_cc


def _han2007_curve(fco, eps_co, Ec, Ac, As, fy, nPts, xMax):
    """
    Han Linhai (2007) full sigma-eps relationship for circular CFST core concrete.

    Confinement factor  xi = As*fy / (Ac*fck)
    Peak stress         sigma_o = (1.212 + B*xi + C*xi^2)*fck

    Shape parameters (circular sections, from Han 2007 Table 2-1):
        B = 0.176*fy/213 + 0.974
        C = -0.104*fck/14.4 + 0.031

    Strain-ratio at peak  epsilon_o (per Appendix C GB 50010 interpolation)

    Normalised curve (x = eps/eps_o, y = sigma/sigma_o):
        Pre-peak  (x <= 1): y = 2*x - x^2
        Post-peak (x > 1) : y = x / (beta*(x-1)^2 + x)

    Post-peak ductility coefficient:
        beta = (xi^2 - 0.01)^0.5 / 2   (capped >= 0.01 for numerical stability)

    NOTE: This model was derived for CIRCULAR sections only.
          Do not use for square/rectangular tubes without recalibration.
    """
    Ac = float(Ac); As = float(As); fy = float(fy)
    fck = float(fco)
    xi = _compute_xi(Ac, As, fy, fck)
    xi = max(xi, 0.01)

    B = 0.176*fy/213.0 + 0.974
    C = -0.104*fck/14.4 + 0.031
    sigma_o = (1.212 + B*xi + C*xi*xi)*fck
    sigma_o = max(sigma_o, fck)

    eps_o = float(eps_co) * max(1.0, sigma_o/fck)
    eps_o = _clip(eps_o, float(eps_co), 0.10)

    beta = max(0.01, sqrt(max(0.0, xi*xi - 0.01)) / 2.0)

    eps_out = []; sig_out = []
    for i in range(max(20, int(nPts))):
        x = float(i)/float(max(20, int(nPts))-1) * float(xMax)
        if x <= 0.0:
            s = 0.0
        elif x <= 1.0:
            s = sigma_o*(2.0*x - x*x)
        else:
            denom = beta*(x-1.0)**2.0 + x
            s = max(0.0, sigma_o*x/denom) if abs(denom) > 1e-12 else 0.0
        eps_out.append(x*eps_o); sig_out.append(s)
    return eps_out, sig_out


def _confined_peak_EC4CIR(fco, eps_co, fl_eff):
    """
    EN 1994-1-1:2004 (Eurocode 4) circular CFST confinement enhancement.

    The code formula for the confined concrete cylinder strength:
        fcc = fco*(1 + eta_c*(As*fy)/(Ac*fco*gamma_c))
    where eta_c is a factor that accounts for the biaxial stress state in the
    concrete.  For full composite action (lambda_bar <= 0.5) eta_c = 4.9 when
    expressed in terms of the lateral confining pressure fl:
        fcc = fco*(1 + 4.9*fl_eff/fco)             [EC4 Annex C, simplified]

    IMPORTANT — applicability limits:
        - Circular sections only (ke ≈ 1).
        - Relative slenderness lambda_bar <= 0.5.
        - e/D <= 0.1  (small eccentricity).
    Outside these limits the confinement benefit is reduced or ignored (EC4 Eq. 6.33a).

    Peak strain follows the Tao et al. (2013) expression for conservatism.
    """
    fco = float(fco); eps_co = float(eps_co); fl_eff = float(fl_eff)
    if fl_eff <= 0.0: return fco, eps_co
    ratio = fl_eff/fco
    fcc    = fco*(1.0 + 4.9*ratio)
    fcc    = _clip(fcc, fco, 3.0*fco)
    eps_cc = eps_co*(1.0 + 35.0*(ratio**1.35))
    eps_cc = _clip(eps_cc, eps_co, 0.20)
    return fcc, eps_cc


def _apply_confinement(confinement_model, fco, eps_co, Ec, fl_eff,
                       Ac, As, fy, nPts, xMax_c):
    """
    Dispatcher: returns (eps_c, sig_c) total-strain / stress arrays for the
    chosen confinement model.  HAN2007 builds the full curve directly;
    all others use peak-point formulas then pass through Popovics.
    """
    cm = str(confinement_model).upper()
    if cm == 'HAN2007':
        return _han2007_curve(fco, eps_co, Ec, Ac, As, fy, nPts, xMax_c)
    elif cm == 'MANDER1988':
        fcc, eps_cc = _confined_peak_MANDER1988(fco, eps_co, fl_eff)
    elif cm == 'TAOET2013':
        fcc, eps_cc = _confined_peak_TAOET2013(fco, eps_co, fl_eff)
    elif cm == 'EC4_CIR':
        fcc, eps_cc = _confined_peak_EC4CIR(fco, eps_co, fl_eff)
    elif cm in ('JT2001', 'JT2007'):
        fcc, eps_cc = _confined_peak_JT2001(fco, eps_co, fl_eff)
    else:  # default / backward-compatible
        fcc, eps_cc = _confined_peak_JT2001(fco, eps_co, fl_eff)
    return _popovics_curve(fcc, eps_cc, Ec, nPts, xMax_c)

# ===========================================================================
# Main curve builder
# ===========================================================================

def build_curves(codeBasis, fc, form, meu, density, dil, exc, fb0_fc0, kshape, visc,
                 tr, cr, tensionlaw, ft_custom, Ecoverride,
                 softeningMode, tensionType, lch, dmax, Gf, memberType,
                 residualTensionRatio, compressionResidualRatio, confinementMode, Ac, As, P, fy, phi,
                 fl_override, ke_override,
                 nPts, keepRatio,
                 compOnsetRatio=1.0, compRampFactor=0.20, compScale=1.0,
                 tensOnsetRatio=1.0, tensRampFactor=0.20, tensScale=1.0,
                 confinementModel='JT2001', GfFormula='MC90',
                 softeningShape='LINEAR',
                 irregularMode='AUTO', cellAreas='', cellPerimeters='',
                 stiffenerSteelArea=0.0, stiffenerEfficiency=0.75,
                 cornerPenalty=1.0,
                 lShapeD=0.0, lShapeB=0.0, lShapeT=0.0,
                 lShapeStiffenerLength=0.0, lShapeStiffenerThickness=0.0,
                 lShapeStiffenerMode='NONE',
                 lShapeCornerDepthRatio=0.30, lShapeReentrantDepthRatio=0.40,
                 lShapeStiffenerBandWidth=0.0,
                 lShapeEtaCorner=0.08, lShapeEtaStiffener=0.05,
                 lShapeEtaReentrant=0.01, lShapeEtaFlat=0.02,
                 lShapeAutoAlpha=LSHAPE_AUTO_ALPHA_DEFAULT):
    """
    Build all Abaqus CDP tables.

    New keyword arguments (v4.0.0)
    ------------------------------
    confinementModel : str  'JT2001' | 'JT2007' | 'MANDER1988' | 'TAOET2013' | 'HAN2007' | 'EC4_CIR'
    GfFormula        : str  'MC90' | 'MC2010'
    softeningShape   : str  'LINEAR' | 'BILINEAR'
    residualTensionRatio : float default tail ratio applied to BOTH tension and compression softening branches

    Returns
    -------
    (CompreB, CompreD, TensioB, TensioD, TensioB_disp, TensioD_disp, Ec, ft)
    """
    nPts = max(20, int(float(nPts)))
    cm   = str(confinementModel).upper()
    gff  = str(GfFormula).upper()
    ss   = str(softeningShape).upper()

    # ------------------------------------------------------------------
    # 1.  Determine base concrete properties
    # ------------------------------------------------------------------
    if str(codeBasis).startswith('GB50010'):
        grade = float(fc)
        fcr, ft, Ec = _gb_props_from_input(grade)  # fcr/fco, tensile strength and modulus
        if ft_custom  and float(ft_custom)  > 0.0: ft = float(ft_custom)
        if Ecoverride and float(Ecoverride) > 0.0: Ec = float(Ecoverride)
        eps_co = _lin_interp(fcr, _C_FC, _C_EPS_CR)
        gf_fc = float(fcr)

        use_cfst = str(confinementMode).startswith('CFST')
        if use_cfst:
            use_irregular = _has_irregular_geometry(irregularMode, cellAreas, cellPerimeters)
            use_lshape = _is_lshape_zone_mode(irregularMode)
            if float(fl_override) <= 0.0:
                if use_lshape:
                    if float(lShapeD) <= 0.0 or float(lShapeB) <= 0.0 or float(lShapeT) <= 0.0 or float(fy) <= 0.0:
                        raise ValueError('L_SHAPE_ZONES requires lShapeD, lShapeB, lShapeT and fy > 0 unless fl_eff override is provided.')
                elif use_irregular:
                    if float(As) <= 0.0 or float(fy) <= 0.0:
                        raise ValueError('MULTICELL_STIFFENED mode requires total As > 0 and fy > 0 unless fl_eff override is provided.')
                else:
                    if float(Ac) <= 0.0 or float(As) <= 0.0 or float(P) <= 0.0 or float(fy) <= 0.0:
                        raise ValueError('CFST mode requires Ac, As, P and fy > 0 unless fl_eff override is provided.')
            _state = _compute_conf_state(Ac, As, P, fy, phi, fl_override, ke_override,
                                         irregularMode, cellAreas, cellPerimeters,
                                         stiffenerSteelArea, stiffenerEfficiency,
                                         cornerPenalty,
                                         lShapeD, lShapeB, lShapeT,
                                         lShapeStiffenerLength, lShapeStiffenerThickness,
                                         lShapeStiffenerMode,
                                         lShapeCornerDepthRatio, lShapeReentrantDepthRatio,
                                         lShapeStiffenerBandWidth,
                                         lShapeEtaCorner, lShapeEtaStiffener,
                                         lShapeEtaReentrant, lShapeEtaFlat)
            fl_eff, ke, De, t_eq = _state['fl_eff'], _state['ke'], _state['De'], _state['t_eq']
            fl_eff = _apply_auto_confinement_adjustment(fl_eff, fcr, fy, fl_override, _state, lshape_auto_alpha=lShapeAutoAlpha)
            xMax_c = 8.0 + 4.0*_clip(fl_eff/max(fcr, 1.0), 0.0, 1.0)
            eps_c, sig_c = _apply_confinement(cm, fcr, eps_co, Ec, fl_eff,
                                              _state.get('Ac_eff', Ac), _state.get('As_eff', As), fy, nPts, xMax_c)
            sig_c = _reshape_compression_postpeak_to_ratio(sig_c, compressionResidualRatio)
            dc_raw = [0.0]*len(eps_c)
        else:
            fl_eff = 0.0; ke = 1.0; De = 0.0; t_eq = 0.0
            eps_c, sig_c, dc_raw = gb_compression_appendixC(fcr, Ec, nPts, xMax=4.0)
            sig_c = _reshape_compression_postpeak_to_ratio(sig_c, compressionResidualRatio)

        inel_c  = _monotonic_nondec([max(0.0, eps_c[i]-sig_c[i]/Ec) for i in range(len(eps_c))])
        dc_abq  = _compression_damage_from_stress(sig_c)
        stressc, inel_c, dc = _sanitize_table(sig_c, inel_c, dc_abq, min_stress=1e-4,
                                              min_step=1e-12, allow_zero_damage=True)
        dc = _rebuild_compression_damage_target(stressc, inel_c, Ec,
                                              target_tail=COMPRESSION_DAMAGE_TAIL_DEFAULT,
                                              min_pl_step=_abaqus_safe_min_step(inel_c, 12))

        # Tension baseline (GB Appendix C)
        eps_t, sig_t, _dt_raw = gb_tension_appendixC(ft, Ec, nPts, xMax=12.0)
        ip = max(range(len(sig_t)), key=lambda i: sig_t[i])
        sig_post = sig_t[ip:]; eps_post = eps_t[ip:]
        if len(sig_post) < 2: sig_post = sig_t; eps_post = eps_t
        crack_t = _monotonic_nondec([max(0.0, e-eps_post[0]) for e in eps_post])
        ft = float(sig_post[0]) if sig_post[0] > 0.0 else float(ft)
        stresst = sig_post
        dt = [0.0] + [_clip(1.0-sig_post[i]/ft, 0.0, 0.9999) for i in range(1, len(sig_post))]

    else:
        # ------------------------------------------------------------------
        # Legacy path (Carreira, Madrid, SN1992, Majewski)
        # ------------------------------------------------------------------
        f_c   = float(fc)
        elim  = _clip(1.0 - exp(-f_c/80.0), 0.0, 0.4)
        a     = 3.5*(12.4 - 0.0166*f_c)**(-0.46)
        b     = 0.83*exp(-911.0/f_c)
        Ec    = 3320.0*(f_c**0.5) + 6900.0
        if Ecoverride and float(Ecoverride) > 0.0: Ec = float(Ecoverride)
        r     = f_c/17.0 + 0.8
        e_c   = f_c/Ec*r/(r-1.0)
        Esec  = f_c/e_c
        n1    = (1.02 - 1.17*(Esec/Ec))**(-0.74)
        e_c0  = elim*f_c/Ec
        ft    = tensile_strength_from(f_c, tensionlaw, ft_custom)
        gf_fc  = float(f_c)
        e_ct  = ft/Ec
        frac  = 5.0
        strainc = [x*(e_c-e_c0)/float(max(1, nPts-1)) for x in range(nPts)]

        if form == 'Carreeira':
            stressc = [f_c*n1*((strainc[x]+e_c0)/e_c)/(n1-1.0+((strainc[x]+e_c0)/e_c)**n1) for x in range(len(strainc))]
        elif form == 'Madrid':
            stressc = [Ec*(strainc[x]+e_c0)*(1.0-0.5*(strainc[x]+e_c0)/e_c) for x in range(len(strainc))]
        elif form == 'SN1992':
            k = 1.05*Ec*e_c/f_c
            stressc = [f_c*(k*((strainc[x]+e_c0)/e_c)-((strainc[x]+e_c0)/e_c)**2.0)/
                       (1.0+(k-2.0)*(strainc[x]+e_c0)/e_c) for x in range(len(strainc))]
        elif form == 'Majewski':
            k = f_c*(elim-2.0)**2.0/(elim-1.0)
            stressc = [k*(strainc[x]+e_c0)**2.0/(4.0*e_c**2.0) -
                       k*(strainc[x]+e_c0)/(2.0*e_c) +
                       f_c*elim**2.0/(4.0*elim-4.0) for x in range(len(strainc))]
        else:
            stressc = [0.0]*26

        use_cfst = str(confinementMode).startswith('CFST')
        if use_cfst:
            use_lshape = _is_lshape_zone_mode(irregularMode)
            use_irregular = _has_irregular_geometry(irregularMode, cellAreas, cellPerimeters)
            if float(fl_override) <= 0.0:
                if use_lshape:
                    if float(lShapeD) <= 0.0 or float(lShapeB) <= 0.0 or float(lShapeT) <= 0.0 or float(fy) <= 0.0:
                        raise ValueError('L_SHAPE_ZONES requires lShapeD, lShapeB, lShapeT and fy > 0 unless fl_eff override is provided.')
                elif use_irregular:
                    if float(As) <= 0.0 or float(fy) <= 0.0:
                        raise ValueError('MULTICELL_STIFFENED mode requires total As > 0 and fy > 0 unless fl_eff override is provided.')
                elif float(Ac) <= 0.0 or float(As) <= 0.0 or float(P) <= 0.0 or float(fy) <= 0.0:
                    raise ValueError('CFST mode requires Ac, As, P and fy > 0 unless fl_eff override is provided.')
            eps_co  = float(e_c) if float(e_c) > 0.0 else 0.002
            _state = _compute_conf_state(Ac, As, P, fy, phi, fl_override, ke_override,
                                         irregularMode, cellAreas, cellPerimeters,
                                         stiffenerSteelArea, stiffenerEfficiency,
                                         cornerPenalty,
                                         lShapeD, lShapeB, lShapeT,
                                         lShapeStiffenerLength, lShapeStiffenerThickness,
                                         lShapeStiffenerMode,
                                         lShapeCornerDepthRatio, lShapeReentrantDepthRatio,
                                         lShapeStiffenerBandWidth,
                                         lShapeEtaCorner, lShapeEtaStiffener,
                                         lShapeEtaReentrant, lShapeEtaFlat)
            fl_eff, ke, De, t_eq = _state['fl_eff'], _state['ke'], _state['De'], _state['t_eq']
            fl_eff = _apply_auto_confinement_adjustment(fl_eff, f_c, fy, fl_override, _state, lshape_auto_alpha=lShapeAutoAlpha)
            xMax_c  = 8.0 + 4.0*_clip(fl_eff/max(f_c, 1.0), 0.0, 1.0)
            eps_c, sig_c = _apply_confinement(cm, f_c, eps_co, Ec, fl_eff,
                                              _state.get('Ac_eff', Ac), _state.get('As_eff', As), fy, nPts=nPts, xMax_c=xMax_c)
            stressc   = _reshape_compression_postpeak_to_ratio(sig_c, compressionResidualRatio)
            total_c   = eps_c
            dc_abq    = _compression_damage_from_stress(stressc)
        else:
            fl_eff = 0.0; ke = 1.0; De = 0.0; t_eq = 0.0
            stressc = _reshape_compression_postpeak_to_ratio(stressc, compressionResidualRatio)
            total_c = [(strainc[x]+e_c0) for x in range(len(strainc))]
            dc_abq  = _compression_damage_from_stress(stressc)
        inel_c  = _monotonic_nondec([max(0.0, total_c[x]-stressc[x]/Ec) for x in range(len(total_c))])
        stressc, inel_c, dc = _sanitize_table(stressc, inel_c, dc_abq, min_stress=1e-4,
                                              min_step=1e-12, allow_zero_damage=True)
        dc = _rebuild_compression_damage_target(stressc, inel_c, Ec,
                                              target_tail=COMPRESSION_DAMAGE_TAIL_DEFAULT,
                                              min_pl_step=_abaqus_safe_min_step(inel_c, 12))

        straint  = [x*e_ct for x in range(nPts)]
        stresst  = [ft*(e_ct/(straint[x]+e_ct))**0.85 for x in range(len(straint))]
        dt       = [1.0-stresst[x]/ft if straint[x] > 0.0 else 0.0 for x in range(len(straint))]
        crack_t  = _monotonic_nondec(straint)

    # ------------------------------------------------------------------
    # 2.  Optional fracture-energy tension override
    # ------------------------------------------------------------------
    tens_disp_B = None; tens_disp_D = None
    if str(softeningMode).startswith('FRACTURE_ENERGY'):
        rr = 0.0 if str(memberType).startswith('Plain') else _clip(float(residualTensionRatio), 0.0, 0.95)
        Gf_eff = float(Gf) if float(Gf) > 0.0 else estimate_Gf(gf_fc, dmax, formula=gff)
        w, crack_t_new, stresst_new, dt_new = tension_from_Gf(
            ft, Gf_eff, lch, nPts=max(20, nPts),
            residual_ratio=rr, softening_shape=ss)
        crack_t = crack_t_new; stresst = stresst_new; dt = dt_new
        _st, _w, _dt = _sanitize_table(stresst, w, dt, min_stress=1e-4,
                                       min_step=1e-12, allow_zero_damage=True)
        tens_disp_B = tuple(zip(roundList(_st, 8), roundList(_w, 12)))
        tens_disp_D = tuple(zip(roundList(_dt, 8), roundList(_w, 12)))

    # Sanitize tension strain table
    stresst, crack_t, dt = _sanitize_table(stresst, crack_t, dt, min_stress=1e-4,
                                           min_step=1e-12, allow_zero_damage=True)

    # ------------------------------------------------------------------
    # 3.  Onset / scale on compression
    # ------------------------------------------------------------------
    cor = _as_float(compOnsetRatio, 1.0); crf = _as_float(compRampFactor, 0.20)
    if cor < 0.999:
        _s, _x = _apply_onset_abscissa_smooth(stressc, inel_c, cor, crf, Ec,
                                              abscissa_scale=1.0, min_pre_pts=10, exponent=2.0)
        stressc = _s; inel_c = _monotonic_nondec(_x)
        dc_abq2 = _compression_damage_from_stress(stressc)
        stressc, inel_c, dc = _sanitize_table(stressc, inel_c, dc_abq2, min_stress=1e-4,
                                              min_step=1e-12, allow_zero_damage=True)
        dc = _rebuild_compression_damage_target(stressc, inel_c, Ec,
                                              target_tail=COMPRESSION_DAMAGE_TAIL_DEFAULT,
                                              min_pl_step=_abaqus_safe_min_step(inel_c, 12))
    csc = _as_float(compScale, 1.0)
    if abs(csc-1.0) > 1e-12:
        inel_c  = _apply_scale_abscissa(inel_c, csc)
        dc_abq3 = _compression_damage_from_stress(stressc)
        stressc, inel_c, dc = _sanitize_table(stressc, inel_c, dc_abq3, min_stress=1e-4,
                                              min_step=1e-12, allow_zero_damage=True)
        dc = _rebuild_compression_damage_target(stressc, inel_c, Ec,
                                              target_tail=COMPRESSION_DAMAGE_TAIL_DEFAULT,
                                              min_pl_step=_abaqus_safe_min_step(inel_c, 12))

    # ------------------------------------------------------------------
    # 4.  Onset / scale on tension
    # ------------------------------------------------------------------
    tor = _as_float(tensOnsetRatio, 1.0); trf = _as_float(tensRampFactor, 0.20)
    if str(tensionType).startswith('STRAIN'):
        if tor < 0.999:
            _s, _x = _apply_onset_abscissa(stresst, crack_t, tor, trf, Ec,
                                           abscissa_scale=1.0, min_pre_pts=6)
            stresst = _s; crack_t = _monotonic_nondec(_x)
            dt = _tension_damage_from_stress(stresst, ft, crack_t)
        tsc = _as_float(tensScale, 1.0)
        if abs(tsc-1.0) > 1e-12:
            crack_t = _apply_scale_abscissa(crack_t, tsc)
            dt = _tension_damage_from_stress(stresst, ft, crack_t)
    else:
        if tens_disp_B:
            _st = [float(p[0]) for p in tens_disp_B]
            _w  = [float(p[1]) for p in tens_disp_B]
            if tor < 0.999:
                _s2, _w2 = _apply_onset_abscissa(_st, _w, tor, trf, Ec,
                                                  abscissa_scale=float(lch), min_pre_pts=6)
                _st = _s2; _w = _monotonic_nondec(_w2)
            tsc = _as_float(tensScale, 1.0)
            if abs(tsc-1.0) > 1e-12:
                _w = _apply_scale_abscissa(_w, tsc)
            _dt = _tension_damage_from_stress(_st, ft, [wi / max(float(lch), 1.0) for wi in _w])
            _st, _w, _dt = _sanitize_table(_st, _w, _dt, min_stress=1e-4,
                                           min_step=1e-12, allow_zero_damage=True)
            tens_disp_B = tuple(zip(roundList(_st, 8), roundList(_w, 12)))
            tens_disp_D = tuple(zip(roundList(_dt, 8), roundList(_w, 12)))

    # ------------------------------------------------------------------
    # 5.  Enforce tension damage / plastic-strain monotonicity
    #     Applied AFTER all onset/scale operations and BEFORE table
    #     assembly.  Prevents the Abaqus CDP error:
    #       "NEGATIVE/DECREASING PLASTIC STRAIN UNDER
    #        *CONCRETE TENSION DAMAGE"
    #     Root cause: _build_damage_via_monotone_plastic (bisection
    #     routine) over-drives dt at low eck values because it was
    #     calibrated for the much larger compression inelastic-strain
    #     scale.  _cap_tension_damage applies the exact non-negativity
    #     ceiling  dt[i] <= eck[i] / (eck[i] + sigma[i]/E0)  first,
    #     then delegates to _fix_damage_for_monotonic_plastic.
    # ------------------------------------------------------------------
    dt = _cap_tension_damage(stresst, crack_t, dt, Ec,
                              min_pl_step=_abaqus_safe_min_step(crack_t, 12))

    # ------------------------------------------------------------------
    # 6.  Final Abaqus-safe tightening, synchronized damage rebuild, and
    #     downsampling. This is where we prevent the two frequent job errors:
    #       - negative/decreasing plastic strain during tension damage conversion
    #       - failed material-data regularization due to tiny first intervals
    # ------------------------------------------------------------------
    keep = _clip(_as_float(keepRatio, KEEP_RATIO_DEFAULT), 0.1, 1.0)

    idxC   = _downsample_indices(len(stressc), keep)
    stressc = [float(stressc[i]) for i in idxC]
    inel_c  = [float(inel_c[i])  for i in idxC]
    inel_c  = _tighten_abscissa_for_abaqus(inel_c, precision=12, anchor_zero=True)
    dc      = _rebuild_compression_damage(stressc, inel_c, Ec,
                                          min_pl_step=_abaqus_safe_min_step(inel_c, 12))

    idxT   = _downsample_indices(len(stresst), keep)
    stresst = [float(stresst[i]) for i in idxT]
    crack_t = [float(crack_t[i]) for i in idxT]
    dt      = [float(dt[i])      for i in idxT]
    crack_t = _tighten_abscissa_for_abaqus(crack_t, precision=12, anchor_zero=True)
    dt      = _cap_tension_damage(stresst, crack_t, dt, Ec,
                                  min_pl_step=_abaqus_safe_min_step(crack_t, 12))

    if tens_disp_B:
        _st = [float(p[0]) for p in tens_disp_B]
        _w  = [float(p[1]) for p in tens_disp_B]
        _dt = [float(p[0]) for p in tens_disp_D]
        idxW = _downsample_indices(len(_st), keep)
        _st = [float(_st[i]) for i in idxW]
        _w  = [float(_w[i])  for i in idxW]
        _dt = [float(_dt[i]) for i in idxW]
        _w  = _tighten_abscissa_for_abaqus(_w, precision=12, anchor_zero=True)
        lch_eff = max(float(lch), 1.0)
        _eck = _tighten_abscissa_for_abaqus([wi / lch_eff for wi in _w], precision=12, anchor_zero=True)
        _dt = _cap_tension_damage(_st, _eck, _dt, Ec,
                                  min_pl_step=_abaqus_safe_min_step(_eck, 12))
        tens_disp_B = tuple(zip(roundList(_st, 8), roundList(_w, 12)))
        tens_disp_D = tuple(zip(roundList(_dt, 8), roundList(_w, 12)))
        if str(tensionType).startswith('DISPLACEMENT'):
            stresst = list(_st)
            crack_t = list(_eck)
            dt      = list(_dt)
    else:
        tens_disp_B = None
        tens_disp_D = None

    CompreB = tuple(zip(roundList(stressc, 8), roundList(inel_c, 12)))
    CompreD = tuple(zip(roundList(dc,      8), roundList(inel_c, 12)))
    TensioB = tuple(zip(roundList(stresst, 8), roundList(crack_t, 12)))
    TensioD = tuple(zip(roundList(dt,      8), roundList(crack_t, 12)))

    return CompreB, CompreD, TensioB, TensioD, tens_disp_B, tens_disp_D, Ec, ft

# ===========================================================================
# CSV export
# ===========================================================================

def export_csv(folder, matKey, CompreB, CompreD, TensioB, TensioD):
    if not folder: return
    try:
        import os
        if not os.path.isdir(folder): os.makedirs(folder)
        def _w(fname, header, pairs):
            f = open(os.path.join(folder, fname), 'w')
            try:
                f.write(header + '\n')
                for a, b in pairs:
                    f.write('%.10g,%.10g\n' % (a, b))
            finally:
                f.close()
        _w(matKey+'_compression_hardening.csv', 'stress_MPa,inelastic_strain', CompreB)
        _w(matKey+'_compression_damage.csv',    'damage,inelastic_strain',      CompreD)
        _w(matKey+'_tension_stiffening.csv',    'stress_MPa,cracking_variable', TensioB)
        _w(matKey+'_tension_damage.csv',        'damage,cracking_variable',     TensioD)
    except Exception:
        pass

# ===========================================================================
# GUI entry point
# ===========================================================================

def _compute_menu_section_geometry(sectionType='MANUAL_AC_AS_P', sectionD=0.0, sectionB=0.0,
                                   sectionT=0.0, sectionVoidD=0.0, sectionVoidB=0.0,
                                   sectionLegWidth=0.0, sectionStiffenerMode='NONE',
                                   sectionStiffenerLength=0.0, sectionStiffenerThickness=0.0,
                                   sectionStiffenerBandWidth=0.0,
                                   Ac=0.0, As=0.0, P=0.0, irregularMode='AUTO',
                                   lShapeD=0.0, lShapeB=0.0, lShapeT=0.0,
                                   lShapeStiffenerLength=0.0, lShapeStiffenerThickness=0.0,
                                   lShapeStiffenerMode='NONE', lShapeStiffenerBandWidth=0.0,
                                   cellAreas='', cellPerimeters=''):
    """Convert the compact GUI section menu to the legacy Ac/As/P inputs."""
    st = str(sectionType).upper().strip()
    Ac0 = _as_float(Ac, 0.0)
    As0 = _as_float(As, 0.0)
    P0  = _as_float(P,  0.0)
    D   = _as_float(sectionD, 0.0)
    B   = _as_float(sectionB, 0.0)
    t   = _as_float(sectionT, 0.0)
    vd  = _as_float(sectionVoidD, 0.0)
    lw  = _as_float(sectionLegWidth, 0.0)
    sm  = str(sectionStiffenerMode).upper().strip()
    sl  = _as_float(sectionStiffenerLength, 0.0)
    stf = _as_float(sectionStiffenerThickness, 0.0)
    band = _as_float(sectionStiffenerBandWidth, 0.0)

    def keep_or(calc, old):
        return float(old) if float(old) > 0.0 else max(0.0, float(calc))

    if st in ('', 'MANUAL', 'MANUAL_AC_AS_P', 'MANUAL (AC, AS, P)'):
        return (Ac0, As0, P0, irregularMode,
                lShapeD, lShapeB, lShapeT,
                lShapeStiffenerLength, lShapeStiffenerThickness,
                lShapeStiffenerMode, lShapeStiffenerBandWidth,
                cellAreas, cellPerimeters)

    if st.startswith('CIRCULAR') and not st.startswith('HOLLOW'):
        Di = max(D - 2.0*t, 0.0)
        Ac_calc = 0.25*pi*Di*Di
        As_calc = 0.25*pi*max(D*D - Di*Di, 0.0)
        P_calc  = pi*Di
        return (keep_or(Ac_calc, Ac0), keep_or(As_calc, As0), keep_or(P_calc, P0), 'AUTO',
                lShapeD, lShapeB, lShapeT,
                lShapeStiffenerLength, lShapeStiffenerThickness,
                lShapeStiffenerMode, lShapeStiffenerBandWidth,
                cellAreas, cellPerimeters)

    if st.startswith('HOLLOW') or st.startswith('CFDST'):
        Do_i = max(D - 2.0*t, 0.0)
        Dv_clear = max(vd, 0.0)
        Di_o = Dv_clear + 2.0*t if Dv_clear > 0.0 and t > 0.0 else Dv_clear
        Ac_calc = 0.25*pi*max(Do_i*Do_i - Di_o*Di_o, 0.0)
        As_outer = 0.25*pi*max(D*D - Do_i*Do_i, 0.0)
        As_inner = 0.25*pi*max(Di_o*Di_o - Dv_clear*Dv_clear, 0.0)
        P_calc = pi*Do_i + (pi*Di_o if Di_o > 0.0 else 0.0)
        return (keep_or(Ac_calc, Ac0), keep_or(As_outer + As_inner, As0), keep_or(P_calc, P0), 'AUTO',
                lShapeD, lShapeB, lShapeT,
                lShapeStiffenerLength, lShapeStiffenerThickness,
                lShapeStiffenerMode, lShapeStiffenerBandWidth,
                cellAreas, cellPerimeters)

    if st.startswith('RECT') or st.startswith('SQUARE'):
        H = D
        W = B if B > 0.0 else D
        Hi = max(H - 2.0*t, 0.0)
        Wi = max(W - 2.0*t, 0.0)
        Ac_calc = Hi*Wi
        As_calc = max(H*W - Ac_calc, 0.0)
        P_calc  = 2.0*(Hi + Wi)
        return (keep_or(Ac_calc, Ac0), keep_or(As_calc, As0), keep_or(P_calc, P0), 'AUTO',
                lShapeD, lShapeB, lShapeT,
                lShapeStiffenerLength, lShapeStiffenerThickness,
                lShapeStiffenerMode, lShapeStiffenerBandWidth,
                cellAreas, cellPerimeters)

    if st.startswith('L'):
        leg = lw if lw > 0.0 else B
        return (Ac0, As0, P0, 'L_SHAPE_ZONES',
                D if D > 0.0 else lShapeD,
                leg if leg > 0.0 else lShapeB,
                t if t > 0.0 else lShapeT,
                sl if sl > 0.0 else lShapeStiffenerLength,
                stf if stf > 0.0 else lShapeStiffenerThickness,
                sm if sm else lShapeStiffenerMode,
                band if band > 0.0 else lShapeStiffenerBandWidth,
                cellAreas, cellPerimeters)

    if st.startswith('T'):
        H = D
        W = B if B > 0.0 else D
        b = lw if lw > 0.0 else (0.5*W)
        gross = max(0.0, W*b + b*max(H-b, 0.0))
        bi = max(b - 2.0*t, 0.0)
        W_i = max(W - 2.0*t, 0.0)
        H_web_i = max(H - b - 2.0*t, 0.0)
        Ac_calc = W_i*bi + bi*H_web_i
        As_calc = max(gross - Ac_calc, 0.0)
        P_calc = max(0.0, 2.0*W + 2.0*H - 8.0*t)
        imode = 'MULTICELL_STIFFENED' if (_parse_float_list(cellAreas) and _parse_float_list(cellPerimeters)) else 'AUTO'
        return (keep_or(Ac_calc, Ac0), keep_or(As_calc, As0), keep_or(P_calc, P0), imode,
                lShapeD, lShapeB, lShapeT,
                lShapeStiffenerLength, lShapeStiffenerThickness,
                lShapeStiffenerMode, lShapeStiffenerBandWidth,
                cellAreas, cellPerimeters)

    if st.startswith('MULTI'):
        return (Ac0, As0, P0, 'MULTICELL_STIFFENED',
                lShapeD, lShapeB, lShapeT,
                lShapeStiffenerLength, lShapeStiffenerThickness,
                lShapeStiffenerMode, lShapeStiffenerBandWidth,
                cellAreas, cellPerimeters)

    return (Ac0, As0, P0, irregularMode,
            lShapeD, lShapeB, lShapeT,
            lShapeStiffenerLength, lShapeStiffenerThickness,
            lShapeStiffenerMode, lShapeStiffenerBandWidth,
            cellAreas, cellPerimeters)

def runCDP(model='Model-1', matname='C30', form='Carreeira', fc=30.0,
           density=2.4e-9, meu=0.20, dil=36.0, exc=0.1, fb0fc0=1.16, kshape=0.667,
           visc=0.001, tr=0.0, cr=1.0, tensionlaw='EC2', ftcustom=0.0,
           codeBasis='GB50010 (tables + Appendix C)', Ecoverride=0.0,
           softeningMode='NONE (strain-based)', tensionType='STRAIN (default)',
           lch=25.0, dmax=16.0, Gf=0.0, memberType='RCC (reinforced)',
           residualTensionRatio=0.10, compressionResidualRatio=0.02,
           confinementMode='NONE', Ac=0.0, As=0.0, P=0.0, fy=0.0, phi=0.5,
           fl_override=0.0, ke_override=0.0,
           nPts=60.0, keepRatio=KEEP_RATIO_DEFAULT, exportDir='',
           compOnsetRatio=1.0, compRampFactor=0.20, compScale=1.0,
           tensOnsetRatio=1.0, tensRampFactor=0.20, tensScale=1.0,
           # NEW v4.0.0 parameters (backward-compatible defaults)
           confinementModel='JT2001', GfFormula='MC90', softeningShape='LINEAR',
           irregularMode='AUTO', cellAreas='', cellPerimeters='',
           stiffenerSteelArea=0.0, stiffenerEfficiency=0.75,
           cornerPenalty=1.0,
           sectionType='MANUAL_AC_AS_P', sectionD=0.0, sectionB=0.0, sectionT=0.0,
           sectionVoidD=0.0, sectionVoidB=0.0, sectionLegWidth=0.0,
           sectionStiffenerMode='NONE', sectionStiffenerLength=0.0,
           sectionStiffenerThickness=0.0, sectionStiffenerBandWidth=0.0,
           lShapeD=0.0, lShapeB=0.0, lShapeT=0.0,
           lShapeStiffenerLength=0.0, lShapeStiffenerThickness=0.0,
           lShapeStiffenerMode='NONE',
           lShapeCornerDepthRatio=0.30, lShapeReentrantDepthRatio=0.40,
           lShapeStiffenerBandWidth=0.0,
           lShapeEtaCorner=0.08, lShapeEtaStiffener=0.05,
           lShapeEtaReentrant=0.01, lShapeEtaFlat=0.02,
           lShapeAutoAlpha=LSHAPE_AUTO_ALPHA_DEFAULT):
    """
    Abaqus/CAE kernel entry point called by the GUI dialog (cdpDB.py).

    v4.2.0 keeps the v4.0.0 interface but adds Abaqus-safe table tightening
    and synchronized damage rebuilds to avoid common CDP tension-damage and
    material-regularization failures.
    """

    # Compact GUI section menu -> legacy Ac/As/P/irregular inputs.
    (Ac, As, P, irregularMode,
     lShapeD, lShapeB, lShapeT,
     lShapeStiffenerLength, lShapeStiffenerThickness,
     lShapeStiffenerMode, lShapeStiffenerBandWidth,
     cellAreas, cellPerimeters) = _compute_menu_section_geometry(
        sectionType=sectionType, sectionD=sectionD, sectionB=sectionB,
        sectionT=sectionT, sectionVoidD=sectionVoidD, sectionVoidB=sectionVoidB,
        sectionLegWidth=sectionLegWidth, sectionStiffenerMode=sectionStiffenerMode,
        sectionStiffenerLength=sectionStiffenerLength,
        sectionStiffenerThickness=sectionStiffenerThickness,
        sectionStiffenerBandWidth=sectionStiffenerBandWidth,
        Ac=Ac, As=As, P=P, irregularMode=irregularMode,
        lShapeD=lShapeD, lShapeB=lShapeB, lShapeT=lShapeT,
        lShapeStiffenerLength=lShapeStiffenerLength,
        lShapeStiffenerThickness=lShapeStiffenerThickness,
        lShapeStiffenerMode=lShapeStiffenerMode,
        lShapeStiffenerBandWidth=lShapeStiffenerBandWidth,
        cellAreas=cellAreas, cellPerimeters=cellPerimeters)

    CompreB, CompreD, TensioB, TensioD, TensioB_disp, TensioD_disp, Ec, ft = build_curves(
        codeBasis=codeBasis, fc=fc, form=form, meu=meu, density=density,
        dil=dil, exc=exc, fb0_fc0=fb0fc0, kshape=kshape, visc=visc, tr=tr, cr=cr,
        tensionlaw=tensionlaw, ft_custom=ftcustom, Ecoverride=Ecoverride,
        softeningMode=softeningMode, tensionType=tensionType,
        lch=lch, dmax=dmax, Gf=Gf, memberType=memberType,
        residualTensionRatio=residualTensionRatio,
        compressionResidualRatio=compressionResidualRatio,
        confinementMode=confinementMode, Ac=Ac, As=As, P=P, fy=fy, phi=phi,
        fl_override=fl_override, ke_override=ke_override,
        nPts=int(nPts), keepRatio=keepRatio,
        compOnsetRatio=compOnsetRatio, compRampFactor=compRampFactor, compScale=compScale,
        tensOnsetRatio=tensOnsetRatio, tensRampFactor=tensRampFactor, tensScale=tensScale,
        confinementModel=confinementModel, GfFormula=GfFormula, softeningShape=softeningShape,
        irregularMode=irregularMode, cellAreas=cellAreas, cellPerimeters=cellPerimeters,
        stiffenerSteelArea=stiffenerSteelArea, stiffenerEfficiency=stiffenerEfficiency,
        cornerPenalty=cornerPenalty,
        lShapeD=lShapeD, lShapeB=lShapeB, lShapeT=lShapeT,
        lShapeStiffenerLength=lShapeStiffenerLength,
        lShapeStiffenerThickness=lShapeStiffenerThickness,
        lShapeStiffenerMode=lShapeStiffenerMode,
        lShapeCornerDepthRatio=lShapeCornerDepthRatio,
        lShapeReentrantDepthRatio=lShapeReentrantDepthRatio,
        lShapeStiffenerBandWidth=lShapeStiffenerBandWidth,
        lShapeEtaCorner=lShapeEtaCorner,
        lShapeEtaStiffener=lShapeEtaStiffener,
        lShapeEtaReentrant=lShapeEtaReentrant,
        lShapeEtaFlat=lShapeEtaFlat,
        lShapeAutoAlpha=lShapeAutoAlpha)

    # Final round-aware validation on the exported tables. This catches any
    # residual collisions introduced by rounding and keeps the damage tables
    # synchronized with the final hardening/stiffening abscissae seen by Abaqus.
    try:
        if CompreB:
            _sc = [float(p[0]) for p in CompreB]
            _eg = _tighten_abscissa_for_abaqus([float(p[1]) for p in CompreB], precision=12, anchor_zero=True)
            _dc = _rebuild_compression_damage_target(_sc, _eg, Ec, target_tail=COMPRESSION_DAMAGE_TAIL_DEFAULT, min_pl_step=_abaqus_safe_min_step(_eg, 12))
            CompreB = tuple(zip(roundList(_sc, 8), roundList(_eg, 12)))
            CompreD = tuple(zip(roundList(_dc, 8), roundList(_eg, 12)))
        if TensioB and TensioD:
            _st = [float(p[0]) for p in TensioB]
            _et = _tighten_abscissa_for_abaqus([float(p[1]) for p in TensioB], precision=12, anchor_zero=True)
            _dt = _cap_tension_damage(_st, _et, [float(p[0]) for p in TensioD], Ec,
                                      min_pl_step=_abaqus_safe_min_step(_et, 12))
            TensioB = tuple(zip(roundList(_st, 8), roundList(_et, 12)))
            TensioD = tuple(zip(roundList(_dt, 8), roundList(_et, 12)))
        if TensioB_disp and TensioD_disp:
            _st = [float(p[0]) for p in TensioB_disp]
            _w  = _tighten_abscissa_for_abaqus([float(p[1]) for p in TensioB_disp], precision=12, anchor_zero=True)
            _e  = _tighten_abscissa_for_abaqus([wi / max(float(lch), 1.0) for wi in _w], precision=12, anchor_zero=True)
            _dt = _cap_tension_damage(_st, _e, [float(p[0]) for p in TensioD_disp], Ec,
                                      min_pl_step=_abaqus_safe_min_step(_e, 12))
            TensioB_disp = tuple(zip(roundList(_st, 8), roundList(_w, 12)))
            TensioD_disp = tuple(zip(roundList(_dt, 8), roundList(_w, 12)))
    except Exception as _e:
        print('CDP v4.4.1 finalisation warning: ' + str(_e))

    # Write material into Abaqus model database
    matKey = '%s_CDP' % str(matname)
    if str(model) not in mdb.models.keys():
        raise ValueError('Model "%s" not found in mdb.models' % str(model))
    m = mdb.models[str(model)]
    if matKey in m.materials.keys():
        del m.materials[matKey]

    m.Material(name=matKey)
    m.materials[matKey].Density(table=((float(density),),))
    m.materials[matKey].Elastic(table=((float(Ec), float(meu)),))
    m.materials[matKey].ConcreteDamagedPlasticity(
        table=((float(dil), float(exc), float(fb0fc0), float(kshape), float(visc)),))
    m.materials[matKey].concreteDamagedPlasticity.ConcreteCompressionHardening(
        rate=OFF, table=CompreB)
    m.materials[matKey].concreteDamagedPlasticity.ConcreteCompressionDamage(
        tensionRecovery=float(tr), table=CompreD)

    use_disp = str(tensionType).startswith('DISPLACEMENT') and (TensioB_disp is not None)
    if use_disp:
        try:
            m.materials[matKey].concreteDamagedPlasticity.ConcreteTensionStiffening(
                rate=OFF, type='DISPLACEMENT', table=TensioB_disp)
            m.materials[matKey].concreteDamagedPlasticity.ConcreteTensionDamage(
                compressionRecovery=float(cr), type='DISPLACEMENT', table=TensioD_disp)
        except Exception:
            m.materials[matKey].concreteDamagedPlasticity.ConcreteTensionStiffening(
                rate=OFF, table=TensioB)
            m.materials[matKey].concreteDamagedPlasticity.ConcreteTensionDamage(
                compressionRecovery=float(cr), table=TensioD)
    else:
        m.materials[matKey].concreteDamagedPlasticity.ConcreteTensionStiffening(
            rate=OFF, table=TensioB)
        m.materials[matKey].concreteDamagedPlasticity.ConcreteTensionDamage(
            compressionRecovery=float(cr), table=TensioD)

    export_csv(exportDir, matKey, CompreB, CompreD, TensioB, TensioD)

    # Diagnostic print
    if str(codeBasis).startswith('GB'):
        _gf_fc = _gb_props_from_input(float(fc))[0]
    else:
        _gf_fc = float(fc)
    Gf_used = float(Gf) if float(Gf) > 0.0 else estimate_Gf(_gf_fc, dmax, formula=str(GfFormula))
    msg = ('CDP v4.7.0  |  mat=%-20s  |  codeBasis=%-25s  |  fc=%5.1f MPa  '
           'ft=%5.3f MPa  Ec=%7.0f MPa\n'
           '             |  Softening: %-20s shape=%-10s  Gf_formula=%-8s  Gf=%.4f N/mm  lch=%.1f mm\n'
           ) % (matKey, codeBasis, float(fc), float(ft), float(Ec),
                softeningMode, softeningShape, GfFormula, Gf_used, float(lch))
    if str(confinementMode).startswith('CFST'):
        try:
            _state = _compute_conf_state(Ac, As, P, fy, phi, fl_override, ke_override,
                                        irregularMode, cellAreas, cellPerimeters,
                                        stiffenerSteelArea, stiffenerEfficiency,
                                        cornerPenalty,
                                        lShapeD, lShapeB, lShapeT,
                                        lShapeStiffenerLength, lShapeStiffenerThickness,
                                        lShapeStiffenerMode,
                                        lShapeCornerDepthRatio, lShapeReentrantDepthRatio,
                                        lShapeStiffenerBandWidth,
                                        lShapeEtaCorner, lShapeEtaStiffener,
                                        lShapeEtaReentrant, lShapeEtaFlat)
            _fco_diag = _gb_props_from_input(float(fc))[0] if str(codeBasis).startswith('GB') else float(fc)
            fl_raw = _state['fl_eff']
            fl_eff = _apply_auto_confinement_adjustment(fl_raw, _fco_diag, fy, fl_override, _state, lshape_auto_alpha=lShapeAutoAlpha)
            ke, De, t_eq = _state['ke'], _state['De'], _state['t_eq']
            xi  = _compute_xi(_state.get('Ac_eff', Ac), _state.get('As_eff', As), fy, _fco_diag)
            dt_ratio = _compute_dt_ratio(_state.get('Ac_eff', Ac), _state.get('As_eff', As), _state.get('P_eff', P))
            msg += ('             |  CFST model=%-12s  fl_eff=%6.3f MPa  ke=%5.3f  '
                    'xi=%5.3f  D/t_eq=%6.1f  De_eq=%7.1f mm  t_eq=%6.2f mm'
                    ) % (confinementModel, fl_eff, ke, xi, dt_ratio, De, t_eq)
            _note = _auto_confinement_note(fl_raw, fl_eff, _fco_diag, fy, _state, fl_override, lShapeAutoAlpha)
            if _note:
                msg += '\n             |  NOTE: ' + _note
            if _state.get('mode') == 'MULTICELL_STIFFENED':
                msg += '\n             |  Irregular confinement: MULTICELL_STIFFENED  n_cells=%d  cornerPenalty=%.2f  stiffEff=%.2f' % (
                    int(_state.get('n_cells', 0)), float(cornerPenalty), float(stiffenerEfficiency))
            if _state.get('mode') == 'L_SHAPE_ZONES':
                msg += '\n             |  Irregular confinement: L_SHAPE_ZONES  stiffener=%s  %s  %s  %s' % (
                    str(_state.get('stiffener_mode', '')),
                    str(_state.get('zone_areas', '')),
                    str(_state.get('zone_fls', '')),
                    str(_state.get('zone_etas', '')))
        except Exception as _e:
            msg += '             |  CFST diagnostic failed: ' + str(_e)
    warnings = _section_model_warnings(confinementMode, confinementModel, Ac, As, P, fy, phi, fl_override, ke_override,
                                       irregularMode, cellAreas, cellPerimeters,
                                       stiffenerSteelArea, stiffenerEfficiency,
                                       cornerPenalty,
                                       lShapeD, lShapeB, lShapeT,
                                       lShapeStiffenerLength, lShapeStiffenerThickness,
                                       lShapeStiffenerMode,
                                       lShapeCornerDepthRatio, lShapeReentrantDepthRatio,
                                       lShapeStiffenerBandWidth,
                                       lShapeEtaCorner, lShapeEtaStiffener,
                                       lShapeEtaReentrant, lShapeEtaFlat)
    if warnings:
        msg += '\n' + '\n'.join(['             |  WARNING: ' + w for w in warnings])
    print(msg)
    return matKey
