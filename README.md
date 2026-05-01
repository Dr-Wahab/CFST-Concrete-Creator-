# CFST Concrete Creator — Abaqus/CAE Plugin  v4.7.0

> **Concrete Damaged Plasticity (CDP) material generator for CFST core concrete**
> Abaqus/CAE 2024 · 2025 · Python 2/3 compatible

---


## v4.7.0 automatic L-shape confinement update

This version adds an automatic L-shaped confinement adjustment so the four-zone
area-averaged pressure is not hidden by the old low-strength floor. For
`L_SHAPE_ZONES`, the plug-in now computes:

```
fl_auto = alpha_L * xi * fco
fl_eff  = max(fl_zone, fl_auto)
xi      = As * fy / (Ac * fco)
```

The GUI parameter is:

```
auto alpha = 0.09
```

For the current L-shaped specimen with `xi ≈ 1.406` and `fco = 19.5 MPa`,
this gives approximately:

```
fl_auto = 0.09 * 1.406 * 19.5 ≈ 2.47 MPa
```

Set `auto alpha = 0` to disable this automatic L-shape target and recover the
older floor behavior. A nonzero `fl override` still overrides all automatic
calculations exactly.

## v4.6.2 L-shaped zone confinement law

This package adds a first dedicated confinement calculator for L-shaped CFST
sections using a four-zone equivalent lateral-pressure law.  Select
`Irregular calc = L_SHAPE_ZONES` in the GUI to activate it.

The L-shaped law is intended for the current research model where the confinement
is non-uniform and the stiffener may be non-extended.  The plug-in computes a
single equivalent confining pressure for one CDP concrete material by
area-averaging the zone pressures:

```
fl_i = eta_i * 2*t*fy / b_i
fl_eff = cornerPenalty * sum(A_i*fl_i) / sum(A_i)
```

The four zones are:

| Zone | Meaning | Default pressure parameters |
|---|---|---|
| Zone 1 | external convex corner zones | `eta corner = 0.08`, `b = B` |
| Zone 2 | local stiffener zone | `eta stiffener = 0.05`, `b = stiffener length` for non-extended stiffeners |
| Zone 3 | re-entrant corner zone | `eta reentrant = 0.01`, `b = D` |
| Zone 4 | flat-plate zones | `eta flat = 0.02`, `b = D` |

The default effective zone areas are:

```
Ag = D^2 - (D-B)^2
lambda = Ac / Ag
A1 = lambda * 5 * (cornerDepthRatio * B)^2
A2 = lambda * Ls * a2                         # NON_EXTENDED
where a2 = stiffenerBandWidth = local stiffener band width
A2 = lambda * 0.5 * Ls^2                    # EXTENDED
A3 = lambda * (reentrantDepthRatio * B)^2
A4 = Ac - A1 - A2 - A3
```

For the current 200 x 200 mm L-shaped specimen with B = 100 mm, t = 3.5 mm,
fy = 244 MPa, non-extended stiffener length 80 mm, and a2 stiffener band width 20 mm, the
default raw equivalent pressure is approximately `fl_eff = 0.393 MPa` before
the existing low-Fc confinement floor is applied.  The Abaqus message area
prints the raw zone areas, zone lateral pressures, and eta values for checking.

Notes:
- `phi` is kept for the existing global and multi-cell calculators.  In
  `L_SHAPE_ZONES`, the `eta` values are the local activation coefficients.
- `NON_EXTENDED` stiffeners use only a local band around the stiffener, not a
  full triangular tied region.
- `NONE` removes Zone 2; `EXTENDED` changes Zone 2 to a triangular tied zone.
- This first implementation still produces one equivalent CDP material.  A later
  extension can create separate concrete materials or field-variable-dependent
  curves for each zone.


## v4.4.1 Low-Fc confinement patch

This package adds a CFST confinement floor for low concrete strengths. In v4.4.0, `fl_eff` was calculated only from steel geometry and steel properties, so low-strength inputs such as Fc = 10, 15, or 19 MPa could produce confinement curves that looked too similar when the geometry-based confining pressure was very small.

In v4.4.1, when CFST confinement is active and `fl_eff override` is left at 0, the kernel now uses:

```
fl_eff = max(fl_eff_from_geometry, 0.05 * fco)
```

A nonzero `fl_eff override` is still respected exactly. The Abaqus message area now prints a note when this floor is active, including the raw and adjusted `fl_eff`.

For `GB50010` mode, entries below 20 MPa are now treated as actual concrete compressive strength values rather than being silently clamped to the C15/C20 grade table. This is intended for low-strength studies such as Fc = 10, 15, and 19 MPa. Standard GB grades C20 and above keep the original grade-table mapping.


## Table of Contents

1. [Overview](#1-overview)
2. [What Is New in v4.4.0](#2-what-is-new-in-v420)
3. [Installation](#3-installation)
4. [Quick-Start Workflow](#4-quick-start-workflow)
5. [Theoretical Background](#5-theoretical-background)
   - 5.1 [Concrete Damaged Plasticity Model (Abaqus CDP)](#51-concrete-damaged-plasticity-model)
   - 5.2 [Abaqus Table Semantics](#52-abaqus-table-semantics)
   - 5.3 [CFST Confinement Geometry](#53-cfst-confinement-geometry)
   - 5.4 [Confinement Models](#54-confinement-models)
   - 5.5 [Fracture Energy and Tension Softening](#55-fracture-energy-and-tension-softening)
6. [Complete Parameter Reference](#6-complete-parameter-reference)
   - 6.1 [Basic](#61-basic)
   - 6.2 [Strength & Code Basis](#62-strength--code-basis)
   - 6.3 [CFST Confinement](#63-cfst-confinement)
   - 6.4 [Tension Softening](#64-tension-softening)
   - 6.5 [CDP Yield Surface](#65-cdp-yield-surface)
   - 6.6 [Numerical Controls & Output](#66-numerical-controls--output)
7. [Confinement Model Selection Guide](#7-confinement-model-selection-guide)
8. [Calibration Workflow](#8-calibration-workflow)
9. [Failure Modes and Limitations](#9-failure-modes-and-limitations)
10. [Troubleshooting](#10-troubleshooting)
11. [References](#11-references)

---

## 1  Overview

This plug-in generates fully validated Concrete Damaged Plasticity (CDP) material
definitions for use in Abaqus/CAE nonlinear finite element analyses of
Concrete-Filled Steel Tube (CFST) structural members.

The plug-in:

- Reads section geometry (Ac, As, P) and steel properties (fy, phi) to compute an
  effective lateral confining pressure fl_eff.
- Applies one of five peer-reviewed confinement constitutive models to the unconfined
  GB 50010 base curve to produce the confined compression stress–strain relationship.
- Converts all stress–strain results to the Abaqus-required inelastic-strain (compression)
  and cracking-strain or crack-opening displacement (tension) table formats.
- Builds consistent compression and tension damage evolution tables d_c(ε_in), d_t(ε_ck)
  that satisfy Abaqus's internal plastic-strain monotonicity constraint.
- Writes the completed material directly into the active Abaqus/CAE model database
  and optionally exports CSV files for post-processing.

### File inventory

| File | Purpose |
|---|---|
| `cdp_kernel.py` | Core computation kernel (no Abaqus GUI dependency) |
| `cdpDB.py` | RSG dialog definition (GUI) |
| `cdp_plugin.py` | Plug-in registrar (called at CAE startup) |
| `README.md` | Main markdown manual |
| `README_v4.4.0.docx` | Word manual |
| `CHANGELOG_v4.4.0.md` | Release notes / hotfix summary |

---

## 2  What Is New in v4.4.0

### Hotfixes for the two most common Abaqus job failures

This release targets the two errors most frequently reported with the v4.0 package:

1. **Negative and/or decreasing plastic strain during conversion from cracking to plastic strain**
2. **Failed to regularize material data**

The kernel now applies four safeguards before the final CDP tables are written:

- It forces the strain/displacement abscissae to remain **strictly increasing after rounding and downsampling**, not just before export.
- It rebuilds the tension and compression damage tables using an **Abaqus-safe minimum increment** based on the total range of the independent variable, so the first few intervals are not excessively small relative to the full table.
- It keeps **strain and displacement softening paths synchronized**, so tension damage is capped consistently in both table modes.
- It fixes a separate **LEGACY + CFST** dispatcher bug in the confinement path.

### Literature / naming cleanup

- `JT2001` is retained only as a **legacy token** for backward compatibility.
- A new alias, `JT2007`, is accepted by the kernel and exposed in the GUI.
- The documentation now consistently attributes that branch to **Jiang & Teng (2007)**.



### Additional fixes in v4.4.0

- `fl_override` is now treated as **effective** confining pressure `f_l,eff`; older versions could double-reduce a user-supplied value by multiplying it by `k_e` again.
- Fracture-energy estimation in `GB50010` mode now uses the **mapped cylinder strength** `f_ck` rather than the grade label (for example, C30 no longer feeds `30 MPa` directly into the `G_f` formula).
- The GUI defaults now favour **TAOET2013** for CFST confinement and **MC2010** for fracture energy in new studies.
- The plugin prints warnings when circular-only confinement models are chosen for strongly non-circular sections.

### Retained v4 feature set

The v4.4.0 package still includes the full v4 capability set:

#### Confinement models (`confinementModel`)

| Token | Model | Reference |
|---|---|---|
| `JT2001` | Jiang & Teng (2007) — legacy token | Jiang & Teng, *Eng Struct* 2007 |
| `JT2007` | Jiang & Teng (2007) — alias of `JT2001` | Jiang & Teng, *Eng Struct* 2007 |
| `MANDER1988` | Mander, Priestley & Park | *ASCE J Struct Eng* 1988 |
| `TAOET2013` | Tao, Wang & Yu — recommended for CFST | *JCSR* 89, 2013 |
| `HAN2007` | Han Linhai full σ-ε model | Science Press 2007 |
| `EC4_CIR` | Eurocode 4 circular enhancement | EN 1994-1-1:2004 Annex C |

#### Fracture energy formula (`GfFormula`)

| Token | Formula | Reference |
|---|---|---|
| `MC90` | Gf = Gf0(dmax) · (fcm/10)^0.7 N/mm | CEB-FIP Model Code 1990 |
| `MC2010` | Gf = 0.073 · fcm^0.18 N/mm | fib Model Code 2010 |

`MC2010` is still recommended for new work. The v4.4.0 GUI default is now aligned with the kernel default (`MC90`) so the interface and exported kernel call are consistent.

#### Tension softening shape (`softeningShape`)

| Token | Description | Reference |
|---|---|---|
| `LINEAR` | Hillerborg linear descending | Hillerborg et al. 1976 |
| `BILINEAR` | Petersson energy-consistent bilinear | Petersson 1981 |

### Diagnostic output (v4.4.0)

The `runCDP()` function prints a structured summary to the Abaqus message area:

```
CDP v4.4.0  |  mat=C40_CDP               |  codeBasis=GB50010 (tables + Appendix C)  |  fc= 40.0 MPa  ft=2.395 MPa  Ec= 32500 MPa
             |  Softening: FRACTURE_ENERGY (crack-band) shape=BILINEAR   Gf_formula=MC2010   Gf=0.0383 N/mm  lch=25.0 mm
             |  CFST model=TAOET2013    fl_eff= 4.210 MPa  ke=0.785  xi= 1.234  D/t=  45.7  De= 180.3 mm  t_eq= 3.94 mm
```

### Backward compatibility

The public function signature remains compatible with v4.0.0. Existing saved workflows that pass `JT2001` continue to work.

---

## 3  Installation

```
C:\SIMULIA\CAE\plugins\2024\
└── CFST_CDP_v4.4.0\
    ├── cdp_kernel.py
    ├── cdpDB.py
    ├── cdp_plugin.py
    └── README.md
```

1. Copy the folder `CFST_CDP_v4.4.0` into `C:\SIMULIA\CAE\plugins\2024\` (or the
   equivalent path for your Abaqus installation).
2. **Delete any older CFST_CDP folders** to prevent module-name collisions on `sys.path`.
3. Delete any `__pycache__` directories inside the folder.
4. Restart Abaqus/CAE.
5. The menu item **Plug-ins → CFST Concrete Creator v4.3** should appear.
6. Open or create a model, then launch the plug-in and click **Create**.

---

## 4  Quick-Start Workflow

```
Step 1  →  Set fc (concrete grade, e.g. 40 for C40) and choose GB50010 code basis.
Step 2  →  Set Ac, As, P, fy for your CFST cross-section and choose TAOET2013.
Step 3  →  Enable FRACTURE_ENERGY softening, set lch = typical mesh size (mm),
            choose MC2010 formula, choose BILINEAR shape.
Step 4  →  Accept default CDP parameters (dil=36, exc=0.1, fb0fc0=1.16, K=0.667).
Step 5  →  Click Create.  Inspect the material in the Property module.
Step 6  →  Run a single-element uniaxial test (see Section 8 for procedure).
Step 7  →  Adjust onset ratio and ramp factor if the initial response looks overly stiff.
```

---

## 5  Theoretical Background

### 5.1  Concrete Damaged Plasticity Model

The CDP model (Lubliner et al. 1989; Lee & Fenves 1998) describes concrete inelastic
behaviour through:

- **Plasticity**: a Drucker-Prager type yield surface with two hardening variables
  (compressive equivalent plastic strain κ_c, tensile equivalent plastic strain κ_t).
- **Damage**: scalar compression damage d_c and tension damage d_t that degrade the
  elastic stiffness:

  ```
  σ = (1 - d) · E₀ · (ε - εᵖˡ)
  ```

  where `(1-d_c)(1-d_t) = (1-s_c·d_c)(1-s_t·d_t)` with stiffness recovery factors
  s_c, s_t depending on the stress state (controlled by `cr` and `tr` in the GUI).

The yield surface is parameterised by four dimensionless numbers:
dilation angle ψ, eccentricity ε, biaxial-to-uniaxial strength ratio f_b0/f_c0,
and the shape factor K (= ratio of distances from the hydrostatic axis on the
tensile and compressive meridians).

### 5.2  Abaqus Table Semantics

Abaqus CDP does **not** use total strain.  The plug-in performs the following
conversions before writing to the model database.

**Compression (Concrete Compression Hardening)**

```
ε_in = ε_total − σ / E₀          (inelastic / crushing strain)
```

First row must be `(σ_peak, ε_in = 0)`.  Abaqus further converts ε_in to
plastic strain internally using:

```
ε_pl = ε_in − [d_c / (1 − d_c)] · (σ / E₀)
```

The plug-in enforces monotonically non-decreasing ε_pl via `_fix_damage_for_monotonic_plastic`.

**Tension (Concrete Tension Stiffening)**

```
ε_ck = ε_total − σ / E₀          (cracking strain)
```

or alternatively crack-opening displacement w (when `DISPLACEMENT` table type is selected).
First row must be `(σ = f_t, ε_ck = 0)`.

### 5.3  CFST Confinement Geometry

For a general CFST cross-section characterised by the concrete core area Ac (mm²),
steel area As (mm²), and perimeter P (mm):

| Quantity | Definition | Notes |
|---|---|---|
| D_e | 4·Ac / P | Hydraulic (equivalent) diameter of concrete core (mm) |
| t_eq | As / P | Equivalent wall thickness of steel tube (mm) |
| k_e | 4π·Ac / P² | Shape effectiveness factor (isoperimetric quotient) |
| f_l | 2·t_eq·σ_h / D_e | Raw lateral confining pressure (MPa) |
| σ_h | φ·f_y | Activated hoop stress; φ ∈ [0,1] accounts for partial mobilisation |
| f_l,eff | k_e · f_l | Effective lateral confining pressure (MPa) |

For a perfect circle, k_e = 1.0. For square sections, k_e ≈ 0.785; for rectangles,
k_e < 0.785 and decreases with increasing aspect ratio.

The **confinement factor** (Han 2007):

```
ξ = As · f_y / (Ac · f_ck)
```

Typical CFST design range: ξ = 0.5 to 2.5.

The **D/t ratio** (derived from geometry):

```
D/t = D_e / t_eq = 4·Ac / As
```

EC4 local buckling limit for circular CFST: D/t ≤ 90 · (235/f_y).

### 5.4  Confinement Models

#### JT2001 — Jiang & Teng (2007) *(default)*

Normal-strength concrete (f_co ≤ 60 MPa):

```
f_cc = f_co · (1 + 3.5 · f_l,eff/f_co)
ε_cc = ε_co · (1 + 17.5 · (f_l,eff/f_co)^1.2)
```

High-strength branch (f_co > 60 MPa, after Xiao et al. 2010):

```
f_cc = f_co · (1 + 3.24 · (f_l,eff/f_co)^0.8)
ε_cc = ε_co · (1 + 17.5 · (f_l,eff/f_co)^1.06)
```

The post-peak descending branch is generated using the Popovics (1973) / Mander (1988)
rational curve:

```
σ = f_cc · r·x / (r − 1 + x^r),   x = ε/ε_cc,   r = E_c / (E_c − f_cc/ε_cc)
```

**Applicability**: circular and mildly non-circular CFST columns (φ = 0.5 recommended).

---

#### MANDER1988 — Mander, Priestley & Park (1988)

Originally derived for spirally-confined RC columns; widely adapted for CFST:

```
f_cc = f_co · (−1.254 + 2.254 · √(1 + 7.94 · f_l/f_co) − 2 · f_l/f_co)
ε_cc = ε_co · (1 + 5 · (f_cc/f_co − 1))
```

Post-peak: Popovics curve as above.

**Applicability**: moderate confinement (f_l/f_co < 0.6).  At high fl/fco the formula
can over-predict peak strain; prefer TAOET2013 for heavy-walled CFST.

---

#### TAOET2013 — Tao, Wang & Yu (2013) *(recommended for CFST)*

Calibrated against 160+ CFST stub column experiments (circular, square, rectangular)
using nonlinear regression (Tao et al., JCSR Vol. 89, 2013):

```
f_cc = f_co · (−1.254 + 2.254 · √(1 + 7.94 · f_l/f_co) − 2 · f_l/f_co)    [same as Mander]
ε_cc = ε_co · (1 + 35 · (f_l/f_co)^1.35)
```

The peak-strain formula departs substantially from Mander because steel-tube confinement
is **passive** (gradually mobilised as concrete dilates), unlike active spiral confinement.
The 35·(f_l/f_co)^1.35 term captures the larger ductility enhancement observed in CFST.

**Recommended default for all CFST FEM studies.**

---

#### HAN2007 — Han Linhai (2007)

Full normalised σ-ε relationship driven by the confinement factor ξ (circular only):

```
ξ  = As · f_y / (Ac · f_ck)

B  = 0.176 · f_y/213 + 0.974
C  = −0.104 · f_ck/14.4 + 0.031
σ_o = (1.212 + B·ξ + C·ξ²) · f_ck          (peak confined stress)

Pre-peak  (x = ε/ε_o ≤ 1):  y = 2x − x²
Post-peak (x > 1)          :  y = x / (β·(x−1)² + x)
β = √max(0, ξ² − 0.01) / 2
```

where x = ε/ε_o and y = σ/σ_o.  The peak strain ε_o is scaled from the unconfined
GB 50010 Appendix C value by the strength gain ratio.

**Applicability**: **CIRCULAR sections only.**  Do not use for square/rectangular tubes
without re-calibrating B, C, β.  Valid for ξ = 0.2 to 4.0.

---

#### EC4_CIR — Eurocode 4 Annex C (circular, simplified)

EN 1994-1-1:2004 provides a simplified enhancement for circular CFST columns under
combined compression and small eccentricity (e/D ≤ 0.1, λ̄ ≤ 0.5):

```
f_cc = f_co · (1 + 4.9 · f_l,eff/f_co)
```

where the coefficient 4.9 represents the effective confinement coefficient η_c for
full circular confinement.  The peak-strain model follows the Tao et al. (2013)
expression.

**Applicability limits** (EC4 Eq. 6.33a):
- Circular sections only (ke ≈ 1.0).
- Relative slenderness λ̄ ≤ 0.5.
- Eccentricity e/D ≤ 0.1.
- Outside these limits, use TAOET2013 or JT2001.

This option produces code-consistent peak strength and is useful for calibrating the
plug-in output to a code-based design value.

---

### 5.5  Fracture Energy and Tension Softening

Concrete tensile behaviour under mode-I cracking is governed by the fracture energy
G_f (work per unit fracture area, N/mm).  Crack-band theory (Bažant & Oh 1983)
regularises the softening response to eliminate mesh-size sensitivity:

```
ε_ck = w / l_ch
```

where w is the crack-opening displacement and l_ch is the characteristic mesh length
(typically equal to the element size in the direction of expected cracking).

#### MC90 Fracture Energy (CEB-FIP 1990)

```
G_f = G_f0(d_max) · (f_cm/10)^0.7   [N/mm]
```

where f_cm = f_ck + 8 MPa (mean cylinder strength) and G_f0 is the base fracture energy:

| d_max (mm) | G_f0 (N/mm) |
|---|---|
| 8  | 0.025 |
| 16 | 0.030 |
| 32 | 0.058 |

**Use MC90** when matching older experimental data or when aggregate size is known and
smaller than 16 mm (e.g. fine-aggregate CFST mixes).

#### MC2010 Fracture Energy (fib Model Code 2010)

```
G_f = 0.073 · f_cm^0.18   [N/mm],   f_cm in MPa
```

Independent of aggregate size; better calibrated against a broader modern dataset.
**Recommended default for new CFST studies** where aggregate characteristics are
unknown or aggregate is relatively small (≤ 20 mm).

#### LINEAR Softening (Hillerborg et al. 1976)

```
w_0 = 2·G_f / f_t
σ(w) = f_t · (1 − w/w_0)
```

Simple and conservative; tends to overestimate post-cracking energy dissipation
slightly due to the linear assumption.

#### BILINEAR Softening (Petersson 1981)

Energy-consistent bilinear with a kink at one-third of the tensile strength:

```
Segment 1: (0, f_t)   →  (w_1, f_t/3)    w_1 = 3·G_f / (4·f_t)
Segment 2: (w_1, f_t/3) → (w_c, 0)       w_c = 15·G_f / (4·f_t)
```

Verification: ∫₀^wc σ dw = Gf exactly.

Provides a better physical representation of aggregate bridging.  The initial steep
descent (segment 1) models matrix cracking; the shallow tail (segment 2) models
aggregate interlock.  **Recommended for cyclic and push-over analyses.**

---

## 6  Complete Parameter Reference

### 6.1  Basic

| Keyword | Type | Default | Range | Description |
|---|---|---|---|---|
| `model` | str | `Model-1` | — | Abaqus model name in mdb.models |
| `matname` | str | `C30` | — | Base name; material is created as `{matname}_CDP` |

### 6.2  Strength & Code Basis

| Keyword | Type | Default | Range | Description |
|---|---|---|---|---|
| `codeBasis` | str | `GB50010` | GB50010, LEGACY | GB50010: uses interpolated fck, ftk, Ec tables + Appendix C σ-ε curves. LEGACY: uses empirical formulas (Carreira, Madrid, SN1992, Majewski). |
| `fc` | float | 30.0 | 15–80 MPa | For GB50010: concrete grade (e.g. 30 for C30). For LEGACY: cylinder compressive strength (MPa). |
| `ftcustom` | float | 0.0 | ≥ 0 | Manual tensile strength override (MPa). Set to 0 to use code-derived value. |
| `Ecoverride` | float | 0.0 | ≥ 0 | Manual elastic modulus override (MPa). Set to 0 to use code-derived value. |

**GB50010 grade–property mapping (key values)**

| Grade | f_ck (MPa) | f_tk (MPa) | E_c (GPa) |
|---|---|---|---|
| C30 | 20.1 | 2.01 | 30.0 |
| C40 | 26.8 | 2.39 | 32.5 |
| C50 | 32.4 | 2.64 | 34.5 |
| C60 | 38.5 | 2.85 | 36.0 |

### 6.3  CFST Confinement

| Keyword | Type | Default | Range | Description |
|---|---|---|---|---|
| `confinementMode` | str | `NONE` | NONE, CFST | Activates confinement calculation. Set to CFST and provide geometry inputs. |
| `confinementModel` | str | `JT2001` | see below | Confinement constitutive model (**NEW v4.0.0**). |
| `Ac` | float | 0.0 | > 0 mm² | Cross-sectional area of concrete core (mm²). |
| `As` | float | 0.0 | > 0 mm² | Cross-sectional area of steel tube (mm²). |
| `P` | float | 0.0 | > 0 mm | Inner perimeter of steel tube (mm). For a circle: P = π·D_i. |
| `fy` | float | 0.0 | > 0 MPa | Steel yield strength (MPa). Typical: Q235 = 235 MPa; Q355 = 355 MPa; Q420 = 420 MPa. |
| `phi` | float | 0.5 | 0–1 | Hoop stress activation ratio (σ_h = φ·f_y). φ = 0.5 is the default per Tao et al. (2013) for passive confinement; φ = 1.0 assumes full yield of the hoop. |
| `fl_override` | float | 0.0 | ≥ 0 MPa | Directly prescribe effective confining pressure f_l,eff (MPa). In v4.4.0 it is no longer multiplied by k_e a second time. |
| `ke_override` | float | 0.0 | 0–1 | Directly prescribe k_e. Overrides isoperimetric quotient formula when > 0. |
| `irregularMode` | str | AUTO | AUTO, MULTICELL_STIFFENED, L_SHAPE_ZONES | Selects the confinement calculator. |
| `lShapeD` | float | 200.0 | > 0 mm | Outer size D for the L-shaped section. |
| `lShapeB` | float | 100.0 | > 0 mm | Leg width B for the L-shaped section. |
| `lShapeT` | float | 3.5 | > 0 mm | Steel tube thickness used in the zone-pressure law. |
| `lShapeStiffenerMode` | str | NON_EXTENDED | NONE, NON_EXTENDED, EXTENDED | Controls Zone 2. |
| `lShapeStiffenerLength` | float | 80.0 | >= 0 mm | Stiffener length/influence length. |
| `lShapeStiffenerThickness` | float | 3.5 | >= 0 mm | Stiffener plate thickness used when estimating steel area. |
| `lShapeStiffenerBandWidth` | float | 20.0 | >= 0 mm | Local Zone 2 band width `a2` for non-extended stiffeners. Zone 2 area uses `A2 = lambda * Ls * a2`. |
| `lShapeEtaCorner` | float | 0.08 | >= 0 | Zone 1 confinement effectiveness. |
| `lShapeEtaStiffener` | float | 0.05 | >= 0 | Zone 2 confinement effectiveness. Use about 0.10 for an extended/tied stiffener. |
| `lShapeEtaReentrant` | float | 0.01 | >= 0 | Zone 3 confinement effectiveness. |
| `lShapeEtaFlat` | float | 0.02 | >= 0 | Zone 4 confinement effectiveness. |

**confinementModel options**

| Token | Reference | Notes |
|---|---|---|
| `JT2001` | Jiang & Teng 2007 | Legacy token kept for backward compatibility; prefer `JT2007` label in new studies |
| `JT2007` | Jiang & Teng 2007 | Alias of `JT2001`; preferred label in new studies |
| `MANDER1988` | Mander et al. 1988 | RC-origin; valid for moderate fl/fco < 0.6 |
| `TAOET2013` | Tao et al. 2013 JCSR | Best for CFST; 160+ test calibration; recommended |
| `HAN2007` | Han 2007 | Full σ-ε model via ξ; circular ONLY |
| `EC4_CIR` | EN 1994-1-1:2004 | Code-based; λ̄ ≤ 0.5 and e/D ≤ 0.1 only |

### 6.4  Tension Softening

| Keyword | Type | Default | Range | Description |
|---|---|---|---|---|
| `softeningMode` | str | `NONE` | NONE, FRACTURE_ENERGY | FRACTURE_ENERGY activates crack-band tension regularisation. Required for mesh-objective results. |
| `tensionType` | str | `STRAIN` | STRAIN, DISPLACEMENT | Output table type. STRAIN writes cracking strain ε_ck = w/l_ch. DISPLACEMENT writes crack-opening w directly. DISPLACEMENT requires Abaqus 2020+ for full support. |
| `GfFormula` | str | `MC2010` | MC90, MC2010 | Fracture energy estimation formula. The v4.4.0 GUI now matches the kernel default (`MC90`) for consistency; MC2010 remains recommended for new work. |
| `softeningShape` | str | `LINEAR` | LINEAR, BILINEAR | Post-peak tension softening shape (**NEW v4.0.0**). BILINEAR recommended for cyclic analyses. |
| `lch` | float | 25.0 | > 0 mm | Characteristic mesh length (mm). Should equal the average element size in the direction perpendicular to expected crack planes. Critical for mesh-objective results — wrong value produces mesh-sensitive response. |
| `dmax` | float | 16.0 | 8–32 mm | Maximum aggregate size (mm). Used only by MC90 formula. Typical CFST values: 10–20 mm. |
| `Gf` | float | 0.0 | ≥ 0 N/mm | Override fracture energy (N/mm). When > 0, bypasses MC90/MC2010 formula entirely. Use for experimental calibration. |
| `memberType` | str | `RCC` | RCC, Plain | Sets residual tension floor. Plain concrete uses zero residual. RCC uses the `residualTensionRatio` value. |
| `residualTensionRatio` | float | 0.10 | 0–0.95 | Residual tensile stress as fraction of f_t. A small value (0.05–0.10) improves convergence in large models by preventing complete stress relaxation. |

### 6.5  CDP Yield Surface

| Keyword | Type | Default | Typical range | Physical meaning |
|---|---|---|---|---|
| `dil` | float | 36.0 | 25–40° | **Dilation angle ψ** (degrees). Controls volumetric plastic dilation under shear. Higher values → more confinement-sensitive response. For CFST concrete: 30–38°; use 36° for NSC, 30° for HSC. |
| `exc` | float | 0.1 | 0.05–0.2 | **Eccentricity ε** of the plastic potential. Controls the shape of the flow potential in the meridional plane. Default 0.1 is adequate for most concrete. |
| `fb0fc0` | float | 1.16 | 1.10–1.25 | **Biaxial/uniaxial strength ratio f_b0/f_c0**. Experimental range for concrete: 1.10–1.20. Default 1.16 is well-established (Kupfer et al. 1969). |
| `kshape` | float | 0.667 | 0.5–1.0 | **Deviatoric shape parameter K**. Ratio of distances from the hydrostatic axis at the tensile and compressive meridians. K = 2/3 (≈ 0.667) matches Drucker-Prager for isotropic concrete. Must satisfy 0.5 < K ≤ 1.0 (Abaqus requirement). |
| `visc` | float | 0.001 | 0.0001–0.005 | **Viscosity parameter μ**. Regularises the yield surface to aid convergence in softening regions. Too high → non-physical stiff response. Too low → convergence difficulties. Typical: 0.0001–0.002. |
| `meu` | float | 0.20 | 0.15–0.25 | **Poisson's ratio ν**. For concrete: 0.15–0.20 (pre-peak); Abaqus uses constant value throughout analysis. |
| `density` | float | 2.4e-9 | — | **Mass density** (t/mm³). In Abaqus SI(mm) units: 2.4e-9 for normal concrete (2400 kg/m³ → 2.4×10⁻⁹ t/mm³). |
| `tr` | float | 0.0 | 0–1 | **Tension stiffness recovery factor w_t** (called `tr` in GUI). Controls regain of tensile stiffness upon crack closure. 0 = no recovery; 1 = full recovery. |
| `cr` | float | 1.0 | 0–1 | **Compression stiffness recovery factor w_c**. Controls regain of compressive stiffness upon crack closure. 1.0 = full recovery upon re-compression (recommended for CFST). |

### 6.6  Numerical Controls & Output

| Keyword | Type | Default | Range | Description |
|---|---|---|---|---|
| `nPts` | float | 60 | 20–120 | **Number of curve discretisation points**. Higher values → smoother curves but larger tables. For production runs: 40–60. For debugging: 80–120. |
| `keepRatio` | float | 0.8 | 0.1–1.0 | **Downsample ratio**. Reduces final table size to keepRatio × nPts points by uniform thinning with peak preservation. |
| `compOnsetRatio` | float | 1.0 | 0.25–1.0 | **Compression onset stress ratio**. The compression table starts at compOnsetRatio × f_cc at ε_in = 0 and ramps to peak. 1.0 = disabled (starts at peak). Reduces the near-zero-strain stiffness artifact. Set to 0.3–0.5 for CFST concrete. |
| `compRampFactor` | float | 0.20 | 0.05–0.5 | **Compression ramp factor**. Minimum pre-peak inelastic strain as a fraction of f_cc/E_c. Increases the pre-peak ramp length. |
| `compScale` | float | 1.0 | 1–100 | **Inelastic strain axis scale factor** (compression). Multiplies the entire ε_in axis (except the first point at 0). Use to align peak strain with test data. |
| `tensOnsetRatio` | float | 1.0 | 0.10–1.0 | **Tension onset stress ratio**. Analogous to compOnsetRatio for the tension table. Set to 0.1–0.3 for CFST core concrete. |
| `tensRampFactor` | float | 0.20 | 0.05–0.5 | **Tension ramp factor**. Minimum pre-peak cracking strain as a fraction of f_t/E_c. |
| `tensScale` | float | 1.0 | 1–100 | **Cracking-strain axis scale factor** (tension). Scales the ε_ck or w axis. |
| `exportDir` | str | `''` | valid path | If non-empty, exports four CSV files (compression hardening, compression damage, tension stiffening, tension damage) to this directory. |

---

## 7  Confinement Model Selection Guide

| Scenario | Recommended model | Rationale |
|---|---|---|
| General CFST FEM (circular/square) | **TAOET2013** | Largest calibration database (160+ tests); captures passive confinement peak strain |
| Circular CFST, code-compliance check | **EC4_CIR** | Directly implements EN 1994-1-1:2004 Annex C for λ̄ ≤ 0.5 |
| Parametric studies requiring simplicity | **JT2001** | Clear NSC/HSC branches; closed-form; easy to validate |
| Replication of RC-origin benchmark | **MANDER1988** | Widely cited baseline; consistent with spiral-confined column literature |
| Circular CFST, full σ-ε from ξ | **HAN2007** | Provides entire normalised curve without separate post-peak model; valid ξ = 0.2–4.0 |
| Square/rectangular CFST | **TAOET2013** with reduced ke | ke < 0.785 for square; Tao 2013 calibration includes rectangular sections |
| High D/t (thin wall, D/t > 60) | **JT2001** or **TAOET2013** | EC4 and Mander may over-predict confinement; check local buckling (D/t ≤ 90·235/fy) |

---

## 8  Calibration Workflow

**Step 1 — Verify elastic properties**
Confirm E_c, ν, and density are consistent with your unit system (SI mm: MPa, mm, t, N).
Run a linear-elastic single-element compression test; check axial stiffness = E_c · A / L.

**Step 2 — Single-element uniaxial compression test**
Create a C3D8 element (1 mm × 1 mm × 1 mm), assign material, apply displacement to the
top face while constraining three perpendicular faces.  Plot RF vs U and verify:
- Initial slope ≈ E_c.
- Peak stress ≈ f_cc.
- Post-peak softening is gradual (not abrupt).
- No abaqus error: "tabular data has zero or blank rows."

**Step 3 — Check the Abaqus message area diagnostic**
The v4.4.0 plug-in prints fl_eff, ke, xi, D/t, and Gf to the message area.
Sanity-check: f_l,eff/f_co should be in the range 0.05–0.40 for typical CFST.
If fl_eff = 0, verify that Ac, As, P, fy > 0 and confinementMode = CFST.

**Step 4 — Adjust onset ratio (compression)**
If the single-element test shows a near-vertical stress jump from ε_in = 0 (common
in GB50010 Appendix C), set compOnsetRatio = 0.3–0.5 and compRampFactor = 0.20.
This prevents the "peak at zero strain" artifact.

**Step 5 — Adjust lch for mesh-objective tension**
Set lch equal to the edge length of the element in the cracking direction.
Run a direct tensile test; the area under the load-displacement curve should equal
Gf × crack area regardless of element size.

**Step 6 — Damage table validation**
In the material editor: open Concrete Compression Damage and Concrete Tension Damage.
Verify: (a) first row is (damage=0, abscissa=0); (b) damage is strictly increasing;
(c) final damage < 0.99.

**Step 7 — Production run**
Reduce nPts to 40–50 (keepRatio = 0.8) for cleaner tables.  Set viscosity to
0.0001–0.001 (lower for static; higher for dynamic).

---

## 9  Failure Modes and Limitations

| Issue | Cause | Remedy |
|---|---|---|
| Abaqus error: "damage table not monotone increasing" | Numerical noise in damage at low inelastic strains | Increase compOnsetRatio; increase nPts; verify first row is zero |
| Abaqus error: "plastic strain not monotone" | CDP internal conversion ε_pl = ε_in − (d/(1-d))·σ/E goes negative | Reduce damage magnitude; use `_fix_damage_for_monotonic_plastic`; increase compRampFactor |
| Analysis diverges at peak load | Viscosity too low or lch too small for mesh | Increase visc (0.001–0.005); check lch = mesh size; enable arc-length (Riks) solver |
| Confinement over-predicted | ke = 1.0 applied to non-circular section | Enter measured ke_override or decrease phi |
| TAOET2013 vs. test: peak strain under-predicted | fl_eff too low (φ too small or section too large) | Increase phi toward 1.0 for thin-walled sections; verify geometry inputs |
| HAN2007 gives poor results for square column | Model calibrated for circular sections only | Switch to TAOET2013 with appropriate ke < 1 |
| EC4_CIR gives no confinement | λ̄ > 0.5 or large eccentricity | EC4 reduces η_c; plug-in applies full formula — manually reduce fcc if needed |
| Mesh-sensitive post-cracking response | lch not matched to mesh size | Set lch = element edge length; ensure FRACTURE_ENERGY mode is active |

---

## 10  Troubleshooting

> v4.4.0 already hardens the exported tables against duplicate near-zero abscissa intervals and post-rounding damage inconsistencies. If you still see a tension-damage error, first verify your units, mesh length `lch`, and any aggressive manual scaling (`tensScale`, `compScale`).

| Symptom | Action |
|---|---|
| Plug-in disappears from menu after update | Delete `__pycache__` folder; remove older plugin folder; restart CAE. |
| ImportError on first run | Confirm folder is directly under `plugins\2024\`, not in a subfolder. |
| "Model not found" error | Check model name in the Model field matches an existing model in the model tree. |
| Material already exists warning | The plug-in deletes and recreates; if the old material is referenced by a section, check the section assignments after creation. |
| Non-monotone strain error in analysis | v4.4.0 rebuilds the final tables automatically. If the error persists, reduce `compScale` or `tensScale`, increase `nPts`, and avoid zero ramp factors in highly softened cases. |
| Very small Gf value (< 0.01 N/mm) | Check fc units; confirm fc is in MPa (not Pa or N/mm²). |
| “Failed to regularize material data” | Usually caused by an interval near zero compared with the total range. v4.4.0 tightens the exported abscissa automatically; remaining cases usually indicate incompatible units or extreme manual scaling. |
| “Negative/decreasing plastic strain under *CONCRETE TENSION DAMAGE” | Usually indicates over-aggressive tensile damage relative to cracking strain or crack opening. v4.4.0 caps and rebuilds the final damage table automatically; remaining cases usually come from inconsistent user overrides. |
| D/t diagnostic shows unrealistic value | Confirm Ac and As are in mm² (not m² or cm²). |


## 11  References

1. **Lubliner J, Oliver J, Oller S, Onate E (1989)**. A plastic-damage model for concrete.
   *Int J Solids Struct*, 25(3), 299–326.

2. **Lee J, Fenves GL (1998)**. Plastic-damage model for cyclic loading of concrete structures.
   *J Eng Mech ASCE*, 124(8), 892–900.

3. **Jiang T, Teng JG (2007)**. Analysis-oriented stress–strain models for FRP-confined concrete.
   *Eng Struct*, 29(11), 2968–2986.

4. **Mander JB, Priestley MJN, Park R (1988)**. Theoretical stress-strain model for confined concrete.
   *J Struct Eng ASCE*, 114(8), 1804–1826.

5. **Tao Z, Wang Z-B, Yu Q (2013)**. Finite element modelling of concrete-filled steel stub columns
   under axial compression. *J Constr Steel Res*, 89, 121–131.

6. **Han LH (2007)**. Concrete Filled Steel Tubular Structures — Theory and Practice (2nd ed.).
   Science Press, Beijing. (Chinese: 钢管混凝土结构 — 理论与实践)

7. **European Committee for Standardization (2004)**. EN 1994-1-1: Eurocode 4 — Design of composite
   steel and concrete structures: Part 1-1. CEN, Brussels.

8. **GB 50010-2010 (2015 revision)**. Code for Design of Concrete Structures.
   MOHURD, China.

9. **Hillerborg A, Modeer M, Petersson PE (1976)**. Analysis of crack formation and crack growth in
   concrete by means of fracture mechanics and finite elements. *Cem Concr Res*, 6(6), 773–782.

10. **Petersson PE (1981)**. Crack growth and development of fracture zones in plain concrete and
    similar materials. Report TVBM-1006, Lund Inst of Technology, Lund, Sweden.

11. **fib (2013)**. Model Code for Concrete Structures 2010. Ernst & Sohn, Berlin.

12. **CEB-FIP Model Code 1990**. Comite Euro-International du Beton.
    Thomas Telford, London.

13. **Popovics S (1973)**. A numerical approach to the complete stress-strain curve of concrete.
    *Cem Concr Res*, 3(5), 583–599.

14. **Bažant ZP, Oh BH (1983)**. Crack band theory for fracture of concrete.
    *Mater Struct (RILEM)*, 16(93), 155–177.

15. **Dassault Systèmes (2024)**. Abaqus Analysis User's Guide, Version 2024.
    SIMULIA, Providence RI. (Sections 23.6.3, 23.6.4, 23.6.5)

16. **Xiao Q-G, Teng J-G, Yu T (2010)**. Behavior and modeling of confined high-strength concrete.
    *J Compos Constr ASCE*, 14(3), 249–259.

17. **Kupfer H, Hilsdorf HK, Rusch H (1969)**. Behavior of concrete under biaxial stresses.
    *ACI J Proc*, 66(8), 656–666.

---

*CFST Concrete Creator v4.6.2 — Released 2026 — Compatible with Abaqus/CAE 2024 and 2025*


## Additional v4.4.0 default

- The default residual tail ratio is `0.10` and is applied to both tension and compression softening branches.


## Additional point-density update

- Legacy mode now uses the same user-selected `nPts` density as the GB50010/Chinese code path for both compression and tension tables.


## Compression tail update

- Compression post-peak stress now reshapes to reach the selected residual tail ratio exactly at the final point.
- Compression damage is rebuilt toward a high tail target (about `0.98`) while remaining Abaqus-safe.


## Post-peak CFST update

- Compression now uses a separate `compressionResidualRatio` control with a low default (`0.02`) instead of reusing the tension residual tail. This helps CFST columns degrade after peak while tension can still keep a 10% tail.
- Compression damage is rebuilt toward a high tail target (~0.98) while remaining Abaqus-safe.
- Legacy mode still uses the same user-selected `nPts` density as the GB50010 path.


## Entry-point fix

- Fixed the Abaqus GUI entry-point signature so `runCDP()` accepts `compressionResidualRatio` correctly.


## Irregular-section confinement calculator (v4.4.0)

Version 4.4.0 adds a **dedicated irregular-section confinement calculator** for built-up and stiffened closed sections.

### New inputs

| Keyword | Type | Default | Description |
|---|---|---|---|
| `irregularMode` | str | `AUTO` | `AUTO` keeps the original global `ke = 4πAc/P²` calculator. `MULTICELL_STIFFENED` activates the chamber-based irregular calculator. |
| `cellAreas` | str | `''` | Comma-separated chamber concrete areas `A_i` in mm². Example: `12000,9500,10100`. |
| `cellPerimeters` | str | `''` | Comma-separated chamber perimeters `P_i` in mm. Must match the number of chamber areas. |
| `stiffenerSteelArea` | float | `0.0` | Internal stiffener steel area included in the total steel area `As` (mm²). |
| `stiffenerEfficiency` | float | `0.75` | Activated fraction of stiffener steel area used in confinement. Recommended engineering range: `0.6–0.9`. |
| `cornerPenalty` | float | `0.90` | Optional reduction for concave/open-corner inefficiency. Use `0.85–0.95` for L/T/cruciform sections when no test calibration is available. |

### Chamber-based irregular calculator

For `MULTICELL_STIFFENED`, the plug-in does **not** use a single global quotient only. Instead it:

1. Reads chamber areas `A_i` and chamber perimeters `P_i`.
2. Computes a chamber hydraulic diameter `D_{e,i} = 4A_i/P_i`.
3. Computes a chamber compactness factor `k_{e,i} = 4πA_i/P_i²`.
4. Distributes the effective steel area across chambers in proportion to chamber perimeter.
5. Builds an area-weighted effective confinement pressure

   `f_l,eff = Σ (A_i/A_tot) · cornerPenalty · k_{e,i} · f_{l,i}`

where `f_{l,i} = 2 t_eq φ f_y / D_{e,i}` and `t_eq = A_{s,eff} / ΣP_i`.

This is an **engineering chamber model** for irregular/stiffened closed sections. It is more defensible than a single global `k_e = 4πAc/P²` for L/T/cross and stiffened sections, but it is still not a substitute for test-based calibration.

### Recommendation

- **Circular / square / mild rectangles**: keep `irregularMode = AUTO`.
- **L-shaped or stiffened closed sections**: use `irregularMode = MULTICELL_STIFFENED`, set `confinementModel = TAOET2013`, and supply chamber areas/perimeters.
- If test data or sectional-analysis confinement estimates are available, still prefer `ke_override` and/or `fl_eff override` for final calibration.

---

## v4.6.2 Compact section-menu GUI

This build keeps the v4.5.0 L-shaped zone confinement law but redesigns the Abaqus/CAE GUI to avoid the long vertical window. The dialog is now organized into four short groups:

1. **CDP laws and concrete material**
2. **Section menu and geometry**
3. **Confinement controls**
4. **Tension softening and numerical controls**

The section menu supports these section-type tokens:

| Section type | GUI geometry interpretation |
|---|---|
| `MANUAL_AC_AS_P` | Uses the manual `Ac`, `As`, and `P` fields. |
| `CIRCULAR` | Uses `D/H` as the outer tube diameter and `tube t` as wall thickness. |
| `HOLLOW_CIRCULAR` | Uses `D/H` as the outer diameter, `void D` as clear inner hollow diameter, and `tube t` as the wall thickness for the outer/inner circular skins. Use manual mode if the hollow section does not have an inner steel skin. |
| `RECTANGULAR` | Uses `D/H` as height, `B/W` as width, and `tube t` as wall thickness. |
| `L_SHAPE` | Uses the dedicated L-shaped zone law. Use `D/H` as the outer square size, `leg width` as the L-leg width, `tube t` as wall thickness, and the stiffener fields for `NONE`, `NON_EXTENDED`, or `EXTENDED` stiffeners. |
| `T_SHAPE` | First implementation only. Uses a simple closed T-section equivalent from `D/H`, `B/W`, `leg width`, and `tube t`. For research calibration, prefer supplying `Cell A_i` and `Cell P_i` so the multi-cell chamber calculator is used. |
| `MULTICELL` | Uses `Cell A_i` and `Cell P_i` with the existing multi-cell chamber confinement calculator. |

For the current L-shaped CFST work, use:

```text
Section type      = L_SHAPE
D/H mm            = 200
B/W mm            = 200
leg width         = 100
tube t mm         = 3.5
Stiffener         = NON_EXTENDED
Ls mm             = 80
ts mm             = 3.5
a2 mm        = 20
Confinement       = CFST (Ac, As, P)
Confinement law   = TAOET2013
```

The L-shaped zone effectiveness factors remain editable in the compact confinement-control group:

```text
eta corner    = 0.08
eta stiff     = 0.05  # non-extended stiffener default
eta re-ent    = 0.01
eta flat      = 0.02
```
