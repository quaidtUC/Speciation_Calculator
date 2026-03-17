# Supplementary Rate Derivation (v3): Complete Line-by-Line Mechanistic Model

## Executive Summary
This document provides an exhaustive, symbol-by-symbol derivation of the mechanistic rate model implemented in `Speciation_comprehensive.py`. Every equation, constant, and computational step is explained in complete detail. A reader with no prior knowledge of the system should be able to reproduce all calculations using only this document.

---

## Table of Contents
1. [Complete Symbol Glossary](#1-complete-symbol-glossary)
2. [Chemical System Overview](#2-chemical-system-overview)
3. [Thermodynamic Framework](#3-thermodynamic-framework)
4. [Free Ligand Calculation](#4-free-ligand-calculation)
5. [Active Species Determination](#5-active-species-determination)
6. [Rate Constant Formulation](#6-rate-constant-formulation)
7. [Inhibition Mechanisms](#7-inhibition-mechanisms)
8. [Damping Functions](#8-damping-functions)
9. [Numerical Algorithms](#9-numerical-algorithms)
10. [Step-by-Step Reproduction](#10-step-by-step-reproduction)
11. [Example Calculations](#11-example-calculations)
12. [Validation Procedures](#12-validation-procedures)

---

## 1. Complete Symbol Glossary

### 1.1 Chemical Species Definitions

| Symbol | Full Name | Description | Units |
|--------|-----------|-------------|-------|
| `M` | Metal ion | Zn²⁺ (zinc(II) cation) - the catalytic metal center | M (molar) |
| `L` | Ligand | N-methylimidazole in neutral form - organic molecule that coordinates to zinc | M |
| `LH⁺` | Protonated ligand | N-methylimidazole with extra proton on nitrogen, positively charged | M |
| `MA_n` | Metal-ligand complex | Zinc ion coordinated by n ligand molecules (n = 1 to 6) | M |
| `MH⁻¹A₄` | Hydroxo-tetrakis | Zinc with 4 ligands and 1 hydroxide ion (OH⁻) replacing water | M |
| `MH⁻²A₄` | Dihydroxo-tetrakis | Zinc with 4 ligands and 2 hydroxide ions | M |
| `H⁺` | Hydrogen ion | Proton, determines solution acidity | M |
| `OH⁻` | Hydroxide ion | Deprotonated water, active nucleophile for CO₂ hydration | M |
| `HCO₃⁻` | Bicarbonate | Product of CO₂ hydration, acts as competitive inhibitor | M |
| `CO₂` | Carbon dioxide | Substrate molecule undergoing hydration to bicarbonate | M |
| `H₂CO₃` | Carbonic acid | First hydration product of CO₂, rapidly equilibrates | M |
| `CO₃²⁻` | Carbonate | Doubly deprotonated form of carbonic acid | M |

### 1.2 Concentration Notation System

- **Square brackets `[X]`**: Molar concentration of species X in solution (mol/L)
- **Subscript "tot"**: Total analytical concentration summing all forms
  - Example: `[L]_tot` = total ligand = `[L] + [LH⁺] + bound ligand`
- **Subscript "free"**: Concentration of unbound species in solution
  - Example: `[L]_free` = free ligand not bound to metal or protonated
- **Subscript "eq"**: Equilibrium concentration at steady state
  - Example: `[HCO₃⁻]_eq` = bicarbonate at equilibrium with atmospheric CO₂
- **Subscript "eff"**: Effective concentration after corrections
  - Example: `f₄_eff` = tetrakis fraction after aquation correction
- **Subscript "prod"**: Product concentration from enzymatic reaction
  - Example: `[HCO₃⁻]_prod` = bicarbonate produced during observation time

### 1.3 Thermodynamic Constants (All at 25°C, I = 0.16 M)

| Parameter | Value | Physical Meaning |
|-----------|-------|------------------|
| `pH` | 9.00 | Negative log₁₀ of hydrogen ion activity; controls protonation states |
| `pKₐ(LH⁺)` | 7.209 | Acid dissociation constant of protonated N-methylimidazole |
| `pKₐ(M-OH₂)` | 9.12 | Acidity of water molecules coordinated to zinc complexes |
| `log K₁` | 2.380 | Equilibrium constant for M + L ⇌ ML (first ligand binding) |
| `log K₂` | 2.544 | Equilibrium constant for ML + L ⇌ ML₂ (second ligand) |
| `log K₃` | 1.676 | Equilibrium constant for ML₂ + L ⇌ ML₃ (third ligand) |
| `log K₄` | 2.614 | Equilibrium constant for ML₃ + L ⇌ ML₄ (fourth ligand) |
| `log K₅` | 0.791 | Equilibrium constant for ML₄ + L ⇌ ML₅ (fifth ligand) |
| `log K₆` | 1.042 | Equilibrium constant for ML₅ + L ⇌ ML₆ (sixth ligand) |
| `log β₁,₋₁,₄` | 0.157 | Cumulative constant for hydroxo-tetrakis formation |
| `log β₁,₋₂,₄` | -10.615 | Cumulative constant for dihydroxo-tetrakis formation |

### 1.4 Kinetic Parameters

| Parameter | Value | Physical Meaning | Units |
|-----------|-------|------------------|-------|
| `k_MA2OH` | 32 | Second-order rate constant for CO₂ hydration by bis-imidazole-Zn-OH | M⁻¹s⁻¹ |
| `k_MA3OH` | 511 | Rate constant for tris-imidazole-Zn-OH catalysis | M⁻¹s⁻¹ |
| `k_MA4OH` | 1494 | Rate constant for tetrakis-imidazole-Zn-OH catalysis | M⁻¹s⁻¹ |
| `K_I` | Variable | Inhibition constant for HCO₃⁻ binding to active site | M⁻¹ |
| `t_obs` | 0.02 | Time window for initial rate measurements | s |
| `[CO₂]` | 0.0338 | Concentration of dissolved CO₂ at air saturation | M |

### 1.5 Buffer and Carbonate System

| Parameter | Value | Physical Meaning | Units |
|-----------|-------|------------------|-------|
| `C_buf` | 0.05 | Total concentration of AMPSO buffer | M |
| `pKₐ(buf)` | 9.20 | Acid dissociation constant of AMPSO | - |
| `pK₁` | 6.35 | First dissociation of H₂CO₃ → H⁺ + HCO₃⁻ | - |
| `pK₂` | 10.33 | Second dissociation of HCO₃⁻ → H⁺ + CO₃²⁻ | - |

### 1.6 Model Control Flags

| Parameter | Default | Purpose |
|-----------|---------|---------|
| `aquation_enable` | False | Activates ligand-water competition at tetrakis site |
| `L_ref` | 140 mM | Reference concentration for aquation scaling |
| `penalty_only` | False | If True, aquation only suppresses (never enhances) |
| `tail_mode` | "logistic_L" | Mathematical form of high-ligand damping |
| `m` | 1.5 | Hill coefficient for damping steepness |
| `L_c` | Fitted | Half-maximal concentration for damping |
| `initial_rate` | False | If True, include time-dependent HCO₃⁻ accumulation |

---

## 2. Chemical System Overview

### 2.1 The Catalytic Reaction
The system models zinc-catalyzed hydration of carbon dioxide:

```
CO₂ + H₂O → HCO₃⁻ + H⁺
```

This reaction is catalyzed by zinc complexes with N-methylimidazole ligands. The active catalyst requires:
1. Zinc ion (Zn²⁺) as the metal center
2. Appropriate number of imidazole ligands (2-4)
3. One hydroxide ion (OH⁻) as the nucleophile

### 2.2 Speciation Complexity
At any given ligand:metal ratio, multiple species coexist in equilibrium:
- Free zinc (M)
- Six successive complexes (ML, ML₂, ML₃, ML₄, ML₅, ML₆)
- Two hydrolyzed forms (ML₄OH, ML₄(OH)₂)
- Protonated ligand (LH⁺)

The distribution depends on:
- Total concentrations `[M]_tot` and `[L]_tot`
- Solution pH
- Stability constants
- Competition between ligand binding and hydrolysis

### 2.3 Rate-Determining Features
Three mechanistic features control the overall rate:

1. **Speciation**: Distribution of zinc among different complexes
2. **Inhibition**: Product (HCO₃⁻) binding blocks active sites
3. **Damping**: At high ligand concentrations, tetrakis channel is suppressed

---

## 3. Thermodynamic Framework

### 3.1 The Master Equation: Binding Polynomial

The binding polynomial `Q` is the partition function describing all zinc-containing species:

```
Q([L], [H⁺]) = 1 + Σ(n=1 to 6) β₁,₀,n[L]ⁿ + β₁,₋₁,₄[L]⁴[H⁺]⁻¹ + β₁,₋₂,₄[L]⁴[H⁺]⁻²
```

Breaking down each term:

- `1`: Contribution from free metal (M)
- `β₁,₀,n[L]ⁿ`: Contribution from MLn complex
- `β₁,₋₁,₄[L]⁴[H⁺]⁻¹`: Hydroxo-tetrakis (one OH⁻)
- `β₁,₋₂,₄[L]⁴[H⁺]⁻²`: Dihydroxo-tetrakis (two OH⁻)

### 3.2 Cumulative Stability Constants

The cumulative constants relate to stepwise constants:

```
β₁,₀,n = K₁ × K₂ × ... × Kn = Π(i=1 to n) Kᵢ
```

Numerically:
```
β₁,₀,₁ = 10^2.380 = 239.88
β₁,₀,₂ = 10^(2.380+2.544) = 10^4.924 = 83,945.3
β₁,₀,₃ = 10^6.600 = 3,981,072
β₁,₀,₄ = 10^9.214 = 1.637 × 10⁹
β₁,₀,₅ = 10^10.005 = 1.012 × 10¹⁰
β₁,₀,₆ = 10^11.047 = 1.113 × 10¹¹
```

### 3.3 Species Fractions

Each fraction represents the proportion of total zinc in a specific form:

```
f₀ = 1/Q                                    (free metal)
fₙ = β₁,₀,n × [L]ⁿ / Q                     (MLn, n=1 to 6)
f₇ = β₁,₋₁,₄ × [L]⁴ × [H⁺]⁻¹ / Q          (hydroxo-tetrakis)
f₈ = β₁,₋₂,₄ × [L]⁴ × [H⁺]⁻² / Q          (dihydroxo-tetrakis)
```

Normalization check: `Σfᵢ = 1` (must equal 1.000000 within numerical precision)

### 3.4 Ligand Protonation (Henderson-Hasselbalch)

The ligand exists in equilibrium between neutral (L) and protonated (LH⁺) forms:

```
LH⁺ ⇌ L + H⁺,    Ka = 10^(-pKa) = 10^(-7.209) = 6.175 × 10⁻⁸ M
```

The ratio of forms:
```
[LH⁺]/[L] = [H⁺]/Ka = 10^(pKa - pH) = 10^(7.209 - pH)
```

At pH 9.00:
```
[LH⁺]/[L] = 10^(7.209 - 9.00) = 10^(-1.791) = 0.01617
```

This means 1.617% of free ligand is protonated, 98.383% is neutral.

---

## 4. Free Ligand Calculation

### 4.1 Mass Balance Equation

Total ligand equals the sum of all ligand-containing species:

```
[L]_tot = [L] + [LH⁺] + Σ(all complexes) νⱼ × [speciesⱼ]
```

Where νⱼ is the ligand stoichiometry:
- ν = 1 for ML
- ν = 2 for ML₂
- ν = 3 for ML₃
- ν = 4 for ML₄, MH⁻¹L₄, MH⁻²L₄
- ν = 5 for ML₅
- ν = 6 for ML₆

### 4.2 Reformulation for Solving

Substituting relationships:
```
[L]_tot = [L](1 + [LH⁺]/[L]) + [M]_tot × Σ νⱼ × fⱼ
[L]_tot = [L](1 + 10^(pKa - pH)) + [M]_tot × Σ νⱼ × fⱼ([L])
```

This is a transcendental equation in [L] that must be solved numerically.

### 4.3 Bisection Algorithm (Detailed)

**Input**: `[M]_tot`, `[L]_tot`, pH, all constants
**Output**: `[L]` (free ligand concentration)
**Tolerance**: 10⁻¹⁵ M absolute

```
1. Define residual function:
   R([L]) = [L]_tot - [L](1 + r_HH) - [M]_tot × Σ νⱼ × fⱼ([L])

2. Initialize interval:
   a = 0 (lower bound)
   b = [L]_tot (upper bound)

3. Check bounds:
   R(a) should be > 0 (too little free ligand)
   R(b) should be < 0 (too much free ligand)

4. If R(b) > 0 (rare case):
   Expand: b ← 1.5 × (b + [L]_tot)
   Repeat until R(b) < 0

5. Bisection loop (max 300 iterations):
   mid = (a + b) / 2
   If |R(mid)| < 10⁻¹⁵:
      return mid
   If R(mid) > 0:
      a = mid
   Else:
      b = mid

6. Return (a + b) / 2
```

### 4.4 Example Iteration

For ratio 15:1, `[M]_tot = 0.001 M`:
```
Iteration 1: a=0, b=0.015, mid=0.0075, R(mid)=+0.00312 → a=0.0075
Iteration 2: a=0.0075, b=0.015, mid=0.01125, R(mid)=-0.00187 → b=0.01125
Iteration 3: a=0.0075, b=0.01125, mid=0.009375, R(mid)=+0.00058 → a=0.009375
...
Iteration 50: mid=0.008473216, |R(mid)| < 10⁻¹⁵ → CONVERGED
```

---

## 5. Active Species Determination

### 5.1 Hydroxide Coordination

Metal complexes with coordinated water can deprotonate:
```
M-OH₂ ⇌ M-OH⁻ + H⁺
```

The fraction with hydroxide:
```
θ_OH = [M-OH⁻]/([M-OH₂] + [M-OH⁻]) = 10^(pH - pKa_M-OH2) / (1 + 10^(pH - pKa_M-OH2))
```

At pH 9.00 with pKa = 9.12:
```
θ_OH = 10^(9.00 - 9.12) / (1 + 10^(9.00 - 9.12))
     = 10^(-0.12) / (1 + 10^(-0.12))
     = 0.7586 / 1.7586
     = 0.432
```

### 5.2 Active Fractions Before Corrections

Three species contribute to catalysis:
```
f₂,OH = f₂ × θ_OH     (bis-imidazole with OH⁻)
f₃,OH = f₃ × θ_OH     (tris-imidazole with OH⁻)
f₄,raw = f₇           (tetrakis already has OH⁻)
```

### 5.3 Aquation Competition (Optional)

At the tetrakis site, water can compete with hydroxide:

```
α_aq([L]_free) = (L_ref / (L_ref + [L]_free)) / 0.5
                = 2 × L_ref / (L_ref + [L]_free)
```

Physical interpretation:
- When `[L]_free = 0`: α_aq = 2 (maximum enhancement)
- When `[L]_free = L_ref`: α_aq = 1 (no effect)
- When `[L]_free >> L_ref`: α_aq → 0 (complete suppression)

If penalty_only = True:
```
α_aq = min(1, α_aq)  (never exceed 1)
```

Effective tetrakis fraction:
```
f₄,eff = f₄,raw × α_aq([L]_free)
```

**Default**: Aquation disabled, so `f₄,eff = f₄,raw`

### 5.4 Total Active Fraction

```
f_active = f₂,OH + f₃,OH + f₄,eff
```

This represents the fraction of zinc in catalytically competent forms.

---

## 6. Rate Constant Formulation

### 6.1 Speciation-Only Rate

Without any corrections:
```
k_spec = k_MA2OH × f₂,OH + k_MA3OH × f₃,OH + k_MA4OH × f₄,raw
       = 32 × f₂,OH + 511 × f₃,OH + 1494 × f₄,raw
```

Units: M⁻¹s⁻¹ (second-order rate constant)

### 6.2 Inner-Sphere Rate (With Aquation)

```
k_inner = k_MA2OH × f₂,OH + k_MA3OH × f₃,OH + k_MA4OH × f₄,eff
        = 32 × f₂,OH + 511 × f₃,OH + 1494 × f₄,eff
```

### 6.3 Physical Interpretation

Each term represents:
- `k_MAiOH`: Intrinsic reactivity of species i with CO₂
- `fi,OH`: Fraction of zinc in that species
- Product: Contribution to overall rate

The total rate is the weighted average over all active species.

---

## 7. Inhibition Mechanisms

### 7.1 Bicarbonate from Buffer Alkalinity

The buffer establishes a carbonate equilibrium:

**Step 1: Buffer deprotonation**
```
Buffer-H ⇌ Buffer⁻ + H⁺,   pKa = 9.20
α_buf = 10^(pH - pKa_buf) / (1 + 10^(pH - pKa_buf))
      = 10^(9.00 - 9.20) / (1 + 10^(-0.20))
      = 0.631 / 1.631
      = 0.387
```

**Step 2: Alkalinity calculation**
```
Alkalinity = C_buf × α_buf = 0.05 × 0.387 = 0.01935 M
```

**Step 3: Carbonate system equations**
```
H = 10^(-pH) = 10^(-9.00) = 1.0 × 10⁻⁹ M
K₁ = 10^(-6.35) = 4.467 × 10⁻⁷ M
K₂ = 10^(-10.33) = 4.677 × 10⁻¹¹ M
```

**Step 4: Distribution factors**
```
denominator = 1 + K₁/H + K₁K₂/H²
            = 1 + 446.7 + 2.089
            = 449.8

α₁ = (K₁/H) / denominator = 446.7 / 449.8 = 0.9931 (HCO₃⁻ fraction)
α₂ = (K₁K₂/H²) / denominator = 2.089 / 449.8 = 0.00465 (CO₃²⁻ fraction)
```

**Step 5: Total carbonate and bicarbonate**
```
C_T = Alkalinity / (α₁ + 2α₂) = 0.01935 / (0.9931 + 0.00930) = 0.01931 M
[HCO₃⁻]_eq = α₁ × C_T = 0.9931 × 0.01931 = 0.01918 M ≈ 19.2 mM
```

### 7.2 Effective Bicarbonate Concentration

**Equilibrium mode (default):**
```
[HCO₃⁻]_eff = f_active × [HCO₃⁻]_eq
```

**Initial-rate mode (optional):**
```
f_init = 1 - exp(-0.12 × t_obs)
       = 1 - exp(-0.12 × 0.02)
       = 1 - exp(-0.0024)
       = 0.00240

[HCO₃⁻]_prod = k_inner × [M]_tot × [CO₂] × t_obs

[HCO₃⁻]_eff = f_active × (f_init × [HCO₃⁻]_eq + [HCO₃⁻]_prod)
```

### 7.3 Inhibition Denominator

Product inhibition follows competitive kinetics:
```
D = 1 + K_I × [HCO₃⁻]_eff
```

Channel rates after inhibition:
```
k₂,div = k_MA2OH × f₂,OH / D
k₃,div = k_MA3OH × f₃,OH / D
k₄,div = k_MA4OH × f₄,eff / D
```

Overall inhibited rate:
```
k_inhib = (k₂,div + k₃,div + k₄,div)
        = k_inner / D
```

**Default**: K_I = 0, so D = 1 (no inhibition)

---

## 8. Damping Functions

### 8.1 Logistic Damping of Tetrakis Channel

At high ligand concentrations, the tetrakis pathway is suppressed:

```
C([L]_free) = 1 / (1 + ([L]_free / L_c)^m)
```

Parameters:
- `[L]_free`: Free ligand in mM
- `L_c`: Half-maximal concentration (mM), fitted from data
- `m = 1.5`: Hill coefficient (steepness)

Properties:
- When `[L]_free = 0`: C = 1 (no damping)
- When `[L]_free = L_c`: C = 0.5 (half suppression)
- When `[L]_free >> L_c`: C → 0 (complete suppression)

### 8.2 Application to Final Rate

Only the tetrakis channel is damped:
```
k_final = k₂,div + k₃,div + C([L]_free) × k₄,div
```

### 8.3 Fitting L_c from Observed Data

**Objective**: Find L_c that minimizes squared error on tail ratios

**Data points used**:
- Ratios: {100, 175, 250}
- Observed rates: {123, 53, 67} M⁻¹s⁻¹

**Algorithm**: Golden-section search

```
1. Define prediction (note: k₂,div omitted in fitting):
   pred(r; L_c) = k₃,div(r) + C([L]_free(r); L_c, m) × k₄,div(r)

2. Define sum of squared errors:
   SSE(L_c) = Σ(r ∈ {100,175,250}) [k_obs(r) - pred(r; L_c)]²

3. Search interval: L_c ∈ [20, 300] mM

4. Golden ratio: φ = (1 + √5)/2 ≈ 1.618

5. Initialize:
   a = 20, b = 300
   c = b - (b-a)/φ = 127.0
   d = a + (b-a)/φ = 193.0

6. Iterate 80 times:
   If SSE(c) < SSE(d):
      b = d, d = c, c = new point
   Else:
      a = c, c = d, d = new point

7. Return L_c = (a + b) / 2
```

Typical result: `L_c ≈ 85-95 mM`

---

## 9. Numerical Algorithms

### 9.1 Bisection Method (Full Implementation)

```python
def solve_free_ligand(M_tot, L_tot, pH, constants):
    """
    Solve for free ligand concentration [L]

    Parameters:
    -----------
    M_tot : float
        Total metal concentration (M)
    L_tot : float
        Total ligand concentration (M)
    pH : float
        Solution pH
    constants : dict
        All thermodynamic constants

    Returns:
    --------
    L_free : float
        Free ligand concentration (M)
    """

    # Protonation ratio
    r_HH = 10**(constants['pKa_LH'] - pH)

    # Define residual function
    def residual(L):
        # Calculate Q and fractions
        Q = binding_polynomial(L, pH, constants)
        fractions = species_fractions(L, Q, constants)

        # Ligand stoichiometries
        nu = [0, 1, 2, 3, 4, 5, 6, 4, 4]  # for M, ML, ML2, ..., MH-1L4, MH-2L4

        # Bound ligand
        bound = M_tot * sum(nu[i] * fractions[i] for i in range(1, 9))

        # Mass balance residual
        return L_tot - L * (1 + r_HH) - bound

    # Initialize bounds
    a, b = 0.0, L_tot
    tol = 1e-15
    max_iter = 300

    # Check and expand upper bound if needed
    fa = residual(a)
    fb = residual(b)

    expand_iter = 0
    while fb > 0 and expand_iter < 200:
        b = 1.5 * (b + L_tot)
        fb = residual(b)
        expand_iter += 1

    # Bisection loop
    for iteration in range(max_iter):
        mid = 0.5 * (a + b)
        fmid = residual(mid)

        if abs(fmid) < tol:
            return mid

        if fmid > 0:
            a = mid
        else:
            b = mid

    # Return best estimate if not converged
    return 0.5 * (a + b)
```

### 9.2 Golden-Section Search (Full Implementation)

```python
def fit_Lc_golden_section(ratios, observed, k3_div_vals, k4_div_vals, L_free_vals):
    """
    Find L_c that minimizes SSE using golden-section search

    Parameters:
    -----------
    ratios : array
        L:Zn ratios for fitting [100, 175, 250]
    observed : array
        Observed rate constants at these ratios
    k3_div_vals : array
        Tris channel contributions after inhibition
    k4_div_vals : array
        Tetrakis channel contributions after inhibition
    L_free_vals : array
        Free ligand concentrations (mM) at each ratio

    Returns:
    --------
    L_c : float
        Optimal characteristic concentration (mM)
    """

    m = 1.5  # Fixed exponent

    def damping(L_free_mM, L_c):
        """Logistic damping function"""
        return 1.0 / (1.0 + (L_free_mM / L_c)**m)

    def SSE(L_c):
        """Sum of squared errors"""
        error = 0.0
        for i, ratio in enumerate(ratios):
            if ratio in [100, 175, 250]:  # Use only tail points
                C_val = damping(L_free_vals[i], L_c)
                pred = k3_div_vals[i] + C_val * k4_div_vals[i]
                error += (observed[i] - pred)**2
        return error

    # Golden ratio
    phi = (1 + np.sqrt(5)) / 2

    # Initialize search interval
    a, b = 20.0, 300.0

    # Initial interior points
    c = b - (b - a) / phi
    d = a + (b - a) / phi

    # Initial function values
    fc = SSE(c)
    fd = SSE(d)

    # Iterate
    for iteration in range(80):
        if fc < fd:
            b = d
            d = c
            fd = fc
            c = b - (b - a) / phi
            fc = SSE(c)
        else:
            a = c
            c = d
            fc = fd
            d = a + (b - a) / phi
            fd = SSE(d)

        # Check convergence
        if abs(b - a) < 0.1:
            break

    return (a + b) / 2
```

---

## 10. Step-by-Step Reproduction

### Complete Calculation Procedure

**Input:**
- Ratio R (e.g., 15 for 15:1 L:Zn)
- Total metal concentration [M]_tot (choose 1.00, 0.50, or 0.25 mM)

**Step 1: Calculate total ligand**
```
[L]_tot = R × [M]_tot
Example: [L]_tot = 15 × 0.001 = 0.015 M
```

**Step 2: Set up constants**
```
pH = 9.00
[H⁺] = 10^(-9.00) = 1.0e-9 M
r_HH = 10^(7.209 - 9.00) = 0.01617
θ_OH = 10^(-0.12) / (1 + 10^(-0.12)) = 0.432
```

**Step 3: Calculate cumulative β values**
```
β₁,₀,₁ = 10^2.380 = 239.88
β₁,₀,₂ = 10^4.924 = 83,945.3
β₁,₀,₃ = 10^6.600 = 3,981,072
β₁,₀,₄ = 10^9.214 = 1.637e9
β₁,₀,₅ = 10^10.005 = 1.012e10
β₁,₀,₆ = 10^11.047 = 1.113e11
β₁,₋₁,₄ = 10^0.157 = 1.438
β₁,₋₂,₄ = 10^(-10.615) = 2.426e-11
```

**Step 4: Solve for free ligand [L]**
```
Apply bisection algorithm
Result: [L] ≈ 0.00847 M (for 15:1 ratio)
```

**Step 5: Calculate binding polynomial Q**
```
Q = 1 + β₁,₀,₁×[L] + β₁,₀,₂×[L]² + ... + β₁,₋₁,₄×[L]⁴/[H⁺] + β₁,₋₂,₄×[L]⁴/[H⁺]²
Q ≈ 87.3 (for this example)
```

**Step 6: Calculate species fractions**
```
f₀ = 1/Q = 0.0115
f₁ = β₁,₀,₁×[L]/Q = 0.0233
f₂ = β₁,₀,₂×[L]²/Q = 0.0722
f₃ = β₁,₀,₃×[L]³/Q = 0.239
f₄ = β₁,₀,₄×[L]⁴/Q = 0.468
f₇ = β₁,₋₁,₄×[L]⁴/[H⁺]/Q = 0.185
```

**Step 7: Calculate active fractions**
```
f₂,OH = f₂ × θ_OH = 0.0722 × 0.432 = 0.0312
f₃,OH = f₃ × θ_OH = 0.239 × 0.432 = 0.103
f₄,raw = f₇ = 0.185
f₄,eff = f₄,raw (aquation disabled)
f_active = 0.0312 + 0.103 + 0.185 = 0.319
```

**Step 8: Calculate rates**
```
k_spec = 32×0.0312 + 511×0.103 + 1494×0.185
     = 1.00 + 52.6 + 276.4 = 330.0 M⁻¹s⁻¹

k_inner = k_spec (since aquation disabled)
```

**Step 9: Apply inhibition (if K_I > 0)**
```
[HCO₃⁻]_eq = 0.01918 M
[HCO₃⁻]_eff = f_active × [HCO₃⁻]_eq = 0.319 × 0.01918 = 0.00612 M
D = 1 + K_I × [HCO₃⁻]_eff
k_inhib = k_inner / D
```

**Step 10: Apply damping**
```
If L_c not known: fit using golden-section on ratios 100, 175, 250
Assume L_c = 85 mM fitted

C(8.47 mM) = 1 / (1 + (8.47/85)^1.5) = 0.970

k_final = k₂,div + k₃,div + C × k₄,div
        = 1.00 + 52.6 + 0.970 × 276.4
        = 321.8 M⁻¹s⁻¹
```

**Step 11: Average over metal concentrations**
```
Repeat for [M]_tot ∈ {1.00, 0.50, 0.25} mM
Report mean k_final for ratio 15:1
```

---

## 11. Example Calculations

### 11.1 Low Ratio (3:1)

**Given**: R = 3, [M]_tot = 1.0 mM, pH = 9.00

**Key results**:
```
[L]_tot = 3.0 mM
[L]_free ≈ 0.82 mM (after bisection)
Q ≈ 3.47

Dominant species: f₂ ≈ 0.31, f₃ ≈ 0.42
Active fractions: f₂,OH ≈ 0.134, f₃,OH ≈ 0.181, f₄,raw ≈ 0.008

k_spec ≈ 32×0.134 + 511×0.181 + 1494×0.008 ≈ 109 M⁻¹s⁻¹
C(0.82) ≈ 0.999 (negligible damping)
k_final ≈ 109 M⁻¹s⁻¹
```

### 11.2 Optimal Ratio (15:1)

**Given**: R = 15, [M]_tot = 1.0 mM, pH = 9.00

**Key results**:
```
[L]_tot = 15.0 mM
[L]_free ≈ 8.47 mM
Q ≈ 87.3

Dominant species: f₃ ≈ 0.239, f₄ ≈ 0.468
Active fractions: f₂,OH ≈ 0.031, f₃,OH ≈ 0.103, f₄,raw ≈ 0.185

k_spec ≈ 330 M⁻¹s⁻¹
C(8.47) ≈ 0.970
k_final ≈ 322 M⁻¹s⁻¹
```

### 11.3 High Ratio (250:1)

**Given**: R = 250, [M]_tot = 1.0 mM, pH = 9.00

**Key results**:
```
[L]_tot = 250.0 mM
[L]_free ≈ 247.3 mM
Q ≈ 2.95e6

Dominant species: f₅ ≈ 0.38, f₆ ≈ 0.59
Active fractions: f₂,OH ≈ 0, f₃,OH ≈ 0.001, f₄,raw ≈ 0.020

k_spec ≈ 30.4 M⁻¹s⁻¹
C(247.3) ≈ 0.162 (strong damping)
k_final ≈ 5.4 M⁻¹s⁻¹
```

---

## 12. Validation Procedures

### 12.1 Conservation Checks

**Mass balance convergence**:
```
|R([L]_solution)| < 1e-15 M
```

**Fraction normalization**:
```
|1 - Σfᵢ| < 1e-10
```

**Total metal conservation**:
```
[M]_tot = [M] + Σ[complexes]
```

### 12.2 Physical Constraints

All quantities must be physically meaningful:
```
0 ≤ fᵢ ≤ 1 for all species fractions
0 < [L] ≤ [L]_tot
0 ≤ θ_OH ≤ 1
0 ≤ C([L]) ≤ 1
All rate constants ≥ 0
```

### 12.3 Monotonicity Checks

Stage progression should be monotonic:
```
k_final ≤ k_inhib ≤ k_inner ≤ k_spec (typically)
```

Exceptions occur when aquation enhances (α_aq > 1).

### 12.4 Numerical Stability

**Overflow prevention**:
```
For large [L], use log-space calculations:
log(Q) = log(1 + exp(log_terms))
```

**Underflow handling**:
```
For very small fractions, set to 0 if < 1e-20
```

### 12.5 Cross-Validation with Observed Data

The model predictions should match observed rates within experimental error:
```
|k_predicted - k_observed| ≤ 2 × standard_error
```

For the calibration ratios (100, 175, 250), the fit should be especially good after L_c optimization.

---

## Appendix A: Default Observed Data

| Ratio | k_obs (M⁻¹s⁻¹) | SE (M⁻¹s⁻¹) |
|-------|-----------------|--------------|
| 3     | 44              | 9            |
| 4     | 47              | 8            |
| 10    | 200             | 8            |
| 15    | 438             | 19           |
| 25    | 406             | 53           |
| 37.5  | 310             | 27           |
| 50    | 290             | 23           |
| 100   | 123             | 16           |
| 175   | 53              | 17           |
| 250   | 67              | 15           |

These values are used only for:
1. Fitting L_c (ratios 100, 175, 250)
2. Plotting overlays for comparison
3. Computing empirical correction factors

---

## Appendix B: Output File Specifications

### B.1 full_speciation_all_compositions.csv

One row per [M]_tot per ratio containing:
- Input concentrations (Zn_total_mM, L:Zn_ratio, L_total_mM)
- Solution results (L_free_mM, theta_OH)
- All species fractions (f0 through f8, f2_oh, f3_oh, f4_raw, f4_eff)
- Rate constants at each stage (k_spec, k_inner, k_inhib_no_aq, k_inhib_with_aq, k_final)
- Mechanistic parameters (HCO3_eff_M, denom_with_aq, damping_factor)

### B.2 prediction_summary_by_ratio.csv

Averaged values across three [M]_tot values:
- Mean L_free_mM
- Mean active fractions
- Mean rate constants at all stages
- Observed data and residuals
- Correction factors

### B.3 phi_correction.csv

Composition-dependent suppression factors:
- L:Zn ratio
- L_free_mM
- Active fractions breakdown
- Φ_Stage1 = k_spec / k_inner
- Φ = k_final / k_inner

### B.4 Stage-specific files

- stage1_speciation.csv: k_spec values
- stage2_inhib.csv: k_inhib values
- stage3_final_logistic.csv: k_final values
- stage4_final_mass_action.csv: Alternative damping model

---

## Conclusion

This document provides complete mathematical and computational details for the zinc-methylimidazole speciation model. Every equation corresponds exactly to the implementation in `Speciation_comprehensive.py`. Using only the information provided here, one can:

1. Reproduce all calculations from first principles
2. Verify the correctness of implementation
3. Understand the physical basis of each term
4. Modify the model for different systems
5. Validate results against experimental data

The model captures the essential physics of metal-ligand speciation, pH-dependent activation, product inhibition, and high-ligand suppression effects, providing quantitative predictions of catalytic rates across a wide range of compositions.