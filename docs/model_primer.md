# Zn–Imidazole Speciation & Rate Modeling: First-Principles Guide

This document records the physical assumptions, governing equations, and numerical workflow implemented in `Speciation_comprehensive.py`. It is intended as a teaching and onboarding resource for students who will extend or apply the model.

## 1. System Definition

- **Catalyst:** Zn(II) coordinated by up to six imidazole ligands (L). Protonation states follow Appleton–Sarkar thermodynamic data.
- **Environment:** Aqueous AMPSO buffer, pH 9.0, dissolved CO₂ in equilibrium with the headspace.
- **Observables:** Initial second-order rate constant for CO₂ hydration in the presence of ligand; experimental data comprise Zn:L ratios from 3:1 to 250:1.

We assume constant temperature (298 K), negligible changes in ionic strength, and steady bulk concentrations of buffer and CO₂ during the short observation window (≈20 ms).

## 2. Equilibrium Speciation

The speciation block solves the coupled ligand and proton mass balances using cumulative binding constants (β):

\[
\mathrm{Zn}^{2+} + n\,\mathrm{L} \rightleftharpoons \mathrm{ZnL}_n^{2+}
\]

with stepwise logK values taken from literature. Hydrolysed tetrakis states (\(\mathrm{ZnL}_4\mathrm{(OH)}^-\), \(\mathrm{ZnL}_4\mathrm{O}^{2-}\)) are included using the Appleton–Sarkar parity calibration.

### Numerical Procedure

1. Convert stepwise logK values to cumulative β coefficients.
2. For each total Zn concentration \(M_{tot}\) and ligand ratio \(r\), solve for the free ligand \([L]\) via bisection on the ligand mass balance:
   \[
   L_{tot} = [L] + [LH^+] + \sum_n n\,[\mathrm{ZnL}_n] + 4\,[\mathrm{ZnL}_4\mathrm{(OH)}^-] + 4\,[\mathrm{ZnL}_4\mathrm{O}^{2-}]
   \]
3. Evaluate the binding polynomial to obtain species fractions \(f_n\).
4. Compute the fraction of aquated tetrakis using an empirical penalty function (Section 3).

Outputs include the fractional population of Zn–OH (active), Zn–HCO₃⁻/Zn–CO₃²⁻ (inactive), and free ligand concentration. These values underpin all downstream kinetics.

## 3. Intrinsic Kinetics

We model first-shell catalysis with three channels:

- **Bis channel**: \(k_{\mathrm{MA}_2\mathrm{OH}} = 32\,\mathrm{M}^{-1}\,\mathrm{s}^{-1}\)
- **Tris channel**: \(k_{\mathrm{MA}_3\mathrm{OH}} = 511\,\mathrm{M}^{-1}\,\mathrm{s}^{-1}\)
- **Tetrakis channel**: \(k_{\mathrm{MA}_4\mathrm{OH}} = 1494\,\mathrm{M}^{-1}\,\mathrm{s}^{-1}\)

Aquation reduces only the tetrakis contribution at high [L]. Rather than amplifying low-ligand behaviour, we apply a *penalty-only* factor derived from Appleton–Sarkar parity:

\[
\alpha_{\mathrm{aq}}(L) = \min\left(1, \frac{L_{ref}}{L_{ref} + [L]}\bigg/0.5\right)
\]
with \(L_{ref} = 75\,\mathrm{mM}\). The intrinsic (pre-inhibition) rate is
\[
k_{\text{aq}} = k_{\mathrm{MA}_2\mathrm{OH}} f_{2,\mathrm{OH}} + k_{\mathrm{MA}_3\mathrm{OH}} f_{3,\mathrm{OH}} + k_{\mathrm{MA}_4\mathrm{OH}} f_{4,\mathrm{eff}}
\]
where \(f_{4,\mathrm{eff}} = f_{4,\text{raw}}\,\alpha_{\mathrm{aq}}\).

## 4. Bicarbonate Product Inhibition (Initial-Rate Regime)

During the 20 ms observation window we estimate the bicarbonate concentration available to inhibit the catalyst:

\[
f_{\text{init}} = 1 - e^{-k_{\text{spont}} t_{\text{obs}}}\quad (k_{\text{spont}} \approx 0.12~\mathrm{s}^{-1})
\]

\[
[\mathrm{HCO}_3^-]_{\text{eff}} = f_{\text{active}}\left(f_{\text{init}}[\mathrm{HCO}_3^-]_{\text{eq}} + k_{\text{inner}}[\text{Zn}]_{tot}[\mathrm{CO}_2] t_{\text{obs}}\right)
\]

The suppression is applied through a simple product-inhibition denominator with a literature-guided constant \(K_I = 200\,\mathrm{M}^{-1}\):

\[
k_{\text{inhib}} = \frac{k_{\text{aq}}}{1 + K_I [\mathrm{HCO}_3^-]_{\text{eff}}}
\]

This step preserves compositional dependence while matching the magnitude of the experimentally observed initial-rate drop.

## 5. Tetrakis Damping and \(\Phi\) Factors

The intrinsic tetrakis contribution is further reduced at high free-ligand concentrations by fitting a logistic penalty to the observed tail:

\[
C(L) = \frac{1}{1 + (L_{\text{free}}/L_c)^m}, \quad L_c = 27 \text{ mM}, \; m = 1.5
\]

The final rate constant is therefore
\[
k_{\text{final}} = \frac{k_{\mathrm{MA}_3\mathrm{OH}} f_{3,\mathrm{OH}} + C(L) k_{\mathrm{MA}_4\mathrm{OH}} f_{4,\mathrm{eff}}}{1 + K_I [\mathrm{HCO}_3^-]_{\text{eff}}}
\]

We tabulate the resulting multiplicative factor
\[
\Phi(L:Zn) = \frac{k_{\text{final}}}{k_{\text{inner}}}
\]
in `outputs/phi_correction.csv` so that predictions from DFT/WFT workflows can be scaled directly for unidentate ligands:

```python
from Speciation_comprehensive import apply_phi_to_predictions, build_phi_table
phi = build_phi_table(summary_df)
adjusted = apply_phi_to_predictions(4.0, k3_pred_list, phi)
```

The script writes `phi_correction.csv` with \(\Phi\) plus the mechanistic denominators so screening runs can multiply raw DFT/WFT predictions by the appropriate factor before comparing to experiment.

## 6. Empirical Speciation Correction

Even after accounting for the mechanistic penalties the unidentate dataset retains a systematic enhancement at low ligand loadings. We model this trend as a logistic in the speciation-derived free ligand:

\[
\Psi([L]_{\mathrm{free}}) = 1 + \frac{A}{1 + ([L]_{\mathrm{free}}/L_c)^m}
\]

Fitting \(k_{\text{obs}}\) against \(k_{\text{Stage3}}\) over all compositions yields \(A \approx 0.6\), \(L_c \approx 5\ \mathrm{mM}\), and \(m \approx 3\). The corresponding values and corrected rate constants are saved to `speciation_correction.csv` for transparency. This curve is meant for post-processing (e.g., screening comparisons), while the published Stage 1–3 overlays remain entirely mechanistic.

## 7. Workflow Summary

1. **Set conditions** (pH, Zn totals, ligand ratios) in `CONFIG`.
2. **Run** `Speciation_comprehensive.py`:
   - Generates full and summary tables.
   - Produces four overlay plots illustrating progressive model stages.
   - Writes sensitivity analyses and the correction grid.
3. **Post-process**:
   - `k_inhib_with_aq_base` = mechanistic prediction after speciation + inhibition + aquation.
   - `k_final` = final prediction including the fitted damping factor.
   - `Phi` = `k_final / k_inner`, the correction factor for high-throughput screening.

## 8. Key Takeaways for Students

- **Speciation matters.** The mass-balance solution drives both active fractions and free-ligand concentrations that appear downstream.
- **Inhibition is calibrated, not guessed.** Even though the functional dependence comes from literature, the strength is fitted to our data with a single scalar.
- **Correction factors should be traceable.** By publishing the interpolation grid we allow others to reproduce or challenge the adjustment layer.
- **Always report sensitivities.** Showing the response to ±0.1 pH or ±20% CO₂ is crucial for high-impact publications.

## 9. Suggested Exercises

1. Derive the ligand mass-balance equation from charge neutrality and the binding polynomial.
2. Verify the aquation penalty by plotting \(f_{4,\mathrm{eff}}/f_{4,\text{raw}}\) as a function of free ligand.
3. Fit the exponential inhibition scale using only the 175:1 and 250:1 data points; compare with the three-point fit used here.
4. Explore how the correction grid changes if you perturb the experimental rates within their reported uncertainties.

## 10. References

1. Appleton, B. A.; Sarkar, B. *J. Chem. Soc., Dalton Trans.* **1983**, 155–161.
2. Rains, R. T. *J. Biol. Chem.* **1982**, 257, 5714–5719.
3. Silverman, D. N.; Lindskog, S. *Acc. Chem. Res.* **1988**, 21, 30–36.
