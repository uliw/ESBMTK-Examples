# Understanding the differences to the original model results

The steady-state depths in the ESBMTK implementation ($z_\mathrm{sat} \approx 3757\text{ m}$ vs. $3715\text{ m}$, and $z_\mathrm{cc} \approx 4812\text{ m}$ vs. $4750\text{ m}$) show minor differences from the values reported in Boudreau et al. (2010), despite nearly identical carbonate ion concentrations. This discrepancy is explained by the logarithmic sensitivity of the depth formulas to small differences in deep-box carbonate chemistry and calcium concentrations.

## 1. High Sensitivity of the Logarithmic Depth Formula

In Boudreau et al. (2010), the depths $z_\mathrm{sat}$ and $z_\mathrm{cc}$ are computed using equations (2) and (3):

$$z_\mathrm{sat} = z_\mathrm{sat0} \ln\left( \frac{[\mathrm{Ca}^{2+}][\mathrm{CO}_3^{2-}]_D}{K_{\mathrm{sp}0}'} \right)$$

$$z_\mathrm{cc} = z_\mathrm{sat0} \ln\left( \frac{B [\mathrm{Ca}^{2+}]}{K_{\mathrm{sp}0}' A_D k_c} + \frac{[\mathrm{Ca}^{2+}][\mathrm{CO}_3^{2-}]_D}{K_{\mathrm{sp}0}'} \right)$$

where $z_\mathrm{sat0} = 5078\text{ m}$.

Differentiating with respect to $[\mathrm{CO}_3^{2-}]$ illustrates the extreme sensitivity to carbonate ion concentration:

$$\Delta z \approx z_\mathrm{sat0} \cdot \frac{\Delta [\mathrm{CO}_3^{2-}]}{[\mathrm{CO}_3^{2-}]}$$

At $[\mathrm{CO}_3^{2-}] \approx 86\ \mu\mathrm{mol/kg}$:

$$\frac{\partial z_\mathrm{sat}}{\partial [\mathrm{CO}_3^{2-}]} \approx \frac{5078\text{ m}}{86\ \mu\mathrm{mol/kg}} \approx 59\text{ m per } \mu\mathrm{mol/kg}$$

A seemingly negligible shift of just $1.0\ \mu\mathrm{mol/kg}$ in $[\mathrm{CO}_3^{2-}]$ shifts both horizons by approximately $60\text{ m}$.

## 2. Specific Sources of Discrepancy

### Simulated vs. Tabulated $[\mathrm{CO}_3^{2-}]$
- **Boudreau et al. Table 3**: reports $[\mathrm{CO}_3^{2-}]_D = 86\ \mu\mathrm{mol/kg}$ (which is rounded in print).
- **ESBMTK steady state**: yields $[\mathrm{CO}_3^{2-}]_D \approx 87.42\ \mu\mathrm{mol/kg}$ (from steady-state $\mathrm{DIC} = 2295\ \mu\mathrm{mol/kg}$ and $\mathrm{TA} = 2404\ \mu\mathrm{mol/kg}$, compared to the preset initial conditions of $2291$ and $2399\ \mu\mathrm{mol/kg}$).
- That $+1.42\ \mu\mathrm{mol/kg}$ difference alone accounts for:
  $$\Delta z \approx 5078 \times \ln\left(\frac{87.42}{86.0}\right) \approx +83\text{ m}$$

### Calcium Concentration $[\mathrm{Ca}^{2+}]$
- Boudreau et al. Table 2 specifies a constant $[\mathrm{Ca}^{2+}] = 0.01030\text{ mol/kg}$ ($10.30\text{ mmol/kg}$).
- ESBMTK determines $[\mathrm{Ca}^{2+}]$ via `pyco2sys` / standard seawater formulations based on salinity ($S = 35$), which evaluates to $[\mathrm{Ca}^{2+}] \approx 0.010282\text{ mol/kg}$ ($10.282\text{ mmol/kg}$).

### Internal Consistency of the Paper's Tabulated Values
- If one evaluates equation (2) directly with Boudreau's Table 2 and Table 3 parameters ($[\mathrm{Ca}^{2+}] = 0.0103\text{ mol/kg}$, $[\mathrm{CO}_3^{2-}] = 86\ \mu\mathrm{mol/kg}$, $K_{\mathrm{sp}0}' = 4.29 \times 10^{-7}\text{ mol}^2/\text{kg}^2$):
  $$z_\mathrm{sat} = 5078 \times \ln\left(\frac{0.0103 \times 86.0 \times 10^{-6}}{4.29 \times 10^{-7}}\right) \approx 3682\text{ m}$$
  Yet Table 3 lists $z_\mathrm{sat} = 3715\text{ m}$.
- To obtain exactly $z_\mathrm{sat} = 3715\text{ m}$, the unrounded carbonate concentration would need to be $86.57\ \mu\mathrm{mol/kg}$.
- Evaluating equation (3) with that concentration yields $z_\mathrm{cc} \approx 4780\text{ m}$ (whereas the paper adopted $4750\text{ m}$ based on global data from Broecker and Takahashi).

## Summary
Because $z_\mathrm{sat0}$ is large ($5078\text{ m}$), sub-$\mu\mathrm{mol/kg}$ differences arising from rounding in published tables, minor equilibrium solver differences (e.g., dissociation constants and minor buffer species), and slight variations in $[\mathrm{Ca}^{2+}]$ translate directly into shifts of $50\text{–}60\text{ m}$ in $z_\mathrm{sat}$ and $z_\mathrm{cc}$.
