"""Sensitivity analysis excluding OHSU participants."""

import pandas as pd
import statsmodels.formula.api as smf

df = pd.read_csv("results/analysis_dataset_preliminary.csv")

formula = (
    "SRS_MOTIVATION_T ~ FC_NAc_rACC + FC_AI_a24pr "
    "+ AGE_AT_SCAN + C(SEX) + DCAN_retained_mean_FD + C(site)"
)

baseline = (
    "SRS_MOTIVATION_T ~ AGE_AT_SCAN + C(SEX) "
    "+ DCAN_retained_mean_FD + C(site)"
)

for label, subset in [
    ("Original sample", df),
    ("OHSU excluded", df[df["site"] != "OHSU"])
]:
    full = smf.ols(formula, data=subset).fit()
    base = smf.ols(baseline, data=subset).fit()
    f_stat, p_joint, df_diff = full.compare_f_test(base)

    print(f"\n=== {label} ===")
    print(f"N: {int(full.nobs)}")
    print("Site counts:")
    print(subset["site"].value_counts())
    print(f"R-squared: {full.rsquared:.4f}")
    print(f"Adjusted R-squared: {full.rsquared_adj:.4f}")
    print(f"Baseline R-squared: {base.rsquared:.4f}")

    for variable in ["FC_NAc_rACC", "FC_AI_a24pr"]:
        lo, hi = full.conf_int().loc[variable]
        print(f"\n{variable}")
        print(f"b = {full.params[variable]:.4f}")
        print(f"SE = {full.bse[variable]:.4f}")
        print(f"t = {full.tvalues[variable]:.4f}")
        print(f"p = {full.pvalues[variable]:.4f}")
        print(f"95% CI: [{lo:.4f}, {hi:.4f}]")

    print(f"\nChange in R-squared: {full.rsquared - base.rsquared:.4f}")
    print(f"Joint FC F({int(df_diff)}, {int(full.df_resid)}) = {f_stat:.4f}")
    print(f"Joint FC p = {p_joint:.4f}")

    print("\nFull regression summary:")
    print(full.summary())
