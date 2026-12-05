"""Compare included and excluded imaging-matched participants."""

import pandas as pd
import numpy as np
from scipy import stats
from pathlib import Path

home = Path.home()
root = Path(__file__).resolve().parents[1]

qc = pd.read_csv(
    home / "cyberneuro/abide2_audit/motion_qc/fd_summary_table.tsv",
    sep="\t"
)

final = pd.read_csv(
    root / "results/analysis_dataset_preliminary.csv"
)

p = home / "cyberneuro/ABIDEII_project/phenotypic"
pheno = pd.read_csv(next(p.glob("*Phenotypic*.csv")))

pheno = pheno.dropna(subset=["SUB_ID"]).copy()
pheno["participant_id"] = pheno["SUB_ID"].astype(int)

cols = ["participant_id", "AGE_AT_SCAN", "SEX", "SRS_MOTIVATION_T"]

df = qc[["participant_id", "site"]].merge(
    pheno[cols], on="participant_id", how="left",
    validate="one_to_one"
)

df["included"] = df["participant_id"].isin(final["participant_id"])

inc = df[df["included"]]
exc = df[~df["included"]]

assert len(df) == 171
assert len(inc) == 119
assert len(exc) == 52

print("Included:", len(inc))
print("Excluded:", len(exc))
print("Missing values:\n", df.isna().sum())

# Continuous variables: Welch's t-tests and Cohen's d
for var in ["AGE_AT_SCAN", "SRS_MOTIVATION_T"]:
    a = inc[var].dropna()
    b = exc[var].dropna()
    result = stats.ttest_ind(a, b, equal_var=False)

    pooled_sd = np.sqrt(
        ((len(a)-1)*a.var() + (len(b)-1)*b.var())
        / (len(a)+len(b)-2)
    )
    d = (a.mean()-b.mean()) / pooled_sd

    print(f"\n{var}")
    print(f"Included: {a.mean():.2f} ({a.std():.2f})")
    print(f"Excluded: {b.mean():.2f} ({b.std():.2f})")
    print(f"t = {result.statistic:.4f}")
    print(f"df = {result.df:.2f}")
    print(f"p = {result.pvalue:.6f}")
    print(f"Cohen's d = {d:.4f}")

# Sex: Fisher's exact test
sex = pd.crosstab(df["SEX"], df["included"])
odds, p = stats.fisher_exact(sex)

print("\nSEX")
print(sex)
print("Column percentages:")
print((sex / sex.sum() * 100).round(2))
print(f"Odds ratio = {odds:.4f}")
print(f"Fisher's p = {p:.6f}")

# Site: chi-square test and Cramer's V
site = pd.crosstab(df["site"], df["included"])
chi2, p, dof, expected = stats.chi2_contingency(site)

v = np.sqrt(chi2 / (site.values.sum() * min(
    site.shape[0]-1, site.shape[1]-1
)))

print("\nSITE")
print(site)
print(f"Chi-square = {chi2:.4f}")
print(f"df = {dof}")
print(f"p = {p:.8f}")
print(f"Cramer's V = {v:.4f}")
print("Expected cell counts:")
print(pd.DataFrame(expected, index=site.index,
                   columns=site.columns).round(2))
