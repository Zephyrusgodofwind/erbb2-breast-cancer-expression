"""Describe the analysed patients and examine what the binary CNA contrast hides.

Run after 06_validation.R. Write only aggregate clinical summaries. The joint
bootstrap resamples patients, preserving the pairing of the two survival scores.
"""
import hashlib
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

RAW = Path(os.environ.get("BRCA_DATA_DIR", "data/raw"))
TABLES = Path("results/tables")
STAGES = {"I": 1, "II": 2, "III": 3, "IV": 4}


def read(name):
    return pd.read_table(TABLES / f"{name}.tsv")


def save(records, name):
    pd.DataFrame(records).to_csv(TABLES / f"{name}.tsv", sep="\t", index=False,
                                 na_rep="NA", float_format="%.12g")


def matched(cohort, values):
    """Use the same sample-to-patient bridge as the original portal import."""
    folder = RAW / cohort.lower()
    sample = pd.read_table(folder / "data_clinical_sample.txt", comment="#", dtype=str)
    patient = pd.read_table(folder / "data_clinical_patient.txt", comment="#", dtype=str)
    data = values.loc[values.cohort == cohort].copy()
    data = data.merge(sample, on="SAMPLE_ID", validate="1:1", how="left")
    data = data.merge(patient, on="PATIENT_ID", validate="1:1", how="left", indicator=True)
    if not (data._merge.eq("both").all() and data.SAMPLE_TYPE.eq("Primary").all()
            and data.PATIENT_ID.is_unique and data.SEX.notna().all()):
        raise ValueError(f"{cohort}: incomplete or non-unique clinical mapping")
    if cohort == "TCGA":
        data["age"] = pd.to_numeric(data.AGE, errors="coerce")
        # Strip the substage, but do not assign stage X or absent records to I.
        roman = data.AJCC_PATHOLOGIC_TUMOR_STAGE.str.extract(
            r"^STAGE (IV|III|II|I)[ABC]?$", expand=False)
        data["stage"] = roman.map(STAGES)
        pca = read("pca_scores").set_index("SAMPLE_ID").loc[data.SAMPLE_ID]
        if not np.array_equal(pca.subtype.fillna("?"), data.SUBTYPE.fillna("?")):
            raise ValueError("TCGA subtypes differ from the discovery analysis")
        data["category"] = data.SUBTYPE
    else:
        data["age"] = pd.to_numeric(data.AGE_AT_DIAGNOSIS, errors="coerce")
        data["stage"] = pd.to_numeric(data.TUMOR_STAGE, errors="coerce")
        data["category"] = pd.to_numeric(data.GRADE, errors="coerce")
    return data


def characteristics(cohort, data):
    for group in ("all", "nonpositive", "positive"):
        part = data if group == "all" else data[data.group == group]
        ages = part.age.dropna()
        row = dict(cohort=cohort, group=group, n=len(part), age_n=len(ages),
                   age_median=ages.median(), age_q1=ages.quantile(.25),
                   age_q3=ages.quantile(.75), female=part.SEX.eq("Female").sum(),
                   male=part.SEX.eq("Male").sum(), stage_unknown=part.stage.isna().sum(),
                   grade_unknown=part.GRADE.isna().sum())
        for stage in range(5):
            row[f"stage_{stage}"] = part.stage.eq(stage).sum()
        for grade in (1, 2, 3):
            row[f"grade_{grade}"] = pd.to_numeric(part.GRADE, errors="coerce").eq(grade).sum()
        yield row


def linear_contrast(data, feature, adjust):
    """OLS group difference with a nominal t interval on identical complete cases."""
    columns = [np.ones(len(data)), data.exposed.to_numpy(float)]
    if adjust:
        columns.extend(pd.get_dummies(data.category, drop_first=True, dtype=float).to_numpy().T)
    X = np.column_stack(columns)
    y = data[feature].to_numpy(float)
    beta, _, rank, _ = np.linalg.lstsq(X, y, rcond=None)
    if rank != X.shape[1]:
        raise ValueError("Rank-deficient design")
    residual = y - X @ beta
    df = len(y) - rank
    variance = (residual @ residual) / df
    half = stats.t.ppf(.975, df) * np.sqrt(variance * np.linalg.inv(X.T @ X)[1, 1])
    return beta[1], beta[1] - half, beta[1] + half


def evaluate(cohort, data, levels, contrasts, adjusted, composition):
    for level, block in data.groupby("cna"):
        for category, count in block.category.value_counts(dropna=False).items():
            composition.append(dict(cohort=cohort, cna=level, variable=(
                "subtype" if cohort == "TCGA" else "grade"), category=category, n=count))
        for feature in ["ERBB2", "GRB7", "E2F"]:
            x = block[feature].dropna()
            half = stats.t.ppf(.975, len(x)-1) * stats.sem(x)
            levels.append(dict(cohort=cohort, feature=feature, cna=level, n=len(x),
                               mean=x.mean(), lower=x.mean()-half, upper=x.mean()+half))
    # Compare the levels within each side of the assignment threshold.
    for feature in ["ERBB2", "GRB7", "E2F"]:
        for first, second in [(2, 1), (-1, 0)]:
            a = data.loc[data.cna == first, feature].dropna()
            b = data.loc[data.cna == second, feature].dropna()
            result = stats.ttest_ind(a, b, equal_var=False)
            low, high = result.confidence_interval()
            contrasts.append(dict(cohort=cohort, feature=feature, contrast=f"{first} vs {second}",
                                  n_a=len(a), n_b=len(b), difference=a.mean()-b.mean(),
                                  lower=low, upper=high, p=result.pvalue))
    # These are descriptive conditional associations. Subtype and grade can
    # themselves reflect proliferation and cannot be treated as causal controls.
    complete = data.dropna(subset=["category", "ERBB2", "GRB7", "E2F"])
    for label, selection, exposed in [
        (">0 vs <=0", complete, complete.cna > 0),
        ("-1 vs 0", complete[complete.cna <= 0], complete.cna == -1)
    ]:
        sub = selection.assign(exposed=exposed)
        for feature in ["ERBB2", "GRB7", "E2F"]:
            crude = linear_contrast(sub, feature, False)[0]
            beta, lo, hi = linear_contrast(sub, feature, True)
            adjusted.append(dict(cohort=cohort, contrast=label, feature=feature, n=len(sub),
                                 variable="subtype" if cohort == "TCGA" else "grade",
                                 unadjusted=crude, adjusted=beta, lower=lo, upper=hi))


def paired_concordance(tcga, draws=5000, seed=41040):
    """Compare the fixed gene score with ordinal stage on the same held-out cases."""
    scores = read("heldout_scores")
    test = scores.merge(tcga, on="SAMPLE_ID", validate="1:1", how="left")
    if not (np.allclose(test.months, test.OS_MONTHS.astype(float))
            and np.array_equal(test.event, test.OS_STATUS.eq("1:DECEASED").astype(int))):
        raise ValueError("Follow-up differs from the original held-out set")
    test = test.dropna(subset=["stage"])
    time = test.months.to_numpy()
    death = test.event.to_numpy(bool)
    # A death and a censoring at the same time are comparable, two deaths
    # at the same time are not. A tied prediction contributes half a pair.
    i, j = np.where(death[:, None] & ((time[:, None] < time) |
                                     ((time[:, None] == time) & ~death)))
    scores = test[["risk", "stage"]].to_numpy()
    credit = (scores[i] > scores[j]).astype(float) + .5 * (scores[i] == scores[j])
    point = credit.mean(axis=0)
    rng = np.random.default_rng(seed)
    n = len(test)
    out = []
    for start in range(0, draws, 100):
        counts = rng.multinomial(n, np.full(n, 1/n), size=min(100, draws-start))
        weights = counts[:, i] * counts[:, j]
        usable = weights[weights.sum(axis=1) > 0]
        out.append((usable @ credit) / usable.sum(axis=1, keepdims=True))
    values = np.vstack(out)
    for name, estimate, sample in [
        ("gene_score", point[0], values[:, 0]), ("stage", point[1], values[:, 1]),
        ("gene_minus_stage", point[0]-point[1], values[:, 0]-values[:, 1])
    ]:
        lo, hi = np.quantile(sample, [.025, .975])
        yield dict(measure=name, n=n, deaths=int(death.sum()), comparable_pairs=len(i),
                   estimate=estimate, lower=lo, upper=hi, replicates=len(sample), seed=seed)


def main():
    # Check the four clinical inputs even if this stage is run independently.
    for row in pd.read_table("config/clinical_checksums.tsv").itertuples():
        with (RAW / row.file).open("rb") as handle:
            if hashlib.file_digest(handle, "sha256").hexdigest() != row.sha256:
                raise ValueError(f"{row.file}: clinical file differs from the archived release")
    data = read("validation_values")
    profile, levels, contrasts, adjusted, composition = [], [], [], [], []
    for cohort in ["TCGA", "METABRIC"]:
        joined = matched(cohort, data)
        profile.extend(characteristics(cohort, joined))
        evaluate(cohort, joined, levels, contrasts, adjusted, composition)
        if cohort == "TCGA":
            save(list(paired_concordance(joined)), "stage_comparison")
        else:
            # The supplied HER2 annotation is descriptive. It is not a
            # substitute for the ERBB2 copy-number definition used above.
            counts = joined.groupby(["cna", "HER2_STATUS"], dropna=False).size()
            save(counts.rename("n").reset_index(), "metabric_her2_by_cna")
    check = pd.DataFrame(adjusted)
    original = read("tcga_subtype_sensitivity").set_index("feature")
    sub = check[(check.cohort == "TCGA") & (check.contrast == ">0 vs <=0")].set_index("feature")
    np.testing.assert_allclose(sub.adjusted, original.loc[sub.index, "effect"], atol=1e-8)
    save(profile, "clinical_profile")
    save(levels, "copy_number_means")
    save(contrasts, "within_group_contrasts")
    save(adjusted, "case_mix_sensitivity")
    save(composition, "case_mix_by_cna")


if __name__ == "__main__":
    main()
