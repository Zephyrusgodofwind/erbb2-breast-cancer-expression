"""Offline consistency checks for the archived analysis and its figures.

This verifies the reported outputs without downloading patient records or
refitting the R models. Run from the repository root with Python 3.12.
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

TABLES = Path("results/tables")


def read(name, key=None):
    data = pd.read_table(TABLES / f"{name}.tsv")
    if key is not None:
        if data.duplicated(key).any() or data[key].isna().to_numpy().any():
            raise ValueError(f"{name}: missing or repeated key {key}")
    return data


def close(actual, expected):
    np.testing.assert_allclose(actual, expected, rtol=2e-6, atol=1e-10)


def check_cohorts():
    profile = read("clinical_profile", ["cohort", "group"])
    values = read("validation_values", ["cohort", "SAMPLE_ID"])
    flow = read("cohort_flow", ["cohort", "step"]).set_index(["cohort", "step"]).n
    for cohort, total in [("TCGA", 1067), ("METABRIC", 1980)]:
        d = values[values.cohort == cohort]
        counts = read(cohort.lower() + "_cna_counts", "cna").set_index("cna").n
        close(d.cna.value_counts().reindex(counts.index, fill_value=0), counts)
        close([len(d), flow[cohort.lower(), "analysis patients"]], [total, total])
        np.testing.assert_array_equal(d.cna.gt(0), d.group.eq("positive"))
        for r in profile[profile.cohort == cohort].itertuples():
            n = len(d) if r.group == "all" else d.group.eq(r.group).sum()
            close([r.n, r.female + r.male, r.grade_1 + r.grade_2 + r.grade_3 + r.grade_unknown,
                   r.stage_0 + r.stage_1 + r.stage_2 + r.stage_3 + r.stage_4 + r.stage_unknown],
                  [n] * 4)
    tcga = values[values.cohort == "TCGA"].set_index("SAMPLE_ID")
    pc = read("pca_scores", "SAMPLE_ID").set_index("SAMPLE_ID")
    if not tcga.index.str[:12].is_unique or set(tcga.index) != set(pc.index):
        raise ValueError("Repeated TCGA patients or inconsistent PCA IDs")
    close(tcga.cna, pc.loc[tcga.index, "cna"])
    met = read("metabric_her2_by_cna", ["cna", "HER2_STATUS"])
    met_calls = values.loc[values.cohort == "METABRIC", "cna"].value_counts().sort_index()
    close(met.groupby("cna").n.sum().reindex(met_calls.index), met_calls)
    mix = read("case_mix_by_cna")
    for (name, level), group in mix.groupby(["cohort", "cna"]):
        close(group.n.sum(), ((values.cohort == name) & (values.cna == level)).sum())
    annotated = pc.dropna(subset=["subtype"])
    for r in read("pca_case_mix", ["PC", "variable"]).itertuples():
        scores = annotated[r.PC]
        group_mean = annotated.groupby(r.variable)[r.PC].transform("mean")
        close(r.r2, group_mean.var() / scores.var())
    heat = read("heatmap_vst", "gene").set_index("gene")
    order = read("heatmap_sample_order", "SAMPLE_ID")
    if set(heat.columns) != set(pc.index) or set(order.SAMPLE_ID) != set(pc.index):
        raise ValueError("Heatmap and PCA samples differ")
    for g in ["ERBB2", "GRB7"]:
        close(heat.loc[g, tcga.index], tcga[g])
    audit = TABLES / "symbol_audit.tsv"
    if audit.exists():
        a = read("symbol_audit", "source")
        close(a.input_rows, a.unnamed_rows + a.excluded_rows_for_repeated_symbols + a.unique_named_rows)
    print("Cohorts, copy-number groups, unique IDs and heatmap alignment verified.")
    return values


def check_expression():
    de = read("tcga_differential_expression", "gene")
    eligible = de.dropna(subset=["padj"])
    close(stats.false_discovery_control(eligible.pvalue), eligible.padj)
    sig = eligible[eligible.padj < .05]
    large = sig[sig.log2FoldChange.abs() >= 1]
    close([len(de), len(eligible), len(sig), len(large)], [15231, 13325, 7003, 107])
    for key, absolute in [("signed", False), ("absolute", True)]:
        ranked = sig.assign(size=sig.log2FoldChange.abs() if absolute else sig.log2FoldChange)
        top = ranked.sort_values(["size", "padj", "gene"], ascending=[False, True, True]).head(10)
        np.testing.assert_array_equal(top.gene, read(f"top10_{key}_log2fc", "gene").gene)
    portal = read("portal_sensitivity_genes", "gene").set_index("gene")
    if set(portal.index) != set(de.gene):
        raise ValueError("RSEM and STAR gene sets differ")
    close(stats.spearmanr(portal.log2FoldChange, portal.portal_log2_difference).statistic,
          read("portal_sensitivity_summary").rho.iloc[0])
    for name, selected in [("hallmark_all_significant", sig), ("hallmark_overrepresentation", large)]:
        tab = read(name, ["term", "direction"])
        close(tab.background, np.full(len(tab), len(eligible)))
        raw = stats.hypergeom.sf(tab.overlap - 1, tab.background, tab.set_size, tab.n_hits)
        close(stats.false_discovery_control(raw), tab.q)
        for row in tab.itertuples():
            hits = set(selected.loc[(selected.log2FoldChange > 0) == (row.direction == "up"), "gene"])
            genes = set(row.genes.split(",")) if pd.notna(row.genes) else set()
            if len(hits) != row.n_hits or len(genes) != row.overlap or not genes <= hits:
                raise ValueError(f"Inconsistent overlap in {row.term} ({row.direction})")
    print("DE gene rankings, portal comparison and both Hallmark analyses verified.")


def check_validation(values):
    close(len(read("validated_e2f_genes", "gene")), 182)
    tests = read("validation_tests", ["cohort", "feature"])
    for cohort, part in values.groupby("cohort"):
        pvalues = []
        subset = tests[tests.cohort == cohort]
        for r in subset.itertuples():
            a = part.loc[part.cna > 0, r.feature].dropna()
            b = part.loc[part.cna <= 0, r.feature].dropna()
            tt = stats.ttest_ind(a, b, equal_var=False)
            close([len(a), len(b), a.mean() - b.mean(), *tt.confidence_interval()],
                  [r.n_positive, r.n_nonpositive, r.difference, r.lower, r.upper])
            pvalues.append(tt.pvalue)
        order = np.argsort(pvalues)
        corrected = np.maximum.accumulate(np.sort(pvalues) * np.arange(len(order), 0, -1))
        close(np.log(np.minimum(1, corrected)), np.log(subset.p_holm.to_numpy()[order]))
    for row in read("copy_number_means", ["cohort", "cna", "feature"]).itertuples():
        x = values.loc[(values.cohort == row.cohort) & (values.cna == row.cna), row.feature]
        close([len(x), x.mean()], [row.n, row.mean])
    print("All six cohort-specific expression tests, Holm corrections and four-level means verified.")


def check_survival():
    split = read("survival_split", "SAMPLE_ID")
    scores = read("heldout_scores", "SAMPLE_ID")
    train = split[split.subset == "train"]
    test = split[split.subset == "test"]
    if not split.SAMPLE_ID.str[:12].is_unique or set(scores.SAMPLE_ID) != set(test.SAMPLE_ID):
        raise ValueError("Patient overlap or incorrect held-out IDs")
    close(np.sort(train.fold.unique()), np.arange(1, 11))
    summary = read("survival_summary", "rule").set_index("rule")
    fit = summary.loc["lambda.min"]
    candidates = read("survival_training_screen", "gene")
    coefs = read("cox_coefficients_lambda.min", "gene")
    if not set(coefs.gene) <= set(candidates.gene):
        raise ValueError("Fitted gene outside the training screen")
    close([len(train), len(test), scores.event.sum(), len(candidates), len(coefs)],
          [fit.train_n, fit.test_n, fit.test_events, fit.candidates, fit.predictors])
    cv = read("cox_cv", "lambda")
    best = cv.loc[cv.cv_deviance.idxmin()]
    one_se = cv.loc[cv.cv_deviance <= best.cv_deviance + best.se, "lambda"].max()
    close([best["lambda"], one_se], summary.loc[["lambda.min", "lambda.1se"], "lambda"])
    # Independent pairwise computation of Harrell's C, including tied survival times.
    total = concordant = 0
    for death in scores[scores.event == 1].itertuples():
        others = scores.loc[(scores.months > death.months) |
                            ((scores.months == death.months) & (scores.event == 0)), "risk"]
        total += len(others)
        concordant += (others < death.risk).sum() + .5 * (others == death.risk).sum()
    close(concordant / total, fit.C)
    paired = read("stage_comparison", "measure").set_index("measure").estimate
    close(paired.gene_score - paired.stage, paired.gene_minus_stage)
    print(f"Training split, CV penalties and held-out C = {concordant/total:.6f} ({total:,} pairs) verified.")


if __name__ == "__main__":
    data = check_cohorts()
    check_expression()
    check_validation(data)
    check_survival()
