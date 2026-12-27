"""Align the portal cohorts to count and microarray measurements. Run from repository root."""
import csv
import gzip
import json
import os
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

raw = Path(os.environ.get("BRCA_DATA_DIR", "data/raw"))
cache = Path("data/derived")
tables = Path("results/tables")
for folder in (cache, tables):
    folder.mkdir(parents=True, exist_ok=True)
audit = []
duplicate_audit = []
targets = ["ERBB2", "GRB7"]


def record(cohort, step, number):
    audit.append({"cohort": cohort, "step": step, "n": int(number)})


def read_clinical(cohort, level):
    return pd.read_csv(raw / cohort / f"data_clinical_{level}.txt", sep="\t", comment="#",
                       dtype=str, keep_default_na=False)


def check_ids(ids, source):
    index = pd.Index(ids)
    if index.has_duplicates or index.isna().any() or index.isin(["", "NA"]).any():
        raise ValueError(f"{source}: duplicate or missing identifier")


def audit_symbols(source, counts):
    # Count every row of each repeated, named symbol. No row wins by file order.
    missing = ("", "NA", "?")
    repeated = [n for s, n in counts.items() if s not in missing and n > 1]
    duplicate_audit.append(dict(source=source, input_rows=sum(counts.values()),
        unnamed_rows=sum(counts[s] for s in missing), repeated_symbols=len(repeated),
        excluded_rows_for_repeated_symbols=sum(repeated),
        unique_named_rows=sum(s not in missing and n == 1 for s, n in counts.items())))


def expression_header_and_targets(filename):
    """Read the actual expression file and return IDs, symbol multiplicities and target rows."""
    counts = Counter()
    found = {}
    with filename.open() as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)
        first = 2 if header[1] == "Entrez_Gene_Id" else 1
        check_ids(header[first:], filename.name)
        for row in reader:
            name = row[0]
            counts[name] += 1
            if name in targets and counts[name] == 1:
                found[name] = pd.to_numeric(pd.Series(row[first:], index=header[first:]), errors="coerce")
    audit_symbols(filename.name, counts)
    if any(counts[g] != 1 for g in targets):
        raise ValueError(f"{filename.name}: missing or ambiguous target gene")
    return header[first:], counts, found


def portal_meta(cohort, expression_ids):
    sample = read_clinical(cohort, "sample")
    patient = read_clinical(cohort, "patient")
    check_ids(sample.SAMPLE_ID, f"{cohort} samples")
    check_ids(patient.PATIENT_ID, f"{cohort} patients")
    record(cohort, "clinical patients", len(patient))
    record(cohort, "clinical samples", len(sample))
    record(cohort, "expression columns", len(expression_ids))
    with (raw / cohort / "data_cna.txt").open() as handle:
        reader = csv.reader(handle, delimiter="\t")
        head = next(reader)
        first = 2 if head[1] == "Entrez_Gene_Id" else 1
        matches = [r for r in reader if r[0] == "ERBB2"]
    check_ids(head[first:], f"{cohort} CNA")
    if len(matches) != 1:
        raise ValueError(f"{cohort}: expected exactly one ERBB2 CNA row")
    calls = pd.to_numeric(pd.Series(matches[0][first:], index=head[first:]), errors="coerce")
    assert set(calls.dropna().unique()) <= {-2, -1, 0, 1, 2}
    record(cohort, "observed ERBB2 CNA", calls.notna().sum())
    meta = sample.merge(patient, on="PATIENT_ID", how="inner", validate="many_to_one").set_index("SAMPLE_ID")
    meta = meta.loc[meta.index.isin(expression_ids)].copy()
    meta["cna"] = calls.reindex(meta.index)
    meta = meta.dropna(subset=["cna"])
    record(cohort, "matched clinical, portal expression and observed CNA", len(meta))
    meta = meta.loc[meta.SAMPLE_TYPE.eq("Primary")].copy()
    record(cohort, "matched primary tumours", len(meta))
    meta["cna"] = meta.cna.astype(int)
    meta["group"] = np.where(meta.cna.gt(0), "positive", "nonpositive")
    meta["months"] = pd.to_numeric(meta.OS_MONTHS, errors="coerce")
    meta["event"] = meta.OS_STATUS.map({"1:DECEASED": 1, "0:LIVING": 0})
    return meta.sort_index()


def main():
    ids, symbols, rsem = expression_header_and_targets(raw / "tcga/data_mrna_seq_v2_rsem.txt")
    tc = portal_meta("tcga", ids)
    ann = pd.read_csv(raw / "gencode.tsv", sep="\t", dtype=str, keep_default_na=False)
    audit_symbols("gencode.tsv", Counter(ann.gene))
    ann = ann[~ann.gene.isin(["", "NA", "?"]) & ~ann.gene.duplicated(keep=False)].set_index("id")
    eligible = {s for s, n in symbols.items() if n == 1 and s not in ("", "NA", "?")}
    ann = ann.loc[ann.gene.isin(eligible)]
    check_ids(ann.index, "eligible GENCODE IDs")
    descriptor = json.loads((raw / "star.json").read_text())
    assert descriptor["unit"] == "log2(count+1)" and descriptor["label"] == "STAR - Counts"
    with gzip.open(raw / "star.tsv.gz", "rt") as handle:
        columns = handle.readline().rstrip().split("\t")
    check_ids(columns[1:], "STAR columns")
    candidates = sorted(v for v in columns[1:] if v[:15] in tc.index and v[13:15] == "01")
    prefixes = {v: v[:15] for v in candidates}
    record("tcga", "portal primary sample IDs with a STAR vial", len(set(prefixes.values())))
    # Xena can average replicate libraries. Examine every gene before accepting each vial.
    valid = np.ones(len(candidates), dtype=bool)
    saved, names = [], []
    for frame in pd.read_csv(raw / "star.tsv.gz", sep="\t", index_col=0, chunksize=500):
        log_counts = frame[candidates].to_numpy(dtype=float)
        reconstructed = np.exp2(log_counts) - 1
        rounded = np.rint(reconstructed)
        bad = ((~np.isfinite(reconstructed)) | (reconstructed < -1e-6) |
               (np.abs(reconstructed - rounded) > 1e-5) | (rounded > np.iinfo(np.int32).max))
        valid &= ~np.any(bad, axis=0)
        keep = frame.index.isin(ann.index)
        saved.append(np.nan_to_num(rounded[keep]).astype(np.int32))
        names.extend(ann.loc[frame.index[keep], "gene"].tolist())
    good = [v for v, ok in zip(candidates, valid) if ok]
    vials = pd.DataFrame({"SAMPLE_ID": [prefixes[v] for v in good], "vial": good})
    # Candidate barcodes were sorted before QC. Keep the first passing vial
    # for each sample, then the first matched primary sample per patient.
    vials = vials.drop_duplicates("SAMPLE_ID", keep="first").set_index("SAMPLE_ID")
    record("tcga", "vials checked for integer counts", len(candidates))
    record("tcga", "fractional or otherwise invalid vials", (~valid).sum())
    record("tcga", "additional passing vials excluded", len(good) - len(vials))
    tc = tc.join(vials, how="inner").sort_index()
    record("tcga", "additional primary samples excluded", tc.PATIENT_ID.duplicated().sum())
    tc = tc.drop_duplicates("PATIENT_ID", keep="first")
    record("tcga", "analysis patients", len(tc))
    frame = pd.DataFrame(np.vstack(saved), index=names, columns=candidates).loc[:, tc.vial]
    frame.columns = tc.index
    assert frame.index.is_unique and frame.columns.is_unique
    frame.index.name = "gene"
    frame.to_csv(cache / "tcga_counts.tsv.gz", sep="\t", compression={"method": "gzip", "compresslevel": 1})
    record("tcga", "unambiguously mapped genes before count filter", len(frame))
    for gene in targets:
        tc["portal_" + gene] = rsem[gene].reindex(tc.index)
    tc[["PATIENT_ID", "vial", "cna", "group", "months", "event", "SUBTYPE", "AGE",
        "AJCC_PATHOLOGIC_TUMOR_STAGE", "portal_ERBB2", "portal_GRB7"]].to_csv(cache / "tcga_metadata.tsv", sep="\t")
    with (raw / "hallmark.gmt").open() as f:
        sets = {row[0]:row[2:] for row in csv.reader(f, delimiter="\t")}
    validation_genes = set(targets) | set(sets["HALLMARK_E2F_TARGETS"])
    path = raw / "metabric/data_mrna_illumina_microarray.txt"
    met_ids, met_symbols, _ = expression_header_and_targets(path)
    met = portal_meta("metabric", met_ids)
    record("metabric", "additional primary samples excluded", met.PATIENT_ID.duplicated().sum())
    met = met.drop_duplicates("PATIENT_ID", keep="first")
    record("metabric", "analysis patients", len(met))
    # The array intensities are already on a log2 scale.
    with path.open() as handle:
        reader = csv.reader(handle, delimiter="\t")
        hdr = next(reader)
        rows = [r for r in reader if r[0] in validation_genes and met_symbols[r[0]] == 1]
    array = pd.DataFrame(rows, columns=hdr).set_index(hdr[0]).loc[:, met.index].apply(pd.to_numeric, errors="coerce")
    array.index.name = "gene"
    array.to_csv(cache / "metabric_panel.tsv.gz", sep="\t")
    met[["PATIENT_ID", "cna", "group", "months", "event"]].to_csv(cache / "metabric_metadata.tsv", sep="\t")
    pd.DataFrame(audit).to_csv(tables / "cohort_flow.tsv", sep="\t", index=False)
    pd.DataFrame(duplicate_audit).to_csv(tables / "symbol_audit.tsv", sep="\t", index=False)
    for name, metadata in (("tcga", tc), ("metabric", met)):
        tab = metadata.cna.value_counts().reindex([-2, -1, 0, 1, 2], fill_value=0).sort_index()
        tab.rename("n").to_csv(tables / f"{name}_cna_counts.tsv", sep="\t", index_label="cna")
    print(pd.DataFrame(audit).to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
