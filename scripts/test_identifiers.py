"""Small fixtures for ambiguity and duplicate handling. No cohort downloads required."""
import importlib
import tempfile
import unittest
from collections import Counter
from pathlib import Path

import pandas as pd

prep = importlib.import_module("01_prepare")


class IdentifierTests(unittest.TestCase):
    def setUp(self):
        prep.duplicate_audit.clear()

    def test_both_copies_and_all_three_copies_are_counted(self):
        prep.audit_symbols("fixture", Counter(["A", "B", "B", "C", "C", "C", "?", "", "NA"]))
        row = prep.duplicate_audit[0]
        self.assertEqual(row["repeated_symbols"], 2)
        self.assertEqual(row["excluded_rows_for_repeated_symbols"], 5)
        self.assertEqual(row["unnamed_rows"], 3)
        self.assertEqual(row["unique_named_rows"], 1)

    def test_ambiguous_marker_is_not_silently_overwritten(self):
        with tempfile.TemporaryDirectory() as folder:
            f = Path(folder) / "expression.tsv"
            f.write_text("gene\ts1\nERBB2\t10\nGRB7\t3\nERBB2\t11\n")
            with self.assertRaisesRegex(ValueError, "ambiguous target"):
                prep.expression_header_and_targets(f)

    def test_missing_and_repeated_identifiers_fail(self):
        for ids in [["sample", "sample"], ["a", ""], ["a", None], ["NA", "b"]]:
            with self.assertRaisesRegex(ValueError, "identifier"):
                prep.check_ids(pd.Index(ids), "fixture")

    def test_unique_named_marker_is_preserved(self):
        with tempfile.TemporaryDirectory() as folder:
            f = Path(folder) / "expression.tsv"
            f.write_text("gene\ts1\nERBB2\t10\nGRB7\t3\nA\t7\nA\t9\n")
            ids, counts, genes = prep.expression_header_and_targets(f)
            self.assertEqual(ids, ["s1"])
            self.assertEqual(counts["A"], 2)
            self.assertEqual(genes["GRB7"]["s1"], 3)

    def test_prep_retains_one_valid_vial_and_excludes_all_ambiguous_genes(self):
        """A missing CNA, a fractional vial and conflicting gene rows must not leak in."""
        import gzip
        import io
        from contextlib import redirect_stdout
        from unittest.mock import patch

        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            cache = root / "derived"
            tables = root / "tables"
            cache.mkdir()
            tables.mkdir()
            sid = "TCGA-AA-0001-01"
            missing = "TCGA-AA-0002-01"
            for cohort, file in [("tcga", "data_mrna_seq_v2_rsem.txt"),
                                 ("metabric", "data_mrna_illumina_microarray.txt")]:
                f = root / cohort
                f.mkdir()
                (f / "data_clinical_sample.txt").write_text(
                    f"SAMPLE_ID\tPATIENT_ID\tSAMPLE_TYPE\n{sid}\tP1\tPrimary\n{missing}\tP2\tPrimary\n")
                (f / "data_clinical_patient.txt").write_text(
                    "PATIENT_ID\tOS_MONTHS\tOS_STATUS\tAGE\tSUBTYPE\tAJCC_PATHOLOGIC_TUMOR_STAGE\n"
                    "P1\t48\t0:LIVING\t55\tBRCA_LumA\tSTAGE II\nP2\t8\t1:DECEASED\t61\tBRCA_Basal\tSTAGE III\n")
                (f / "data_cna.txt").write_text(f"gene\t{sid}\t{missing}\nERBB2\t1\tNA\n")
                (f / file).write_text(f"gene\t{sid}\t{missing}\nERBB2\t9\t8\nGRB7\t7\t6\n"
                                      "DUP\t1\t2\nDUP\t3\t4\nAMB\t5\t6\n")
            (root / "gencode.tsv").write_text("id\tgene\nG1\tERBB2\nG2\tGRB7\nG3\tDUP\nG4\tAMB\nG5\tAMB\n")
            (root / "star.json").write_text('{"label":"STAR - Counts","unit":"log2(count+1)"}')
            (root / "hallmark.gmt").write_text("HALLMARK_E2F_TARGETS\tlink\tDUP\n")
            with gzip.open(root / "star.tsv.gz", "wt") as out:
                out.write(f"id\t{sid}C\t{sid}B\t{sid}A\nG1\t3\t2\t0.5\nG2\t3\t1\t1\n"
                          "G3\t2\t2\t2\nG4\t2\t2\t2\nG5\t2\t2\t2\n")
            with patch.multiple(prep, raw=root, cache=cache, tables=tables, audit=[]):
                with redirect_stdout(io.StringIO()):
                    prep.main()
            tcga = pd.read_table(cache / "tcga_metadata.tsv")
            self.assertEqual(tcga.vial.tolist(), [sid + "B"])
            self.assertEqual(tcga.group.tolist(), ["positive"])
            genes = pd.read_table(cache / "tcga_counts.tsv.gz")
            self.assertEqual(genes.gene.tolist(), ["ERBB2", "GRB7"])
            self.assertEqual(genes[sid].tolist(), [3, 1])
            met = pd.read_table(cache / "metabric_panel.tsv.gz")
            self.assertEqual(met.gene.tolist(), ["ERBB2", "GRB7"])
            self.assertEqual(met.columns.tolist(), ["gene", sid])


if __name__ == "__main__":
    unittest.main()
