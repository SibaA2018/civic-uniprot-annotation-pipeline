"""Tests for CiviC_to_UniProt.py. They do not contact UniProt.

Run from the repository root:
    python -m unittest discover tests
"""

import logging
import sys
import unittest
from pathlib import Path
from unittest import mock

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import CiviC_to_UniProt as pipeline  # noqa: E402

# The lookup tests trigger expected warnings (retries, ambiguous genes); keep them off the console.
logging.getLogger().addHandler(logging.NullHandler())


class ExtractGenesTest(unittest.TestCase):
    def check(self, profile, expected, fusion_only=False):
        self.assertEqual(pipeline.extract_genes(profile, fusion_only=fusion_only), expected,
                         msg=profile)

    def test_single_variant(self):
        self.check("TP53 R175H", ["TP53"])

    def test_fusion(self):
        self.check("EML4::ALK Fusion", ["EML4", "ALK"])

    def test_fusion_exon_labels_ignored(self):
        self.check("EML4::ALK e20::e20", ["EML4", "ALK"])

    def test_unknown_fusion_partner_ignored(self):
        self.check("v::ALK Fusion", ["ALK"])

    def test_boolean_operators(self):
        self.check("PIK3CA E545K AND FGFR3 S249C", ["PIK3CA", "FGFR3"])
        self.check("PIK3CA E545K OR FGFR3 S249C", ["PIK3CA", "FGFR3"])
        self.check("EGFR + MET", ["EGFR", "MET"])
        self.check("BRAF, KRAS", ["BRAF", "KRAS"])

    def test_grouping_brackets_and_duplicates(self):
        self.check("BRAF Amplification AND ( BRAF V600E OR BRAF V600K )", ["BRAF"])

    def test_not_genes_are_mapped(self):
        self.check("NOT KIT D816V", ["KIT"])
        self.check("CD274 Expression AND NOT EGFR Mutation AND NOT v::ALK Fusion",
                   ["CD274", "EGFR", "ALK"])

    def test_notch1_not_mistaken_for_not(self):
        self.check("NOTCH1 Mutation", ["NOTCH1"])

    def test_variant_notation_in_parentheses(self):
        self.check("VHL Splice Site (c.340+1G>A)", ["VHL"])
        self.check("VHL P81S (c.241C>T) and L188V (c.562C>G)", ["VHL"])

    def test_missing_profile(self):
        self.check(float("nan"), [])

    def test_fusion_only(self):
        self.check("EML4::ALK Fusion AND ABCB1 Overexpression", ["EML4", "ALK"], fusion_only=True)
        self.check("TP53 R175H", [], fusion_only=True)
        # Regulatory rearrangement: the gene token is BCL2, which is not a fusion protein.
        self.check("BCL2 reg_e@[IGH]::BCL2", [], fusion_only=True)


class FormatDoidTest(unittest.TestCase):
    def test_values(self):
        self.assertEqual(pipeline.format_doid(1234), "DOID:1234")
        self.assertEqual(pipeline.format_doid("1234.0"), "DOID:1234")
        self.assertEqual(pipeline.format_doid(float("nan")), "")
        self.assertEqual(pipeline.format_doid(None), "")


def make_row(**overrides):
    row = {
        "molecular_profile": "BRAF V600E",
        "disease": "Melanoma",
        "doid": "DOID:1909",
        "therapies": "Vemurafenib",
        "evidence_type": "Predictive",
        "evidence_statement": "Patients responded.",
        "is_fusion": False,
    }
    row.update(overrides)
    return pd.Series(row)


class BuildAnnotationTest(unittest.TestCase):
    def test_full_annotation(self):
        self.assertEqual(
            pipeline.build_annotation(make_row()),
            "[Disease & Variants] Variant: BRAF V600E. Disease: Melanoma (DOID:1909). "
            "Therapy: Vemurafenib. Predictive: " + pipeline.EVIDENCE_TYPE_DEF["Predictive"] +
            ". Evidence Statement: Patients responded.",
        )

    def test_missing_disease_therapy_and_doid(self):
        text = pipeline.build_annotation(make_row(disease=float("nan"), doid="", therapies=""))
        self.assertNotIn("Disease:", text)
        self.assertNotIn("Therapy:", text)

    def test_disease_without_doid(self):
        text = pipeline.build_annotation(make_row(doid=""))
        self.assertIn("Disease: Melanoma. ", text)

    def test_fusion_note(self):
        self.assertIn("Note: fusion protein. Evidence Statement:",
                      pipeline.build_annotation(make_row(is_fusion=True)))
        self.assertNotIn("fusion", pipeline.build_annotation(make_row(is_fusion=False)))

    def test_unknown_evidence_type(self):
        self.assertIn("Other: CIViC evidence.",
                      pipeline.build_annotation(make_row(evidence_type="Other")))


class FilterRecordsTest(unittest.TestCase):
    def test_drops_flagged_and_doi_records(self):
        df = pd.DataFrame({
            "evidence_id": [1, 2, 3, 4],
            "is_flagged": [False, True, False, "True"],
            "citation_id": ["12345", "23456", "10.1200/JCO.2020.38.15_suppl.3510", "34567"],
        })
        kept = pipeline.filter_records(df)
        self.assertEqual(kept["evidence_id"].tolist(), [1])


class ExpandByGeneTest(unittest.TestCase):
    def test_fusion_flag_is_per_gene(self):
        df = pd.DataFrame({
            "molecular_profile": ["EML4::ALK Fusion AND ABCB1 Overexpression", "TMB High"],
            "doid": [3908, 1612],
            "therapies": [None, None],
            "evidence_id": [7869, 1],
        })
        df = pipeline.prepare_records(df)
        df["uniprot_ids"] = [["Q9HC35", "Q9UM73", "P08183"], [None]]
        expanded = pipeline.expand_by_gene(df)
        self.assertEqual(expanded["gene_symbol"].tolist(), ["EML4", "ALK", "ABCB1", "TMB"])
        self.assertEqual(expanded["is_fusion"].tolist(), [True, True, False, False])
        self.assertEqual(expanded["doid"].tolist(), ["DOID:3908"] * 3 + ["DOID:1612"])

    def test_zfta_methylation_class_maps_to_zfta_only(self):
        df = pd.DataFrame({"molecular_profile": ["Methylation signature ST-EPN-ZFTA"],
                           "doid": [None], "therapies": [None], "evidence_id": [11445]})
        df = pipeline.prepare_records(df)
        df["uniprot_ids"] = [["C9JLR9"]]
        expanded = pipeline.expand_by_gene(df)
        self.assertEqual(expanded["gene_symbol"].tolist(), ["ZFTA"])
        self.assertEqual(expanded["is_fusion"].tolist(), [True])
        self.assertEqual(expanded["molecular_profile"].iloc[0], "Methylation signature ST-EPN-ZFTA")

    def test_record_without_genes_is_kept(self):
        df = pd.DataFrame({"molecular_profile": ["v::? Fusion"], "doid": [None],
                           "therapies": [None], "evidence_id": [5]})
        df = pipeline.prepare_records(df)
        df["uniprot_ids"] = df["mapped_genes"].apply(lambda genes: [None for _ in genes])
        expanded = pipeline.expand_by_gene(df)
        self.assertEqual(len(expanded), 1)
        self.assertIsNone(expanded["uniprot_id"].iloc[0])


def fake_response(status, json_data=None, headers=None):
    r = mock.Mock()
    r.status_code = status
    r.json.return_value = json_data or {}
    r.headers = headers or {}
    return r


def entry(accession, primary_gene):
    return {"primaryAccession": accession, "genes": [{"geneName": {"value": primary_gene}}],
            "entryType": "UniProtKB reviewed (Swiss-Prot)"}


class UniProtLookupTest(unittest.TestCase):
    def setUp(self):
        patches = [
            mock.patch.object(pipeline, "REQUEST_PAUSE_SECONDS", 0),
            mock.patch.object(pipeline.time, "sleep"),
            mock.patch.object(pipeline, "gene_cache", {}),
            mock.patch.object(pipeline, "stale_gene_cache", {}),
            mock.patch.object(pipeline, "uniprot_release", "2026_04"),
        ]
        for p in patches:
            p.start()
            self.addCleanup(p.stop)

    def search(self, results):
        return fake_response(200, {"results": results}, {"X-UniProt-Release": "2026_04"})

    def test_prefers_primary_gene_name_over_synonym(self):
        results = [entry("Q9P1W9", "MAGI1"), entry("Q92560", "BAP1")]  # BAP1 is a MAGI1 synonym
        with mock.patch.object(pipeline.requests, "get", return_value=self.search(results)):
            self.assertEqual(pipeline.query_uniprot("BAP1"), ("Q92560", "primary", "BAP1", "2026_04"))

    def test_single_synonym_match(self):
        with mock.patch.object(pipeline.requests, "get",
                               return_value=self.search([entry("Q03164", "KMT2A")])):
            self.assertEqual(pipeline.query_uniprot("MLL")[:3], ("Q03164", "synonym", "KMT2A"))

    def test_ambiguous_and_not_found(self):
        results = [entry("P00001", "AAA"), entry("P00002", "BBB")]
        with mock.patch.object(pipeline.requests, "get", return_value=self.search(results)):
            self.assertEqual(pipeline.query_uniprot("XYZ")[:2], ("", "ambiguous"))
        with mock.patch.object(pipeline.requests, "get", return_value=self.search([])):
            self.assertEqual(pipeline.query_uniprot("TMB")[:2], ("", "not_found"))

    def test_retries_rate_limit_then_succeeds(self):
        responses = [fake_response(429, headers={"Retry-After": "5"}),
                     self.search([entry("P04637", "TP53")])]
        with mock.patch.object(pipeline.requests, "get", side_effect=responses):
            self.assertEqual(pipeline.query_uniprot("TP53")[0], "P04637")

    def test_gives_up_after_repeated_errors(self):
        with mock.patch.object(pipeline.requests, "get", return_value=fake_response(503)):
            with self.assertRaises(pipeline.UniProtLookupError):
                pipeline.query_uniprot("TP53")

    def test_override_used_without_lookup(self):
        with mock.patch.object(pipeline.requests, "get") as get:
            self.assertEqual(pipeline.add_gene_to_uniprot("GNAS"), pipeline.GENE_OVERRIDES["GNAS"])
            get.assert_not_called()

    def test_stale_entry_used_when_uniprot_unreachable(self):
        pipeline.stale_gene_cache["TP53"] = {
            "gene": "TP53", "accession": "P04637", "match": "primary", "uniprot_gene": "TP53",
            "uniprot_release": "2026_03", "looked_up": "2026-08-01"}
        with mock.patch.object(pipeline.requests, "get", return_value=fake_response(503)):
            self.assertEqual(pipeline.add_gene_to_uniprot("TP53"), "P04637")

    def test_override_check_confirms_current_entry(self):
        def get(url, params=None, timeout=None):
            accession = url.rsplit("/", 1)[1]
            return fake_response(200, entry(accession, "X"))
        with mock.patch.object(pipeline.requests, "get", side_effect=get):
            pipeline.check_gene_overrides()
        for gene, accession in pipeline.GENE_OVERRIDES.items():
            self.assertEqual(pipeline.gene_cache[gene]["match"], "override")
            self.assertEqual(pipeline.gene_cache[gene]["accession"], accession)

    def test_override_check_warns_on_obsolete_entry(self):
        with mock.patch.object(pipeline.requests, "get", return_value=fake_response(404)):
            with self.assertLogs(level="WARNING") as logs:
                pipeline.check_gene_overrides()
        self.assertTrue(any("needs review" in line for line in logs.output))
        self.assertNotIn("GNAS", pipeline.gene_cache)


if __name__ == "__main__":
    unittest.main()
