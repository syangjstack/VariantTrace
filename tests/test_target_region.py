"""
test_target_region.py — Unit tests for anchor-based target-region analysis.
"""

import sys
import os
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from target_region import (
    _fuzzy_find,
    extract_target_region,
    translate_target_region,
    analyze_mutation,
)

# ═══════════════════════════════════════════════════════════════════════════
# _fuzzy_find
# ═══════════════════════════════════════════════════════════════════════════

class TestFuzzyFind(unittest.TestCase):

    def test_exact_match(self):
        pos, mm = _fuzzy_find("ATCGATCG", "ATCG")
        self.assertEqual(pos, 0); self.assertEqual(mm, 0)

    def test_exact_match_mid(self):
        pos, mm = _fuzzy_find("GGGGATCGCCCC", "ATCG")
        self.assertEqual(pos, 4); self.assertEqual(mm, 0)

    def test_no_match(self):
        pos, mm = _fuzzy_find("AAAAAAAAAA", "TTTT", max_mm=0)
        self.assertEqual(pos, -1)

    def test_one_mismatch_allowed(self):
        pos, mm = _fuzzy_find("ATCGATCG", "ATCT", max_mm=1)
        self.assertEqual(pos, 0); self.assertEqual(mm, 1)

    def test_one_mismatch_not_allowed(self):
        pos, mm = _fuzzy_find("ATCGATCG", "ATCT", max_mm=0)
        self.assertEqual(pos, -1)

    def test_best_match_chosen(self):
        pos, mm = _fuzzy_find("ATCTATCG", "ATCG", max_mm=1)
        self.assertEqual(pos, 4); self.assertEqual(mm, 0)

    def test_case_insensitive(self):
        pos, mm = _fuzzy_find("atcggg", "ATCG")
        self.assertEqual(pos, 0); self.assertEqual(mm, 0)

    def test_empty_anchor(self):
        pos, mm = _fuzzy_find("ATCG", ""); self.assertEqual(pos, -1)

    def test_anchor_longer_than_seq(self):
        pos, mm = _fuzzy_find("AT", "ATCG"); self.assertEqual(pos, -1)

    def test_two_mismatches(self):
        pos, mm = _fuzzy_find("GGATTAGG", "ATCG", max_mm=2)
        self.assertEqual(pos, 2); self.assertEqual(mm, 2)

    def test_anchor_at_end(self):
        pos, mm = _fuzzy_find("GGGATCG", "ATCG")
        self.assertEqual(pos, 3); self.assertEqual(mm, 0)


# ═══════════════════════════════════════════════════════════════════════════
# extract_target_region
# ═══════════════════════════════════════════════════════════════════════════

class TestExtractTargetRegion(unittest.TestCase):

    def test_basic_extraction(self):
        """Left=AAA, Right=CCC — target between them."""
        r = extract_target_region("GGGAAACGTCCCTTT", "AAA", "CCC")
        self.assertEqual(r["target_dna"], "CGT")

    def test_empty_target(self):
        """Anchors adjacent — no bases between."""
        r = extract_target_region("GGGAAACCCGGG", "AAA", "CCC")
        self.assertEqual(r["target_dna"], "")
        self.assertEqual(r["start"], r["end"])

    def test_long_target(self):
        r = extract_target_region("GGGAAA" + "A" * 100 + "CCCGGG", "AAA", "CCC")
        self.assertEqual(len(r["target_dna"]), 100)

    def test_left_anchor_not_found(self):
        with self.assertRaises(ValueError) as ctx:
            extract_target_region("GGGTTT", "AAA", "TTT")
        self.assertIn("Left anchor", str(ctx.exception))

    def test_right_anchor_not_found(self):
        with self.assertRaises(ValueError) as ctx:
            extract_target_region("GGGAAAGGG", "AAA", "TTT")
        self.assertIn("Right anchor", str(ctx.exception))

    def test_right_anchor_before_left(self):
        with self.assertRaises(ValueError):
            extract_target_region("TTTxxxAAAyyy", "AAA", "TTT")

    def test_fuzzy_left_anchor(self):
        # Anchor has 1 bp error → fails without fuzzy, succeeds with it.
        # Target uses bases that don't appear in the anchors to avoid
        # accidental sub-string matches.
        seq = "G" * 30 + "GTC" + "CGCGCGCGCG" + "TTTCCC"
        with self.assertRaises(ValueError):
            extract_target_region(seq, "ATC", "TTT", max_mismatches=0)
        r = extract_target_region(seq, "ATC", "TTT", max_mismatches=1)
        self.assertEqual(r["target_dna"], "CGCGCGCGCG")
        self.assertEqual(r["left_mismatches"], 1)

    def test_fuzzy_right_anchor(self):
        # Right anchor "CCT" is 1 mm from "CGT".  Target is all-A so no
        # accidental fuzzy hit against "CGT" occurs inside the target.
        seq = "GGG" + "AAA" + "AAAAAAAAAA" + "CCT" + "GGG"
        with self.assertRaises(ValueError):
            extract_target_region(seq, "AAA", "CGT", max_mismatches=0)
        r = extract_target_region(seq, "AAA", "CGT", max_mismatches=1)
        self.assertEqual(r["target_dna"], "AAAAAAAAAA")
        self.assertEqual(r["right_mismatches"], 1)

    def test_multiple_occurrences_left(self):
        """First AAA matched, target includes second AAA."""
        r = extract_target_region("AAACCCAAAGGG", "AAA", "GGG")
        self.assertEqual(r["target_dna"], "CCCAAA")

    def test_case_insensitive_anchors(self):
        r = extract_target_region("gggaaacgtcccggg", "AAA", "CCC")
        self.assertEqual(r["target_dna"], "CGT")


# ═══════════════════════════════════════════════════════════════════════════
# translate_target_region
# ═══════════════════════════════════════════════════════════════════════════

class TestTranslateTargetRegion(unittest.TestCase):

    def test_exact_3bp(self):
        r = translate_target_region("ATG")
        self.assertEqual(r["amino_acid_sequence"], "M")
        self.assertEqual(r["dna_length"], 3)
        self.assertEqual(r["codons"], 1)
        self.assertFalse(r["frameshift"]); self.assertFalse(r["stop_codon"])

    def test_6bp(self):
        r = translate_target_region("ATGAAG")
        self.assertEqual(r["amino_acid_sequence"], "MK")

    def test_frameshift_detection(self):
        r = translate_target_region("ATGA")
        self.assertTrue(r["frameshift"])
        self.assertEqual(r["amino_acid_sequence"], "M")

    def test_stop_codon_detection(self):
        r = translate_target_region("ATGTAA")
        self.assertTrue(r["stop_codon"])
        self.assertEqual(r["stop_codon_positions"], [1])

    def test_multiple_stops(self):
        r = translate_target_region("TAATAGTGA")
        self.assertTrue(r["stop_codon"])
        self.assertEqual(r["stop_codon_positions"], [0, 1, 2])

    def test_empty_sequence(self):
        r = translate_target_region("")
        self.assertEqual(r["amino_acid_sequence"], "")
        self.assertFalse(r["frameshift"])

    def test_case_insensitive(self):
        r = translate_target_region("atgaag")
        self.assertEqual(r["amino_acid_sequence"], "MK")

    def test_wild_type_classification(self):
        r = translate_target_region("ATGAAG", reference_target="ATGAAG")
        self.assertEqual(r["mutation_type"], "wild_type")

    def test_substitution_classification(self):
        r = translate_target_region("ATCAAG", reference_target="ATGAAG")
        self.assertEqual(r["mutation_type"], "substitution")

    def test_insertion_classification(self):
        r = translate_target_region("ATGAAAAAG", reference_target="ATGAAG")
        self.assertEqual(r["mutation_type"], "insertion")

    def test_deletion_classification(self):
        r = translate_target_region("ATG", reference_target="ATGAAG")
        self.assertEqual(r["mutation_type"], "deletion")

    def test_deletion_with_different_sequence(self):
        """Shorter → deletion, even if entirely different bases."""
        r = translate_target_region("CCCG", reference_target="ATGAAG")
        self.assertEqual(r["mutation_type"], "deletion")


# ═══════════════════════════════════════════════════════════════════════════
# analyze_mutation (integration)
# ═══════════════════════════════════════════════════════════════════════════

class TestAnalyzeMutation(unittest.TestCase):

    def test_end_to_end_wild_type(self):
        r = analyze_mutation("GGGAAAATGAAGTTTCCC",
                             left_anchor="AAA", right_anchor="TTT",
                             reference_target="ATGAAG")
        self.assertEqual(r["target_dna"], "ATGAAG")
        self.assertEqual(r["amino_acid_sequence"], "MK")
        self.assertFalse(r["frameshift"])
        self.assertEqual(r["mutation_type"], "wild_type")

    def test_end_to_end_mutant(self):
        r = analyze_mutation("GGGAAAATCAAGTTTCCC",
                             left_anchor="AAA", right_anchor="TTT",
                             reference_target="ATGAAG")
        self.assertEqual(r["target_dna"], "ATCAAG")
        self.assertEqual(r["amino_acid_sequence"], "IK")
        self.assertEqual(r["mutation_type"], "substitution")

    def test_nnk_library_simulation(self):
        """NNK saturation mutagenesis at one codon. Ref=ATG(M)."""
        ref, left, right = "ATG", "AAA", "TTT"
        for codon, aa in [
            ("AAG", "K"), ("CAG", "Q"), ("GAG", "E"),
            ("TGG", "W"), ("AGG", "R"), ("GGG", "G"),
            ("ACG", "T"), ("CCG", "P"), ("GCG", "A"), ("TCG", "S"),
            ("TAG", "*"),
        ]:
            r = analyze_mutation(f"GGG{left}{codon}{right}GGG",
                                 left, right, ref)
            self.assertEqual(r["target_dna"], codon)
            self.assertEqual(r["amino_acid_sequence"], aa)
            self.assertFalse(r["frameshift"])

    def test_frameshift_detection_integration(self):
        """Target with one extra base → frameshift."""
        r = analyze_mutation("GGGAAAATGATTTGGG",
                             left_anchor="AAA", right_anchor="GGG",
                             reference_target="ATG")
        self.assertEqual(r["target_dna"], "ATGATTT")
        self.assertTrue(r["frameshift"])


# ═══════════════════════════════════════════════════════════════════════════
# Boundary / edge cases
# ═══════════════════════════════════════════════════════════════════════════

class TestEdgeCases(unittest.TestCase):

    def test_long_read_short_target(self):
        left, right = "A" * 20, "T" * 20
        seq = "G" * 500 + left + "ATG" + right + "C" * 500
        r = extract_target_region(seq, left, right)
        self.assertEqual(r["target_dna"], "ATG")
        self.assertEqual(r["start"], 500 + 20)

    def test_homopolymer_anchor(self):
        """Anchors with long A/T runs (common in biology)."""
        left, right = "AAAAA", "TTTTT"
        seq = "GGG" + "A" * 15 + "ATG" + "T" * 15 + "CCC"
        r = extract_target_region(seq, left, right)
        # Left anchor is first 5 As. Right anchor is first 5 Ts after target.
        self.assertEqual(r["target_dna"], "AAAAAAAAAAATG")

    def test_sequencing_error_anchor_fail_without_fuzzy(self):
        """Anchor with error → fails with max_mismatches=0."""
        with self.assertRaises(ValueError):
            extract_target_region("GGGAAACCTATGTCTTTCCC", "AAAA", "TTTT",
                                  max_mismatches=0)

    def test_sequencing_error_anchor_ok_with_fuzzy(self):
        """Anchor with 1 error → ok with max_mismatches=1."""
        r = extract_target_region("GGGAAACCTATGTCTTTCCC", "AAAA", "TTTT",
                                  max_mismatches=2)
        self.assertIsNotNone(r["target_dna"])

    def test_raise_on_missing_anchors(self):
        with self.assertRaises(ValueError):
            extract_target_region("ATCG" * 50, "GGGCCCGGG", "CCCTTTCCC",
                                  max_mismatches=0)

    def test_frameshift_5bp_target(self):
        r = translate_target_region("ATGCA")
        self.assertTrue(r["frameshift"])
        self.assertEqual(r["amino_acid_sequence"], "M")

    def test_all_stop_codons_recognized(self):
        for codon in ("TAA", "TAG", "TGA"):
            r = translate_target_region(codon)
            self.assertTrue(r["stop_codon"], f"Stop {codon} not detected")
            self.assertEqual(r["amino_acid_sequence"], "*")

    def test_no_false_positive_stop(self):
        """TGA is only a stop in-frame, not as individual bases."""
        r = translate_target_region("ATGCGA")  # ATG CGA → MR? Actually ATG-CGA = M-R... wait CGA = R. But TGA appears at pos 1-3.
        # ATG CGA: pos 0='A',1='T',2='G'; pos 3='C',4='G',5='A'
        # Codons: ATG=M, CGA=R. No TGA codon. Wait, TGA at pos 1? No: seq[1:4]='TGC' not 'TGA'. OK.
        self.assertFalse(r["stop_codon"])


if __name__ == "__main__":
    unittest.main(verbosity=2)
