import unittest

from alignment import align_sequences,find_differences


class TestMutation(unittest.TestCase):

    def test_unaligned_input(self):
            find_differences("ACGT", "ACG")

    def test_align_insertion(self):

        aligned_sam = "TTAGAAAAAAAATTCGTTAAGATTAATCATACGCGTTCACGTAAGGGTCTGCCTATTATCACTCCAGAT"
        aligned_ref = "ttagaaaaaaaattcaacgaaattaatcataaacgttcattagagggtctgcctattatcactccagat"
        aligned_sam, aligned_ref = align_sequences(aligned_sam.upper(), aligned_ref.upper())
        result1 = find_differences(
            aligned_sam, aligned_ref
        )
        print(result1)
        
        

