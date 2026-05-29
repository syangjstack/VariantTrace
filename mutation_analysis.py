"""
mutation_analysis.py — Determine amino acid consequences of DNA mutations.

Works with aligned sequences and mutation lists from alignment.py
to classify each mutation as synonymous, missense, nonsense, or frameshift.
"""

from Bio.Seq import Seq


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

def translate_sequence(dna_seq: str) -> str:
    """Translate a DNA coding sequence into an amino acid sequence."""
    return str(Seq(dna_seq).translate())


def get_codon(sequence: str, position: int) -> dict:
    """Find the codon containing a given 1-based nucleotide position.

    Returns:
        codon_start: 1-based start position of the codon
        codon_seq:   the 3-base codon string
        codon_index: 0, 1, or 2 — position of the base within the codon
    """
    pos_0 = position - 1          # convert to 0-based
    codon_index = pos_0 % 3
    codon_start_0 = pos_0 - codon_index  # 0-based start of codon
    codon_start_1 = codon_start_0 + 1    # 1-based start
    codon_end_1 = codon_start_1 + 2
    codon_seq = sequence[codon_start_0 : codon_start_0 + 3]
    return {
        "codon_start": codon_start_1,
        "codon_seq": codon_seq,
        "codon_index": codon_index,
    }


def analyze_mutation_effect(reference_seq: str, sample_seq: str,
                            mutation: dict) -> dict:
    """Classify a single mutation by its effect on the amino acid sequence.

    reference_seq and sample_seq are the aligned (gap-containing) sequences
    from alignment.py.  mutation is one entry from the mutations list.

    Returns a dict with position, reference/observed bases, reference/mutated
    codons, reference/mutated amino acids, and an effect classification.
    """
    ref_pos_target = mutation["position"]
    mtype = mutation["type"]

    # Insertions and deletions are labelled as frameshift
    if mtype in ("insertion", "deletion"):
        return {
            "position":       ref_pos_target,
            "reference_base": mutation["reference"],
            "observed_base":  mutation["observed"],
            "type":           mtype,
            "reference_codon": None,
            "mutated_codon":   None,
            "reference_aa":    None,
            "mutated_aa":      None,
            "effect":          "frameshift",
        }

    # ---------- substitution ----------

    # Locate the column in the aligned reference where this position lives
    col = _find_ref_column(reference_seq, ref_pos_target)
    if col is None:
        raise ValueError(
            f"Position {ref_pos_target} not found in reference sequence"
        )

    # Map the column to a 1-based position in the ungapped sample
    sample_pos = _gapped_col_to_ungapped_pos(sample_seq, col)

    # Derive ungapped sequences for codon lookup
    ungapped_ref = _strip_gaps(reference_seq)
    ungapped_sam = _strip_gaps(sample_seq)

    # Codon info
    ref_codon = get_codon(ungapped_ref, ref_pos_target)["codon_seq"]
    mut_codon = get_codon(ungapped_sam, sample_pos)["codon_seq"]

    # Translate
    ref_aa = translate_sequence(ref_codon)
    mut_aa = translate_sequence(mut_codon)

    # Classify
    if ref_aa == mut_aa:
        effect = "synonymous"
    elif mut_aa == "*":
        effect = "nonsense"
    else:
        effect = "missense"

    return {
        "position":        ref_pos_target,
        "reference_base":  mutation["reference"],
        "observed_base":   mutation["observed"],
        "type":            mtype,
        "reference_codon": ref_codon,
        "mutated_codon":   mut_codon,
        "reference_aa":    ref_aa,
        "mutated_aa":      mut_aa,
        "effect":          effect,
    }


def analyze_all_mutations(reference_seq: str, sample_seq: str,
                          mutations: list[dict]) -> list[dict]:
    """Process all detected mutations and return annotated effect descriptions."""
    return [
        analyze_mutation_effect(reference_seq, sample_seq, m)
        for m in mutations
    ]


# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------

def _find_ref_column(aligned_ref: str, ref_pos_target: int) -> int | None:
    """Return the 0-based column index in the aligned reference for a given
    1-based ungapped reference position, or None if not found."""
    ref_pos = 0
    for col, base in enumerate(aligned_ref):
        if base != "-":
            ref_pos += 1
        if ref_pos == ref_pos_target:
            return col
    return None


def _gapped_col_to_ungapped_pos(aligned_seq: str, col: int) -> int:
    """Count non-gap bases up to (inclusive) *col* in an aligned sequence,
    returning a 1-based position in the ungapped sequence."""
    return sum(1 for c in aligned_seq[:col + 1] if c != "-")


def _strip_gaps(aligned_seq: str) -> str:
    """Remove gap characters from an aligned sequence."""
    return aligned_seq.replace("-", "")


# ---------------------------------------------------------------------------
# Example usage (run directly with: python mutation_analysis.py)
# ---------------------------------------------------------------------------
if __name__ == "__main__":
    import sys
    sys.path.insert(0, ".")

    from alignment import align_sequences, find_differences

    # Quick end-to-end demo with inline data
    ref = "ATGGGTGGTACTGAT"   # 15 bp coding sequence
    sam = "ATGGGTAGTACTGAT"   # substitution at position 8: G → A

    aligned_sam, aligned_ref = align_sequences(sam, ref)
    mutations = find_differences(aligned_sam, aligned_ref)

    print("Aligned S:", aligned_sam)
    print("Aligned R:", aligned_ref)
    print()

    annotated = analyze_all_mutations(aligned_ref, aligned_sam, mutations)
    for a in annotated:
        print(f"pos={a['position']}  ref_base={a['reference_base']}  "
              f"obs_base={a['observed_base']}")
        print(f"  ref_codon={a['reference_codon']}  mut_codon={a['mutated_codon']}")
        print(f"  ref_aa={a['reference_aa']}  mut_aa={a['mutated_aa']}")
        print(f"  effect={a['effect']}")
