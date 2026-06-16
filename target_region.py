"""
target_region.py — Anchor-based target-region extraction and translation.

For site-directed / saturation mutagenesis (NNK) library analysis.
Uses conserved flanking anchors to isolate the variable region,
avoiding the ambiguity of global-alignment gap placement.

Usage
-----
>>> r = analyze_mutation(seq, left="AATAAAAATAAGAAATTAG", right="GAAGAGCCATTT")
>>> r["amino_acid_sequence"]
'KSCVAA'
"""

from Bio.Seq import Seq

# Standard genetic code (translation table 1)
CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


# ═══════════════════════════════════════════════════════════════════════════
# Anchor matching
# ═══════════════════════════════════════════════════════════════════════════

def _fuzzy_find(seq, anchor, max_mm=0):
    """Find *anchor* in *seq*, allowing up to *max_mm* mismatches.

    Returns (position, mismatches) of the best match, or (-1, ∞) if none.
    Tries exact match first, then scans with increasing mismatch tolerance.
    """
    seq, anchor = seq.upper(), anchor.upper()
    n, m = len(seq), len(anchor)
    if m == 0 or m > n:
        return -1, float("inf")

    # Exact match first
    pos = seq.find(anchor)
    if pos >= 0:
        return pos, 0

    if max_mm <= 0:
        return -1, float("inf")

    # Scan for best fuzzy match
    best_pos, best_mm = -1, max_mm + 1
    for i in range(n - m + 1):
        mm = sum(1 for j in range(m) if seq[i + j] != anchor[j])
        if mm < best_mm:
            best_pos, best_mm = i, mm
            if mm == 0:
                return best_pos, best_mm  # exact found during scan

    if best_mm <= max_mm:
        return best_pos, best_mm
    return -1, float("inf")


# ═══════════════════════════════════════════════════════════════════════════
# Target-region extraction
# ═══════════════════════════════════════════════════════════════════════════

def extract_target_region(sequence, left_anchor, right_anchor, max_mismatches=1):
    """Extract the DNA between two anchor sequences.

    Locates *left_anchor* and *right_anchor* in *sequence*, then returns
    the bases between them (exclusive of the anchors themselves).

    Parameters
    ----------
    sequence : str
        The DNA read (AB1 base-called sequence).
    left_anchor : str
        Conserved sequence immediately before the variable region.
    right_anchor : str
        Conserved sequence immediately after the variable region.
    max_mismatches : int
        Maximum allowed mismatches per anchor (default 1, for seq errors).

    Returns
    -------
    dict
        {"target_dna": str, "start": int, "end": int,
         "left_anchor_pos": int, "right_anchor_pos": int,
         "left_mismatches": int, "right_mismatches": int}

        - start: 0-based position of the first target base in *sequence*
        - end:   0-based exclusive position after the last target base
        - target_dna: sequence[start:end]

    Raises
    ------
    ValueError
        If either anchor is not found.
    """
    seq = sequence.upper()

    # Locate left anchor
    lpos, lmm = _fuzzy_find(seq, left_anchor, max_mismatches)
    if lpos < 0:
        raise ValueError(
            f"Left anchor not found in sequence ({len(left_anchor)} bp, "
            f"max_mismatches={max_mismatches}).  "
            f"Check the anchor sequence or increase tolerance."
        )

    # Locate right anchor — search AFTER the left anchor
    search_start = lpos + len(left_anchor)
    rpos, rmm = _fuzzy_find(seq[search_start:], right_anchor, max_mismatches)
    if rpos < 0:
        raise ValueError(
            f"Right anchor not found after left anchor "
            f"(pos {search_start}).  "
            f"Check orientation and anchor sequences."
        )
    rpos += search_start  # absolute position

    start = lpos + len(left_anchor)
    end = rpos

    return {
        "target_dna": seq[start:end],
        "start": start,
        "end": end,
        "left_anchor_pos": lpos,
        "right_anchor_pos": rpos,
        "left_mismatches": lmm,
        "right_mismatches": rmm,
    }


# ═══════════════════════════════════════════════════════════════════════════
# Translation & mutation classification
# ═══════════════════════════════════════════════════════════════════════════

def _translate_codons(dna):
    """Translate a DNA sequence codon-by-codon using the standard table.

    Returns (aa_string, stop_positions, frameshift).
    Stops at first in-frame stop codon and records its position.
    """
    aa, stops = [], []
    for i in range(0, len(dna) - len(dna) % 3, 3):
        codon = dna[i:i + 3]
        if len(codon) < 3:
            break
        a = CODON_TABLE.get(codon, "X")
        if a == "*":
            stops.append(i // 3)
        aa.append(a)
    return "".join(aa), stops


def translate_target_region(target_dna, reference_target=None):
    """Translate a target DNA region and classify the mutation.

    Parameters
    ----------
    target_dna : str
        Extracted target DNA sequence.
    reference_target : str or None
        Expected (wild-type) target DNA.  If provided, the result includes
        a mutation_type classification.

    Returns
    -------
    dict
        {"dna_sequence", "amino_acid_sequence", "dna_length",
         "codons": int, "frameshift": bool, "stop_codon": bool,
         "stop_codon_positions": [int], "mutation_type": str}
    """
    dna = target_dna.upper()
    dna_len = len(dna)
    frameshift = (dna_len % 3 != 0)
    aa, stops = _translate_codons(dna)
    stop_codon = len(stops) > 0

    result = {
        "dna_sequence": dna,
        "amino_acid_sequence": aa,
        "dna_length": dna_len,
        "codons": dna_len // 3,
        "frameshift": frameshift,
        "stop_codon": stop_codon,
        "stop_codon_positions": stops,
    }

    # Classify vs reference
    if reference_target is not None:
        ref = reference_target.upper()
        result["mutation_type"] = _classify(dna, ref)
        result["reference_dna"] = ref
        result["reference_aa"], _ = _translate_codons(ref)
    else:
        result["mutation_type"] = "unknown"

    return result


def _classify(observed, reference):
    """Classify mutation: wild_type | substitution | insertion | deletion | multiple."""
    if observed == reference:
        return "wild_type"
    lo, lr = len(observed), len(reference)
    if lo == lr:
        return "substitution"
    if lo < lr:
        return "deletion"
    if lo > lr:
        return "insertion"
    return "multiple"  # unreachable


# ═══════════════════════════════════════════════════════════════════════════
# Top-level convenience
# ═══════════════════════════════════════════════════════════════════════════

def analyze_mutation(sequence, left_anchor, right_anchor,
                     reference_target=None, max_mismatches=1):
    """End-to-end analysis: extract target → translate → classify.

    Parameters
    ----------
    sequence : str         — AB1 base-called sequence.
    left_anchor : str      — conserved sequence before variable region.
    right_anchor : str     — conserved sequence after variable region.
    reference_target : str — expected wild-type target DNA (optional).
    max_mismatches : int   — anchor mismatch tolerance.

    Returns
    -------
    dict
        Merged result from extract_target_region + translate_target_region.
    """
    ext = extract_target_region(sequence, left_anchor, right_anchor,
                                max_mismatches)
    trans = translate_target_region(ext["target_dna"], reference_target)
    return {**ext, **trans}
