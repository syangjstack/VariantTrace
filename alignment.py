"""
alignment.py — Align sample DNA to reference and identify mutations.

Two modes:
  1. --region specified:  global-align the entire AB1 read against the
     user-specified reference window only.  No searching — the window IS
     the alignment target.  This produces clean codon-to-codon matching
     because both sequences cover the same CDS.

  2. Auto-detect:  local-align to find the best-matching region on the
     reference, then global-align against that region.
"""

from Bio import Align
from Bio import SeqIO
from Bio.Seq import Seq


# ---------------------------------------------------------------------------
# Alignment scoring — tuned for Sanger reads against plasmid
# ---------------------------------------------------------------------------
_MATCH = 2.0
_MISMATCH = -3.0
_GAP_OPEN = -5.0
_GAP_EXTEND = -2.0


def _make_aligner(mode: str = "global") -> Align.PairwiseAligner:
    """Create a pre-configured aligner with sensible DNA scoring."""
    aligner = Align.PairwiseAligner()
    aligner.mode = mode
    aligner.match_score = _MATCH
    aligner.mismatch_score = _MISMATCH
    aligner.open_gap_score = _GAP_OPEN
    aligner.extend_gap_score = _GAP_EXTEND
    return aligner


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

def _detect_format(filepath: str) -> str:
    """Detect SeqIO format based on file extension."""
    lower = filepath.lower()
    if lower.endswith(".dna"):
        return "snapgene"
    return "fasta"


def load_reference(filepath: str) -> str:
    """Read a reference DNA sequence from a FASTA or SnapGene file."""
    fmt = _detect_format(filepath)
    record = SeqIO.read(filepath, fmt)
    return str(record.seq)


def load_reference_features(filepath: str) -> list:
    """Return the features list from a SnapGene or GenBank file.

    Returns an empty list for formats without features (e.g. FASTA).
    """
    fmt = _detect_format(filepath)
    if fmt == "fasta":
        return []
    record = SeqIO.read(filepath, fmt)
    return record.features


def get_feature_region(features: list, feature_name: str) -> dict | None:
    """Find a feature by its label and return region info.

    Returns a dict with keys:
        start, end: 1-based inclusive coordinates on the reference
        strand, type, label, codon_start
    or None if not found.
    """
    # Exact match first
    for f in features:
        label = f.qualifiers.get("label", [""])[0]
        if label.lower() == feature_name.lower():
            return _feature_to_dict(f)

    # Partial (case-insensitive substring) match
    matches = []
    for f in features:
        label = f.qualifiers.get("label", [""])[0]
        if feature_name.lower() in label.lower():
            matches.append(f)

    if len(matches) == 1:
        return _feature_to_dict(matches[0])
    if len(matches) > 1:
        names = sorted(f.qualifiers.get("label", [""])[0] for f in matches)
        raise ValueError(
            f"Multiple features match '{feature_name}': {names}. "
            f"Use the exact label."
        )

    # List available features for the user
    available = sorted(
        f.qualifiers.get("label", [""])[0]
        for f in features
        if f.qualifiers.get("label", [""])[0]
    )
    raise ValueError(
        f"Feature '{feature_name}' not found. Available features: {available}"
    )


def _feature_to_dict(f) -> dict:
    """Convert a Biopython SeqFeature to a simple dict."""
    return {
        "start": int(f.location.start) + 1,   # 1-based inclusive
        "end": int(f.location.end),            # 1-based inclusive
        "strand": f.location.strand,
        "type": f.type,
        "label": f.qualifiers.get("label", [""])[0],
        "codon_start": int(f.qualifiers.get("codon_start", [1])[0]),
    }


def find_best_match(sample_seq: str, reference_seq: str) -> dict:
    """Locate where *sample_seq* maps onto *reference_seq* using seed matches.

    Takes multiple seed chunks from the sample (avoiding the ends, where
    quality is lower) and finds their exact positions in the reference.
    Validates that estimates agree (within tolerance), then extrapolates
    to find the full mapping region.

    Returns {"ref_start": int, "ref_end": int} (1-based).
    """
    sample = sample_seq.upper()
    ref = reference_seq.upper()
    n_sam = len(sample)
    n_ref = len(ref)

    # Pick seeds from the interior (avoid AB1 ends, where quality is lower)
    seed_size = min(40, n_sam // 5)
    if seed_size < 12:
        seed_size = min(12, n_sam)

    # Seeds at 10%, 30%, 50%, 70%, 90% of the sample
    fractions = [0.10, 0.30, 0.50, 0.70, 0.90]
    estimates = []
    for frac in fractions:
        offset = int(n_sam * frac)
        offset = min(offset, n_sam - seed_size)
        seed = sample[offset : offset + seed_size]
        pos = ref.find(seed)
        if pos >= 0:
            est = pos - offset  # estimated ref position for sample[0]
            if est >= 0:
                estimates.append((offset, est))

    if len(estimates) < 2:
        return _find_best_match_local(sample, ref)

    # Validate consistency: estimates from different offsets should agree
    # (within a small tolerance for indels)
    est_values = [e for _, e in estimates]
    median_est = sorted(est_values)[len(est_values) // 2]

    # Keep only estimates close to the median
    good = [(off, est) for off, est in estimates if abs(est - median_est) < 100]
    if len(good) < 2:
        good = estimates  # fall back to all

    ref_start_0b = int(sum(e for _, e in good) / len(good))
    ref_end_0b = ref_start_0b + n_sam

    # Add a small margin for indels at edges
    margin = 10
    ref_start_0b = max(0, ref_start_0b - margin)
    ref_end_0b = min(n_ref, ref_end_0b + margin)

    return {
        "ref_start": ref_start_0b + 1,
        "ref_end":   ref_end_0b,
        "sam_start": 1,
        "sam_end":   n_sam,
        "score":     len(good),
    }


def _find_best_match_local(sample_seq: str, reference_seq: str) -> dict:
    """Fallback: use local alignment to locate the best-matching region."""
    aligner = Align.PairwiseAligner()
    aligner.mode = "local"
    aligner.match_score = 1.0
    aligner.mismatch_score = -1.0
    aligner.open_gap_score = -0.5
    aligner.extend_gap_score = -0.5
    alignments = aligner.align(reference_seq, sample_seq)
    best = next(alignments)

    return {
        "ref_start": int(best.coordinates[0][0]) + 1,
        "ref_end":   int(best.coordinates[0][1]),
        "sam_start": int(best.coordinates[1][0]) + 1,
        "sam_end":   int(best.coordinates[1][1]),
        "score":     best.score,
    }


def align_sequences(sample_seq: str, reference_seq: str) -> tuple:
    """Globally align *sample_seq* end-to-end against *reference_seq*.

    Returns (aligned_sample, aligned_reference) as gap-containing strings.
    """
    aligner = _make_aligner(mode="global")
    alignments = aligner.align(reference_seq, sample_seq)
    best = next(alignments)
    return (str(best[1]), str(best[0]))


def find_differences(aligned_sample: str, aligned_reference: str) -> list[dict]:
    """Compare aligned sequences position by position and identify mutations.

    Returns a list of dicts, each with keys:
        position: 1-based position in the reference sequence
        reference: expected base in the reference
        observed: observed base in the sample
        type: "substitution", "insertion", or "deletion"
    """
    mutations = []
    ref_pos = 0  # 1-based position along the reference (excludes gaps)

    for ref_base, sample_base in zip(aligned_reference, aligned_sample):
        if ref_base != "-":
            ref_pos += 1

        if ref_base == sample_base:
            continue

        if ref_base == "-":
            mutations.append({
                "position": ref_pos,
                "reference": "-",
                "observed": sample_base,
                "type": "insertion",
            })
        elif sample_base == "-":
            mutations.append({
                "position": ref_pos,
                "reference": ref_base,
                "observed": "-",
                "type": "deletion",
            })
        else:
            mutations.append({
                "position": ref_pos,
                "reference": ref_base,
                "observed": sample_base,
                "type": "substitution",
            })

    return mutations


def find_variant_blocks(aligned_sample: str, aligned_reference: str) -> list[dict]:
    """Detect variant blocks by scanning the alignment for low-identity regions.

    Walks the aligned columns and groups consecutive mismatched columns
    into variant blocks.  Small islands of matching bases (<= 5 bp) within
    a divergent region are absorbed into the block rather than splitting it.

    Each block dict:
        ref_start, ref_end: 1-based reference coordinates
        ref_bases:          reference bases in the block
        sample_bases:       sample bases in the block
        net_change:         sample - ref (negative = deletion)
        identity:           fraction of matching columns in the block
    """
    n = len(aligned_reference)

    # Pass 1: label each column as match (True) or mismatch (False)
    col_match = [aligned_reference[i] == aligned_sample[i] for i in range(n)]

    # Pass 2: absorb small match islands (<=5 consecutive matches flanked by mismatches)
    MAX_ISLAND = 5
    i = 0
    while i < n:
        if not col_match[i]:
            i += 1
            continue
        # Found a match — check if it's a small island between mismatches
        island_start = i
        while i < n and col_match[i]:
            i += 1
        island_end = i
        island_len = island_end - island_start

        before_mismatch = (island_start == 0) or not col_match[island_start - 1]
        after_mismatch = (island_end == n) or not col_match[island_end]

        if island_len <= MAX_ISLAND and (before_mismatch or after_mismatch):
            for j in range(island_start, island_end):
                col_match[j] = False

    # Pass 3: group consecutive mismatches into blocks
    blocks = []
    i = 0
    while i < n:
        if col_match[i]:
            i += 1
            continue
        start = i
        while i < n and not col_match[i]:
            i += 1
        end = i - 1

        ref_bases = sum(1 for j in range(start, end + 1) if aligned_reference[j] != "-")
        sam_bases = sum(1 for j in range(start, end + 1) if aligned_sample[j] != "-")
        matches_in_block = sum(1 for j in range(start, end + 1) if aligned_reference[j] == aligned_sample[j])
        block_len = end - start + 1

        ref_start = sum(1 for j in range(start) if aligned_reference[j] != "-") + 1
        ref_end = ref_start + ref_bases - 1

        blocks.append({
            "ref_start":    ref_start,
            "ref_end":      ref_end,
            "ref_bases":    ref_bases,
            "sample_bases": sam_bases,
            "net_change":   sam_bases - ref_bases,
            "identity":     round(matches_in_block / block_len, 3) if block_len else 0,
        })

    return blocks


def analyze_alignment(sample_seq: str, reference, region: str = None,
                     feature: str = None) -> dict:
    """Align an AB1 read to a reference and identify mutations.

    If *region* is given (e.g. "100-600"), ONLY that reference window is used
    — the AB1 is globally aligned against it directly.  This is the preferred
    mode for coding-region analysis.

    If *feature* is given (e.g. "Cas12j3"), the named feature from the
    SnapGene file defines the window.  Coordinates in the output are
    relative to the feature start (position 1 = first base of the feature).

    If neither is given, a local-alignment search locates the best-matching
    window automatically.

    reference can be a filepath (str) or a pre-loaded sequence string.

    Returns:
        {
            "aligned_sample":    gap-containing sample string,
            "aligned_reference": gap-containing reference string,
            "mutations":         [list of mutation dicts — positions are
                                 1-based within the reference window],
            "ref_start":         1-based start position on reference,
            "ref_end":           1-based end position on reference,
            "covered_length":    number of sample bases aligned,
            "feature":           feature info dict (if feature was used),
        }
    """
    if _is_filepath(reference):
        reference_seq = load_reference(reference)
    else:
        reference_seq = reference

    feature_info = None

    # Normalise case — AB1 reads are typically uppercase,
    # SnapGene exports may be lowercase.
    sample_seq = sample_seq.upper()
    reference_seq = reference_seq.upper()

    if region:
        ref_start, ref_end = _parse_region(region, len(reference_seq))
    elif feature:
        if not _is_filepath(reference):
            raise ValueError(
                "--feature requires a reference file path, not a raw sequence"
            )
        features = load_reference_features(reference)
        feature_info = get_feature_region(features, feature)
        # Search within the feature to find where the AB1 maps
        feat_seq = reference_seq[
            feature_info["start"] - 1 : feature_info["end"]
        ]
        match_info = find_best_match(sample_seq, feat_seq)
        ref_start = feature_info["start"] + match_info["ref_start"] - 1
        ref_end = feature_info["start"] + match_info["ref_end"] - 1
    else:
        match_info = find_best_match(sample_seq, reference_seq)
        ref_start, ref_end = match_info["ref_start"], match_info["ref_end"]

    # ---- Extract the reference window ----
    ref_window = reference_seq[ref_start - 1 : ref_end]

    # ---- Global alignment of AB1 against this window ----
    aligned_sample, aligned_ref_window = align_sequences(sample_seq, ref_window)

    # ---- Detect mutations ----
    mutations = find_differences(aligned_sample, aligned_ref_window)

    # ---- Detect variant blocks via low-identity sliding window ----
    blocks = find_variant_blocks(aligned_sample, aligned_ref_window)
    blocks = filter_edge_blocks(blocks, aligned_ref_window)

    result = {
        "aligned_sample":    aligned_sample,
        "aligned_reference": aligned_ref_window,
        "mutations":         mutations,
        "blocks":            blocks,
        "ref_start":         ref_start,
        "ref_end":           ref_end,
        "covered_length":    len(sample_seq),
    }
    if feature_info:
        result["feature"] = feature_info
    return result


def extract_block_sequences(aligned_ref: str, aligned_sample: str,
                            ref_start: int, ref_end: int) -> tuple:
    """Extract ungapped DNA sequences from a variant block in the alignment.

    ref_start/ref_end are 1-based ungapped positions within the reference
    window.  Returns (ref_dna, sample_dna) strings without gaps.
    """
    ref_chars = []
    sam_chars = []
    ref_pos = 0
    collecting = False

    for r, s in zip(aligned_ref, aligned_sample):
        if r != "-":
            ref_pos += 1

        # Enter block when we hit ref_start (or the insertion gap before it)
        if not collecting:
            if ref_start <= ref_end and ref_pos == ref_start:
                collecting = True
            elif ref_start > ref_end and ref_pos == ref_start - 1:
                # Pure insertion after ref_start-1 — start collecting on the
                # next column (which will have ref gap and sample base)
                collecting = True
                continue  # skip this column, start on next

        if collecting:
            ref_chars.append(r)
            sam_chars.append(s)

        if not collecting:
            continue

        # Exit conditions
        if ref_end >= ref_start:
            # Normal block: stop after last reference base in the block
            if ref_pos >= ref_end and r != "-":
                break
        else:
            # Pure insertion: stop when we see a non-gap reference base
            # (i.e., we've moved past the insertion)
            if r != "-" and ref_pos >= ref_start:
                # Remove this last reference base from the collected chars
                if ref_chars and ref_chars[-1] == r:
                    ref_chars.pop()
                    sam_chars.pop()
                break

    return (
        "".join(c for c in ref_chars if c != "-"),
        "".join(c for c in sam_chars if c != "-"),
    )


def filter_edge_blocks(blocks: list, aligned_ref: str) -> list:
    """Remove blocks that are likely alignment edge artifacts.

    Edge artifacts typically appear at the very beginning or end of the
    alignment window, with extreme size ratios between reference and sample.
    """
    if not blocks:
        return blocks

    # Count total reference bases in the alignment window
    total_ref = sum(1 for c in aligned_ref if c != "-")

    filtered = []
    for b in blocks:
        # Skip empty blocks
        if b["ref_bases"] == 0 and b["sample_bases"] == 0:
            continue
        # Skip pure insertions at the very end of the alignment
        if b["ref_start"] > total_ref:
            continue
        # Skip edge artifacts: tiny reference with huge sample (or vice versa)
        if b["ref_bases"] <= 2 and b["sample_bases"] >= 20:
            continue
        if b["sample_bases"] <= 2 and b["ref_bases"] >= 20:
            continue
        filtered.append(b)
    return filtered


# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------

def _parse_region(region: str, ref_length: int) -> tuple:
    """Parse a region string like "100-600" or "100..600" into (start, end).

    Both values are 1-based and inclusive.
    """
    import re

    parts = re.split(r"[-:.]+", region.strip())
    if len(parts) != 2:
        raise ValueError(f"Invalid region format: {region!r}.  Expected e.g. '100-600'.")

    start, end = int(parts[0]), int(parts[1])

    if start < 1:
        raise ValueError(f"Region start must be >= 1, got {start}")
    if end > ref_length:
        raise ValueError(f"Region end ({end}) exceeds reference length ({ref_length})")
    if start >= end:
        raise ValueError(f"Region start ({start}) must be < end ({end})")

    return start, end


def _is_filepath(value: str) -> bool:
    """Heuristic: treat as filepath if it looks like a path, not raw DNA."""
    import os
    if not isinstance(value, str):
        return False
    stripped = value.strip().upper()
    if stripped and all(c in "ATCGN" for c in stripped):
        return False
    return os.path.exists(value) or "." in os.path.basename(value)


# ---------------------------------------------------------------------------
# Example usage
# ---------------------------------------------------------------------------
if __name__ == "__main__":
    import sys

    sample_seq = sys.argv[1] if len(sys.argv) > 1 else "ATCGATCG"
    fasta_path = sys.argv[2] if len(sys.argv) > 2 else "reference.fasta"

    try:
        analysis = analyze_alignment(sample_seq, fasta_path)
    except FileNotFoundError:
        print(f"Reference file not found: {fasta_path}")
        sys.exit(1)

    print(f"Reference region:   {analysis['ref_start']}–{analysis['ref_end']}")
    print(f"Aligned sample:     {analysis['aligned_sample']}")
    print(f"Aligned reference:  {analysis['aligned_reference']}")
    print(f"Mutations found:    {len(analysis['mutations'])}")
    for m in analysis["mutations"]:
        print(f"  pos={m['position']} ref={m['reference']} obs={m['observed']} type={m['type']}")
