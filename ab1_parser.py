"""
ab1_parser.py — Parse Sanger sequencing .ab1 (ABIF) files.

Extracts base-called sequence, per-base quality scores, and
chromatogram trace data for A/C/G/T peaks using Biopython.
"""

from Bio import SeqIO


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

def load_ab1(filepath: str):
    """Read an AB1 file and return a Biopython SeqRecord."""
    return SeqIO.read(filepath, "abi")


def extract_sequence(record) -> str:
    """Return the base-called DNA sequence string from a SeqRecord."""
    return str(record.seq)


def extract_quality(record):
    """Return per-base Phred quality scores as a list of ints.

    Tries PCON1 (primary confidence), then PCON2, then QUAL tag.
    Returns an empty list if no quality data is found.
    """
    abi = record.annotations.get("abif_raw", {})

    for tag in ("PCON1", "PCON2", "QUAL"):
        if tag in abi:
            scores = abi[tag]
            if hasattr(scores, "tolist"):
                scores = scores.tolist()
            return [int(s) for s in scores]

    return []


def extract_trace(record):
    """Return A/C/G/T trace peak intensity arrays.

    Detects base-to-channel mapping from the ABIF "FWO_" tag
    (filter wheel order).  Falls back to a default mapping.

    Returns a dict with keys "A","C","G","T", each a list of ints.
    """
    abi = record.annotations.get("abif_raw", {})

    # Discover which DATA channel holds which base
    mapping = _get_channel_mapping(abi)

    traces = {}
    for channel_idx, raw in _iter_trace_channels(abi, mapping):
        if hasattr(raw, "tolist"):
            raw = raw.tolist()
        traces[mapping[channel_idx]] = [int(v) for v in raw]

    return traces


def parse_ab1(filepath: str) -> dict:
    """Parse an AB1 file and return a dictionary with:
        - seq:        DNA sequence string
        - quality:    list of per-base Phred quality scores
        - traces:     dict of A/C/G/T → peak intensity arrays
        - meta:       selected file-level metadata
    """
    record = load_ab1(filepath)

    return {
        "seq": extract_sequence(record),
        "quality": extract_quality(record),
        "traces": extract_trace(record),
        "meta": _extract_meta(record),
    }


# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------

def _get_channel_mapping(abi: dict) -> dict:
    """Build a mapping of {channel_index: base_letter} from FWO_ data.

    FWO_ (filter wheel order) is a string, e.g. "GATC" or "ACGT",
    indicating which base each DATA channel corresponds to.
    """
    fwo = abi.get("FWO_", None)

    if fwo is not None:
        # FWO_ is often a string like "ACGT"
        order = str(fwo).strip()
        if len(order) == 4 and set(order.upper()) == {"A", "C", "G", "T"}:
            return {i: b.upper() for i, b in enumerate(order)}

    # Default mapping: DATA9=A, DATA10=C, DATA11=G, DATA12=T
    return {0: "A", 1: "C", 2: "G", 3: "T"}


def _iter_trace_channels(abi: dict, mapping: dict):
    """Yield (channel_index, raw_data) for each trace channel present."""
    # DATA9 through DATA12 hold the four trace channels
    data_tags = ["DATA9", "DATA10", "DATA11", "DATA12"]

    for channel_idx, tag in enumerate(data_tags):
        if tag not in abi:
            continue
        yield channel_idx, abi[tag]


def _extract_meta(record) -> dict:
    """Extract a few useful metadata fields from the AB1 record."""
    abi = record.annotations.get("abif_raw", {})

    return {
        "sample_name": getattr(abi.get("SMPL1"), "decode", lambda: str(abi.get("SMPL1", "")))(),
        "run_name": getattr(abi.get("RunN1"), "decode", lambda: str(abi.get("RunN1", "")))(),
        "mach_name": getattr(abi.get("MCHN1"), "decode", lambda: str(abi.get("MCHN1", "")))(),
        "n_bases": len(record.seq),
    }


# ---------------------------------------------------------------------------
# Example usage (run directly with: python ab1_parser.py)
# ---------------------------------------------------------------------------
if __name__ == "__main__":
    import sys

    filepath = sys.argv[1] if len(sys.argv) > 1 else "sample.ab1"
    result = parse_ab1(filepath)
    print(result.keys())

    print(f"\nSequence length : {len(result['seq'])}")
    print(f"Sequence (first 60): {result['seq'][:60]}")
    print(f"Quality (first 10) : {result['quality'][:10]}")
    print(f"Traces            : {list(result['traces'].keys())}")
    if result["traces"]:
        for base, arr in result["traces"].items():
            print(f"  {base} → {len(arr)} points")
