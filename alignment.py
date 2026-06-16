"""
alignment.py — Align AB1 reads to a SnapGene reference, detect mutations.

Modes: auto-detect | --region | --feature | --aa-region
"""

from Bio import Align
from Bio import SeqIO
from Bio.Seq import Seq

# ---- Scoring ----
_MATCH, _MISMATCH = 2.0, -3.0
_GAP_OPEN, _GAP_EXTEND = -5.0, -2.0


def _make_aligner(mode="global"):
    a = Align.PairwiseAligner()
    a.mode = mode
    a.match_score, a.mismatch_score = _MATCH, _MISMATCH
    a.open_gap_score, a.extend_gap_score = _GAP_OPEN, _GAP_EXTEND
    return a


# ---- Reference loading ----

def load_reference(path):
    """Read a SnapGene (.dna) reference sequence."""
    return str(SeqIO.read(path, "snapgene").seq)


def load_features(path):
    """Return feature list from a SnapGene file."""
    return SeqIO.read(path, "snapgene").features


def get_feature_region(features, name):
    """Find a feature by label, return {start, end, strand, type, label, codon_start}."""
    for f in features:
        label = f.qualifiers.get("label", [""])[0]
        if label.lower() == name.lower():
            return _feature_dict(f)

    matches = [f for f in features
               if name.lower() in f.qualifiers.get("label", [""])[0].lower()]
    if len(matches) == 1:
        return _feature_dict(matches[0])
    if len(matches) > 1:
        names = [f.qualifiers.get("label", [""])[0] for f in matches]
        raise ValueError(f"Multiple matches for '{name}': {names}")
    available = sorted(f.qualifiers.get("label", [""])[0] for f in features
                       if f.qualifiers.get("label", [""])[0])
    raise ValueError(f"Feature '{name}' not found. Available: {available}")


def _feature_dict(f):
    return {
        "start": int(f.location.start) + 1,
        "end": int(f.location.end),
        "strand": f.location.strand,
        "type": f.type,
        "label": f.qualifiers.get("label", [""])[0],
        "codon_start": int(f.qualifiers.get("codon_start", [1])[0]),
    }


# ---- Seed-based mapping ----

def find_best_match(sample, ref):
    """Locate sample on reference via seed matches.  Returns {ref_start, ref_end} 1-based."""
    sample, ref = sample.upper(), ref.upper()
    n_sam, n_ref = len(sample), len(ref)
    seed_size = min(40, max(12, n_sam // 5))

    estimates = []
    for frac in (0.10, 0.30, 0.50, 0.70, 0.90):
        off = min(int(n_sam * frac), n_sam - seed_size)
        pos = ref.find(sample[off:off + seed_size])
        if pos >= 0:
            est = pos - off
            if est >= 0:
                estimates.append((off, est))

    if len(estimates) < 2:
        return _local_match(sample, ref)

    median = sorted(e for _, e in estimates)[len(estimates) // 2]
    good = [(o, e) for o, e in estimates if abs(e - median) < 100]
    if len(good) < 2:
        good = estimates

    r0 = int(sum(e for _, e in good) / len(good))
    margin = 10
    return {"ref_start": max(0, r0 - margin) + 1,
            "ref_end": min(n_ref, r0 + n_sam + margin),
            "sam_start": 1, "sam_end": n_sam, "score": len(good)}


def _local_match(sample, ref):
    a = Align.PairwiseAligner()
    a.mode, a.match_score, a.mismatch_score = "local", 1.0, -1.0
    a.open_gap_score, a.extend_gap_score = -0.5, -0.5
    best = next(a.align(ref, sample))
    return {"ref_start": int(best.coordinates[0][0]) + 1,
            "ref_end": int(best.coordinates[0][1]),
            "sam_start": int(best.coordinates[1][0]) + 1,
            "sam_end": int(best.coordinates[1][1]), "score": best.score}


# ---- Alignment & Mutation Detection ----

def align_sequences(sample, ref):
    """Global alignment → (aligned_sample, aligned_reference) with gaps."""
    best = next(_make_aligner("global").align(ref, sample))
    return str(best[1]), str(best[0])


def find_differences(aligned_sam, aligned_ref):
    """Column-by-column comparison → list of {position, reference, observed, type}."""
    mutations, ref_pos = [], 0
    if len(aligned_sam) != len(aligned_ref):
        raise ValueError("Aligned sequences must be the same length")
    for rb, sb in zip(aligned_ref, aligned_sam):
        if rb != "-":
            ref_pos += 1
        if rb == sb:
            continue
        mutations.append({"position": ref_pos,
                          "reference": rb, "observed": sb,
                          "type": "insertion" if rb == "-" else
                                 "deletion" if sb == "-" else "substitution"})
    return mutations


def find_variant_blocks(aligned_sam, aligned_ref):
    """Group consecutive mismatches into blocks, absorbing ≤5bp match islands."""
    n = len(aligned_ref)
    col = [aligned_ref[i] == aligned_sam[i] for i in range(n)]

    # Absorb small match islands
    i = 0
    while i < n:
        if not col[i]:
            i += 1; continue
        start = i
        while i < n and col[i]:
            i += 1
        end = i
        if end - start <= 5:
            for j in range(start, end):
                col[j] = False

    # Group mismatches
    blocks, i = [], 0
    while i < n:
        if col[i]:
            i += 1; continue
        start = i
        while i < n and not col[i]:
            i += 1
        end = i - 1

        rb = sum(1 for j in range(start, end + 1) if aligned_ref[j] != "-")
        sb = sum(1 for j in range(start, end + 1) if aligned_sam[j] != "-")
        matches = sum(1 for j in range(start, end + 1) if aligned_ref[j] == aligned_sam[j])
        length = end - start + 1
        rs = sum(1 for j in range(start) if aligned_ref[j] != "-") + 1

        blocks.append({"ref_start": rs, "ref_end": rs + rb - 1,
                       "ref_bases": rb, "sample_bases": sb,
                       "net_change": sb - rb,
                       "identity": round(matches / length, 3) if length else 0})
    return blocks


def filter_edge_blocks(blocks, aligned_ref):
    """Remove alignment boundary artifacts (extreme size ratios)."""
    if not blocks:
        return blocks
    total = sum(1 for c in aligned_ref if c != "-")
    return [b for b in blocks
            if not (b["ref_bases"] == 0 and b["sample_bases"] == 0)
            and b["ref_start"] <= total
            and not (b["ref_bases"] <= 2 and b["sample_bases"] >= 20)
            and not (b["sample_bases"] <= 2 and b["ref_bases"] >= 20)]


def extract_block_sequences(aligned_ref, aligned_sam, ref_start, ref_end):
    """Extract ungapped (ref_dna, sample_dna) for a variant block."""
    ref_chars, sam_chars, ref_pos, collecting = [], [], 0, False
    for r, s in zip(aligned_ref, aligned_sam):
        if r != "-":
            ref_pos += 1
        if not collecting:
            if ref_start <= ref_end and ref_pos == ref_start:
                collecting = True
            elif ref_start > ref_end and ref_pos == ref_start - 1:
                collecting = True; continue
        if collecting:
            ref_chars.append(r); sam_chars.append(s)
        if not collecting:
            continue
        if ref_end >= ref_start:
            if ref_pos >= ref_end and r != "-":
                break
        elif r != "-" and ref_pos >= ref_start:
            if ref_chars and ref_chars[-1] == r:
                ref_chars.pop(); sam_chars.pop()
            break
    return ("".join(c for c in ref_chars if c != "-"),
            "".join(c for c in sam_chars if c != "-"))


# ---- Main analysis entry point ----

def analyze_alignment(sample_seq, ref_path, region=None, feature=None):
    """Align an AB1 read to a SnapGene reference, return full analysis dict.

    Parameters
    ----------
    sample_seq : str   — AB1 DNA sequence
    ref_path : str     — path to SnapGene .dna file
    region : str|None  — nucleotide window e.g. "448-519"
    feature : str|None — feature label e.g. "Cas12j3"

    Returns
    -------
    {aligned_sample, aligned_reference, mutations, blocks,
     ref_start, ref_end, covered_length, feature?}
    """
    ref_seq = load_reference(ref_path).upper()
    sample_seq = sample_seq.upper()
    feature_info = None

    if feature:
        features = load_features(ref_path)
        feature_info = get_feature_region(features, feature)

    if region:
        ref_start, ref_end = _parse_region(region, len(ref_seq))
        sample_seq = _trim_to_region(sample_seq, ref_seq, ref_start, ref_end)
    elif feature_info:
        feat_seq = ref_seq[feature_info["start"] - 1:feature_info["end"]]
        m = find_best_match(sample_seq, feat_seq)
        ref_start = feature_info["start"] + m["ref_start"] - 1
        ref_end = feature_info["start"] + m["ref_end"] - 1
    else:
        m = find_best_match(sample_seq, ref_seq)
        ref_start, ref_end = m["ref_start"], m["ref_end"]

    ref_window = ref_seq[ref_start - 1:ref_end]
    aligned_sam, aligned_ref = align_sequences(sample_seq, ref_window)
    mutations = find_differences(aligned_sam, aligned_ref)
    blocks = filter_edge_blocks(find_variant_blocks(aligned_sam, aligned_ref), aligned_ref)

    result = {"aligned_sample": aligned_sam, "aligned_reference": aligned_ref,
              "mutations": mutations, "blocks": blocks,
              "ref_start": ref_start, "ref_end": ref_end,
              "covered_length": len(sample_seq)}
    if feature_info:
        result["feature"] = feature_info
    return result


# ---- Internal helpers ----

def _trim_to_region(sample, ref, ref_start, ref_end):
    """Trim AB1 to the portion mapping within [ref_start, ref_end]."""
    wlen = ref_end - ref_start + 1
    if abs(len(sample) - wlen) < max(wlen, 30):
        return sample

    m = find_best_match(sample, ref)
    fw = ref[m["ref_start"] - 1:m["ref_end"]]
    fal_s, fal_r = align_sequences(sample, fw)

    extracted, rpos = [], m["ref_start"] - 1
    for rc, sc in zip(fal_r, fal_s):
        if rc != "-":
            rpos += 1
        if ref_start <= rpos <= ref_end:
            extracted.append(sc)
        if rpos > ref_end:
            break
    trimmed = "".join(extracted).replace("-", "")
    return trimmed if trimmed else sample


def _parse_region(region, ref_len):
    """Parse '100-600' or '100..600' → (start, end) 1-based inclusive."""
    import re
    parts = re.split(r"[-:.]+", region.strip())
    if len(parts) != 2:
        raise ValueError(f"Invalid region: {region!r}")
    s, e = int(parts[0]), int(parts[1])
    if s < 1 or e > ref_len or s >= e:
        raise ValueError(f"Region {s}-{e} out of bounds (ref={ref_len})")
    return s, e


# ---- CLI test ----
if __name__ == "__main__":
    import sys
    s, ref = sys.argv[1] if len(sys.argv) > 1 else "ATCG", \
             sys.argv[2] if len(sys.argv) > 2 else "plasmid.dna"
    r = analyze_alignment(s, ref)
    print(f"region:{r['ref_start']}-{r['ref_end']}  blocks:{len(r['blocks'])}")
    for b in r["blocks"]:
        ref_d, sam_d = extract_block_sequences(
            r["aligned_reference"], r["aligned_sample"],
            b["ref_start"], b["ref_end"])
        print(f"  [{b['ref_start']}-{b['ref_end']}] {b['ref_bases']}bp→{b['sample_bases']}bp"
              f"  net:{b['net_change']:+d}  {ref_d}/{sam_d}")
