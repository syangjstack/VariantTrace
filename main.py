"""
main.py — CLI entry point for dna-analyze.

Pipes together the full workflow:
    AB1 parse(s) → reference alignment → mutation effect analysis → report

Supports batch processing of multiple AB1 files, Excel export,
targeted region analysis (--region), and SnapGene feature-based
window selection (--feature).
"""

import argparse
import os
import sys

from Bio.Seq import Seq
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment

from ab1_parser import parse_ab1
from alignment import (
    analyze_alignment,
    extract_block_sequences,
    load_reference,
    load_reference_features,
    get_feature_region,
)
from mutation_analysis import analyze_all_mutations


def main():
    parser = argparse.ArgumentParser(
        prog="dna-analyze",
        description="Analyze Sanger sequencing .ab1 files against a reference genome.",
    )
    parser.add_argument(
        "ab1_files", nargs="+", help="One or more .ab1 Sanger sequencing files"
    )
    parser.add_argument(
        "--reference", "-r", required=True,
        help="Reference FASTA (.fasta) or SnapGene (.dna) file",
    )
    parser.add_argument(
        "--region",
        help="Reference window to compare against, e.g. '100-600' (1-based, inclusive).  "
             "The AB1 read is globally aligned ONLY against this region.",
    )
    parser.add_argument(
        "--feature", "-f",
        help="SnapGene feature name (label) defining the comparison window.  "
             "Coordinates are reported relative to the feature start.",
    )
    parser.add_argument(
        "--excel", "-o",
        help="Export results to an Excel (.xlsx) file",
    )
    parser.add_argument(
        "--json", action="store_true",
        help="Output results as JSON",
    )
    parser.add_argument(
        "--no-translate", action="store_true",
        help="Skip amino acid translation, show nucleotide mutations only",
    )
    args = parser.parse_args()

    # ---- 1. Load reference ----
    try:
        reference_seq = load_reference(args.reference)
    except FileNotFoundError:
        print(f"Error: reference file not found: {args.reference}", file=sys.stderr)
        sys.exit(1)
    except Exception as e:
        print(f"Error reading reference: {e}", file=sys.stderr)
        sys.exit(1)

    if args.region and args.feature:
        print("Error: --region and --feature are mutually exclusive", file=sys.stderr)
        sys.exit(1)

    # Resolve feature info for display
    feature_info = None
    if args.feature:
        features = load_reference_features(args.reference)
        if not features:
            print("Error: reference file has no features (FASTA format?).  "
                  "--feature requires a SnapGene or GenBank file.", file=sys.stderr)
            sys.exit(1)
        try:
            feature_info = get_feature_region(features, args.feature)
        except ValueError as e:
            print(f"Error: {e}", file=sys.stderr)
            sys.exit(1)

    region_label = ""
    if args.feature:
        region_label = f" (feature {feature_info['label']}: {feature_info['start']}-{feature_info['end']})"
    elif args.region:
        region_label = f" (region {args.region})"

    print(f"Reference: {args.reference} ({len(reference_seq)} bp){region_label}")
    print(f"Samples:   {len(args.ab1_files)} file(s)")
    print()

    # ---- 2. Process each AB1 file ----
    all_results = []
    for ab1_path in args.ab1_files:
        if not os.path.exists(ab1_path):
            print(f"  [SKIP] File not found: {ab1_path}", file=sys.stderr)
            continue

        try:
            sample = parse_ab1(ab1_path)
        except Exception as e:
            print(f"  [SKIP] Failed to parse {ab1_path}: {e}", file=sys.stderr)
            continue

        sample_name = _sample_label(ab1_path, sample)
        # When --feature is used, pass the file path so features can be read.
        # Otherwise pass the pre-loaded sequence to avoid re-reading the file.
        ref_input = args.reference if args.feature else reference_seq
        alignment = analyze_alignment(
            sample["seq"], ref_input,
            region=args.region,
            feature=args.feature,
        )

        annotated = analyze_all_mutations(
            alignment["aligned_reference"],
            alignment["aligned_sample"],
            alignment["mutations"],
        )

        # Convert relative positions to absolute plasmid coordinates
        ref_offset = alignment["ref_start"] - 1
        for m in annotated:
            m["position"] += ref_offset
            m["aa_position"] = (m["position"] + 2) // 3

        abs_blocks = []
        for b in alignment.get("blocks", []):
            b_abs = dict(b)
            b_abs["ref_start"] += ref_offset
            b_abs["ref_end"] += ref_offset
            abs_blocks.append(b_abs)

        all_results.append({
            "filename": ab1_path,
            "sample_name": sample_name,
            "seq_length": len(sample["seq"]),
            "aligned_sample": alignment["aligned_sample"],
            "aligned_reference": alignment["aligned_reference"],
            "mutations": annotated,
            "blocks": abs_blocks,
            "ref_start": alignment["ref_start"],
            "ref_end": alignment["ref_end"],
            "covered_length": alignment["covered_length"],
            "feature": alignment.get("feature"),
        })

        # Build region string for display
        use_feature = alignment.get("feature")
        if use_feature:
            region_str = f"{use_feature['label']}:1-{use_feature['end'] - use_feature['start'] + 1}"
        else:
            region_str = f"ref:{alignment['ref_start']}-{alignment['ref_end']}"

        n_blocks = len(abs_blocks)
        block_info = ""
        if n_blocks:
            # Summarize: count by type
            dels = sum(1 for b in abs_blocks if b["net_change"] < -3)
            inss = sum(1 for b in abs_blocks if b["net_change"] > 3)
            norms = n_blocks - dels - inss
            parts = []
            if dels: parts.append(f"{dels} deletion(s)")
            if inss: parts.append(f"{inss} insertion(s)")
            if norms: parts.append(f"{norms} normal")
            block_info = f"  ({', '.join(parts)})"

        print(f"  {sample_name}: {n_blocks} variant block(s)  [{region_str}]{block_info}")

    if not all_results:
        print("No samples processed.", file=sys.stderr)
        sys.exit(1)

    # ---- 3. Output ----
    if args.excel:
        _export_excel(all_results, args.excel, args.no_translate)
    elif args.no_translate:
        for r in all_results:
            _report_nucleotide(r)
    elif args.json:
        import json
        print(json.dumps(all_results, indent=2, default=str))
    else:
        for r in all_results:
            _report_full(r)


# ---------------------------------------------------------------------------
# Report formatters (terminal)
# ---------------------------------------------------------------------------

def _sample_label(filepath, sample):
    meta_name = sample["meta"].get("sample_name", "")
    if meta_name:
        return str(meta_name)
    return os.path.splitext(os.path.basename(filepath))[0]


def _region_str(result):
    """Human-readable region label for one result."""
    feat = result.get("feature")
    if feat:
        feat_len = feat["end"] - feat["start"] + 1
        return f"{feat['label']}:1-{feat_len}"
    return f"ref:{result.get('ref_start', '?')}-{result.get('ref_end', '?')}"


def _report_nucleotide(result):
    """Print nucleotide-level variant block summary for one sample."""
    region = _region_str(result)
    print(f"Sample:    {result['sample_name']}")
    print(f"Region:    {region}  ({result['seq_length']} bp)")
    print()

    blocks = result.get("blocks", [])
    if not blocks:
        print("  (wild-type)")
        return

    for b in blocks:
        _, _, label = _block_display_pos(result, b)
        rel_start, rel_end = _block_window_relative(result, b)
        ref_dna, sam_dna = extract_block_sequences(
            result["aligned_reference"],
            result["aligned_sample"],
            rel_start, rel_end,
        )
        judgment = _classify_block(b)
        print(f"  [{label}] {judgment}")
        print(f"    DNA: {ref_dna}/{sam_dna}")


def _report_full(result):
    """Print human-readable variant block summary for one sample."""
    region = _region_str(result)
    print(f"Sample:    {result['sample_name']}")
    print(f"Region:    {region}  ({result['seq_length']} bp)")
    print()

    blocks = result.get("blocks", [])
    if not blocks:
        print("  (wild-type)")
        return

    for b in blocks:
        _, _, label = _block_display_pos(result, b)
        rel_start, rel_end = _block_window_relative(result, b)

        ref_dna, sam_dna = extract_block_sequences(
            result["aligned_reference"],
            result["aligned_sample"],
            rel_start, rel_end,
        )
        judgment = _classify_block(b)

        ref_aa = _translate_frame(ref_dna, result, b["ref_start"])
        sam_aa = _translate_frame(sam_dna, result, b["ref_start"])

        print(f"  [{label}]  {judgment}")
        print(f"    DNA: {ref_dna}/{sam_dna}")
        print(f"    AA:  {ref_aa}/{sam_aa}")
        print()


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _translate_frame(dna_seq, result, block_plasmid_start):
    """Translate a DNA sequence with correct reading frame.

    When a feature is active, the frame is computed from the block's
    feature-relative position.  Otherwise translates from frame 0.
    """
    if not dna_seq:
        return ""
    feat = result.get("feature")
    if feat:
        feat_pos = block_plasmid_start - feat["start"] + 1
        frame = (feat_pos - feat["codon_start"]) % 3
    else:
        frame = 0

    trimmed = dna_seq[frame:] if frame > 0 else dna_seq
    if len(trimmed) < 3:
        return ""
    return str(Seq(trimmed).translate())


def _block_display_pos(result, block):
    """Return (display_start, display_end, region_label) for a block.

    In feature mode, positions are relative to the feature start.
    Otherwise, positions are absolute plasmid coordinates.
    """
    feat = result.get("feature")
    if feat:
        start = block["ref_start"] - feat["start"] + 1
        end = block["ref_end"] - feat["start"] + 1
        label = f"{feat['label']}:{start}-{end}"
        return start, end, label
    else:
        return block["ref_start"], block["ref_end"], f"ref:{block['ref_start']}-{block['ref_end']}"


def _block_window_relative(result, block):
    """Return (rel_start, rel_end) for extracting sequences from the alignment.

    These are 1-based positions relative to the alignment window start.
    """
    window_start = result["ref_start"]
    return (
        block["ref_start"] - window_start + 1,
        block["ref_end"] - window_start + 1,
    )


def _classify_block(block):
    """Classify a variant block as normal, deletion, or insertion."""
    net = block["net_change"]
    ref_bp = block["ref_bases"]
    sam_bp = block["sample_bases"]

    # Large net change → deletion / insertion
    if net <= -3:
        return "deletion"
    if net >= 3:
        return "insertion"
    return "normal"


# ---------------------------------------------------------------------------
# Excel export
# ---------------------------------------------------------------------------

_EXCEL_HEADERS = [
    ("Sample", 18),
    ("Region", 22),
    ("DNA Mutation", 50),
    ("AA Mutation", 30),
    ("Judgment", 12),
]


def _export_excel(results, output_path, no_translate=False):
    """Write mutation analysis to an .xlsx workbook."""
    wb = Workbook()

    # ---- Sheet 1: Mutations ----
    ws = wb.active
    ws.title = "Mutations"
    _write_headers(ws, _EXCEL_HEADERS)
    _write_mutation_rows(ws, results, no_translate)

    # ---- Sheet 2: Variant Blocks (detail) ----
    ws_blk = wb.create_sheet("Variant Blocks")
    _write_blocks_sheet(ws_blk, results)

    wb.save(output_path)
    print(f"\nExported to {output_path}")


def _write_headers(ws, headers):
    header_font = Font(bold=True, size=11)
    header_fill = PatternFill(start_color="D9E1F2", end_color="D9E1F2", fill_type="solid")

    for col_idx, (title, width) in enumerate(headers, 1):
        cell = ws.cell(row=1, column=col_idx, value=title)
        cell.font = header_font
        cell.fill = header_fill
        cell.alignment = Alignment(horizontal="center")
        ws.column_dimensions[cell.column_letter].width = width


def _write_mutation_rows(ws, results, no_translate):
    """Write one row per variant block per sample."""
    effect_fills = {
        "deletion":  PatternFill(start_color="F4CCCC", end_color="F4CCCC", fill_type="solid"),
        "insertion": PatternFill(start_color="FFF2CC", end_color="FFF2CC", fill_type="solid"),
        "normal":    None,
    }
    wrap_align = Alignment(wrap_text=True, vertical="top")

    row = 2
    for r in results:
        blocks = r.get("blocks", [])

        if not blocks:
            ws.cell(row=row, column=1, value=r["sample_name"])
            ws.cell(row=row, column=2, value=_region_str(r))
            ws.cell(row=row, column=3, value="-")
            ws.cell(row=row, column=4, value="-")
            ws.cell(row=row, column=5, value="wild-type")
            row += 1
            continue

        for b in blocks:
            rel_start, rel_end = _block_window_relative(r, b)
            _, _, reg_label = _block_display_pos(r, b)

            ref_dna, sam_dna = extract_block_sequences(
                r["aligned_reference"],
                r["aligned_sample"],
                rel_start, rel_end,
            )

            if no_translate:
                ref_aa, sam_aa = "", ""
            else:
                ref_aa = _translate_frame(ref_dna, r, b["ref_start"])
                sam_aa = _translate_frame(sam_dna, r, b["ref_start"])

            judgment = _classify_block(b)

            dna_str = f"{ref_dna}/{sam_dna}" if ref_dna or sam_dna else "-"
            aa_str = f"{ref_aa}/{sam_aa}" if (ref_aa or sam_aa) else "-"

            ws.cell(row=row, column=1, value=r["sample_name"])
            ws.cell(row=row, column=2, value=reg_label)
            ws.cell(row=row, column=3, value=dna_str)
            ws.cell(row=row, column=4, value=aa_str)
            ws.cell(row=row, column=5, value=judgment)

            for c in range(1, 6):
                ws.cell(row=row, column=c).alignment = wrap_align

            fill = effect_fills.get(judgment)
            if fill:
                for c in range(1, 6):
                    ws.cell(row=row, column=c).fill = fill

            row += 1

    ws.freeze_panes = "A2"
    ws.auto_filter.ref = f"A1:E{row - 1}"


_BLOCK_HEADERS = [
    ("Sample", 18),
    ("Region", 22),
    ("Ref Start", 12),
    ("Ref End", 10),
    ("Ref Bases", 12),
    ("Sample Bases", 14),
    ("Net Change", 12),
    ("Identity", 10),
    ("Description", 40),
]


def _write_blocks_sheet(ws, results):
    """Write variant blocks detail sheet."""
    _write_headers(ws, _BLOCK_HEADERS)

    row = 2
    for r in results:
        for b in r.get("blocks", []):
            net = b["net_change"]
            rb = b["ref_bases"]
            sb = b["sample_bases"]

            if rb > 0 and sb > 0:
                desc = f"{rb}bp replaced by {sb}bp (net {net:+d}bp)"
            elif rb > 0:
                desc = f"{rb}bp deletion"
            else:
                desc = f"{sb}bp insertion"

            disp_start, disp_end, reg_label = _block_display_pos(r, b)

            ws.cell(row=row, column=1, value=r["sample_name"])
            ws.cell(row=row, column=2, value=reg_label)
            ws.cell(row=row, column=3, value=disp_start)
            ws.cell(row=row, column=4, value=disp_end)
            ws.cell(row=row, column=5, value=rb)
            ws.cell(row=row, column=6, value=sb)
            ws.cell(row=row, column=7, value=net)
            ws.cell(row=row, column=8, value=round(b.get("identity", 0), 3))
            ws.cell(row=row, column=9, value=f"{desc} ({b.get('identity', 0):.0%} identity)")
            row += 1

        if not r.get("blocks"):
            ws.cell(row=row, column=1, value=r["sample_name"])
            ws.cell(row=row, column=9, value="no variants")
            row += 1

    ws.freeze_panes = "A2"


if __name__ == "__main__":
    main()
