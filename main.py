"""
main.py — CLI + REPL for dna-analyze: AB1 vs SnapGene mutation analysis.
"""

import argparse
import os
import sys

from Bio.Seq import Seq
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment

from ab1_parser import parse_ab1
from alignment import (analyze_alignment, extract_block_sequences,
                       load_reference, load_features, get_feature_region)
from mutation_analysis import analyze_all_mutations


# ═══════════════════════════════════════════════════════════════════════════
# CLI
# ═══════════════════════════════════════════════════════════════════════════

def main():
    p = argparse.ArgumentParser(prog="dna-analyze")
    p.add_argument("ab1_files", nargs="*", help=".ab1 files")
    p.add_argument("--reference", "-r", required=True, help="SnapGene .dna file")
    p.add_argument("--region", help="NT window e.g. '448-519'")
    p.add_argument("--feature", "-f", help="Feature label for window + frame")
    p.add_argument("--aa-region", help="AA range e.g. '150-173'")
    p.add_argument("--trim-ends", type=int, default=0, metavar="N")
    p.add_argument("--excel", "-o", help="Export .xlsx")
    p.add_argument("--json", action="store_true")
    p.add_argument("--no-translate", action="store_true")
    p.add_argument("--interactive", "-i", action="store_true")
    args = p.parse_args()

    if args.interactive:
        return _repl(args)
    if not args.ab1_files:
        sys.exit("Need at least one .ab1 file (or use --interactive)")

    # Load reference
    ref_seq = load_reference(args.reference)
    feat_info = _resolve_feature(args)
    region = _resolve_region(args, feat_info, len(ref_seq))

    label = ""
    if args.feature:
        label = f" (feature {feat_info['label']}: {feat_info['start']}-{feat_info['end']})"
    elif region:
        label = f" (region {region})"
    print(f"Reference: {args.reference} ({len(ref_seq)} bp){label}")
    print(f"Samples:   {len(args.ab1_files)} file(s)\n")

    all_results = []
    for path in args.ab1_files:
        if not os.path.exists(path):
            print(f"  [SKIP] not found: {path}", file=sys.stderr); continue
        try:
            sample = parse_ab1(path)
        except Exception as e:
            print(f"  [SKIP] parse error {path}: {e}", file=sys.stderr); continue

        sample_name = sample["meta"].get("sample_name") or \
                      os.path.splitext(os.path.basename(path))[0]
        seq = _trim_sample(sample["seq"], args.trim_ends)
        if seq is None:
            print(f"  [SKIP] {sample_name}: too short for trim", file=sys.stderr); continue

        aln = analyze_alignment(seq, args.reference,
                                region=region,
                                feature=args.feature)
        annotated = _annotate(aln)
        abs_blocks = _abs_blocks(aln)

        all_results.append({"filename": path, "sample_name": sample_name,
                            "seq_length": len(seq),
                            "aligned_sample": aln["aligned_sample"],
                            "aligned_reference": aln["aligned_reference"],
                            "mutations": annotated, "blocks": abs_blocks,
                            "ref_start": aln["ref_start"],
                            "ref_end": aln["ref_end"],
                            "covered_length": aln["covered_length"],
                            "feature": aln.get("feature")})

        reg_str = _region_label(aln, args)
        n = len(abs_blocks)
        info = _block_summary(abs_blocks)
        print(f"  {sample_name}: {n} block(s) [{reg_str}]  ({info})")

    if not all_results:
        sys.exit("No samples processed.")

    if args.excel:
        _export_excel(all_results, args.excel, args.no_translate)
    elif args.json:
        import json; print(json.dumps(all_results, indent=2, default=str))
    elif args.no_translate:
        for r in all_results:
            _print_nt(r)
    else:
        for r in all_results:
            _print_full(r)


# ═══════════════════════════════════════════════════════════════════════════
# REPL
# ═══════════════════════════════════════════════════════════════════════════

_HELP = """\
  compare <aa>    AA region + run  (e.g. compare 150-173)
  region <nt>     NT region + run  (e.g. region 448-519)
  feature <name>  Set feature
  trim <N>        Trim N bp from AB1 ends
  add <file...>   Load AB1 files
  clear           Clear AB1 list
  run             Re-run with current settings
  excel <file>    Export .xlsx
  show            Display last results
  status          Show settings
  help            This help
  quit / q        Exit"""


def _repl(args):
    ref_seq = load_reference(args.reference)
    features = load_features(args.reference)

    print(f"Reference: {args.reference} ({len(ref_seq)} bp)")
    if features:
        names = sorted(f.qualifiers.get("label", [""])[0]
                       for f in features if f.qualifiers.get("label", [""])[0])
        print(f"Features:  {', '.join(names[:8])}"
              f"{' ...' if len(names) > 8 else ''}")
    print("Type 'help' for commands, 'quit' to exit.\n")

    ab1_paths = list(args.ab1_files)
    aa_region = args.aa_region
    nt_region = args.region
    feat_name = args.feature
    feat_info = None
    trim_ends = args.trim_ends
    no_trans = args.no_translate
    last = None

    if feat_name and features:
        try:
            feat_info = get_feature_region(features, feat_name)
        except ValueError as e:
            print(f"Feature error: {e}")

    while True:
        try:
            cmd = input("dna> ").strip()
        except (EOFError, KeyboardInterrupt):
            print("\nBye."); break
        if not cmd:
            continue

        parts = cmd.split()
        act = parts[0].lower()
        run = False

        if act in ("help", "h", "?"):
            print(_HELP); continue
        if act in ("quit", "exit", "q"):
            print("Bye."); break
        if act == "status":
            _repl_status(args, feat_name, aa_region, nt_region, trim_ends,
                         ab1_paths, no_trans); continue
        if act == "feature":
            feat_name, feat_info = _repl_feature(parts, features, feat_name, feat_info)
            continue
        if act == "trim":
            trim_ends = _repl_trim(parts, trim_ends); continue
        if act == "add":
            _repl_add(parts, ab1_paths); continue
        if act == "clear":
            ab1_paths.clear(); last = None; print("Cleared."); continue
        if act == "show":
            _repl_show(last, no_trans); continue
        if act == "excel":
            _repl_excel(parts, last, no_trans); continue
        if act == "no-translate":
            no_trans = not no_trans
            print(f"Translation: {'OFF' if no_trans else 'ON'}"); continue

        # compare / region / run
        if act in ("compare", "cmp"):
            if len(parts) < 2:
                print("Usage: compare <aa_range>"); continue
            try:
                _parse_aa(parts[1])
            except (ValueError, IndexError):
                print(f"Bad AA range: '{parts[1]}'.  Use e.g. '150-173'"); continue
            aa_region = parts[1]; nt_region = None; run = True

        elif act == "region":
            if len(parts) < 2:
                print("Usage: region <nt_range>"); continue
            if parts[1].lower() == "none":
                nt_region = aa_region = None; print("Region cleared."); continue
            nt_region = parts[1]; aa_region = None; run = True

        elif act == "run":
            run = True

        else:
            print(f"Unknown: {act}.  Type 'help'."); continue

        if not run:
            continue
        if not ab1_paths:
            print("No AB1 files.  Use 'add <file>'."); continue

        # Build effective region
        effective, feat_info = _repl_build_region(
            aa_region, nt_region, feat_name, feat_info, features, ref_seq)

        # Process
        results = []
        for path in ab1_paths:
            if not os.path.exists(path):
                print(f"  [SKIP] not found: {path}", file=sys.stderr); continue
            try:
                sample = parse_ab1(path)
            except Exception as e:
                print(f"  [SKIP] parse: {path}: {e}", file=sys.stderr); continue

            name = sample["meta"].get("sample_name") or \
                   os.path.splitext(os.path.basename(path))[0]
            seq = _trim_sample(sample["seq"], trim_ends)
            if seq is None:
                print(f"  [SKIP] {name}: too short"); continue

            aln = analyze_alignment(seq, args.reference,
                                    region=effective, feature=feat_name)
            annotated = _annotate(aln)
            abs_blocks = _abs_blocks(aln)

            results.append({"filename": path, "sample_name": name,
                            "seq_length": len(seq),
                            "aligned_sample": aln["aligned_sample"],
                            "aligned_reference": aln["aligned_reference"],
                            "mutations": annotated, "blocks": abs_blocks,
                            "ref_start": aln["ref_start"],
                            "ref_end": aln["ref_end"],
                            "covered_length": aln["covered_length"],
                            "feature": aln.get("feature")})

            reg_str = _repl_region_label(aln, feat_info, aa_region, effective)
            n = len(abs_blocks)
            info = _block_summary(abs_blocks)
            print(f"  {name}: {n} block(s) [{reg_str}]  ({info})")

        if results:
            last = results
            print()
            for r in results:
                (_print_nt(r) if no_trans else _print_full(r))


def _repl_status(args, feat, aa, nt, trim, paths, no_trans):
    print(f"  Reference:  {args.reference}")
    print(f"  Feature:    {feat or '(none)'}")
    print(f"  AA region:  {aa or '(none)'}")
    print(f"  NT region:  {nt or '(none)'}")
    print(f"  Trim ends:  {trim} bp")
    print(f"  AB1 files:  {len(paths)}")
    for p in paths:
        print(f"    - {os.path.basename(p)}")
    print(f"  Translate:  {'off' if no_trans else 'on'}")


def _repl_feature(parts, features, cur_name, cur_info):
    if len(parts) < 2:
        names = sorted(f.qualifiers.get("label", [""])[0]
                       for f in features if f.qualifiers.get("label", [""])[0])
        print(f"Available: {', '.join(names)}" if names else "No features.")
        return cur_name, cur_info
    if parts[1].lower() == "none":
        return None, None
    try:
        info = get_feature_region(features, parts[1])
        print(f"Feature: {info['label']} ({info['start']}-{info['end']}, {info['type']})")
        return parts[1], info
    except ValueError as e:
        print(f"Error: {e}")
        return cur_name, cur_info


def _repl_trim(parts, cur):
    if len(parts) < 2:
        print(f"Trim: {cur} bp")
        return cur
    try:
        v = int(parts[1])
        print(f"Trim: {v} bp"); return v
    except ValueError:
        print(f"Bad trim: {parts[1]}"); return cur


def _repl_add(parts, paths):
    if len(parts) < 2:
        print("Usage: add <file.ab1> ..."); return
    for f in parts[1:]:
        if os.path.exists(f):
            paths.append(f); print(f"  + {os.path.basename(f)}")
        else:
            print(f"  [SKIP] not found: {f}")


def _repl_show(last, no_trans):
    if not last:
        print("No results. Run a comparison first."); return
    for r in last:
        (_print_nt(r) if no_trans else _print_full(r))


def _repl_excel(parts, last, no_trans):
    if len(parts) < 2:
        print("Usage: excel <file.xlsx>"); return
    if not last:
        print("No results. Run a comparison first."); return
    _export_excel(last, parts[1], no_trans)


def _repl_build_region(aa_region, nt_region, feat_name, feat_info, features, ref_seq):
    effective = None
    if feat_name and feat_info is None and features:
        try:
            feat_info = get_feature_region(features, feat_name)
        except ValueError:
            pass
    if aa_region:
        try:
            if feat_info:
                ns, ne = _aa_to_nt(aa_region, feat_info)
                ps = feat_info["start"] + ns - 1
                pe = feat_info["start"] + ne - 1
            else:
                dummy = {"codon_start": 1, "start": 1, "end": len(ref_seq)}
                ns, ne = _aa_to_nt(aa_region, dummy)
                ps, pe = ns, ne
            effective = f"{ps}-{pe}"
        except (ValueError, IndexError) as e:
            print(f"Error: {e}")
    elif nt_region:
        effective = nt_region
    return effective, feat_info


def _repl_region_label(aln, feat_info, aa_region, effective):
    if aa_region and feat_info:
        return f"{feat_info['label']}:AA{aa_region}"
    if aa_region:
        return f"ref:{aln['ref_start']}-{aln['ref_end']} (AA {aa_region})"
    if feat_info:
        return f"{feat_info['label']}:1-{feat_info['end'] - feat_info['start'] + 1}"
    if effective:
        return f"ref:{aln['ref_start']}-{aln['ref_end']}"
    return f"ref:{aln['ref_start']}-{aln['ref_end']}"


# ═══════════════════════════════════════════════════════════════════════════
# Shared helpers
# ═══════════════════════════════════════════════════════════════════════════

def _resolve_feature(args):
    if not args.feature:
        return None
    features = load_features(args.reference)
    if not features:
        sys.exit("No features in reference.  --feature requires a SnapGene file.")
    try:
        return get_feature_region(features, args.feature)
    except ValueError as e:
        sys.exit(f"Error: {e}")


def _resolve_region(args, feat_info, ref_len):
    if args.region and args.feature:
        sys.exit("--region and --feature are mutually exclusive")
    if args.aa_region and args.region:
        sys.exit("--aa-region and --region are mutually exclusive")
    if not args.aa_region:
        return args.region
    if feat_info:
        ns, ne = _aa_to_nt(args.aa_region, feat_info)
        return f"{feat_info['start'] + ns - 1}-{feat_info['start'] + ne - 1}"
    else:
        ns, ne = _aa_to_nt(args.aa_region, {"codon_start": 1, "start": 1, "end": ref_len})
        return f"{ns}-{ne}"


def _trim_sample(seq, trim):
    if trim <= 0:
        return seq
    if len(seq) > trim * 2:
        return seq[trim:-trim]
    return None


def _annotate(aln):
    annotated = analyze_all_mutations(
        aln["aligned_reference"], aln["aligned_sample"], aln["mutations"])
    off = aln["ref_start"] - 1
    for m in annotated:
        m["position"] += off
        m["aa_position"] = (m["position"] + 2) // 3
    return annotated


def _abs_blocks(aln):
    off = aln["ref_start"] - 1
    result = []
    for b in aln.get("blocks", []):
        d = dict(b)
        d["ref_start"] += off
        d["ref_end"] += off
        result.append(d)
    return result


def _region_label(aln, args):
    feat = aln.get("feature")
    if args.aa_region and feat:
        return f"{feat['label']}:AA{args.aa_region}"
    if args.aa_region:
        return f"ref:{aln['ref_start']}-{aln['ref_end']} (AA {args.aa_region})"
    if feat:
        return f"{feat['label']}:1-{feat['end'] - feat['start'] + 1}"
    if args.region or args.aa_region:
        return f"ref:{aln['ref_start']}-{aln['ref_end']}"
    return f"ref:{aln['ref_start']}-{aln['ref_end']}"


def _block_summary(blocks):
    d = sum(1 for b in blocks if b["net_change"] < -3)
    i = sum(1 for b in blocks if b["net_change"] > 3)
    n = len(blocks) - d - i
    return ", ".join(filter(None, [
        f"{d} del" if d else "", f"{i} ins" if i else "", f"{n} norm" if n else ""]))


# ---- AA ↔ NT conversion ----

def _parse_aa(s):
    """'150-173' → (150, 173)."""
    import re
    parts = re.split(r"[-:.]+", s.strip())
    if len(parts) != 2:
        raise ValueError(f"Invalid AA range: {s!r}")
    return int(parts[0]), int(parts[1])


def _aa_to_nt(aa_range, feat):
    """AA range → (nt_start, nt_end) feature-relative."""
    a1, a2 = _parse_aa(aa_range)
    cs = feat.get("codon_start", 1)
    ns = (a1 - 1) * 3 + cs
    ne = (a2 - 1) * 3 + cs + 2
    fl = feat["end"] - feat["start"] + 1
    if ns < 1 or ne > fl:
        raise ValueError(f"AA {a1}-{a2} → nt {ns}-{ne} exceeds feature ({fl} bp)")
    return ns, ne


# ---- Translation ----

def _translate_frame(dna, result, block_abs_start):
    if not dna:
        return ""
    feat = result.get("feature")
    if feat:
        fpos = block_abs_start - feat["start"] + 1
        frame = (fpos - feat["codon_start"]) % 3
    else:
        frame = 0
    trimmed = dna[frame:] if frame > 0 else dna
    return str(Seq(trimmed).translate()) if len(trimmed) >= 3 else ""


def _classify(block):
    net = block["net_change"]
    if net <= -3:
        return "deletion"
    if net >= 3:
        return "insertion"
    return "normal"


# ---- Display ----

def _block_display(result, block):
    feat = result.get("feature")
    if feat:
        s = block["ref_start"] - feat["start"] + 1
        e = block["ref_end"] - feat["start"] + 1
        return s, e, f"{feat['label']}:{s}-{e}"
    return block["ref_start"], block["ref_end"], f"ref:{block['ref_start']}-{block['ref_end']}"


def _block_window_rel(result, block):
    ws = result["ref_start"]
    return block["ref_start"] - ws + 1, block["ref_end"] - ws + 1


def _print_nt(result):
    reg = result.get("feature")
    rl = f"{reg['label']}:1-{reg['end'] - reg['start'] + 1}" if reg else \
         f"ref:{result.get('ref_start','?')}-{result.get('ref_end','?')}"
    print(f"Sample: {result['sample_name']}")
    print(f"Region: {rl}  ({result['seq_length']} bp)\n")
    blocks = result.get("blocks", [])
    if not blocks:
        print("  (wild-type)"); return
    for b in blocks:
        _, _, label = _block_display(result, b)
        rs, re_ = _block_window_rel(result, b)
        rd, sd = extract_block_sequences(result["aligned_reference"],
                                         result["aligned_sample"], rs, re_)
        print(f"  [{label}] {_classify(b)}\n    DNA: {rd}/{sd}")


def _print_full(result):
    reg = result.get("feature")
    rl = f"{reg['label']}:1-{reg['end'] - reg['start'] + 1}" if reg else \
         f"ref:{result.get('ref_start','?')}-{result.get('ref_end','?')}"
    print(f"Sample: {result['sample_name']}")
    print(f"Region: {rl}  ({result['seq_length']} bp)\n")
    blocks = result.get("blocks", [])
    if not blocks:
        print("  (wild-type)"); return
    for b in blocks:
        _, _, label = _block_display(result, b)
        rs, re_ = _block_window_rel(result, b)
        rd, sd = extract_block_sequences(result["aligned_reference"],
                                         result["aligned_sample"], rs, re_)
        j = _classify(b)
        ra = _translate_frame(rd, result, b["ref_start"])
        sa = _translate_frame(sd, result, b["ref_start"])
        print(f"  [{label}]  {j}\n    DNA: {rd}/{sd}")
        if ra or sa:
            print(f"    AA:  {ra}/{sa}")
        print()


# ═══════════════════════════════════════════════════════════════════════════
# Excel export
# ═══════════════════════════════════════════════════════════════════════════

_MUT_HEADERS = [("Sample", 18), ("Region", 22), ("DNA Mutation", 50),
                ("AA Mutation", 30), ("Judgment", 12)]

_BLK_HEADERS = [("Sample", 18), ("Region", 22), ("Ref Start", 12),
                ("Ref End", 10), ("Ref Bases", 12), ("Sample Bases", 14),
                ("Net Change", 12), ("Identity", 10), ("Description", 40)]

_FILLS = {"deletion": PatternFill(start_color="F4CCCC", end_color="F4CCCC", fill_type="solid"),
          "insertion": PatternFill(start_color="FFF2CC", end_color="FFF2CC", fill_type="solid")}
_WRAP = Alignment(wrap_text=True, vertical="top")
_HFONT = Font(bold=True, size=11)
_HFILL = PatternFill(start_color="D9E1F2", end_color="D9E1F2", fill_type="solid")
_HALIGN = Alignment(horizontal="center")


def _export_excel(results, path, no_trans=False):
    wb = Workbook()
    ws = wb.active
    ws.title = "Mutations"
    _xl_headers(ws, _MUT_HEADERS)
    _xl_mutations(ws, results, no_trans)

    ws2 = wb.create_sheet("Variant Blocks")
    _xl_headers(ws2, _BLK_HEADERS)
    _xl_blocks(ws2, results)

    try:
        wb.save(path)
        print(f"\nExported to {path}")
    except PermissionError:
        print(f"\nError: '{path}' is open in another program.  Close it and retry.",
              file=sys.stderr)


def _xl_headers(ws, headers):
    for i, (title, width) in enumerate(headers, 1):
        c = ws.cell(row=1, column=i, value=title)
        c.font, c.fill, c.alignment = _HFONT, _HFILL, _HALIGN
        ws.column_dimensions[c.column_letter].width = width


def _xl_mutations(ws, results, no_trans):
    row = 2
    for r in results:
        blocks = r.get("blocks", [])
        if not blocks:
            ws.cell(row=row, column=1, value=r["sample_name"])
            ws.cell(row=row, column=5, value="wild-type")
            for ci in (2, 3, 4):
                ws.cell(row=row, column=ci, value="-")
            row += 1; continue

        for b in blocks:
            rs, re_ = _block_window_rel(r, b)
            rd, sd = extract_block_sequences(r["aligned_reference"],
                                             r["aligned_sample"], rs, re_)
            _, _, label = _block_display(r, b)
            j = _classify(b)
            ra = "" if no_trans else _translate_frame(rd, r, b["ref_start"])
            sa = "" if no_trans else _translate_frame(sd, r, b["ref_start"])

            ws.cell(row=row, column=1, value=r["sample_name"])
            ws.cell(row=row, column=2, value=label)
            ws.cell(row=row, column=3, value=f"{rd}/{sd}" if rd or sd else "-")
            ws.cell(row=row, column=4, value=f"{ra}/{sa}" if (ra or sa) else "-")
            ws.cell(row=row, column=5, value=j)

            for c in range(1, 6):
                ws.cell(row=row, column=c).alignment = _WRAP
            fill = _FILLS.get(j)
            if fill:
                for c in range(1, 6):
                    ws.cell(row=row, column=c).fill = fill
            row += 1

    ws.freeze_panes = "A2"
    ws.auto_filter.ref = f"A1:E{row - 1}"


def _xl_blocks(ws, results):
    row = 2
    for r in results:
        for b in r.get("blocks", []):
            net, rb, sb = b["net_change"], b["ref_bases"], b["sample_bases"]
            desc = (f"{rb}bp replaced by {sb}bp (net {net:+d}bp)" if rb and sb else
                    f"{rb}bp deletion" if rb else f"{sb}bp insertion")
            ds, de, label = _block_display(r, b)
            ident = b.get("identity", 0)

            ws.cell(row=row, column=1, value=r["sample_name"])
            ws.cell(row=row, column=2, value=label)
            ws.cell(row=row, column=3, value=ds)
            ws.cell(row=row, column=4, value=de)
            ws.cell(row=row, column=5, value=rb)
            ws.cell(row=row, column=6, value=sb)
            ws.cell(row=row, column=7, value=net)
            ws.cell(row=row, column=8, value=round(ident, 3))
            ws.cell(row=row, column=9, value=f"{desc} ({ident:.0%} identity)")
            row += 1

        if not r.get("blocks"):
            ws.cell(row=row, column=1, value=r["sample_name"])
            ws.cell(row=row, column=9, value="no variants")
            row += 1
    ws.freeze_panes = "A2"


if __name__ == "__main__":
    main()
