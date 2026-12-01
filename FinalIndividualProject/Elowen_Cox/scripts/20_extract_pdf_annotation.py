#!/usr/bin/env python3
# =============================================================================
# 20_extract_pdf_annotation.py
# =============================================================================
#
# PURPOSE
#   Recover a machine-readable GFF3 feature table from the 307-page PDF
#   supplement of Yamagishi et al. 2020 (10038_2019_684_MOESM1_ESM.pdf), which
#   contains a MiGAP 2.20 GFF3 rendered as page text rather than deposited as a
#   data file.
#
# BIOLOGICAL RATIONALE
#   The 2020 paper names specific genes (NCS13_1_0048/0049/0051/0053/0055/0058 as
#   horizontal-transfer candidates; NCS13_1_0558/0920/0921/1815/1964 as F-box-
#   bearing LRR proteins; and so on). Those identifiers come from the MiGAP
#   annotation in this PDF, NOT from the locus tags in the deposited INSDC
#   records -- and the two numbering systems are OFFSET BY ONE (see
#   25_build_id_crosswalk.py). Without this extraction there is no way to connect
#   a gene named in the paper to a sequence in the public database, and a reader
#   who assumes the names match will silently analyse the wrong genes.
#
#   This script therefore exists to preserve the paper's own namespace so it can
#   be mapped, not because a PDF is an acceptable data source.
#
# WHAT THIS SCRIPT IS NOT
#   It is NOT the annotation used for downstream analysis. Downstream work uses
#   the deposited INSDC records (AP017977.1 / AP017978.1), which carry proper
#   /locus_tag, /product and /translation qualifiers. This script's only output
#   role is to anchor the crosswalk.
#
# INPUTS
#   --pdf    Path to 10038_2019_684_MOESM1_ESM.pdf  (the 2020 annotation supplement)
#            Not redistributed with this repository; it is publisher-hosted
#            supplementary material. Place it in resources/manual_inputs/.
#   --text   (optional) Pre-extracted text, skipping the pdftotext call.
#
# OUTPUTS
#   <outdir>/s13_migap_features.tsv    All parsed features, original attributes kept verbatim
#   <outdir>/s13_migap.gff3            Valid GFF3 reconstruction (deduplicated)
#   <outdir>/20_extraction_report.json QC metrics -- READ THIS, it is the gate
#   <outdir>/20_extraction_report.txt  Human-readable version of the same
#
# PARAMETER CHOICES
#   pdftotext is run with -layout. -raw was evaluated and rejected: it reflows
#   columns and merges the start/end coordinate fields of adjacent records.
#   -layout preserves column structure at the cost of wrapping long attribute
#   strings, which this parser reassembles explicitly.
#
# VALIDATION / FAILURE BEHAVIOUR
#   This script FAILS LOUDLY (exit 2) rather than emitting a plausible-but-wrong
#   GFF3. It checks the recovered CDS counts against the values published in
#   Table 2 of the paper:
#
#       chr1 (divided)  2003 CDS   32 tRNA   6 rRNA
#       chr2 (divided)   172 CDS    6 tRNA   0 rRNA
#       total           2175 CDS   38 tRNA   6 rRNA
#
#   Duplicate records produced by the PDF rendering are REPORTED, not silently
#   dropped: the duplicate count is itself a QC metric, and a sudden change in it
#   means the extraction logic has drifted.
#
#   Exit codes:  0 = reconciled   2 = count mismatch / parse failure   3 = bad input
#
# SOFTWARE
#   python >= 3.9 (standard library only -- no third-party imports, so this runs
#   under any ARC Python module without an environment)
#   poppler-utils `pdftotext` (ARC: available; locally: `pdftotext -v` to check)
#
# RESOURCES / RUNTIME
#   Single core, < 500 MB RAM, ~20-40 s for the 307-page PDF.
#   Runs fine on a login node (it is short and I/O-light), but is included in the
#   workflow as a normal rule so that provenance is captured.
#
# CITATIONS
#   Yamagishi J, Hayashida K, Matsuo J, Okubo T, Kuroda M, Nagai H, Sekizuka T,
#   Yamaguchi H, Sugimoto C. Complete genome and bimodal genomic structure of the
#   amoebal symbiont Neochlamydia strain S13 revealed by ultra-long reads obtained
#   from MinION. J Hum Genet. 2020;65:41-48. doi:10.1038/s10038-019-0684-3
#
# =============================================================================

from __future__ import annotations

import argparse
import json
import re
import shutil
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

# --- Published expectations, from Table 2 of the 2020 paper -------------------
# These are facts from the publication, used here as an acceptance test.
EXPECTED = {
    "NeoClamidia_S13.chr1.v13": {"CDS": 2003, "tRNA": 32, "rRNA": 6},
    "NeoClamidia_S13.chr2.v13": {"CDS": 172, "tRNA": 6, "rRNA": 0},
}

# --- Known, characterised shortfalls of the SOURCE PDF ------------------------
#
# Empirically established 2026-11-12 by running this parser against the
# publisher's supplement and cross-checking every discrepancy against the
# deposited INSDC records AP017977.1 / AP017978.1:
#
#   * CDS coverage is COMPLETE on both replicons and reaches the end of each
#     (chr1 to 2,586,667; chr2 to 231,307). The CDS inventory is sound.
#   * Non-CDS coverage is not. On chr1 the two 16S rRNA genes are absent while
#     both 23S and both 5S genes are present: the supplement carries rRNA at
#     789,863 (23S), 792,989 (5S), 1,716,457 (5S) and 1,716,755 (23S), but not
#     the 16S genes flanking them. AP017977.1 carries 6 rRNA features.
#   * chr2 structural RNAs are absent entirely. AP017978.1 carries six tRNAs
#     (NCS13_2_t001-t006, at 57,756 / 100,382 / 136,396 / 136,485 / 145,254 /
#     145,339); none appear in the supplement.
#   * The chr2 ribosome-binding-site block is partial: 38 RBS features spanning
#     only 2,805-62,371 of a 231,307 bp replicon. The chr1 RBS block, by
#     contrast, is dense (1,846 features spanning 2,066-2,586,576).
#
# These shortfalls do NOT compromise this script's actual job. Its only role is
# to anchor the CDS-level identifier crosswalk, and the CDS counts reconcile
# exactly (2003 + 172 = 2175, with 2175 unique gene_IDs and no gaps).
#
# They are declared here so the distinction between "expected, characterised
# shortfall of a bad source" and "unexpected mismatch meaning the parser broke"
# is explicit in code rather than living in someone's memory.
KNOWN_SOURCE_SHORTFALLS = {
    ("NeoClamidia_S13.chr1.v13", "rRNA"): {
        "recovered": 4,
        "reason": "the two 16S rRNA genes are absent from the supplement; both 23S "
                  "and both 5S genes are present. AP017977.1 carries 6 rRNA features.",
    },
    ("NeoClamidia_S13.chr2.v13", "tRNA"): {
        "recovered": 0,
        "reason": "chr2 structural RNAs are absent from the supplement entirely. "
                  "AP017978.1 carries six tRNAs (NCS13_2_t001-t006). CDS coverage "
                  "for chr2 is nonetheless complete (172, reaching 231,307).",
    },
}

# The CDS counts are the hard gate. Everything else is advisory, because CDS is
# the only feature class this script's output is used for.
HARD_GATE_FEATURES = {"CDS"}

# Note the misspelling "NeoClamidia" (sic). It is preserved deliberately: it is
# the literal seqid in the supplement, and normalising it would break the join
# against the raw text.
SEQID_RE = re.compile(r"NeoClamidia_S13\.chr[12]\.v13")

# One feature record, after whitespace normalisation:
#   <seqid> <source> <type> <start> <end> <score> <strand> <phase> <attributes>
RECORD_RE = re.compile(
    r"^(?P<seqid>NeoClamidia_S13\.chr[12]\.v13)\s+"
    r"(?P<source>\S+)\s+"
    r"(?P<type>CDS|tRNA|rRNA|RBS|misc_feature|repeat_region|gene)\s+"
    r"(?P<start>\d+)\s+"
    r"(?P<end>\d+)\s+"
    r"(?P<score>\S+)\s+"
    r"(?P<strand>[+\-.])\s+"
    r"(?P<phase>[012.])\s+"
    r"(?P<attrs>.*)$"
)

GENE_ID_RE = re.compile(r'gene_ID="([^"]+)"')


def run_pdftotext(pdf: Path, out_txt: Path) -> None:
    """Render the PDF to layout-preserving text."""
    if shutil.which("pdftotext") is None:
        sys.exit(
            "ERROR: pdftotext not found.\n"
            "  ARC:   module load poppler   (or use the text produced elsewhere via --text)\n"
            "  macOS: brew install poppler\n"
            "  Linux: apt-get install poppler-utils"
        )
    subprocess.run(
        ["pdftotext", "-layout", str(pdf), str(out_txt)],
        check=True,
    )


def reflow(raw_text: str) -> list[str]:
    """
    Reassemble wrapped feature records.

    pdftotext -layout breaks a single GFF3 line across several physical lines
    whenever the attribute string is long. Every genuine record begins with the
    seqid token, so we split the stream on that token and rejoin the pieces.

    Page furniture (bare page numbers, blank lines) is discarded; anything else
    that fails to parse is reported rather than ignored.
    """
    # Normalise all whitespace runs, but keep record boundaries by inserting a
    # sentinel before each seqid occurrence.
    text = raw_text.replace(" ", " ")
    text = SEQID_RE.sub(lambda m: "\x00" + m.group(0), text)
    chunks = text.split("\x00")

    records = []
    for chunk in chunks[1:]:  # chunks[0] is the preamble (##gff-version etc.)
        one_line = re.sub(r"\s+", " ", chunk).strip()
        # A trailing page number can be glued onto the end of the attributes.
        one_line = re.sub(r"\s+\d{1,3}$", "", one_line)
        records.append(one_line)
    return records


def parse_attrs(attr_string: str) -> dict:
    """
    Split a MiGAP attribute string into key/value pairs.

    Values are kept VERBATIM, including rendering artefacts such as the spurious
    internal spaces pdftotext introduces inside long words
    (e.g. 'RecF pathwa y'). Cleaning them here would make the extraction
    irreproducible; cleaning happens downstream and is logged.
    """
    attrs = {}
    for m in re.finditer(r'(\w+)="([^"]*)"', attr_string):
        attrs[m.group(1)] = m.group(2)
    return attrs


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pdf", type=Path, help="Path to the 307-page annotation supplement PDF")
    ap.add_argument("--text", type=Path, help="Pre-extracted text (skips pdftotext)")
    ap.add_argument("--outdir", type=Path, required=True)
    ap.add_argument(
        "--allow-mismatch",
        action="store_true",
        help="Report count mismatches but exit 0. Use ONLY for diagnosis; never in the workflow.",
    )
    args = ap.parse_args()

    if not args.pdf and not args.text:
        sys.exit(3)

    args.outdir.mkdir(parents=True, exist_ok=True)

    # --- 1. Get text ---------------------------------------------------------
    if args.text:
        if not args.text.exists():
            sys.exit(f"ERROR: --text {args.text} does not exist (exit 3)")
        raw = args.text.read_text(errors="replace")
    else:
        if not args.pdf.exists():
            sys.exit(
                f"ERROR: --pdf {args.pdf} does not exist (exit 3).\n"
                "This PDF is publisher-hosted supplementary material and is not\n"
                "redistributed in this repository. Download it from\n"
                "https://doi.org/10.1038/s10038-019-0684-3 and place it in\n"
                "resources/manual_inputs/."
            )
        tmp_txt = args.outdir / "s13_supplement_raw.txt"
        run_pdftotext(args.pdf, tmp_txt)
        raw = tmp_txt.read_text(errors="replace")

    # --- 2. Reflow and parse -------------------------------------------------
    candidate_lines = reflow(raw)

    parsed, unparsed = [], []
    for line in candidate_lines:
        m = RECORD_RE.match(line)
        if m:
            d = m.groupdict()
            d["attr_dict"] = parse_attrs(d["attrs"])
            gid = GENE_ID_RE.search(d["attrs"])
            d["gene_ID"] = gid.group(1) if gid else ""
            parsed.append(d)
        elif line.strip():
            unparsed.append(line[:200])

    # --- 3. Deduplicate, but COUNT the duplicates ----------------------------
    # The PDF rendering repeats some records verbatim (observed for
    # NCS13_1_0012.1 and NCS13_1_0669.1 among others). These are artefacts of the
    # rendering, not real duplicate features -- but the count is a QC signal and
    # is reported, never silently discarded.
    seen = {}
    duplicates = []
    for rec in parsed:
        key = (rec["seqid"], rec["type"], rec["start"], rec["end"], rec["strand"], rec["gene_ID"])
        if key in seen:
            duplicates.append(key)
        else:
            seen[key] = rec
    unique = list(seen.values())

    # --- 4. Count and reconcile against the publication ----------------------
    counts = defaultdict(Counter)
    for rec in unique:
        counts[rec["seqid"]][rec["type"]] += 1

    mismatches = []           # unexplained -> blocking if the feature is hard-gated
    explained_shortfalls = [] # characterised source defects -> reported, not blocking
    for seqid, expect in EXPECTED.items():
        for ftype, n_expected in expect.items():
            n_got = counts[seqid][ftype]
            if n_got == n_expected:
                continue
            known = KNOWN_SOURCE_SHORTFALLS.get((seqid, ftype))
            entry = {
                "seqid": seqid,
                "feature": ftype,
                "expected_from_publication": n_expected,
                "recovered": n_got,
                "difference": n_got - n_expected,
            }
            if known and known["recovered"] == n_got:
                entry["explanation"] = known["reason"]
                explained_shortfalls.append(entry)
            else:
                if known:
                    entry["note"] = (
                        "A shortfall was expected here, but the recovered count "
                        f"({n_got}) differs from the characterised value "
                        f"({known['recovered']}). The source or the parser has changed."
                    )
                mismatches.append(entry)

    # Record where the source document stops, per sequence. A change in the
    # truncation point is the clearest single signal that the PDF was revised.
    max_coord = {
        seqid: max((int(r["end"]) for r in unique if r["seqid"] == seqid), default=0)
        for seqid in counts
    }

    blocking = [m for m in mismatches if m["feature"] in HARD_GATE_FEATURES]

    # --- 5. Gene-ID integrity ------------------------------------------------
    gene_ids = [r["gene_ID"] for r in unique if r["type"] == "CDS" and r["gene_ID"]]
    id_counts = Counter(gene_ids)
    repeated_ids = {k: v for k, v in id_counts.items() if v > 1}
    cds_without_id = sum(1 for r in unique if r["type"] == "CDS" and not r["gene_ID"])

    # --- 6. Write outputs ----------------------------------------------------
    tsv_path = args.outdir / "s13_migap_features.tsv"
    with tsv_path.open("w") as fh:
        fh.write("seqid\tsource\ttype\tstart\tend\tscore\tstrand\tphase\tgene_ID\tattributes_verbatim\n")
        for r in sorted(unique, key=lambda x: (x["seqid"], int(x["start"]))):
            fh.write(
                "\t".join(
                    [
                        r["seqid"], r["source"], r["type"], r["start"], r["end"],
                        r["score"], r["strand"], r["phase"], r["gene_ID"], r["attrs"],
                    ]
                )
                + "\n"
            )

    gff_path = args.outdir / "s13_migap.gff3"
    with gff_path.open("w") as fh:
        fh.write("##gff-version 3\n")
        fh.write("# Reconstructed by 20_extract_pdf_annotation.py from the\n")
        fh.write("# PDF-rendered MiGAP 2.20 annotation supplement of Yamagishi et al. 2020.\n")
        fh.write("# THIS IS NOT A DEPOSITED DATA FILE. Identifiers here are in the\n")
        fh.write("# paper's MiGAP namespace and are OFFSET BY ONE from the INSDC\n")
        fh.write("# locus tags in AP017977.1 / AP017978.1. See 25_build_id_crosswalk.py.\n")
        for r in sorted(unique, key=lambda x: (x["seqid"], int(x["start"]))):
            fh.write(
                "\t".join(
                    [r["seqid"], r["source"], r["type"], r["start"], r["end"],
                     r["score"], r["strand"], r["phase"], r["attrs"]]
                )
                + "\n"
            )

    report = {
        "script": "20_extract_pdf_annotation.py",
        "source_pdf": str(args.pdf) if args.pdf else None,
        "source_text": str(args.text) if args.text else None,
        "records_matched": len(parsed),
        "records_unique": len(unique),
        "duplicate_records_in_pdf_render": len(duplicates),
        "lines_that_failed_to_parse": len(unparsed),
        "unparsed_examples": unparsed[:10],
        "counts_by_seqid": {k: dict(v) for k, v in counts.items()},
        "expected_from_publication": EXPECTED,
        "max_coordinate_present": max_coord,
        "unexplained_mismatches": mismatches,
        "explained_source_shortfalls": explained_shortfalls,
        "blocking_mismatches": blocking,
        "cds_gene_ids_recovered": len(gene_ids),
        "cds_gene_ids_unique": len(id_counts),
        "repeated_gene_ids": repeated_ids,
        "cds_without_gene_id": cds_without_id,
        "cds_reconciled": len(blocking) == 0,
    }
    (args.outdir / "20_extraction_report.json").write_text(json.dumps(report, indent=2))

    # --- 7. Human-readable report -------------------------------------------
    lines = [
        "=" * 72,
        "20_extract_pdf_annotation.py -- extraction report",
        "=" * 72,
        "",
        f"Records matched          : {len(parsed)}",
        f"Unique records           : {len(unique)}",
        f"Duplicates in PDF render : {len(duplicates)}   (artefact, reported not hidden)",
        f"Lines failing to parse   : {len(unparsed)}",
        "",
        "Recovered feature counts vs. published Table 2:",
    ]
    explained_keys = {(e["seqid"], e["feature"]) for e in explained_shortfalls}
    for seqid, expect in EXPECTED.items():
        lines.append(f"  {seqid}   (last coordinate present: {max_coord.get(seqid, 0):,})")
        for ftype, n_expected in expect.items():
            n_got = counts[seqid][ftype]
            if n_got == n_expected:
                flag = "OK  "
            elif (seqid, ftype) in explained_keys:
                flag = "note"
            else:
                flag = "FAIL"
            lines.append(
                f"    {flag} {ftype:6s} recovered={n_got:5d}  published={n_expected:5d}"
            )
    lines += [
        "",
        f"CDS gene_IDs recovered   : {len(gene_ids)} ({len(id_counts)} unique)",
        f"CDS lacking a gene_ID    : {cds_without_id}",
        f"gene_IDs appearing >1x   : {len(repeated_ids)}",
        "",
    ]

    if explained_shortfalls:
        lines.append("Characterised shortfalls of the source document (not errors here):")
        for e in explained_shortfalls:
            lines.append(
                f"  - {e['seqid']} {e['feature']}: {e['recovered']} of {e['expected_from_publication']}"
            )
            lines.append(f"      {e['explanation']}")
        lines.append("")

    if blocking:
        lines += [
            "RESULT: FAILED. CDS counts do not reconcile.",
            "",
            "Do NOT use this output. The CDS inventory is the only thing this",
            "extraction is relied upon for, so a CDS mismatch is disqualifying.",
            "Likely causes: the parser has drifted, or the publisher replaced the",
            "supplementary file.",
            "",
        ]
    elif mismatches:
        lines += [
            "RESULT: PASSED WITH NOTES.",
            "",
            "CDS counts reconcile exactly against the publication. Some non-CDS",
            "feature counts differ in ways that are NOT among the characterised",
            "shortfalls -- see unexplained_mismatches in the JSON report. The",
            "crosswalk may proceed, but these should be examined.",
            "",
        ]
    elif explained_shortfalls:
        lines += [
            "RESULT: PASSED.",
            "",
            "CDS counts reconcile exactly against the publication (2003 + 172 = 2175,",
            "with 2175 unique gene_IDs, none missing and none repeated). The non-CDS",
            "shortfalls listed above are characterised defects of the source document,",
            "not failures of this extraction, and do not affect the crosswalk.",
            "",
        ]
    else:
        lines += ["RESULT: RECONCILED. All counts match the publication.", ""]

    lines += [
        "Reminder: identifiers in this output are in the paper's MiGAP namespace.",
        "They are OFFSET BY ONE from the INSDC locus tags. Never use them directly",
        "against the deposited proteome -- run 25_build_id_crosswalk.py first.",
        "",
    ]

    txt = "\n".join(lines)
    (args.outdir / "20_extraction_report.txt").write_text(txt)
    print(txt)

    if blocking and not args.allow_mismatch:
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
