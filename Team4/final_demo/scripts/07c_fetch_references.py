#!/usr/bin/env python3
"""
Step 2 of 5: fetch one RdRp/Rep/replicase protein per external reference
accession (from scripts/07b_reference_accessions.tsv) via NCBI efetch,
selecting the correct CDS by product-keyword when a record has more than
one annotated gene (e.g. phage genomes with coat+replicase, togaviruses
with structural+nonstructural polyproteins).

Uses `efetch -db nuccore -id ACC -format fasta_cds_aa`, which returns every
annotated CDS of the record already translated -- no local ORF-calling
needed, and avoids any ambiguity about reading frame/strand.

Needs internet access (NCBI E-utilities) -- run this on a login/data
-transfer node, not inside a compute job without internet.
"""
import csv
import re
import subprocess
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
REF_TSV = ROOT / "scripts" / "07b_reference_accessions.tsv"
OUT_DIR = ROOT / "results" / "07_phylogeny" / "ref_proteins"
OUT_DIR.mkdir(parents=True, exist_ok=True)
LOG_PATH = ROOT / "results" / "07_phylogeny" / "fetch_references.log"

# ordered by specificity -- first match wins when a record has multiple CDS
KEYWORDS = [
    "rna-dependent rna polymerase", "rna dependent rna polymerase", "rdrp",
    "nonstructural polyprotein", "replicase polyprotein",
    "replication-associated protein", "replication associated protein",
    "replication initiator", "rep protein", "bunya-rdrp", "bunya rdrp",
    "polymerase", "replicase", "polyprotein", "rep",
]


def parse_fasta_cds_aa(text):
    """Yield (header, product, sequence) for each CDS record in
    efetch's fasta_cds_aa output."""
    header, chunks = None, []
    for line in text.splitlines():
        if line.startswith(">"):
            if header is not None:
                yield header, "".join(chunks)
            header, chunks = line[1:], []
        else:
            chunks.append(line.strip())
    if header is not None:
        yield header, "".join(chunks)


def pick_cds(records):
    """records: list of (header, seq). Pick by keyword priority, else
    longest sequence."""
    if not records:
        return None
    for kw in KEYWORDS:
        for header, seq in records:
            m = re.search(r"\[protein=([^\]]+)\]", header)
            product = m.group(1).lower() if m else ""
            if kw in product:
                return header, seq
    return max(records, key=lambda hs: len(hs[1]))


def fetch_accession(accession, retries=3):
    for attempt in range(retries):
        try:
            result = subprocess.run(
                ["efetch", "-db", "nuccore", "-id", accession, "-format", "fasta_cds_aa"],
                capture_output=True, text=True, timeout=60,
            )
            text = result.stdout
            if text.strip().startswith(">"):
                return text
        except subprocess.TimeoutExpired:
            pass
        time.sleep(2 * (attempt + 1))
    return None


def main():
    rows = list(csv.DictReader(open(REF_TSV), delimiter="\t"))
    by_clade = {}
    n_ok, n_fail = 0, 0
    with open(LOG_PATH, "w") as log:
        for i, row in enumerate(rows, 1):
            acc, name, clade = row["accession"], row["organism_name"], row["clade"]
            text = fetch_accession(acc)
            if not text:
                print(f"[{i}/{len(rows)}] FAIL  {acc}  {name}", flush=True)
                log.write(f"FAIL\t{acc}\t{name}\t{clade}\n")
                n_fail += 1
                time.sleep(0.4)
                continue
            records = list(parse_fasta_cds_aa(text))
            chosen = pick_cds(records)
            if chosen is None:
                print(f"[{i}/{len(rows)}] NOCDS {acc}  {name}", flush=True)
                log.write(f"NOCDS\t{acc}\t{name}\t{clade}\n")
                n_fail += 1
                time.sleep(0.4)
                continue
            header, seq = chosen
            m = re.search(r"\[protein=([^\]]+)\]", header)
            product = m.group(1) if m else "unknown"
            safe_name = name.replace(" ", "_").replace("(", "").replace(")", "")
            fasta_header = f">{acc}|{safe_name}|{clade}|{product}"
            by_clade.setdefault(clade, []).append((fasta_header, seq))
            print(f"[{i}/{len(rows)}] OK    {acc}  {name}  ({len(records)} CDS, chose '{product}', {len(seq)} aa)", flush=True)
            log.write(f"OK\t{acc}\t{name}\t{clade}\t{product}\t{len(seq)}\n")
            n_ok += 1
            time.sleep(0.4)

    for clade, seqs in by_clade.items():
        out_fasta = OUT_DIR / f"{clade}.fasta"
        with open(out_fasta, "w") as fh:
            for header, seq in seqs:
                fh.write(header + "\n")
                for j in range(0, len(seq), 70):
                    fh.write(seq[j:j+70] + "\n")
        print(f"wrote {out_fasta} ({len(seqs)} sequences)")

    print(f"TOTAL ok={n_ok} fail={n_fail} of {len(rows)}")


if __name__ == "__main__":
    main()
