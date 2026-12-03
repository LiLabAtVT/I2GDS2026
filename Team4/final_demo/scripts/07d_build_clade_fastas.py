#!/usr/bin/env python3
"""
Step 3 of 5: combine our own curated RdRp proteins with the downloaded
paper-reference proteins into one FASTA per clade, ready for alignment.
"""
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
PHY_DIR = ROOT / "results" / "07_phylogeny"
OUR_FASTA = PHY_DIR / "our_rdrp_proteins.fasta"
REF_DIR = PHY_DIR / "ref_proteins"
OUT_DIR = PHY_DIR / "clades"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def read_fasta(path):
    """yield (header_without_gt, seq)"""
    header, chunks = None, []
    if not path.exists():
        return
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(chunks)
                header, chunks = line[1:], []
            else:
                chunks.append(line)
        if header is not None:
            yield header, "".join(chunks)


def main():
    our_by_clade = {}
    for header, seq in read_fasta(OUR_FASTA):
        clade = header.split("|")[-1]
        our_by_clade.setdefault(clade, []).append((header, seq))

    all_clades = set(our_by_clade) | {p.stem for p in REF_DIR.glob("*.fasta")}

    summary = []
    for clade in sorted(all_clades):
        out_path = OUT_DIR / f"{clade}.fasta"
        n_our = len(our_by_clade.get(clade, []))
        n_ref = 0
        with open(out_path, "w") as out:
            for header, seq in our_by_clade.get(clade, []):
                out.write(f">OUR__{header}\n")
                for i in range(0, len(seq), 70):
                    out.write(seq[i:i+70] + "\n")
            ref_path = REF_DIR / f"{clade}.fasta"
            for header, seq in read_fasta(ref_path):
                out.write(f">REF__{header}\n")
                for i in range(0, len(seq), 70):
                    out.write(seq[i:i+70] + "\n")
                n_ref += 1
        summary.append((clade, n_our, n_ref, n_our + n_ref))
        print(f"{clade}: {n_our} ours + {n_ref} refs = {n_our + n_ref} total -> {out_path}")

    with open(PHY_DIR / "clade_summary.tsv", "w") as fh:
        fh.write("clade\tn_ours\tn_refs\tn_total\n")
        for clade, n_our, n_ref, n_total in summary:
            fh.write(f"{clade}\t{n_our}\t{n_ref}\t{n_total}\n")


if __name__ == "__main__":
    main()
