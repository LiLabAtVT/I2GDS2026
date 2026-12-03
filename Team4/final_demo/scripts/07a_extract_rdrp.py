#!/usr/bin/env python3
"""
Step 1 of 5: extract one RdRp (or, for the ssDNA virus, Rep) protein per
curated virus_id, and assign each to a phylogenetic clade group matching
the paper's reference figures (Figs 4, 5, 7, 9, 11, 12 of
Ruiz-Padilla et al. 2021, mBio 12:e03705-20).

For single-segment viruses (segment=="U"), the RdRp is reliably the
single best/longest predicted ORF already in results/05_curation/orf_best.fasta
(supplied with this demo -- the output of the upstream dereplication/ORF
-calling stage). For the 12 multi-segment virus_ids, the RdRp is NOT
always the longest segment (confirmed exception: Botrytis cinerea
mycovirus 4 / BcMyV4, where RNA3 -- not the longest RNA1 -- carries the
RdRp per the paper's own Fig 10 and body text) -- so these are hardcoded
from the paper's explicit per-segment domain descriptions.

Run from anywhere; paths are resolved relative to this script's location
(final_demo/scripts/ -> final_demo/).
"""
import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
CURATED_TSV = ROOT / "results" / "05_curated_viruses.tsv"
ORF_BEST_FASTA = ROOT / "results" / "05_curation" / "orf_best.fasta"
OUT_DIR = ROOT / "results" / "07_phylogeny"
OUT_DIR.mkdir(parents=True, exist_ok=True)

# virus_id -> RdRp-bearing segment label (as used in 05_curated_viruses.tsv)
RDRP_SEGMENT_OVERRIDE = {
    "VG0001": "RNA1",  # Botryotinia fuckeliana partitivirus 1 (RNA2=CP)
    "VG0003": "1",     # Botrytis cinerea binarnavirus 1 (seg2=HP)
    "VG0004": "1",     # binarnavirus 2
    "VG0005": "1",     # binarnavirus 3
    "VG0006": "1",     # binarnavirus 5
    "VG0007": "1",     # bocivirus 1 (RNA1=Bunya-RdRp; RNA2=MP, RNA3=NCP)
    "VG0008": "RNA1",  # botybirnavirus 2 (RNA2=HP)
    "VG0033": "RNA1",  # mycovirus 3 (RNA2=HP)
    "VG0034": "RNA3",  # mycovirus 4 (BcMyV4) -- RdRp on RNA3, NOT RNA1 (longest)
    "VG0035": "RNA1",  # mycovirus 5 (RNA2=HP)
    "VG0065": "RNA1",  # partitivirus 3 (RNA2=CP)
    "VG0071": "RNA1",  # Botrytis porri botybirnavirus 1 (RNA2=HP)
}

# virus_id -> clade group, matching the paper's reference figures.
# Groups "hypovirus_fusarivirus" and "endornavirus" have NO paper reference
# accessions available in this demo: the paper placed those phylogenies in
# supplementary figures not included here -- our own curated sequences are
# used alone for those clades.
CLADE_ASSIGNMENT = {
    # Fig 4: Mitovirus + Botourmiaviridae
    "VG0023": "mitovirus_botourmia", "VG0024": "mitovirus_botourmia",
    "VG0025": "mitovirus_botourmia", "VG0026": "mitovirus_botourmia",
    "VG0027": "mitovirus_botourmia", "VG0028": "mitovirus_botourmia",
    "VG0029": "mitovirus_botourmia", "VG0030": "mitovirus_botourmia",
    "VG0031": "mitovirus_botourmia", "VG0085": "mitovirus_botourmia",
    "VG0086": "mitovirus_botourmia",
    "VG0048": "mitovirus_botourmia", "VG0049": "mitovirus_botourmia",
    "VG0050": "mitovirus_botourmia", "VG0051": "mitovirus_botourmia",
    "VG0052": "mitovirus_botourmia", "VG0053": "mitovirus_botourmia",
    "VG0054": "mitovirus_botourmia", "VG0055": "mitovirus_botourmia",
    "VG0056": "mitovirus_botourmia", "VG0057": "mitovirus_botourmia",
    "VG0058": "mitovirus_botourmia", "VG0059": "mitovirus_botourmia",
    "VG0060": "mitovirus_botourmia", "VG0061": "mitovirus_botourmia",
    "VG0062": "mitovirus_botourmia", "VG0063": "mitovirus_botourmia",
    "VG0064": "mitovirus_botourmia", "VG0070": "mitovirus_botourmia",
    "VG0078": "mitovirus_botourmia", "VG0080": "mitovirus_botourmia",
    "VG0081": "mitovirus_botourmia", "VG0088": "mitovirus_botourmia",
    # Fig 5: Narnavirus/Leviviridae (binarnavirus test case)
    "VG0003": "narna_levi", "VG0004": "narna_levi",
    "VG0005": "narna_levi", "VG0006": "narna_levi",
    "VG0036": "narna_levi", "VG0076": "narna_levi",
    # Fig 7: ssRNA+ misc (alpha-like, umbra-like, deltaflexi, flexi, mycotymovirus)
    "VG0002": "ssRNA_misc", "VG0067": "ssRNA_misc", "VG0089": "ssRNA_misc",
    "VG0090": "ssRNA_misc", "VG0009": "ssRNA_misc", "VG0084": "ssRNA_misc",
    "VG0072": "ssRNA_misc", "VG0012": "ssRNA_misc", "VG0032": "ssRNA_misc",
    "VG0087": "ssRNA_misc", "VG0075": "ssRNA_misc",
    # Fig 9: ssRNA- viruses
    "VG0037": "ssRNA_neg", "VG0038": "ssRNA_neg", "VG0039": "ssRNA_neg",
    "VG0040": "ssRNA_neg", "VG0041": "ssRNA_neg", "VG0042": "ssRNA_neg",
    "VG0043": "ssRNA_neg", "VG0044": "ssRNA_neg", "VG0045": "ssRNA_neg",
    "VG0046": "ssRNA_neg", "VG0047": "ssRNA_neg", "VG0007": "ssRNA_neg",
    "VG0079": "ssRNA_neg", "VG0082": "ssRNA_neg",
    # Fig 11A: Partitiviridae + other bisegmented dsRNA
    "VG0001": "dsRNA_partiti", "VG0065": "dsRNA_partiti",
    "VG0033": "dsRNA_partiti", "VG0035": "dsRNA_partiti",
    "VG0077": "dsRNA_partiti",
    # Fig 11B: Botybirnavirus / Totiviridae (Victorivirus) / Quadriviridae
    "VG0008": "dsRNA_toti_quad", "VG0071": "dsRNA_toti_quad",
    "VG0068": "dsRNA_toti_quad", "VG0069": "dsRNA_toti_quad",
    "VG0034": "dsRNA_toti_quad", "VG0083": "dsRNA_toti_quad",
    # Fig 12C: ssDNA (Geminiviridae/Genomoviridae context)
    "VG0066": "ssDNA", "VG0018": "ssDNA", "VG0091": "ssDNA",
    # No paper reference figure available in this demo -- own-sequences-only
    # trees.
    "VG0019": "hypovirus_fusarivirus", "VG0020": "hypovirus_fusarivirus",
    "VG0021": "hypovirus_fusarivirus", "VG0022": "hypovirus_fusarivirus",
    "VG0013": "hypovirus_fusarivirus", "VG0014": "hypovirus_fusarivirus",
    "VG0015": "hypovirus_fusarivirus", "VG0016": "hypovirus_fusarivirus",
    "VG0017": "hypovirus_fusarivirus",
    "VG0010": "endornavirus", "VG0011": "endornavirus",
    # VG0073, VG0074 intentionally omitted: no comparable reference clade
    # in any of Figs 4/5/7/9/11/12 (unrelated families).
}


def load_orf_best():
    seqs = {}
    gid = None
    chunks = []
    with open(ORF_BEST_FASTA) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if gid is not None:
                    seqs[gid] = "".join(chunks)
                gid = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line)
        if gid is not None:
            seqs[gid] = "".join(chunks)
    return seqs


def main():
    orf_seqs = load_orf_best()

    # virus_id -> list of (segment, rep_global_id)
    members = {}
    virus_name = {}
    with open(CURATED_TSV) as fh:
        r = csv.DictReader(fh, delimiter="\t")
        for row in r:
            vid = row["virus_id"]
            virus_name[vid] = row["virus_name"]
            members.setdefault(vid, []).append((row["segment"], row["rep_global_id"]))

    out_fasta = OUT_DIR / "our_rdrp_proteins.fasta"
    out_meta = OUT_DIR / "our_rdrp_meta.tsv"
    n_written = 0
    n_skipped_no_clade = 0
    n_skipped_no_orf = 0
    with open(out_fasta, "w") as ffa, open(out_meta, "w", newline="") as fmeta:
        w = csv.writer(fmeta, delimiter="\t")
        w.writerow(["virus_id", "virus_name", "clade", "segment_used", "rep_global_id", "aa_len"])
        for vid, segs in sorted(members.items()):
            clade = CLADE_ASSIGNMENT.get(vid)
            if clade is None:
                n_skipped_no_clade += 1
                continue
            if vid in RDRP_SEGMENT_OVERRIDE:
                target_seg = RDRP_SEGMENT_OVERRIDE[vid]
                match = [gid for seg, gid in segs if seg == target_seg]
                if not match:
                    print(f"WARNING: {vid} override segment {target_seg} not found among {segs}")
                    continue
                rep_global_id = match[0]
                seg_used = target_seg
            else:
                # single-segment (segment == "U"): take its one representative
                rep_global_id = segs[0][1]
                seg_used = segs[0][0]

            seq = orf_seqs.get(rep_global_id)
            if not seq:
                n_skipped_no_orf += 1
                print(f"WARNING: no ORF found for {vid} ({rep_global_id})")
                continue

            safe_name = virus_name[vid].replace(" ", "_").replace("(", "").replace(")", "")
            header = f">{vid}|{safe_name}|{clade}"
            ffa.write(header + "\n")
            for i in range(0, len(seq), 70):
                ffa.write(seq[i:i+70] + "\n")
            w.writerow([vid, virus_name[vid], clade, seg_used, rep_global_id, len(seq)])
            n_written += 1

    print(f"wrote {n_written} RdRp/Rep proteins ({out_fasta.name}); "
          f"skipped {n_skipped_no_clade} (no clade assigned), "
          f"{n_skipped_no_orf} (no ORF found)")


if __name__ == "__main__":
    main()
