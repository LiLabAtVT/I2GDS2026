# =============================================================================
# 01_download_genbank.R
# ONE-TIME step, run only by the project owner (Shuang), NOT by peer reviewers.
#
# Searches NCBI GenBank for each species x marker, downloads up to `cap`
# records, and saves a FROZEN snapshot:
#   data/frozen/accessions.csv   - exactly which records were used, and when
#   data/frozen/raw_12S.fasta    - raw sequences (headers: accession|species|marker)
#   data/frozen/raw_COI.fasta
#
# Peers start from these frozen files, so everyone gets the same answer even
# though GenBank changes daily.
#
# Usage (from the repo root):   Rscript scripts/01_download_genbank.R
# Optional: set an NCBI API key for faster downloads:
#   Sys.setenv(ENTREZ_KEY = "your_key")   or   export ENTREZ_KEY=your_key
# =============================================================================

suppressPackageStartupMessages({
  library(rentrez)
  library(readr)
  library(dplyr)
})

cap <- 50  # max records per species x marker (keeps the peer module small)

if (nzchar(Sys.getenv("ENTREZ_KEY"))) set_entrez_key(Sys.getenv("ENTREZ_KEY"))

species <- read_csv("data/species.csv", show_col_types = FALSE)

# Search terms per marker. Complete mitochondrial genomes are included because
# they contain every marker region; in-silico PCR later cuts out the region.
marker_terms <- c(
  "12S" = '(12S[All Fields] OR "mitochondrion, complete genome"[Title])',
  "COI" = '(COI[Gene] OR COX1[Gene] OR CO1[Gene] OR "cytochrome oxidase subunit I"[Title] OR "mitochondrion, complete genome"[Title])'
)

dir.create("data/frozen", recursive = TRUE, showWarnings = FALSE)
today <- format(Sys.Date())
records <- list()
fasta_lines <- list("12S" = character(), "COI" = character())

for (sp in species$species) {
  for (mk in names(marker_terms)) {
    term <- sprintf('"%s"[ORGN] AND %s AND 1:30000[SLEN]', sp, marker_terms[[mk]])
    hits <- entrez_search(db = "nucleotide", term = term, retmax = cap)
    message(sprintf("%-26s %-4s total in GenBank: %5d | downloading: %d",
                    sp, mk, hits$count, length(hits$ids)))
    if (length(hits$ids) == 0) {
      records[[length(records) + 1]] <- tibble(
        species_query = sp, marker = mk, total_in_genbank = hits$count,
        accession = NA_character_, organism = NA_character_,
        title = NA_character_, length = NA_integer_, retrieved = today)
      next
    }
    # Metadata (accession, organism, title, length)
    summ <- entrez_summary(db = "nucleotide", id = hits$ids)
    if (length(hits$ids) == 1) summ <- list(summ)
    meta <- tibble(
      species_query = sp, marker = mk, total_in_genbank = hits$count,
      accession = vapply(summ, `[[`, "", "accessionversion"),
      organism  = vapply(summ, `[[`, "", "organism"),
      title     = vapply(summ, `[[`, "", "title"),
      length    = vapply(summ, function(x) as.integer(x$slen), 1L),
      retrieved = today)
    records[[length(records) + 1]] <- meta

    # Sequences
    fa <- entrez_fetch(db = "nucleotide", id = hits$ids, rettype = "fasta")
    fa <- strsplit(fa, "\n")[[1]]
    fa <- fa[nzchar(fa)]
    hdr <- grep("^>", fa)
    acc_in_fa <- sub("^>(\\S+).*", "\\1", fa[hdr])
    org <- meta$organism[match(acc_in_fa, meta$accession)]
    fa[hdr] <- sprintf(">%s|%s|%s", acc_in_fa, gsub(" ", "_", org), mk)
    fasta_lines[[mk]] <- c(fasta_lines[[mk]], fa)
    Sys.sleep(0.4)  # be polite to NCBI (max 3 requests/s without a key)
  }
}

write_csv(bind_rows(records), "data/frozen/accessions.csv")
for (mk in names(fasta_lines)) {
  writeLines(fasta_lines[[mk]], sprintf("data/frozen/raw_%s.fasta", mk))
}
message("Frozen snapshot written to data/frozen/ on ", today)
