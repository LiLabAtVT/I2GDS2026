# Manually supplied inputs

One pipeline input is published as supplementary material rather than as
deposited data, and it is not redistributable. Fetch your own copy.

| File | Source | Licence as printed in the document | Used by |
|---|---|---|---|
| `10038_2019_684_MOESM1_ESM.pdf` | Yamagishi et al. 2020, *J Hum Genet* 65:41–48, supplementary annotation — https://doi.org/10.1038/s10038-019-0684-3 | *"© The Author(s), under exclusive licence to The Japan Society of Human Genetics 2019"* | `20_extract_pdf_annotation.py` |

The supplement carries no licence statement of its own, so it inherits its
parent article's terms. That article is a subscription work, so the file is not
redistributed here. Using your own copy is ordinary use of an article your
institution subscribes to; committing it to a repository other people clone is
publication, which is a different thing. Virginia Tech has access, so retrieving
it from the DOI above takes about a minute.

Drop it in this directory under exactly that filename. The pipeline looks for it
here by name and `20_extract_pdf_annotation.py` fails with an explicit message
if it is absent, rather than proceeding without it.

**Class members (I2GDS 2026):** a copy is kept in the class project folder on
ARC, readable by the class allocation only. From this folder on TinkerCliffs:

```bash
cp "/projects/intro2gds/I2GDS2026/Team3/Elowen Final Project/10038_2019_684_MOESM1_ESM.pdf" resources/manual_inputs/
```

Otherwise, if you are setting up on ARC, copy your own download across directly rather than expecting a
`git clone` to bring it:

```bash
scp "10038_2019_684_MOESM1_ESM.pdf" \
    <user>@tinkercliffs1.arc.vt.edu:~/I2GDS2026/FinalIndividualProject/Elowen_Cox/resources/manual_inputs/
```

## Why a PDF is a pipeline input at all

The 2020 annotation was distributed as a **PDF-rendered GFF3**, not as a data
file. The gene identifiers used throughout that paper exist only in that
rendering, and they do **not** match the `/locus_tag` values in the deposited
INSDC records — they are offset by one on chromosome 1. Recovering them is the
only way to connect a gene named in the paper to a sequence in the public
database. See `docs/08_results_identifier_crosswalk.md`.

`20_extract_pdf_annotation.py` validates its own output against the counts
published in Table 2 and refuses to emit a GFF3 that does not reconcile. Treat
its report as a gate, not as logging.
