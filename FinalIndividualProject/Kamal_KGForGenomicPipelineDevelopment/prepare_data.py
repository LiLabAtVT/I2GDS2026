"""Convert the three prototype plans (docx/pdf) to plain text and copy highlights.md into data/.

Usage: python prepare_data.py [--src PlansFromI2GDS_students]
"""
import argparse
import shutil
from pathlib import Path

import docx
from pypdf import PdfReader

PLANS = {"Yuwen": "Yuwen.pdf", "Shuang": "Shuang.docx", "Orlando": "Orlando.docx"}
OUT = Path("data")


def docx_text(path):
    d = docx.Document(path)
    parts = [p.text for p in d.paragraphs if p.text.strip()]
    for t in d.tables:  # plans often hold approach comparisons in tables
        for row in t.rows:
            cells = []
            for c in row.cells:
                if c.text.strip() and c.text.strip() not in cells:  # merged cells repeat
                    cells.append(c.text.strip())
            if cells:
                parts.append(" | ".join(cells))
    return "\n".join(parts)


def pdf_text(path):
    return "\n".join(page.extract_text() or "" for page in PdfReader(path).pages)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--src", default="PlansFromI2GDS_students")
    src = Path(ap.parse_args().src)
    (OUT / "plans").mkdir(parents=True, exist_ok=True)
    for name, fn in PLANS.items():
        f = src / fn
        text = pdf_text(f) if f.suffix == ".pdf" else docx_text(f)
        (OUT / "plans" / f"{name}.txt").write_text(text)
        print(f"{name}: {len(text):,} chars -> data/plans/{name}.txt")
    shutil.copy(src / "highlights.md", OUT / "highlights.md")
    print("copied highlights.md -> data/highlights.md")


if __name__ == "__main__":
    main()
