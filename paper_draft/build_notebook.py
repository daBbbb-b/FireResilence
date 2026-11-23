"""Turn paper_draft/notebook_source.py (cells separated by '# %%') into notebooks/paper_draft_results.ipynb.

    python paper_draft/build_notebook.py
    jupyter nbconvert --to notebook --execute --inplace notebooks/paper_draft_results.ipynb
"""
from pathlib import Path

import nbformat

ROOT = Path(__file__).resolve().parents[1]
source = (ROOT / "paper_draft" / "notebook_source.py").read_text(encoding="utf-8")

cells = []
for block in source.split("\n# %%")[1:]:
    header, _, body = block.partition("\n")
    body = body.strip("\n")
    if header.strip() == "[markdown]":
        text = "\n".join(line[2:] if line.startswith("# ") else line.lstrip("#") for line in body.split("\n"))
        cells.append(nbformat.v4.new_markdown_cell(text))
    else:
        cells.append(nbformat.v4.new_code_cell(body))

notebook = nbformat.v4.new_notebook(cells=cells)
notebook.metadata["kernelspec"] = {"display_name": "Python 3", "language": "python", "name": "python3"}
nbformat.write(notebook, ROOT / "notebooks" / "paper_draft_results.ipynb")
print(f"[OK] {len(cells)} cells")
