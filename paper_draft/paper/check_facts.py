"""Check that every \\fact[form]{key} used in main.tex is defined in facts.tex, and list facts printed as n/a.

    python paper_draft/paper/check_facts.py
"""
from pathlib import Path
import re
import sys

here = Path(__file__).resolve().parent
tex = (here / "main.tex").read_text(encoding="utf-8")
defined = set(re.findall(r"\\csname fact@([^@]+)@([a-z]*)\\endcsname", (here / "facts.tex").read_text(encoding="utf-8")))
empty = set(re.findall(r"\\csname fact@([^@]+)@[a-z]*\\endcsname\{n/a\}", (here / "facts.tex").read_text(encoding="utf-8")))
used = re.findall(r"\\fact(?:\[([a-z]*)\])?\{([^}]+)\}", tex)
missing = sorted({(key, form) for form, key in used if (key, form) not in defined})
print(f"{len(used)} uses of {len({k for _, k in used})} facts; {len(defined)} definitions")
for key, form in missing:
    print("[FAIL] not defined:", key, f"[{form}]" if form else "")
for key in sorted({k for _, k in used} & empty):
    print("[WARN] printed as n/a:", key)
cites = set(re.findall(r"\\cite\{([^}]+)\}", tex))
keys = {k.strip() for group in cites for k in group.split(",")}
bib = set(re.findall(r"\\bibitem\{([^}]+)\}", tex))
for key in sorted(keys - bib):
    print("[FAIL] cited but no bibitem:", key)
for key in sorted(bib - keys):
    print("[WARN] bibitem never cited:", key)
labels = set(re.findall(r"\\label\{([^}]+)\}", tex))
for ref in sorted(set(re.findall(r"\\ref\{([^}]+)\}", tex)) - labels):
    print("[FAIL] reference without label:", ref)
sys.exit(1 if missing or (keys - bib) else 0)
