#!/usr/bin/env python3
"""Replace the 'Citation, license ...' section of README.md with a new section file.
Usage: python3 update_readme_citations.py README.md README_citation_section.md
The section is replaced from its '## ' heading up to the next '## ' heading (or end of file).
"""
import re, sys
from pathlib import Path

readme, new = Path(sys.argv[1]), Path(sys.argv[2])
text = readme.read_text(encoding="utf-8")
body = new.read_text(encoding="utf-8").rstrip() + "\n"
m = re.search(r"^##\s+.*Citation, license.*$", text, flags=re.M | re.I)
if not m:
    sys.exit("Heading 'Citation, license ...' not found; nothing changed.")
nxt = re.search(r"^## ", text[m.end():], flags=re.M)
end = m.end() + nxt.start() if nxt else len(text)
out = text[:m.start()] + body + ("\n" + text[end:] if nxt else "")
readme.write_text(out, encoding="utf-8")
print(f"Replaced characters {m.start()}-{end}; new length {len(out)}")
