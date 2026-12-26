"""Fetch pinned author-use blocks to a private directory. Stop on content drift."""

from pathlib import Path
import sys, hashlib, json, re
import requests
from bs4 import BeautifulSoup

pins = Path("manifests/aj26/credit_sources.json")


def block(page, spec):
    paragraphs = page.select(spec["selector"])
    a, b = spec["range"]
    assert len(paragraphs) >= b
    if spec["selector"] == "pre":
        return paragraphs[a].get_text().strip()
    return "\n\n".join(" ".join(p.get_text().split()) for p in paragraphs[a:b])


def digest(text):
    return hashlib.sha256(text.encode("utf8")).hexdigest()


def tex(text):
    # Protect visible links. Never execute HTML, source macros or retrieved code.
    escape = {c: "\\" + c for c in "#%$_{}&"}
    escape.update(
        {
            "~": r"\textasciitilde{}",
            "^": r"\textasciicircum{}",
            "\\": r"\textbackslash{}",
        }
    )
    parts = re.split(r"((?:https?://|www\.)[^\s()]+)", text)
    for j, s in enumerate(parts):
        if j % 2:
            a = s.rstrip(".,:;")
            parts[j] = r"\url{" + a + "}" + s[len(a) :]
        else:
            parts[j] = "".join(escape.get(x, x) for x in s)
    return "".join(parts)


if __name__ == "__main__":
    dest = Path(sys.argv[1]).resolve()
    if Path.cwd().resolve() in [dest, *dest.parents]:
        raise ValueError("Choose a private location outside this checkout")
    pages = {}
    pending = {}
    for key, spec in json.loads(pins.read_text()).items():
        url = spec["source"]
        if url not in pages:
            r = requests.get(url, timeout=25)
            r.raise_for_status()
            pages[url] = BeautifulSoup(r.content, "html.parser")
        s = block(pages[url], spec)
        if digest(s) != spec["sha256"]:
            raise ValueError(key + " changed. Review the source manually.")
        if key == "desi":
            assert "opinions" in s and "funding agencies" in s
        if key == "website_only":
            continue
        pending[key + ".txt"] = s
        pending[key + ".tex"] = s if spec["selector"] == "pre" else tex(s)
    dest.mkdir(mode=0o700, parents=True, exist_ok=False)
    for name, s in pending.items():
        (dest / name).write_text(s, encoding="utf8")
    print("Pinned blocks verified. Inspect the private drafts before typesetting.")
