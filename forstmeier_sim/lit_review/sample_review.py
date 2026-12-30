"""Draw 10 of the papers coded `uses_glm_2plus = y` for blind manual review.
Writes review_blind.csv: paper metadata plus the empty coding columns of
coding.csv (definitions in coding_rules.md). Refuses to overwrite an existing
file, which may hold hand-entered codings.
"""

import csv
import random
from pathlib import Path

HERE = Path(__file__).parent
SEED = 20261229
N = 10


def read(name):
    with open(HERE / name, newline="") as f:
        return list(csv.DictReader(f))


def files(doi):
    """Local copies of the article (PDF, else XML) and of its supplements."""
    stem = doi.replace("/", "_")
    main = [HERE / "papers" / (stem + ext) for ext in (".pdf", ".xml")]
    main = [p for p in main if p.exists()][:1]
    si = sorted(p for p in (HERE / "papers" / "si").glob(stem + "_si*") if p.suffix != ".txt")
    return ["; ".join(str(p.relative_to(HERE)) for p in x) for x in (main, si)]


coding = read("coding.csv")
titles = {r["doi"]: r["title"] for r in read("sample.csv")}
dois = sorted(r["doi"] for r in coding if r["uses_glm_2plus"] == "y")
chosen = random.Random(SEED).sample(dois, N)
journals = {r["doi"]: r["journal"] for r in coding}
blank = [k for k in coding[0] if k not in ("doi", "journal")]
meta = ["doi", "journal", "title", "url", "file", "supplement"]

with open(HERE / "review_blind.csv", "x", newline="") as f:
    w = csv.DictWriter(f, fieldnames=meta + blank, restval="")
    w.writeheader()
    for doi in sorted(chosen, key=lambda d: (journals[d], d)):
        main, si = files(doi)
        w.writerow({"doi": doi, "journal": journals[doi], "title": titles[doi],
                    "url": "https://doi.org/" + doi, "file": main, "supplement": si})
