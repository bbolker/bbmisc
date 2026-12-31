"""Build toc_sept2007.csv: every article in the September 2007 issues of the
five journals surveyed by Forstmeier & Schielzeth (2011), with abstracts.
All five come from Crossref by print-issue date; see get_toc.py for abstracts.
"""

import csv
from pathlib import Path

from get_toc import (PRINT_JOURNALS, clean_jats, fill_europepmc, fill_openalex,
                     get_json)

OUT = Path(__file__).with_name("toc_sept2007.csv")
JOURNALS = {**PRINT_JOURNALS, "ProcB": "0962-8452"}


def rows_for(journal, issn):
    flt = ("from-print-pub-date:2007-09-01,until-print-pub-date:2007-09-30,"
           "type:journal-article")
    url = (f"https://api.crossref.org/journals/{issn}/works?filter={flt}&rows=500"
           "&select=DOI,title,volume,issue,page,abstract")
    return [{"journal": journal,
             "doi": it["DOI"].lower(),
             "volume": it.get("volume", ""),
             "issue": it.get("issue", ""),
             "page": it.get("page", ""),
             "title": clean_jats((it.get("title") or [""])[0]),
             "abstract": clean_jats(it.get("abstract", "")),
             "abstract_source": "crossref" if it.get("abstract") else ""}
            for it in get_json(url)["message"]["items"]]


def main():
    rows = []
    for journal, issn in JOURNALS.items():
        rows += rows_for(journal, issn)
    fill_openalex(rows)
    fill_europepmc(rows)

    fields = ["journal", "doi", "volume", "issue", "page", "title",
              "abstract_source", "abstract"]
    with OUT.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)

    for j in JOURNALS:
        sub = [r for r in rows if r["journal"] == j]
        issues = sorted({(r["volume"], r["issue"]) for r in sub})
        print(f"{j:10s} {len(sub):3d} articles, "
              f"{sum(bool(r['abstract']) for r in sub):3d} with abstracts, {issues}")


if __name__ == "__main__":
    main()
