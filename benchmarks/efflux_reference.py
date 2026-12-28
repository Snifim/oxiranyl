"""Optional local check of the original no-inhibitor tables. No PDFs or rows exported.

The final unit in the methods must be read visually from printed p. 318.
The typed confirmation is a record of that check, never inferred from PDF text.
"""
import argparse
from decimal import Decimal as D
import json
from pathlib import Path
import re

from benchmarks.efflux_retests import compatible, historical, outliers
from benchmarks.membrane_panels import CUT, MDR, ratio, require, source

DOI = "10.1007/s11095-006-9149-4"


def original(lines):
    untreated = {}
    waiting = False
    for line in lines:
        if "WithCSA" in line:
            require(waiting and line.startswith("WithCSA "), "Unpaired inhibitor arm")
            waiting = False
        if "NoCSA" not in line:
            continue
        m = re.fullmatch(r"(\w+) NoCSA A-B:([\d.]+)T[\d.]+ B-A:([\d.]+)T[\d.]+ ([\d.]+)", line)
        require(not waiting and m and m[1].casefold() not in untreated, "Changed table layout or duplicate control")
        waiting = True
        untreated[m[1].casefold()] = m[2], m[3], m[4]
    # In this layout inhibitor rows use a separate line without a compound name.
    require(len(untreated) == 10 and not waiting,
            "Check condition boundaries")
    return untreated


def summary(data, old, flags, visual_um):
    matches = joined = rounded = same_side = 0
    seen = set()
    for k, entry in old.items():
        if entry["ref"] != 33:
            continue
        name = entry["name"]
        if name == "cetirizinea":
            name = "cetirizine"  # S4 footnote a
        require(name in data and entry["endpoint"] == MDR, "Unmatched article link")
        require(name not in seen, "Repeated compound in crosswalk")
        seen.add(name)
        ab, ba, er = data[name]
        calculated = ratio(ba) / ratio(ab)
        require(entry["concentration"] == visual_um, "Concentration discrepancy")
        matches += abs(entry["er"] - calculated) < D("1e-12")
        rounded += compatible(ab, ba, er)
        same_side += (ratio(er) >= CUT) == (entry["er"] >= CUT)
        joined += 1
    selected = [(old[k], v["measured"]) for k, v in flags.items()
                if old[k]["ref"] == 33 and v["measured"] is not None]
    require(joined == 9 and selected, "Article coverage changed")
    require(matches == joined == rounded == same_side, "Review original ratio arithmetic")
    return dict(doi=DOI, articleNoInhibitor=len(data), matchedNames=joined, sameSide=same_side,
                directionalQuotientsReproduced=matches, printedRatiosCompatible=rounded,
                tableS6WorkbookLinks=len(selected), visualFinalMicromolar=str(visual_um),
                matchedProtocolConfirmed=False)


def audit(root, pdf, visual_um):
    import pdfplumber
    require(pdfplumber.__version__ == "0.11.9" and pdf.is_file() and not pdf.is_symlink(),
            "Review reader and input")
    with pdfplumber.open(pdf) as paper:
        first = paper.pages[0].extract_text()
        require(DOI in first.replace(" ", "") and "Obradovic" in first, "Check article/version")
        data = original(paper.pages[2].extract_text().splitlines())
    old, book = historical(source(root, "kotze.zip"))
    return summary(data, old, outliers(book), ratio(visual_um))


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("root", type=Path)
    cmd.add_argument("pdf", type=Path)
    cmd.add_argument("--visually-confirmed-final-um", required=True)
    args = cmd.parse_args()
    print(json.dumps(audit(args.root, args.pdf, args.visually_confirmed_final_um), indent=2, sort_keys=True))
