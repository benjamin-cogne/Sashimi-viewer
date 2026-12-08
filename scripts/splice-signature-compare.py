#!/usr/bin/env python3
"""
Compares the splicing-signature counts of the viewer (Apps > Splicing signature, counted in the alignments, exported as
events.tsv) with rMATS-turbo's own counts of the same BAM files (A5SS.MATS.JC.txt), event by event and sample by
sample: the check that the page counts as rMATS-turbo does.

Run rMATS-turbo 4.3.0 as the signature was defined, on the same BAM files:
    rmats.py --b1 b1.txt --b2 b2.txt --gtf gencode.v49.annotation.gtf --od out --tmp tmp \
             -t paired --libType fr-firststrand --anchorLength 1 --novelSS --readLength 100 \
             --variable-read-length --allow-clipping --statoff
then:
    python3 splice-signature-compare.py events.tsv out/A5SS.MATS.JC.txt \
             --group1 PATIENT1,PATIENT2 --group2 CTRL1,CTRL2,CTRL3
where --group1 / --group2 are the page's sample names in the order of the BAM files in b1.txt / b2.txt.

Prints every event and sample whose counts differ, then a summary (exact matches, and the differences in IJC and SJC).
The page knows only the event's three exons where rMATS knows the gene's whole annotation: a difference, if any, is
expected in reads whose rMATS encoding depends on another exon of the gene.
"""
import argparse
import csv
import sys

COORDS = ("longExonStart_0base", "longExonEnd", "shortES", "shortEE", "flankingES", "flankingEE")


def key_of_id(event_id: str) -> tuple:
    p = event_id.split(":")
    return (p[2].removeprefix("chr"), *map(int, p[3:]))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("events", help="events.tsv exported from the Splicing signature app")
    ap.add_argument("rmats", help="A5SS.MATS.JC.txt of rMATS-turbo on the same BAM files")
    ap.add_argument("--group1", required=True, help="the page's sample names of rMATS group 1 (b1.txt order), comma-separated")
    ap.add_argument("--group2", default="", help="the page's sample names of rMATS group 2 (b2.txt order), comma-separated")
    a = ap.parse_args()
    names = [n for n in a.group1.split(",") if n] + [n for n in a.group2.split(",") if n]

    page: dict[tuple, dict[str, tuple[int, int]]] = {}
    with open(a.events, newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["ijc"] == "NA":
                continue
            page.setdefault(key_of_id(r["event"]), {})[r["sample"]] = (int(r["ijc"]), int(r["sjc"]))
    rm: dict[tuple, dict[str, tuple[int, int]]] = {}
    with open(a.rmats, newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            k = (r["chr"].removeprefix("chr"), *(int(r[c]) for c in COORDS))
            if k not in page:
                continue
            ijc = r["IJC_SAMPLE_1"].split(",") + (r["IJC_SAMPLE_2"].split(",") if r["IJC_SAMPLE_2"] else [])
            sjc = r["SJC_SAMPLE_1"].split(",") + (r["SJC_SAMPLE_2"].split(",") if r["SJC_SAMPLE_2"] else [])
            if len(ijc) != len(names):
                sys.exit(f"rMATS has {len(ijc)} samples, --group1/--group2 name {len(names)}")
            rm[k] = {n: (int(i), int(s)) for n, i, s in zip(names, ijc, sjc) if i != "NA" and s != "NA"}

    missing = [k for k in page if k not in rm]
    same = diff = 0
    di, ds = [], []
    print("sample\tevent\tpage_IJC\trmats_IJC\tpage_SJC\trmats_SJC")
    for k, by in page.items():
        for n, (pi, ps) in by.items():
            if k not in rm or n not in rm[k]:
                continue
            ri, rs = rm[k][n]
            if (pi, ps) == (ri, rs):
                same += 1
            else:
                diff += 1
                print(f"{n}\t{':'.join(map(str, k))}\t{pi}\t{ri}\t{ps}\t{rs}")
            di.append(pi - ri)
            ds.append(ps - rs)
    total = same + diff
    print(f"\n{same}/{total} sample-event counts identical ({100 * same / total:.1f} %)" if total else "\nno event in common")
    if diff:
        print(f"IJC page − rMATS: min {min(di)}, max {max(di)}; SJC: min {min(ds)}, max {max(ds)}")
    if missing:
        print(f"{len(missing)} event(s) of the page not in the rMATS file (another annotation, or not detected): {missing}")
    return 0 if not diff else 1


if __name__ == "__main__":
    sys.exit(main())
