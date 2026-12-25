"""Census of the genome-engineering levers (chromatin writers, repair, replication, centromere)
in the HS6 gene set, from the eggNOG-mapper annotation.

Run from the repository root:
    python3 scripts/engineering_levers_census.py

Input   results/eggnog/hs6_eggnog.emapper.annotations.tsv   (already in this repo)
Output  results/engineering_levers_census.tsv                one row per (lever, gene)
        and a printed comparison with the gene lists quoted on epigenetics.html, section 8

Matching is by Pfam family name or KEGG ortholog, with a short description pattern only where
no family name exists. Free-text description alone is not used for a call: it matches GO-term
text on unrelated genes (for example K11592, the Dicer ortholog, is attached by eggNOG to the
MCM5, RPS7 and a cilium gene as well, so a Dicer call requires the Dicer-type Pfam families).

Limit: eggNOG-mapper annotated 9,134 of 16,088 gene models (56.8%). "Not found" means absent
from that subset, not proven absent from the genome. Every call is an annotation, not a test.
"""
import re
import sys

EGGNOG = sys.argv[1] if len(sys.argv) > 1 else "results/eggnog/hs6_eggnog.emapper.annotations.tsv"
OUT = sys.argv[2] if len(sys.argv) > 2 else "results/engineering_levers_census.tsv"


def load(path):
    rows, hdr = [], None
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            if line.startswith("query\t"):
                hdr = line.rstrip("\n").split("\t")
                continue
            if hdr:
                rows.append(dict(zip(hdr, line.rstrip("\n").split("\t"))))
    return rows


def gid(r):
    return r["query"].split(".")[0]


def pf(r):
    return set(r["PFAMs"].split(","))


def ko(r):
    return {k.replace("ko:", "") for k in r["KEGG_ko"].split(",")}


def desc(r, rx):
    return re.search(rx, r["Description"], re.I) is not None


def pfx(r, rx):
    """True if any Pfam family name of the gene matches the regular expression."""
    return any(re.search(rx, p) for p in pf(r))


# lever -> (predicate, genes quoted on the page; an empty list means "expected not found").
# The "not found" levers test Pfam names by pattern; the patterns were checked against every
# Pfam name in the annotation, so a mistyped family name cannot make a lever look absent.
LEVERS = [
    ("H3K4me3 writer, SET1/COMPASS", lambda r: "K11422" in ko(r), ["g2914", "g15152"]),
    ("Acetyltransferase, CBP/p300 type", lambda r: "HAT_KAT11" in pf(r), ["g1517", "g4398", "g4401"]),
    ("Acetyltransferase, GCN5 type", lambda r: {"Acetyltransf_1", "Bromodomain"} <= pf(r), ["g1011"]),
    ("Acetyltransferase, MYST (g8736 is ESA1, the NuA4 catalytic subunit)",
     lambda r: "MOZ_SAS" in pf(r), ["g16034", "g5581", "g8736"]),
    ("H3K79 methyltransferase, DOT1", lambda r: "DOT1" in pf(r), ["g2979", "g3872", "g6147", "g8018"]),
    ("HP1-type reader (chromo + chromo shadow)", lambda r: "Chromo_shadow" in pf(r), ["g10831"]),
    ("PRC2 core (EZH, EED, SUZ12)", lambda r: pfx(r, r"EZH2|^CXC$|VEFS|SUZ12|^EED"), []),
    ("Enhancer of polycomb-like (NuA4/Tip60 subunit elsewhere)", lambda r: "EPL1" in pf(r),
     ["g7095", "g14995"]),
    ("Dicer", lambda r: {"Dicer_dimer", "PAZ", "Ribonuclease_3"} <= pf(r), ["g4177"]),
    ("Argonaute / PIWI", lambda r: pfx(r, r"^Piwi"), []),
    ("RNA-dependent RNA polymerase", lambda r: pfx(r, r"^RdRP"), []),
    ("End joining, Ku70/Ku80", lambda r: "Ku_N" in pf(r), ["g8644", "g11508"]),
    ("End joining, ligase IV", lambda r: "DNA_ligase_IV" in pf(r), ["g10290"]),
    ("End joining, XRCC4 / XLF", lambda r: pfx(r, r"XRCC4|XLF|Cernunnos|PAXX"), []),
    ("Recombination, RAD51 and paralogs (g9831, a Tim44 fusion, excluded)",
     lambda r: "Rad51" in pf(r) and "Tim44" not in pf(r),
     ["g732", "g3624", "g5038", "g5946", "g6880", "g11414", "g13076", "g15170"]),
    ("Recombination, RAD52 type", lambda r: "Rad52_Rad22" in pf(r), ["g5392", "g10489", "g10610"]),
    ("Recombination, RAD54", lambda r: "Rad54_N" in pf(r), ["g2175"]),
    ("Recombination, MRE11", lambda r: "Mre11_DNA_bind" in pf(r), ["g595"]),
    ("Recombination, RAD50", lambda r: desc(r, r"DNA repair protein RAD50"), ["g6556"]),
    ("Recombination, BRCA2", lambda r: "BRCA-2_helical" in pf(r), ["g8588"]),
    ("Replication origin, ORC1-5",
     lambda r: bool(ko(r) & {"K02603", "K02604", "K02605", "K02606", "K02607"}),
     ["g3371", "g3653", "g14677", "g15006", "g15474"]),
    ("Replication origin, ORC6", lambda r: pfx(r, r"^ORC6"), []),
    ("Replication licensing, CDC6", lambda r: "K02213" in ko(r), ["g875"]),
    ("Replication licensing, CDT1", lambda r: pfx(r, r"^CDT1|^Cdt1"), []),
    ("MCM helicase, MCM2-7 (MCM3 appears twice)", lambda r: "MCM_N" in pf(r),
     ["g4071", "g4710", "g4711", "g8189", "g9547", "g9701", "g13690"]),
    ("Kinetochore, CENP-I/M/N/O/S/W, NDC80, NUF2, MIS12",
     lambda r: bool(pf(r) & {"CENP-I", "CENP-M", "CENP-N", "CENP-O", "CENP-S", "CENP-W",
                            "Ndc80_HEC", "Nuf2", "Mis12"}) or desc(r, r"^CENP-S protein"),
     ["g4613", "g4718", "g9837", "g10706", "g11663", "g13682", "g14178", "g14841", "g15970", "g16005"]),
    ("Histone H3 family (CENH3 candidates among them)",
     lambda r: "Histone" in pf(r) and desc(r, r"^histone H3"),
     ["g140", "g1285", "g2989", "g5386", "g9469"]),
]

def main():
    rows = load(EGGNOG)
    print(f"{len(rows)} annotated gene models read from {EGGNOG}")
    out = ["lever\tgene\tdescription\tkegg_ko\tpfams"]
    n_diff = 0
    for name, pred, expected in LEVERS:
        hits = sorted((r for r in rows if pred(r)), key=lambda r: int(gid(r)[1:]))
        found = [gid(r) for r in hits]
        same = set(found) == set(expected)
        n_diff += not same
        print(f"{'ok  ' if same else 'DIFF'} {name:58s} {len(found):2d}  {', '.join(found) or 'not found'}")
        if not same:
            print(f"       quoted on the page: {', '.join(expected) or 'not found'}")
        for r in hits:
            out.append("\t".join([name, gid(r), r["Description"], r["KEGG_ko"], r["PFAMs"]]))
    with open(OUT, "w", encoding="utf-8") as fh:
        fh.write("\n".join(out) + "\n")
    print(f"\nwrote {OUT} ({len(out) - 1} rows); {n_diff} lever(s) differ from the page")
    return 1 if n_diff else 0


if __name__ == "__main__":
    sys.exit(main())
