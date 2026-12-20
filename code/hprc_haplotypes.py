"""Step 5: distinct TATDN2P1 proteins in the HPRC release 2 graph, and copies where the frame is missing.
bcftools view -r chrX:44184288-44386246 WAVE_VCF | python3 hap.py frame.fa
Adds to tat-break's a5.py (0 of 347 broken): which proteins there are, and whether the copies unread in the
frame are read next to it. Unread in the frame but read on both sides = the gene may be deleted there.
Unread everywhere = no X copy (a man's second column) or no assembly of the region. Totals only.
"""
import sys
from collections import Counter

START, END = 44284288, 44286246          # 1-based, + strand, 653 codons with the stop
B = "TCAG"
AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODE = {a + b + c: AA[16 * i + 4 * j + k] for i, a in enumerate(B) for j, b in enumerate(B) for k, c in enumerate(B)}


def protein(s):
    return "".join(CODE.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))


def changes(ref, alt):
    return " ".join("%s%d%s" % (a, i, b) for i, (a, b) in enumerate(zip(ref, alt), 1) if a != b) or "reference"


def count(lines, seq):
    names, read, sites, own, odd = [], {}, Counter(), {}, Counter()
    for l in lines:
        if l.startswith("##"):
            continue
        f = l.rstrip("\n").split("\t")
        if l[0] == "#":
            names = f[9:]
            continue
        pos, ref, alts = int(f[1]), f[3].upper(), f[4].upper().split(",")
        last = pos + len(ref) - 1
        part = "left" if last < START else "right" if pos > END else "frame"
        sites[part] += 1
        for n, g in zip(names, f[9:]):
            for h, x in enumerate(g.split(":")[0].replace("/", "|").split("|")):
                k = (n, h)
                c = read.setdefault(k, Counter())
                if x == ".":
                    continue
                c[part] += 1
                if part != "frame" or x == "0":
                    continue
                a = alts[int(x) - 1]
                if len(a) != len(ref) or set(a) - set("ACGT"):
                    odd["%d %d>%d bases" % (pos, len(ref), len(a))] += 1
                    continue
                for j, (r, y) in enumerate(zip(ref, a)):
                    q = pos - START + j
                    if r != y and 0 <= q < len(seq):
                        assert seq[q] == r, (pos, j, seq[q], r)
                        old = own.setdefault(k, {}).setdefault(q, y)
                        assert old == y, ("two alleles on one copy", pos, j)
    return read, sites, own, odd


def main(lines, fasta):
    seq = "".join(l.strip() for l in open(fasta) if l[0] != ">").upper()
    assert len(seq) == END - START + 1, len(seq)
    ref = protein(seq)
    assert ref[0] == "M" and ref.index("*") == len(ref) - 1
    read, sites, own, odd = count(lines, seq)
    whole = [k for k, c in read.items() if c["frame"] == sites["frame"]]
    some = [k for k, c in read.items() if 0 < c["frame"] < sites["frame"]]
    none = [k for k, c in read.items() if c["frame"] == 0]
    print("sites: left", sites["left"], "frame", sites["frame"], "right", sites["right"])
    print("copies: whole frame read", len(whole), "| part", len(some), "| none", len(none))
    kinds = Counter()
    for k in none:
        l, r = read[k]["left"], read[k]["right"]
        kinds["read on both sides" if l and r else "read on one side" if l or r else "read nowhere"] += 1
    print("copies with no frame:", dict(kinds))
    both = {n for n, h in none if all(read.get((n, i), Counter())["frame"] == 0 for i in (0, 1))}
    print("people with no frame on either copy:", len(both))
    print("alleles of another length in the frame:", dict(odd))
    dna, prot = Counter(), Counter()
    for k in whole:
        s = list(seq)
        for q, y in own.get(k, {}).items():
            s[q] = y
        s = "".join(s)
        dna[s] += 1
        prot[protein(s)] += 1
    print("distinct frames", len(dna), "| distinct proteins", len(prot))
    for p, n in prot.most_common():
        print("  %4d copies  %s%s" % (n, changes(ref, p), "  BROKEN" if "*" in p[:-1] or p[-1] != "*" else ""))


if __name__ == "__main__":
    main(sys.stdin, sys.argv[1])
