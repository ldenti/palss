import argparse
from ctypes import alignment
import re


def load_novel(txt_fn):
    novel_vertices, novel_edges = {}, {}
    for line in open(txt_fn):
        if line[0] == "v":
            _, idx, l = line.strip("\n").split(",")
            idx = int(idx)
            l = int(l)
            novel_vertices[idx] = [0, l]
        elif line[0] == "e":
            _, v1, s1, v2, s2 = line.strip("\n").split(",")
            v1, v2 = int(v1), int(v2)
            s1, s2 = bool(s1), bool(s2)
            novel_edges[((v1, s1), (v2, s2))] = 0
    return novel_vertices, novel_edges


def parse_gaf(gaf_fn, strict=True, minc=0.4):
    alignments = {}
    alignment_counts = {}  # Track alignment count per read in non-strict mode

    for line in open(gaf_fn):
        line = line.strip("\n").split("\t")
        qidx = line[0]
        ql = int(line[1])
        qs = int(line[2])  # closed
        qe = int(line[3])  # open
        coverage = (qe - qs) / ql

        if coverage < minc:
            continue

        nm = line[12]
        nm = nm.split(":")
        assert nm[0] == "NM"
        nm = int(nm[2])

        path = line[5]
        path = list(re.findall(r"[<>]\d+|[^<>]+", path))
        path = [(int(x[1:]), x[0] == ">") for x in path]

        if not strict:
            # Keep all alignments with incremental ID
            if qidx not in alignment_counts:
                alignment_counts[qidx] = 0
            key = f"{qidx}.{alignment_counts[qidx]}"
            alignments[key] = [coverage, nm, path]
            alignment_counts[qidx] += 1
        else:
            # Keep only best alignment per read (highest coverage, then lowest NM)
            if qidx not in alignments:
                alignments[qidx] = [coverage, nm, path]
            else:
                old_coverage, old_nm, old_path = alignments[qidx]
                if old_coverage > coverage:
                    pass
                elif old_coverage < coverage:
                    alignments[qidx] = [coverage, nm, path]
                else:
                    if old_nm > nm:
                        alignments[qidx] = [coverage, nm, path]
                    else:
                        pass
    return alignments


def main():
    parser = argparse.ArgumentParser()

    parser.add_argument("TXT")
    parser.add_argument("GAF")
    parser.add_argument("--nostrict", action="store_true")

    parser.add_argument("--tool", type=str, default="tool", required=False)
    parser.add_argument("-n", type=str, default="0", required=False)
    parser.add_argument("-c", type=str, default="0", required=False)
    parser.add_argument("-l", type=str, default="50000", required=False)

    args = parser.parse_args()

    Ns = [n for n in args.n.split(",")]
    Cs = [c for c in args.c.split(",")]

    novel_vertices, _ = load_novel(args.TXT)
    alignments = parse_gaf(args.GAF, not args.nostrict)
    print("tool,n,coverage,l,contig,c,nm,nv,nb")
    for qidx, (cov, nm, path) in alignments.items():
        nv = 0  # novel vertices supported by path
        nb = 0  # novel bases supported by path
        for v, strand in path:
            if v in novel_vertices:
                nv += 1
                nb += novel_vertices[v][1]
        for c in Cs:
            print(f"{args.tool},{args.n},{c},{args.l},{qidx},{cov},{nm},{nv},{nb}")


if __name__ == "__main__":
    main()
