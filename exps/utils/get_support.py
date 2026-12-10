import sys
import argparse
import os
import glob
import re
from collections import Counter
from collections import defaultdict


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
            # novel_edges[((v1, s1), (v2, s2))] = 0
            novel_edges[(min(v1, v2), max(v1, v2))] = 0
    return novel_vertices, novel_edges


def parse_gaf(gaf_fn, strict=False, minc=0.4):
    alignments = {}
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

        if not strict:
            path = line[5]
            path = list(re.findall(r"[<>]\d+|[^<>]+", path))
            path = [(int(x[1:]), x[0] == ">") for x in path]
            if qidx not in alignments:
                alignments[qidx] = [coverage, nm, path]
            else:
                alignments[qidx][2].extend(path)
        else:
            path = line[5]
            path = list(re.findall(r"[<>]\d+|[^<>]+", path))
            path = [(int(x[1:]), x[0] == ">") for x in path]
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
    parser.add_argument("--strict", action="store_true")

    parser.add_argument("--tool", type=str, default="tool", required=False)
    parser.add_argument("-n", type=str, default="0", required=False)
    parser.add_argument("-c", type=str, default="0", required=False)
    parser.add_argument("-l", type=str, default="50000", required=False)

    args = parser.parse_args()

    novel_vertices, novel_edges = load_novel(args.TXT)

    alignments = parse_gaf(args.GAF, args.strict)

    print("tool,n,coverage,clen,kind,v,l,supp")
    for _, _, path in alignments.values():
        v = path[0][0]
        if v in novel_vertices:
            novel_vertices[v][0] += 1
        for (v1, strand1), (v2, strand2) in zip(path[:-1], path[1:]):
            if v2 in novel_vertices:
                novel_vertices[v2][0] += 1
            if (min(v1, v2), max(v1, v2)) in novel_edges:
                novel_edges[(min(v1, v2), max(v1, v2))] += 1
            # if ((v1, strand1), (v2, strand2)) in novel_edges:
            #     novel_edges[((v1, strand1), (v2, strand2))] += 1

    Cs = [int(c) for c in args.c.split(",")]
    for v, info in novel_vertices.items():
        for c in Cs:
            print(
                args.tool,
                args.n,
                c,
                args.l,
                "vertex",
                v,
                info[1],
                info[0],
                sep=",",
            )

    for (v1, v2), supp in novel_edges.items():
        for c in Cs:
            print(
                args.tool,
                args.n,
                c,
                args.l,
                "edge",
                f"{v1}>{v2}",
                ".",
                supp,
                sep=",",
            )
    # already_printed = set()
    # for ((v1, s1), (v2, s2)), supp in novel_edges.items():
    #     if ((v1, s1), (v2, s2)) in already_printed:
    #         continue

    #     other_supp = novel_edges.get(((v2, not s2), (v1, not s1)), 0)
    #     real_supp = supp + other_supp
    #     already_printed.add(((v1, s1), (v2, s2)))
    #     already_printed.add(((v2, not s2), (v1, not s1)))

    #     for c in Cs:
    #         print(
    #             args.tool,
    #             args.n,
    #             c,
    #             args.l,
    #             "edge",
    #             f"{v1}{'-+'[s1]}>{v2}{'-+'[s2]}",
    #             ".",
    #             real_supp,
    #             sep=",",
    #         )


if __name__ == "__main__":
    main()
