import sys
import argparse
import re


def load_graph(gfa_fn, sample=""):
    """
    Ss: {v : (seq, seq_len, is_known)}
    Ls: {(v,strand) : {(v, strand} : is_known}
    """
    print("Parsing GFA...", file=sys.stderr)
    Ss, Ls = {}, {}

    for line in open(gfa_fn):
        if line.startswith("S"):
            _, idx, seq, *_ = line.strip("\n").split("\t")
            idx = int(idx)
            Ss[idx] = [len(seq), False]
        elif line.startswith("L"):
            _, idx1, s1, idx2, s2, *_ = line.strip("\n").split("\t")
            idx1, idx2 = int(idx1), int(idx2)
            # L direction
            k = (idx1, s1 == "+")
            v = (idx2, s2 == "+")
            if k not in Ls:
                Ls[k] = {}
            Ls[k][v] = False
            # add also bidirection
            k = (idx2, s2 != "+")
            v = (idx1, s1 != "+")
            if k not in Ls:
                Ls[k] = {}
            Ls[k][v] = False
        elif line[0] in ["P", "W"]:
            # XXX: assuming P and W are after S and L lines
            fields = line.strip("\n").split("\t")

            # Skip novel paths for the given sample, note: palss only outputs known paths
            if sample != "" and sample in fields[1]:
                continue

            path = []
            if line.startswith("P"):
                path = [(int(x[:-1]), x[-1] == "+") for x in fields[2].split(",")]
            elif line.startswith("W"):
                path = list(re.findall(r"[<>]\d+|[^<>]+", fields[6]))
                path = [(int(x[1:]), x[0] == ">") for x in path]

            Ss[path[0][0]][1] = True
            for t1, t2 in zip(path[:-1], path[1:]):
                Ss[t2[0]][1] = True

                assert t1 in Ls
                Ls[t1][t2] = True

                # flag bidirection
                t1 = (t1[0], not t1[1])
                t2 = (t2[0], not t2[1])
                assert t2 in Ls
                Ls[t2][t1] = True

    print("Total vertices:", len(Ss), file=sys.stderr)
    print("Novel vertices:", sum([not Ss[x][1] for x in Ss]), file=sys.stderr)
    return Ss, Ls


def main():
    parser = argparse.ArgumentParser()

    parser.add_argument("GFA")
    parser.add_argument("-s", "--sample", type=str, default="")

    args = parser.parse_args()

    vertices, edges = load_graph(args.GFA, args.sample)

    for v, info in vertices.items():
        if not info[1]:
            print(f"v,{v},{info[0]}")
    for v1 in edges:
        for v2 in edges[v1]:
            if not edges[v1][v2] and vertices[v1[0]][1] and vertices[v2[0]][1]:
                print(f"e,{v1[0]},{v1[1]},{v2[0]},{v2[1]}")


if __name__ == "__main__":
    main()
