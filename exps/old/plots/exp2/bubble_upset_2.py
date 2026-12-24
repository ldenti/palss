import argparse
import sys
from collections import Counter

import pandas as pd
from intervaltree import IntervalTree
from upsetplot import UpSet
import matplotlib.pyplot as plt


def split_region(region):
    chrom = region.split(":")[0]
    start, end = region.replace(",", "").split(":")[1].split("-")
    return chrom, int(start), int(end)


def overlap_membership_counts(trees, graphs):
    """Count each graph's intervals by which graphs have any overlapping interval."""
    counts = Counter()
    for source_graph in graphs:
        for chrom, source_tree in trees[source_graph].items():
            for interval in source_tree:
                membership = []
                for graph in graphs:
                    target_tree = trees.get(graph, {}).get(chrom)
                    membership.append(
                        target_tree is not None
                        and bool(target_tree.overlap(interval.begin, interval.end))
                    )
                membership = tuple(membership)
                counts[membership] += 1
    return counts


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("CSV")
    parser.add_argument("-c", default=15, type=int)
    parser.add_argument("-n", default=64, type=int)
    #
    parser.add_argument("-o", default=None, type=str)
    # parser.add_argument("--title", default="", type=str)

    args = parser.parse_args()

    csv_fn = args.CSV

    trees = {}
    graphs = set()
    for line in open(csv_fn):
        if line.startswith("tool"):
            continue
        fields = line.split(",")
        if fields[4] != "vertex":
            continue
        graph, n, coverage = fields[:3]
        if graph == "palss-d0.5-w2":
            graph = "palss"
        elif graph == "mgcactus":
            graph = "MinigraphCactus"
        elif graph == "original-full":
            graph = "HPRC"
        else:
            continue
        graphs.add(graph)
        n, coverage = int(n), int(coverage)
        run = f"{n}.{coverage}x"
        if n != args.n or coverage != args.c:
            continue
        region = fields[9]
        if region == ".":
            continue
        chrom, start, end = split_region(region)
        if start > end:
            start, end = end, start
        end += 1

        if graph not in trees:
            trees[graph] = {}
        if chrom not in trees[graph]:
            trees[graph][chrom] = IntervalTree()
        trees[graph][chrom].addi(start, end)

    # for run in trees:
    #     for graph in trees[run]:
    #         for chrom in trees[run][graph]:
    #             trees[run][graph][chrom].merge_overlaps()

    graphs = list(graphs)
    graphs = ["palss", "MinigraphCactus", "HPRC"]

    # Each input interval is one item; membership in another graph means any overlap.
    rows = []
    counts = overlap_membership_counts(trees, graphs)
    print(counts)
    for label, count in counts.items():
        if count > 0:
            rows.append((*label, count))

    df = pd.DataFrame(rows, columns=[*graphs, "count"]).set_index(graphs)
    upset = UpSet(
        df,
        subset_size="sum",
        sum_over="count",
        show_counts=True,
    )
    upset.plot()
    plt.title(f"{args.n} individuals ({args.c}x)")

    if args.o is None:
        plt.show()
    else:
        plt.savefig(args.o)



if __name__ == "__main__":
    main()
