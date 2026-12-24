import argparse
import sys
import pandas as pd
from intervaltree import IntervalTree
from upsetplot import UpSet
import matplotlib.pyplot as plt


def split_region(region):
    chrom = region.split(":")[0]
    start, end = region.replace(",", "").split(":")[1].split("-")
    return chrom, int(start), int(end)


def union3(trees1, trees2, trees3, t="all"):
    subset = ["TP", "FP"] if t == "all" else [t]
    x = 0
    chroms = set(trees1) & set(trees2) & set(trees3)
    for chrom in chroms:
        tree = trees1[chrom] | trees2[chrom] | trees3[chrom]
        for interval in tree:
            x += interval.data in subset
    return x


def intersect2(trees1, trees2, t="all"):
    subset = ["TP", "FP"] if t == "all" else [t]
    x = 0
    chroms = set(trees1) & set(trees2)
    for chrom in chroms:
        if chrom not in trees2:
            continue
        tree = trees1[chrom] & trees2[chrom]
        for interval in tree:
            x += interval.data in subset
    return x


def intersect3(trees1, trees2, trees3, t="all"):
    subset = ["TP", "FP"] if t == "all" else [t]
    x = 0
    chroms = set(trees1) & set(trees2) & set(trees3)
    for chrom in chroms:
        tree = trees1[chrom] & trees2[chrom] & trees3[chrom]
        for interval in tree:
            x += interval.data in subset
    return x


def size(trees, t="all"):
    subset = ["TP", "FP"] if t == "all" else [t]
    x = 0
    for chrom in trees:
        for interval in trees[chrom]:
            x += interval.data in subset
    return x


def upset_counts_3(
    size_a,
    size_b,
    size_c,
    ab,
    ac,
    bc,
    abc,
    union,
):
    """Return exact membership counts for three sets.

    ab, ac, and bc are inclusive pairwise intersections:
    for example, ab includes elements also in C.
    """
    counts = {
        (True, False, False): size_a - ab - ac + abc,
        (False, True, False): size_b - ab - bc + abc,
        (False, False, True): size_c - ac - bc + abc,
        (True, True, False): ab - abc,
        (True, False, True): ac - abc,
        (False, True, True): bc - abc,
        (True, True, True): abc,
    }

    if union is not None:
        counts[(False, False, False)] = union - sum(counts.values())

    if any(count < 0 for count in counts.values()):
        raise ValueError("The supplied sizes and intersections are inconsistent.")

    return counts


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("CSV")
    parser.add_argument("-c", default=10, type=int)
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
        support = int(fields[7])
        t = "TP" if support > 0 else "FP"
        # t += "." + fields[10]
        region = fields[9]
        if region == ".":
            continue
        chrom, start, end = split_region(region)
        if start > end:
            start, end = end, start
        end += 1

        # print(graph, n, coverage, support, chrom, start, end)

        if graph not in trees:
            trees[graph] = {}
        if chrom not in trees[graph]:
            trees[graph][chrom] = IntervalTree()
        trees[graph][chrom].addi(start, end, t)

    # for run in trees:
    #     for graph in trees[run]:
    #         for chrom in trees[run][graph]:
    #             trees[run][graph][chrom].merge_overlaps()

    graphs = list(graphs)
    graphs = ["palss", "MinigraphCactus", "HPRC"]
    print(graphs)
    
    tree1 = trees[graphs[0]]
    tree2 = trees[graphs[1]]
    tree3 = trees[graphs[2]]

    # counts per interval type (TP/FP); they partition "all", so the stacked bars sum to it
    rows = []
    for t in ["TP", "FP"]:
        counts = upset_counts_3(
            size_a=size(tree1, t),
            size_b=size(tree2, t),
            size_c=size(tree3, t),
            ab=intersect2(tree1, tree2, t),
            ac=intersect2(tree1, tree3, t),
            bc=intersect2(tree2, tree3, t),
            abc=intersect3(tree1, tree2, tree3, t),
            union=None,
        )
        print(t, counts)
        for label, count in counts.items():
            if count > 0:
                rows.append((*label, t, count))

    df = pd.DataFrame(rows, columns=[*graphs, "type", "count"]).set_index(graphs)
    upset = UpSet(
        df,
        subset_size="sum",
        sum_over="count",
        show_counts=True,
        intersection_plot_elements=0,  # replaced by the stacked bars below
    )
    upset.add_stacked_bars(
        by="type",
        sum_over="count",
        colors={"TP": "#4c72b0", "FP": "#dd8452"},
        title="Intervals",
        elements=10,
    )
    ax_dict = upset.plot()

    # replace the count above each bar with "total (%TP)"
    tp = df[df["type"] == "TP"]["count"].groupby(level=graphs).sum()
    tp = tp.reorder_levels(upset.intersections.index.names)  # UpSet reorders the sets
    bar_ax = ax_dict["extra0"]
    for text, (key, total) in zip(bar_ax.texts, upset.intersections.items()):
        pct = 100 * tp.get(key, 0) / total
        text.set_text(f"{total}\n({pct:.0f}%)")
        text.set_fontsize(7)
    bar_ax.set_ylim(top=bar_ax.get_ylim()[1] * 1.15)
    plt.title(f"{args.n} individuals ({args.c}x)")

    if args.o is None:
        plt.show()
    else:
        plt.savefig(args.o)



if __name__ == "__main__":
    main()
