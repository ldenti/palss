import argparse
import pandas as pd
from intervaltree import IntervalTree
from upsetplot import UpSet, from_memberships
import matplotlib.pyplot as plt
import seaborn as sns

def split_region(region):
    chrom = region.split(":")[0]
    start, end = region.replace(",", "").split(":")[1].split("-")
    return chrom, int(start), int(end)

def union2(trees1, trees2, t="all"):
    subset = ["TP", "FP"] if t == "all" else [t]
    x = 0
    chroms = set(trees1) & set(trees2)
    for chrom in chroms:
        tree = trees1[chrom] | trees2[chrom]
        for interval in tree:
            x += interval.data in subset
    return x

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

def jaccard(trees1, trees2, t="all"):
    inter = intersect2(trees1, trees2, t)
    union = union2(trees1, trees2, t)
    return inter / union if union > 0 else 0

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("CSV")
    #
    # parser.add_argument("-c", default=10, type=int)
    # parser.add_argument("-n", default=64, type=int)
    #
    # parser.add_argument("-o", default="", type=str)
    # parser.add_argument("--title", default="", type=str)

    args = parser.parse_args()

    # csv_fn = args.CSV

    trees = {}
    graphs = set()
    Ns = set()
    Cs = set()
    for line in open(args.CSV):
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
        Ns.add(n)
        Cs.add(coverage)
        support = int(fields[7])
        is_tp = "TP" if support > 0 else "FP"
        region = fields[9]
        if region == ".":
            continue
        chrom, start, end = split_region(region)
        if start > end:
            start, end = end, start
        end += 1
        if graph not in trees:
            trees[graph] = {}
        if n not in trees[graph]:
            trees[graph][n] = {}
        if coverage not in trees[graph][n]:
            trees[graph][n][coverage] = {}
        if chrom not in trees[graph][n][coverage]:
            trees[graph][n][coverage][chrom] = IntervalTree()
        trees[graph][n][coverage][chrom].addi(start, end, is_tp)

    # for graph in trees:
    #     for n in trees[graph]:
    #         for coverage in trees[graph][n]:
    #             for chrom in trees[graph][n][coverage]:
    #                 trees[graph][n][coverage][chrom].merge_overlaps()
    Ns = sorted(Ns)
    Cs = sorted(Cs)
    # fixed order so run labels are deterministic (a set has arbitrary order)
    graphs = [g for g in ["palss", "MinigraphCactus", "HPRC"] if g in graphs]
    print(graphs)
    data = []
    for n in Ns:
        for coverage in Cs:
            for i,g1 in enumerate(graphs):
                for j in range(i+1, len(graphs)):
                    for t in ["TP", "FP"]:
                        trees1 = trees.get(g1, {}).get(n, {}).get(coverage, {})
                        g2 = graphs[j]
                        trees2 = trees.get(g2, {}).get(n, {}).get(coverage, {})
                        jaccard_idx = jaccard(trees1, trees2, t)
                        # print(f"Jaccard index for {g1} vs {g2}, n={n}, coverage={coverage}, type={t}: {jaccard_idx}")
                        data.append({
                            "run": f"{g1}-{g2} ({t})",
                            "g1": g1,
                            "g2": g2,
                            "n": n,
                            "coverage": f"{coverage}x",
                            "type": t,
                            "jaccard": jaccard_idx
                        })
    df = pd.DataFrame(data)
    print(df)
    # fig, axes = plt.subplots(1, 3, figsize=(15, 5))

    fig = plt.figure(figsize=(11, 4), layout="constrained")
    gs = fig.add_gridspec(1, 4, width_ratios=[1, 1, 1, 0.06])
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 1])
    ax3 = fig.add_subplot(gs[0, 2])
    cax = fig.add_subplot(gs[0, 3])   # colorbar beside the first heatmap
    axes = [ax1, ax2, ax3]

    coverage_order = ["5x", "10x", "15x"]  # replace with your coverage values
    run_order = ["palss-HPRC (TP)", "palss-MinigraphCactus (TP)", "MinigraphCactus-HPRC (TP)",
                 "palss-HPRC (FP)", "palss-MinigraphCactus (FP)", "MinigraphCactus-HPRC (FP)"]
    for i,n in enumerate(Ns):
        ax = axes[i]
        # plot heatmap for this coverage
        d = df[df["n"] == n].pivot(
            index="coverage",
            columns="run",
            values="jaccard",
        ).reindex(index=coverage_order, columns=run_order).T
        print(d)
        sns.heatmap(
            data=d,
            ax=ax,
            annot=True,
            fmt=".3f",
            cmap="icefire",
            xticklabels=True,
            yticklabels=i==0,
            cbar=i==2,
            cbar_ax=cax,
            vmin=0,
            vmax=1,
        )
        ax.set_title(f"{n} individuals")
        ax.set_xlabel("Coverage")
        ax.set_ylabel("")
    # plt.tight_layout()
    plt.show()




    # graphs = ["original-full", "palss-d0.5-w2", "mgcactus"]
    # print(graphs)
    # for run in trees:
    #     tree1 = trees[run][graphs[0]]
    #     tree2 = trees[run][graphs[1]]
    #     tree3 = trees[run][graphs[2]]

    #     for t in ["TP"]:  # , "TP", "FP"]:
    #         size_a = size(tree1, t)
    #         size_b = size(tree2, t)
    #         size_c = size(tree3, t)
    #         ab = intersect2(tree1, tree2, t)
    #         ac = intersect2(tree1, tree3, t)
    #         bc = intersect2(tree2, tree3, t)
    #         abc = intersect3(tree1, tree2, tree3, t)
    #         union = union3(tree1, tree2, tree3, t)

    #         counts = upset_counts_3(
    #             size_a=size_a,
    #             size_b=size_b,
    #             size_c=size_c,
    #             ab=ab,
    #             ac=ac,
    #             bc=bc,
    #             abc=abc,
    #             union=union,
    #         )
    #         print(counts)

    #         membership_for_label = {
    #             (True, False, False): [graphs[0]],
    #             (False, True, False): [graphs[1]],
    #             (False, False, True): [graphs[2]],
    #             (True, True, False): [graphs[0], graphs[1]],
    #             (True, False, True): [graphs[0], graphs[2]],
    #             (False, True, True): [graphs[1], graphs[2]],
    #             (True, True, True): [graphs[0], graphs[1], graphs[2]],
    #             (False, False, False): [],
    #         }

    #         memberships = []
    #         values = []

    #         for label, membership in membership_for_label.items():
    #             if counts[label] > 0:
    #                 memberships.append(membership)
    #                 values.append(counts[label])
    #         print(counts, values)

    #         data = from_memberships(memberships, data=values)
    #         UpSet(data, subset_size="sum", show_counts=True).plot()
    #         plt.title(f"n={args.n} ({args.c}x)")
    #         plt.show()
    #         # ax_dict = UpSet(counts).plot()
    #         # plt.show()

    #     # for graph1 in graphs:
    #     #     for graph2 in graphs:
    #     #         for t in ["all", "TP", "FP"]:
    #     #             size1 = size(tree1, t)
    #     #             size2 = size(tree2, t)
    #     #             intersection = intersect(tree1, tree2, t)
    #     #             print(t, graph1, graph2, intersection, size1, size2, intersection / (size1 + size2 - intersection))


if __name__ == "__main__":
    main()
