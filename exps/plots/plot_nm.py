import argparse

import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns
from matplotlib.patches import Patch


def main():
    parser = argparse.ArgumentParser()

    parser.add_argument("CSV")

    parser.add_argument("-x", type=float, default=0.995)
    parser.add_argument("-c", type=int, default=15)
    parser.add_argument("-n", type=int, default=64)
    parser.add_argument("-l", type=int, default=50000)
    parser.add_argument("-m", type=int, default=1000)
    parser.add_argument("-e", action="store_true")
    parser.add_argument("-o", type=str, default="")
    parser.add_argument("-t", type=str, default="")
    parser.add_argument(
        "-s", type=str, choices=["All", "Simple", "Complex"], default="All"
    )

    args = parser.parse_args()

    df = pd.read_csv(args.CSV)
    df[df["clen"] == args.l]
    if args.n > 0:
        df = df[df["n"] == args.n]
    if args.c > 0:
        df = df[df["coverage"] == args.c]
    df = df[df["cov"] > args.x]
    if args.s != "All":
        # XXX: assuming Simple/Complex in the "type" column
        df = df[df["type"] == args.s]

    # print(df["cov"].gt(args.c).mean() * 100)
    # print(df.describe(percentiles=[0.05, 0.1, 0.25, 0.5, 0.75]))

    tools = {
        "mgcactus": "MinigraphCactus",
        # "mgcactus-haploid" : "MGC-h",
        # "mgcactus-real": "MinigraphCactus (real)",
        "original-full": "HPRC",
        "palss-d0.5-w2": "palss",
        # "reference" : "Reference",
    }
    df = df[df["tool"].isin(tools)]
    df["tool"] = df["tool"].map(tools)

    df = df.rename(columns={"tool": "Graph", "coverage": "Coverage"})

    graphs = df["Graph"].unique()
    # for g in graphs:
    #     zeros = len(df[(df["Graph"] == g) & (df["nm"] == 0)])
    #     size = len(df[df["Graph"] == g])
    #     print(g, zeros, size, zeros / size)
    #     print(df[df["Graph"] == g][["cov", "nm"]].describe())
    #     print("")

    bins = [0, 1, 2, 21, float("inf")]
    labels = [
        "Perfect (NM=0)",
        "Near-perfect (NM=1)",
        "Moderate (2 ≤ NM ≤ 20)",
        "Severe (NM > 20)",
    ]

    df["NM_class"] = pd.cut(
        df["nm"],
        bins=bins,
        labels=labels,
        right=False,
    )

    plot_df = (
        df.groupby(["Graph", "NM_class"], observed=True)
        .size()
        .reset_index(name="count")
    )

    totals = plot_df.groupby("Graph")["count"].sum()
    plot_df["fraction"] = (
        plot_df["count"]
        # / plot_df.groupby("Graph")["count"].transform("sum")
        / totals.max()
    )

    fig, (ax1, ax2) = plt.subplots(
        1,
        2,
        figsize=(8, 4),
        gridspec_kw={"width_ratios": [2, 1]},
        sharey=True,
    )

    palette = sns.color_palette("Set2", len(labels))
    colors = dict(zip(labels, palette))
    sns.histplot(
        data=plot_df,
        y="Graph",
        hue="NM_class",
        weights="fraction",
        multiple="stack",
        discrete=True,
        hue_order=labels[::-1],
        palette=colors,
        shrink=0.5,
        alpha=1,
        legend=False,
        ax=ax1,
    )

    for tool, total in totals.items():
        ax1.annotate(
            f"n={total}",
            xy=(total / totals.max(), ax1.convert_yunits(tool)),
            xytext=(5, 0),
            textcoords="offset points",
            va="center",
            bbox=dict(facecolor="white", edgecolor="none"),
        )

    ax1.set_xlabel("Fraction (over the largest total)")
    ax1.set_ylabel("")
    ax1.legend(
        handles=[
            Patch(facecolor=colors[label], edgecolor="black", linewidth=1, label=label)
            for label in labels
        ],
        title="Edit distance",
        loc="upper left",
        fontsize=9,
        # ncol=2,
    )

    perfect = plot_df[plot_df["NM_class"] == "Perfect (NM=0)"]
    llim = round(perfect["fraction"].min() - 0.01, 2)
    ax1.set_xlim(llim, 1.01)
    ax1.axvspan(
        llim,
        llim + 0.005,
        facecolor="none",
        edgecolor="gray",
        hatch="...",
        linewidth=0,
        zorder=10,
    )
    ax1.plot(
        [-0.008, 0.008],
        [-0.015, 0.015],
        transform=ax1.transAxes,
        color="black",
        clip_on=False,
    )
    ax1.text(0.01, 1.02, f"Axis starts at {llim}", transform=ax1.transAxes)

    c = "Severe (NM > 20)"
    severe = df[df["NM_class"] == c]
    sns.violinplot(severe, x="nm", y="Graph", color=colors[c], ax=ax2)
    sns.stripplot(severe, x="nm", y="Graph", color="black", size=1, ax=ax2)

    counts = severe.groupby("Graph")["nm"].count()
    count_by_label = {str(graph): n for graph, n in counts.items()}
    # ax2.margins(x=0.15)  # leave room for the labels

    for y, tick in zip(ax2.get_yticks(), ax1.get_yticklabels()):
        ax2.annotate(
            f"n={count_by_label.get(tick.get_text(), 0)}",
            xy=(1, y),
            xycoords=("axes fraction", "data"),
            xytext=(-7, 13),
            textcoords="offset points",
            ha="right",
            va="center",
        )

    if args.t != "":
        plt.suptitle(args.t)

    plt.tight_layout()
    if args.o == "":
        plt.show()
    else:
        plt.savefig(args.o)


if __name__ == "__main__":
    main()
