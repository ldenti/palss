import argparse

import matplotlib.pyplot as plt

# import numpy as np
import pandas as pd

# from matplotlib.patches import Patch
import seaborn as sns
import venn


def main():
    parser = argparse.ArgumentParser()

    parser.add_argument("CSV")
    parser.add_argument("-c", type=int, default=10)
    parser.add_argument("-n", type=int, default=64)
    parser.add_argument("-l", type=int, default=50000)
    parser.add_argument("-o", type=str, default="")
    args = parser.parse_args()

    fn = args.CSV
    df = pd.read_csv(fn)

    df = df[(df["n"] == args.n) & (df["coverage"] == args.c)]
    df = df[df["cov"] >= 0.995]
    df = df[df["clen"] == args.l]

    graphs = {
        "palss-d0.5-w2": "palss",
        "mgcactus": "MinigraphCactus",
        "original-full": "HPRC",
    }
    df["tool"] = df["tool"].replace(graphs)
    graphs = list(graphs.values())
    df = df[df["tool"].isin(graphs)]

    wide_df = (
        df.pivot(index=["n", "read", "type"], columns="tool", values="nm")
        .reset_index()
        .dropna()
    )
    wide_df = wide_df[(wide_df[graphs] == 0).any(axis=1)]

    sets = {}
    for g in graphs:
        zeros = wide_df.loc[wide_df[g].eq(0), "read"].tolist()
        sets[g] = set(zeros)

    venn.venn(
        sets,
        fmt="{size}\n({percentage:.1f}%)",
        cmap=sns.color_palette(),
        # fontsize=21,
        # legend_loc="upper left",
        # ax=ax3,
        # legend_loc=None,
        figsize=(7, 7),
    )
    plt.tight_layout()
    if args.o == "":
        plt.show()
    else:
        plt.savefig(args.o, dpi=300)

    interesting = wide_df[
        (wide_df["palss"] == 0)
        & (wide_df["HPRC"] == 0)
        & (wide_df["MinigraphCactus"] > 0)
    ]

    # interesting_reads = interesting[(interesting["type"] == "Simple")]["read"].tolist()
    # print("\n".join(interesting_reads))

    interesting_reads = interesting[
        (interesting["type"] == "Simple") & (interesting["MinigraphCactus"] == 2)
    ]["read"].tolist()
    print("\n".join(interesting_reads))


if __name__ == "__main__":
    main()
