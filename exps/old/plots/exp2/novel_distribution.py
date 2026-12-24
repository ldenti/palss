import argparse
import pandas as pd
import numpy as np
from matplotlib.transforms import ScaledTranslation
import matplotlib.pyplot as plt
import seaborn as sns


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("CSV")
    parser.add_argument("-l", default=50000, type=int)
    parser.add_argument("-n", default=64, type=int)
    parser.add_argument("-c", default=15, type=int)
    # parser.add_argument("-o", default="", type=str)
    parser.add_argument("--title", default="", type=str)

    args = parser.parse_args()

    df = pd.read_csv(args.CSV)
    df = df[df["n"] == args.n]
    df = df[df["coverage"] == args.c]
    df = df[df["clen"] == args.l]
    df = df[df["kind"] == "vertex"]

    tools = {
        "mgcactus": "MGC",
        # "mgcactus-real": "MGC (real)",
        "original-full": "HPRC",
        "palss-d0.5-w2": "palss",
    }
    df = df[df["tool"].isin(tools)]
    df["tool"] = df["tool"].map(tools)

    df = df.rename(columns={"tool": "Graph", "coverage": "Coverage"})

    df["l"] = df["l"].astype(int)

    print(df.head())

    df2 = (
        df.groupby(["Graph"])[["supp", "l"]]
        .apply(
            lambda x: pd.Series(
                {
                    "NovelVertices": (x["supp"] >= 0).sum(),
                    "NovelBases": (x["l"]).sum(),
                }
            )
        )
        .reset_index()
    )
    df2["ratio"] = df2["NovelBases"] / df2["NovelVertices"]
    print(df2)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9, 5))
    sns.boxplot(data=df, x="l", y="Graph", ax=ax1)
    df = df[df["l"] < 50]
    sns.histplot(
        data=df,
        x="l",
        hue="Graph",
        discrete=True,
        # multiple="dodge",
        # log_scale=(False, True),
        ax=ax2,
    )
    ax2.set_yscale("log")
    if args.title != "":
        plt.set_title(args.title)
    plt.tight_layout()
    plt.show()

    # df = (
    #     df.groupby(["Graph", "n", "Coverage"])[["supp", "l", "qual"]]
    #     .apply(
    #         lambda x: pd.Series(
    #             {
    #                 "SupportedVertices": (x["supp"] > 0).sum(),
    #                 "SupportedBases": (x["qual"] * x["l"]).sum(),
    #                 "NovelVertices": (x["supp"] >= 0).sum(),
    #                 "NovelBases": (x["l"]).sum(),
    #             }
    #         )
    #     )
    #     .reset_index()
    # )
    # df["ratio"] = df["NovelBases"] / df["NovelVertices"]
    # df["ratio_s"] = df["SupportedBases"] / df["SupportedVertices"]
    # print(df)

    # df.rename(columns={"n": "Individuals"}, inplace=True)

    # X = "NovelVertices"
    # X = "SupportedVertices"
    # Y = "NovelBases"
    # Y = "SupportedBases"
    # palette = dict(
    #     zip(
    #         sorted(df["Graph"].unique()),
    #         sns.color_palette(n_colors=df["Graph"].nunique()),
    #     )
    # )
    # ax = sns.scatterplot(
    #     data=df,
    #     x=X,
    #     y=Y,
    #     hue="Graph",
    #     size="Individuals",
    #     sizes=(40, 160),
    #     palette=palette,
    # )

    # # arrows between consecutive coverages, one chain per (Graph, n)
    # for (graph, n), g in df.groupby(["Graph", "Individuals"]):
    #     g = g.sort_values("Coverage")
    #     xs, ys = g[X].to_numpy(), g[Y].to_numpy()
    #     for i in range(len(g) - 1):
    #         ax.annotate(
    #             "",
    #             xy=(xs[i + 1], ys[i + 1]),
    #             xytext=(xs[i], ys[i]),
    #             arrowprops=dict(
    #                 arrowstyle="->",
    #                 color="gray",
    #                 alpha=0.6,
    #                 lw=0.6,
    #                 shrinkA=4,
    #                 shrinkB=4,
    #             ),
    #             zorder=1,
    #         )

    # # label the coverages on a single chain only, to keep the plot readable
    # ref = df[(df["Graph"] == "MinigraphCactus") & (df["Individuals"] == 8)]
    # for _, r in ref.iterrows():
    #     ax.annotate(
    #         f"{int(r['Coverage'])}x",
    #         xy=(r[X], r[Y]),
    #         xytext=(5, 5),
    #         textcoords="offset points",
    #         fontsize=8,
    #         color="0.3",
    #     )

    # # isolines: bases = k * vertices
    # xmax = df[X].max() * 1.05
    # ymax = df[Y].max() * 1.05
    # ax.set_xlim(0, xmax)
    # ax.set_ylim(0, ymax)
    # plt.tight_layout()  # axes geometry must be final to get the on-screen slope

    # gap, shift = 5, 4  # points: distance below the line, distance back from its end
    # for k in [2, 5, 10, 15, 20]:
    #     # end of the line inside the axes: it exits through the top or the right edge
    #     x_end = min(xmax, ymax / k)
    #     ax.plot(
    #         [0, x_end],
    #         [0, k * x_end],
    #         color="0.6",
    #         linestyle="--",
    #         linewidth=0.8,
    #         zorder=0,
    #     )

    #     p0 = ax.transData.transform((0, 0))
    #     p1 = ax.transData.transform((x_end, k * x_end))
    #     theta = np.arctan2(p1[1] - p0[1], p1[0] - p0[0])
    #     # move back along the line and perpendicular (below) to it, so the gap is uniform
    #     dx = -shift * np.cos(theta) + gap * np.sin(theta)
    #     dy = -shift * np.sin(theta) - gap * np.cos(theta)
    #     offset = ScaledTranslation(dx / 72, dy / 72, ax.figure.dpi_scale_trans)
    #     ax.text(
    #         x_end,
    #         k * x_end,
    #         f"{k} bp/vertex",
    #         transform=ax.transData + offset,
    #         ha="right",
    #         va="top",
    #         rotation=np.degrees(theta),
    #         rotation_mode="anchor",
    #         fontsize=8,
    #         color="0.4",
    #     )

    # # inset zoom on the low-value region
    # #     axins = ax.inset_axes([0.08, 0.5, 0.38, 0.42])
    # #     sns.scatterplot(data=df, x="NovelVertices", y="NovelBases", hue="Graph", size="Individuals",
    # #                     sizes=(40, 160), palette=palette, ax=axins, legend=False)
    # #     for (graph, n), g in df.groupby(["Graph", "Individuals"]):
    # #         g = g.sort_values("Coverage")
    # #         xs, ys = g["NovelVertices"].to_numpy(), g["NovelBases"].to_numpy()
    # #         for i in range(len(g) - 1):
    # #             axins.annotate("", xy=(xs[i + 1], ys[i + 1]), xytext=(xs[i], ys[i]),
    # #                            arrowprops=dict(arrowstyle="->", color="gray", alpha=0.6, lw=0.6,
    # #                                            shrinkA=4, shrinkB=4), zorder=1)
    # #     for k in [2, 5, 10, 15, 20]:
    # #         axins.plot([0, 4000], [0, k * 4000], color="0.6", linestyle="--", linewidth=0.8, zorder=0)
    # #     axins.set_xlim(0, 4000)
    # #     axins.set_ylim(0, 20000)
    # #     axins.set_xlabel("")
    # #     axins.set_ylabel("")
    # #     axins.tick_params(labelsize=7)
    # #     ax.indicate_inset_zoom(axins, edgecolor="0.4")


if __name__ == "__main__":
    main()
