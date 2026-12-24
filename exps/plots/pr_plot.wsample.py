import argparse
from functools import reduce
from turtle import mode

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from click import group
from matplotlib.patches import Patch

# sns.set_theme()
# sns.set_style("whitegrid")
custom_params = {"axes.spines.right": False, "axes.spines.top": False}
sns.set_theme(style="ticks", rc=custom_params)
# plt.rcParams.update({"font.size": 18})


def get_pr(pdf, rdf, label):
    # pdf.loc[pdf["qual"] == -1, "qual"] = 0
    def summarize(group):
        vertices = group[group["kind"] == "vertex"]
        vertices["l"] = vertices["l"].astype(int)
        edges = group[group["kind"] == "edge"]
        return pd.Series(
            {
                "nn": (vertices["supp"] >= 0).sum(),
                "snn": (vertices["supp"] > 0).sum(),
                "ll": vertices["l"].sum(),
                "sum": vertices.loc[group["supp"] > 0, "l"].sum(),
                "Pv": (vertices["supp"] > 0).mean(),
                "Pb": (
                    vertices.loc[group["supp"] > 0, "l"].sum() / vertices["l"].sum()
                ),
                "Pe": (edges["supp"] > 0).mean(),
            }
        )

    # "Pb": ((vertices["qual"] * vertices["l"]).astype(int)).sum() / vertices["l"].sum(),
    pdf = (
        pdf.groupby(["sample", "tool", "n", "coverage"])[["supp", "l", "kind"]]
        # pdf.groupby(["tool", "n", "coverage"])[["supp", "qual", "l", "kind"]]
        .apply(summarize).reset_index()
    )
    pdf["nn"] = pdf["nn"].astype(int)
    pdf["sum"] = pdf["sum"].astype(int)
    pdf["ll"] = pdf["ll"].astype(int)
    pdf["snn"] = pdf["snn"].astype(int)

    # print(pdf)
    # XXX: Pooled Precision (Micro-Average)
    # Simple Average (Macro-Average)
    pdf["P"] = (pdf["Pv"] + pdf["Pb"] + pdf["Pe"]) / 3
    # pdf["P"] = (pdf["Pv"] + pdf["Pb"]) / 2
    # pdf["P"] = pdf["Pb"]

    rdf = (
        rdf.groupby(["sample", "tool", "n", "coverage"])[["nm"]]
        .apply(
            lambda x: pd.Series(
                {
                    "R": (x["nm"] == 0).sum() / x["nm"].count(),
                }
            )
        )
        .reset_index()
    )
    oneout = rdf.loc[rdf["tool"] == "original-oneout"].copy()
    oneout["type"] = label

    df = pd.merge(pdf, rdf, on=["sample", "tool", "n", "coverage"], how="inner")
    df["type"] = label
    return df, oneout


def clean_df(df):
    tools = {
        "mgcactus": "MinigraphCactus",
        # "mgcactus-haploid" : "MGC-h",
        # "mgcactus-real": "MinigraphCactus (real)",
        "original-full": "HPRC",
        "original-oneout": "HPRC (1out)",
        "palss-d0.5-w2": "palss",
    }
    df = df[df["tool"].isin(tools)]
    df["tool"] = df["tool"].map(tools)

    df = df.rename(
        columns={"tool": "Graph", "coverage": "Coverage", "sample": "Sample"}
    )

    return df


def add_ellipse(ax, group, color):
    from matplotlib.patches import Ellipse, Patch

    points = group[["P", "R"]].dropna().to_numpy()
    if len(points) < 3:
        return

    covariance = np.cov(points, rowvar=False)
    eigenvalues, eigenvectors = np.linalg.eigh(covariance)
    order = eigenvalues.argsort()[::-1]
    eigenvalues, eigenvectors = eigenvalues[order], eigenvectors[:, order]

    angle = np.degrees(np.arctan2(eigenvectors[1, 0], eigenvectors[0, 0]))
    width, height = 2 * np.sqrt(5.991 * np.maximum(eigenvalues, 0))
    ellipse = Ellipse(
        points.mean(axis=0),
        width,
        height,
        angle=angle,
        facecolor=color,
        edgecolor=color,
        alpha=0.15,
        zorder=1,
    )
    ax.add_patch(ellipse)


def add_hull(ax, group, color):
    from matplotlib.patches import Patch, Polygon  # add Polygon to your existing import
    from scipy.spatial import ConvexHull

    points = np.unique(group[["P", "R"]].dropna().to_numpy(), axis=0)
    if len(points) < 3 or np.linalg.matrix_rank(points - points.mean(axis=0)) < 2:
        return  # fewer than 3 distinct, non-collinear points

    hull = ConvexHull(points)
    ax.add_patch(
        Polygon(
            points[hull.vertices],
            closed=True,
            facecolor=color,
            edgecolor=color,
            alpha=0.15,
            zorder=1,
        )
    )


def main():
    parser = argparse.ArgumentParser()

    parser.add_argument("PT")
    parser.add_argument("RT")
    #
    parser.add_argument("--cov", default=0.995, type=float)
    parser.add_argument("--coverage", default=10, type=int)
    # parser.add_argument("-b", "--bases", action="store_true")
    parser.add_argument("-l", default=50000, type=int)
    parser.add_argument("--mode", default="kde", choices=["hull", "ellipse", "kde"])
    #
    parser.add_argument("-o", default="", type=str)
    parser.add_argument("--title", default="", type=str)

    args = parser.parse_args()

    pdf = pd.read_csv(args.PT)
    pdf = pdf[pdf["n"].isin([8, 32, 64])]
    pdf = pdf[pdf["clen"] == args.l]
    pdf = pdf[pdf["coverage"] == args.coverage]

    rdf = pd.read_csv(args.RT)
    rdf = rdf[rdf["cov"] >= args.cov]
    rdf = rdf[rdf["coverage"] == args.coverage]
    rdf = rdf[rdf["n"].isin([8, 32, 64])]

    df, oneout = get_pr(
        # pdf[pdf["type"].isin(["Simple", "Complex"])],
        # rdf[rdf["type"].isin(["Simple", "Complex"])],
        pdf,
        rdf,
        "All",
    )
    # df_all["Sample"] = sample
    # df_smp = get_pr(
    #     pdf[pdf["type"] == "Simple"], rdf[rdf["type"] == "Simple"], "Simple"
    # )
    # df_smp["Sample"] = sample
    # df_cpx = get_pr(
    #     pdf[pdf["type"] == "Complex"], rdf[rdf["type"] == "Complex"], "Complex"
    # )
    # df_cpx["Sample"] = sample
    # df = pd.concat([df_all, df_smp, df_cpx])

    df = clean_df(df)
    oneout = clean_df(oneout)
    print(df)

    ### === Plotting ===
    Ns = df["n"].unique()
    Ns.sort()
    nn = len(Ns) if len(Ns) > 1 else 2

    # XXX: order is hardcoded
    hue_order = ["palss", "MinigraphCactus", "HPRC"]  # "MinigraphCactus (real)"

    # soft_palette = sns.color_palette("pastel", n_colors=len(hue_order))
    # palette = sns.color_palette("bright", n_colors=len(hue_order))

    fig, axes = plt.subplots(1, nn, sharex=True, sharey=True, figsize=(11, 4))
    for col, n in enumerate(Ns):
        ax = axes[col]
        subdf = df[(df["n"] == n) & (df["type"] == "All")]

        palette = dict(zip(hue_order, sns.color_palette(n_colors=len(hue_order))))

        for graph, group in subdf.groupby("Graph"):
            if args.mode == "hull":
                add_hull(ax, group, palette[graph])
            if args.mode == "ellipse":
                add_ellipse(ax, group, palette[graph])
            if args.mode == "kde":
                points = group[["P", "R"]].dropna().to_numpy()
                if (
                    len(points) < 3
                    or np.linalg.matrix_rank(points - points.mean(axis=0)) < 2
                ):
                    continue  # KDE needs enough non-collinear points
                sns.kdeplot(
                    data=group,
                    x="P",
                    y="R",
                    fill=True,
                    levels=6,
                    thresh=0.05,
                    color=palette[graph],
                    alpha=0.2,
                    ax=ax,
                )

        sns.scatterplot(
            data=subdf,
            x="P",
            y="R",
            hue="Graph",
            hue_order=hue_order,
            style="Sample",
            s=75,
            ax=ax,
            legend=col == len(Ns) - 1,
        )

        oneout_R = oneout[(oneout["n"] == n) & (oneout["type"] == "All")]["R"].iloc[0]
        print(oneout_R)
        ax.axhline(y=oneout_R, color="red", linestyle="--", linewidth=1)
        if col == 0:
            ax.text(
                0.01,
                oneout_R,
                "HPRC (1out)",
                transform=ax.get_yaxis_transform(),
                # ha="center",
                va="bottom",
                color="red",
                fontsize=9,
            )

        # F1 iso-curves
        # xmin, xmax = ax.get_xlim()  # 0.01, 1.05
        # ymin, ymax = ax.get_ylim()  # 0.01, 1.05
        xmin, xmax = 0.01, 1.05
        ymin, ymax = 0.01, 1.05
        recall_grid = np.linspace(xmin, xmax, 500)
        precision_grid = np.linspace(ymin, ymax, 500)
        f_scores = np.linspace(0.2, 0.9, 8)  # F1 levels to draw

        # recall_grid = np.linspace(0.01, 1.05, 500)
        # precision_grid = np.linspace(0.01, 1.05, 500)
        R, P = np.meshgrid(recall_grid, precision_grid)
        F1 = 2 * (P * R) / (P + R)
        cs = ax.contour(
            R,
            P,
            F1,
            levels=f_scores,
            colors="0.6",
            linestyles="dashed",
            linewidths=0.8,
        )
        plt.clabel(cs, inline=1, fmt="F1=%.2f", fontsize=11)

        ax.set_title(f"{n} individuals")
        if col == 0:
            ax.set_ylabel("Completeness")  # (% perfect alignments)")
        if col == 0 or col == 2:
            ax.set_xlabel("")
        if col == 1:
            ax.set_xlabel("Correctness")  # (% supported bases)")
        if col == len(Ns) - 1:
            ax.legend(ncol=1, fontsize=10, loc="lower right", frameon=True)

    if args.title != "":
        plt.suptitle(args.title)

    plt.tight_layout()
    if args.o == "":
        plt.show()
    else:
        plt.savefig(args.o, dpi=300)


if __name__ == "__main__":
    main()
