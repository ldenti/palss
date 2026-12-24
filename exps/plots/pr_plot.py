import argparse

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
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
        pdf.groupby(["tool", "n", "coverage"])[["supp", "l", "kind"]]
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
        rdf.groupby(["tool", "n", "coverage"])[["nm"]]
        .apply(
            lambda x: pd.Series(
                {
                    "Alignments": x["nm"].count(),
                    "R": (x["nm"] == 0).sum() / x["nm"].count(),
                }
            )
        )
        .reset_index()
    )
    oneout = rdf.loc[
        (rdf["tool"] == "original-oneout") & (rdf["coverage"] == 15)
    ].copy()
    oneout["type"] = label

    df = pd.merge(pdf, rdf, on=["tool", "n", "coverage"], how="inner")
    df["type"] = label
    return df, oneout


def clean_df(df):
    tools = {
        "mgcactus": "MinigraphCactus",
        # "mgcactus-haploid" : "MGC-h",
        "mgcactus-real": "MinigraphCactus (real)",
        "original-full": "HPRC",
        "original-oneout": "HPRC (1out)",
        "palss-d0.5-w2": "palss",
    }
    df = df[df["tool"].isin(tools)]
    df["tool"] = df["tool"].map(tools)

    df = df.rename(columns={"tool": "Graph", "coverage": "Coverage"})

    return df


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("PT")
    parser.add_argument("RT")
    parser.add_argument("-c", default=0.995, type=float)
    parser.add_argument("-s", "--stratify", action="store_true")
    parser.add_argument("-l", default=50000, type=int)
    parser.add_argument("-o", default="", type=str)
    parser.add_argument("--title", default="", type=str)

    args = parser.parse_args()

    pdf = pd.read_csv(args.PT)
    pdf = pdf[pdf["n"].isin([8, 32, 64])]
    # pdf = pdf[pdf["kind"] == "vertex"]
    pdf = pdf[pdf["clen"] == args.l]

    rdf = pd.read_csv(args.RT)
    rdf = rdf[rdf["cov"] >= args.c]
    rdf = rdf[rdf["n"].isin([8, 32, 64])]

    df_all, oneout_all = get_pr(
        pdf,  # pdf[pdf["type"].isin(["Simple", "Complex"])],
        rdf,  # rdf[rdf["type"].isin(["Simple", "Complex"])],
        "All",
    )
    df_smp, oneout_smp = get_pr(
        pdf[pdf["type"] == "Simple"], rdf[rdf["type"] == "Simple"], "Simple"
    )
    df_cpx, oneout_cpx = get_pr(
        pdf[pdf["type"] == "Complex"], rdf[rdf["type"] == "Complex"], "Complex"
    )

    df = pd.concat([df_all, df_smp, df_cpx])
    df = clean_df(df)
    # print(df.to_string())

    oneout = pd.concat([oneout_all, oneout_smp, oneout_cpx])
    oneout = clean_df(oneout)

    df["Coverage"] = df["Coverage"].astype(str) + "x"
    oneout["Coverage"] = oneout["Coverage"].astype(str) + "x"

    # latex = df[df["type"] == "All"].drop(columns=["type"]).to_latex(index=False, float_format="%.2f")
    latex = df[df["type"] == "All"][
        ["Graph", "n", "Coverage", "Pb", "Pv", "Pe", "P", "R"]
    ]
    latex["Pb"] = latex["Pb"].astype(float) * 100
    latex["Pv"] = latex["Pv"].astype(float) * 100
    latex["Pe"] = latex["Pe"].astype(float) * 100
    latex["P"] = latex["P"].astype(float) * 100
    latex["R"] = latex["R"].astype(float) * 100
    col = latex.pop("n")
    latex.insert(0, "n", col)
    latex = latex.to_latex(index=False, float_format="%.1f")
    print(latex)
    print(oneout)

    ### === Plotting ===
    Ns = df["n"].unique()
    Ns.sort()
    nn = len(Ns) if len(Ns) > 1 else 2

    # XXX: order is hardcoded
    hue_order = ["palss", "MinigraphCactus", "HPRC"]  # "MinigraphCactus (real)"
    # hue_order = [5, 10, 15]

    # soft_palette = sns.color_palette("pastel", n_colors=len(hue_order))
    # palette = sns.color_palette("bright", n_colors=len(hue_order))

    if args.stratify:
        fig, axes = plt.subplots(3, nn, sharex=True, sharey=True, figsize=(11, 6))
        for row, t in enumerate(["All", "Simple", "Complex"]):
            for col, n in enumerate(Ns):
                ax = axes[row, col]
                subdf = df[(df["n"] == n) & (df["type"] == t)]
                sns.scatterplot(
                    data=subdf,
                    x="P",
                    y="R",
                    hue="Graph",
                    hue_order=hue_order,
                    style="Coverage",
                    s=75,
                    ax=ax,
                    legend=False,  # True if col == 2 else False,
                )
                sns.lineplot(
                    data=subdf,
                    x="P",
                    y="R",
                    hue="Graph",
                    hue_order=hue_order,
                    # style="Coverage",
                    # s=75,
                    sort=False,
                    ax=ax,
                    legend=False,  # True if row == 2 and col == 2 else False,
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

                # ax.set_title(f"{n} individuals")
                # if col == 0:
                #     ax.set_ylabel("Completeness (% perfect alignments)")
                # if col == 0 or col == 2:
                #     ax.set_xlabel("")
                # if col == 1:
                #     ax.set_xlabel("Correctness (% supported bases)")

                # if col == 2:
                #     ax.legend(ncol=2, fontsize=9)
    else:
        fig, axes = plt.subplots(1, nn, sharex=True, sharey=True, figsize=(11, 4))
        # for row, t in enumerate(["All", "Simple", "Complex"]):
        for col, n in enumerate(Ns):
            ax = axes[col]
            subdf = df[(df["n"] == n) & (df["type"] == "All")]
            sns.scatterplot(
                data=subdf,
                x="P",
                y="R",
                hue="Graph",
                hue_order=hue_order,
                style="Coverage",
                s=75,
                ax=ax,
                legend=True if col == 2 else False,
            )
            sns.lineplot(
                data=subdf,
                x="P",
                y="R",
                hue="Graph",
                hue_order=hue_order,
                # style="Coverage",
                # s=75,
                sort=False,
                ax=ax,
                legend=False,  # True if row == 2 and col == 2 else False,
            )

            oneout_R = oneout[(oneout["n"] == n) & (oneout["type"] == "All")]["R"].iloc[
                0
            ]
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
                ax.set_ylabel("Completeness")
            if col == 0 or col == 2:
                ax.set_xlabel("")
            if col == 1:
                ax.set_xlabel("Correctness")

            if col == 2:
                ax.legend(ncol=2, fontsize=9)

    if args.title != "":
        plt.suptitle(args.title)

    plt.tight_layout()
    if args.o == "":
        plt.show()
    else:
        plt.savefig(args.o, dpi=300)


if __name__ == "__main__":
    main()
