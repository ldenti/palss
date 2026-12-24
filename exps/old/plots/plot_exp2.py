import argparse
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import seaborn as sns
import numpy as np

# sns.set_theme()
# sns.set_style("whitegrid")
custom_params = {"axes.spines.right": False, "axes.spines.top": False}
sns.set_theme(style="ticks", rc=custom_params)
# plt.rcParams.update({"font.size": 18})


def get_pr(pdf, rdf, label):
    pdf.loc[pdf["qual"] == -1, "qual"] = 0
    def summarize(group):
        vertices = group[group["kind"] == "vertex"]
        vertices["l"] = vertices["l"].astype(int)
        edges = group[group["kind"] == "edge"]
        return pd.Series(
            {
                "Pv": (vertices["supp"] > 0).mean(),
                "Pb": (vertices["qual"] * vertices["l"]).sum() / vertices["l"].sum(),
                "Pe": (edges["supp"] > 0).mean(),
            }
        )

    pdf = (
        pdf.groupby(["tool", "n", "coverage"])[["supp", "qual", "l", "kind"]]
        .apply(summarize)
        .reset_index()
    )
    # XXX: Pooled Precision (Micro-Average)
    # Simple Average (Macro-Average)
    pdf["P"] = (pdf["Pv"] + pdf["Pb"] + pdf["Pe"]) / 3
    # pdf["P"] = pdf["Pb"]

    rdf = (
        rdf.groupby(["tool", "n", "coverage"])[["nm"]]
        .apply(
            lambda x: pd.Series(
                {
                    "R": (x["nm"] == 0).sum() / x["nm"].count(),
                }
            )
        )
        .reset_index()
    )

    df = pd.merge(pdf, rdf, on=["tool", "n", "coverage"], how="inner")
    df["type"] = label
    return df


def clean_df(df):
    tools = {
        "mgcactus": "MGC",
        "mgcactus-real": "MGC (real)",
        "original-full": "Truth",
        # "palss-d0.1-w2",
        # "palss-d0.25-w2",
        # "palss-d0.33-w2",
        "palss-d0.5-w2": "palss",
        # "palss-d0.5",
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
    # parser.add_argument("-t", default="", type=str)
    parser.add_argument("-l", default=50000, type=int)
    # parser.add_argument("-s", action="store_true")
    #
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

    df_all = get_pr(
        pdf[pdf["type"].isin(["Simple", "Complex"])],
        rdf[rdf["type"].isin(["Simple", "Complex"])],
        "All",
    )
    df_smp = get_pr(
        pdf[pdf["type"] == "Simple"], rdf[rdf["type"] == "Simple"], "Simple"
    )
    df_cpx = get_pr(
        pdf[pdf["type"] == "Complex"], rdf[rdf["type"] == "Complex"], "Complex"
    )

    df = pd.concat([df_all, df_smp, df_cpx])
    df = clean_df(df)
    print(df.to_string())

    ### === Plotting ===
    Ns = df["n"].unique()
    Ns.sort()
    nn = len(Ns) if len(Ns) > 1 else 2

    # XXX: order is hardcoded
    hue_order = ["palss", "MGC", "Truth"]
    # x_order = ["Truth", "palss", "MGC"]
    # hue_order = [5, 10, 15]

    # soft_palette = sns.color_palette("pastel", n_colors=len(hue_order))
    # palette = sns.color_palette("bright", n_colors=len(hue_order))

    fig, axes = plt.subplots(3, nn, sharex=True, sharey=True, figsize=(11, 9))
    for row, t in enumerate(["All", "Simple", "Complex"]):
        for col, n in enumerate(Ns):
            ax = axes[row][col]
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
                legend=True if row == 0 and col == 0 else False,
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

            if row == 0:
                ax.set_title(f"n = {n}")
            if col == 0:
                ax.set_ylabel(f"{t}")
            ax.set_xlabel("")
    fig.supxlabel("Correctness (% supported bases)")
    fig.supylabel("Completeness (% perfect alignments)")

    if args.title != "":
        plt.suptitle(args.title)

    # # # XXX: a lot of hardcoded stuff ##################################

    # # axes[0][0].set_ylabel("P (vertices)")
    # # axes[1][0].set_ylabel("P (bases)")
    # # axes[2][0].set_ylabel("P (edges)")
    # # axes[3][0].set_ylabel("R")
    # # for i in range(3):
    # #     axes[3][i].set_xlabel(f"Graph (n={Ns[i]})")

    # # labels = [f"{x}x" for x in hue_order]
    # # palette = sns.color_palette(palette, n_colors=len(labels))
    # # color_map = dict(zip(labels, palette))
    # # handles = [Patch(facecolor=color_map[l], edgecolor="none", label=l) for l in labels]
    # # fig.legend(
    # #     handles=handles,
    # #     title="Coverage",
    # #     loc="lower center",
    # #     bbox_to_anchor=(0.5375, -0.01),
    # #     ncol=len(handles),
    # #     frameon=False,
    # # )
    # # fig.tight_layout(rect=[0, 0.05, 1, 1])

    # ##################################################################

    plt.tight_layout()
    if args.o == "":
        plt.show()
    else:
        plt.savefig(args.o)


if __name__ == "__main__":
    main()
