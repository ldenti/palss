import argparse
import pandas as pd
import matplotlib.pyplot as plt

# from matplotlib.patches import Patch
import seaborn as sns

# import numpy as np
from intervaltree import IntervalTree

# # sns.set_theme()
# # sns.set_style("whitegrid")
# custom_params = {"axes.spines.right": False, "axes.spines.top": False}
# sns.set_theme(style="ticks", rc=custom_params)
# # plt.rcParams.update({"font.size": 18})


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
    pdf["P"] = (pdf["Pv"] + pdf["Pb"] + pdf["Pe"]) / 3
    # print(pdf)

    # rdf = (
    #     rdf.groupby(["tool", "n", "coverage"])[["nm"]]
    #     .apply(
    #         lambda x: pd.Series(
    #             {
    #                 "R": (x["nm"] == 0).sum() / x["nm"].count(),
    #             }
    #         )
    #     )
    #     .reset_index()
    # )

    # df = pd.merge(pdf, rdf, on=["tool", "n", "coverage"], how="inner")
    pdf["type"] = label
    return pdf


def clean_tools(df):
    tools = {
        "mgcactus": "MG-Cactus",
        "mgcactus-real": "MG-Cactus (real)",
        "original-full": "HPRC",
        "palss-d0.5-w2": "palss",
        "reference": "Reference",
        # "original-oneout"
    }
    df = df[df["tool"].isin(tools)]
    df["tool"] = df["tool"].map(tools)
    df = df.rename(columns={"tool": "Graph"})
    return df


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("PT")
    # parser.add_argument("RT")
    # parser.add_argument("--cov", default=10, type=int)
    parser.add_argument("-c", default=0.995, type=float)
    # parser.add_argument("-t", default="", type=str)
    parser.add_argument("-l", default=50000, type=int)
    # parser.add_argument("-s", action="store_true")
    parser.add_argument("--nm", default=5, type=int)
    parser.add_argument("--steps", default=1, type=int)
    #
    parser.add_argument("-o", default="", type=str)
    parser.add_argument("--title", default="", type=str)

    args = parser.parse_args()

    pdf = pd.read_csv(args.PT)
    pdf = pdf[pdf["n"].isin([8, 32, 64])]
    # pdf = pdf[pdf["coverage"] == args.cov]
    # pdf = pdf[pdf["kind"] == "vertex"]
    pdf = pdf[pdf["clen"] == args.l]

    # rdf = pd.read_csv(args.RT)
    # rdf = rdf[rdf["n"].isin([8, 32, 64])]
    # rdf = rdf[rdf["coverage"] == args.cov]
    # rdf = rdf[rdf["cov"] >= args.c]

    df_all = get_pr(
        pdf[pdf["type"].isin(["Unknown"])],
        None,
        "All",
    )
    print(df_all)

    df_all = get_pr(
            pdf[pdf["type"].isin(["Simple", "Complex"])],
            None,
            "All",
    )
    print(df_all)

    # df_all = get_pr(
    #     pdf[pdf["type"].isin(["Simple"])],
    #     rdf[rdf["type"].isin(["Simple"])],
    #     "Simple",
    # )
    # df_all = get_pr(
    #     pdf[pdf["type"].isin(["Complex"])],
    #     rdf[rdf["type"].isin(["Complex"])],
    #     "Complex",
    # )
    # df_all = get_pr(
    #     pdf,
    #     rdf,
    #     "All",
    # )
    # df_smp = get_pr(pdf[pdf["type"] == "Simple"], rdf[rdf["type"] == "Simple"], "Simple")
    # df_cpx = get_pr(pdf[pdf["type"] == "Complex"], rdf[rdf["type"] == "Complex"], "Complex")
    # df = pd.concat([df_all, df_smp, df_cpx])

    df = clean_tools(df_all)
    # print(df.to_string())

    df = df.melt(
        id_vars=["Graph", "n", "coverage", "type"],
        value_vars=["Pb", "Pv", "Pe"],
        var_name="metric",
        value_name="value",
    )

    # ### === Recall ===
    # rdf = clean_tools(rdf)
    # # long_rdf = rdf[["n", "Graph", "nm"]].copy()
    # grouped_df = rdf.groupby(["n", "Graph", "coverage"])[["nm"]]
    # data = []
    # for name, grp in grouped_df:
    #     n, t, c = name
    #     for nm in range(0, args.nm + 1, args.steps):
    #         R = grp[grp["nm"] <= nm].count().iloc[0] / grp.count().iloc[0]
    #         data.append([n, t, c, nm, round(R * 100, 2)])
    # rdf = pd.DataFrame(data, columns=["n", "Graph", "coverage", "nm", "R"])
    # # print(rdf)

    ### === Plotting ===
    Ns = df["n"].unique()
    Ns.sort()
    nn = len(Ns) if len(Ns) > 1 else 2
    Cs = df["coverage"].unique()
    Cs.sort()

    # XXX: order is hardcoded
    hue_order_1 = ["palss", "MG-Cactus", "HPRC"]
    hue_order_2 = ["palss", "MG-Cactus", "HPRC", "Reference"]
    hue_order_3 = ["palss", "MG-Cactus", "HPRC", "MG-Cactus (real)", "Reference"]
    #     # x_order = ["Truth", "palss", "MGC"]
    #     # hue_order = [5, 10, 15]

    #     # soft_palette = sns.color_palette("pastel", n_colors=len(hue_order))
    #     # palette = sns.color_palette("bright", n_colors=len(hue_order))

    # fig, axes = plt.subplots(len(Cs)*2, nn, sharex=False, sharey="row", figsize=(15, 9))
    fig, axes = plt.subplots(len(Cs), nn, sharex=False, sharey="row", figsize=(15, 9))
    for col, n in enumerate(Ns):
        for row, c in enumerate(Cs):
            sub_df = df[(df["n"] == n) & (df["coverage"] == c)]
            # sub_rdf = rdf[(rdf["n"] == n) & (rdf["coverage"] == c)]
            ax = axes[row][col]
            sns.barplot(
                data=sub_df,
                x="metric",
                y="value",
                hue="Graph",
                hue_order=hue_order_1,
                ax=ax,
                legend=col==0 and row==0,
            )
            if col == 0:
                ax.set_ylabel(f"Correcteness ({c}x)")
            # ax = axes[len(Cs) + row][col]
            # sns.lineplot(
            #     data=sub_rdf,
            #     x="nm",
            #     y="R",
            #     hue="Graph",
            #     hue_order=hue_order_2,
            #     ax=ax,
            #     legend=False,
            # )
            # if col == 0:
            #     ax.set_ylabel(f"Completeness ({c}x)")
            if row == 0:
                axes[0][col].set_title(f"{n} individuals")
    # ##################################################################
    # plt.suptitle(f"Results for {args.cov}x")
    plt.tight_layout()
    if args.o == "":
        plt.show()
    else:
        plt.savefig(args.o)


if __name__ == "__main__":
    main()
