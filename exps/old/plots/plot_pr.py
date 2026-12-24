import argparse
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import seaborn as sns

sns.set_theme()
# sns.set_style("whitegrid")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("PT")
    parser.add_argument("RT")
    # parser.add_argument("-c", "--cov", default=15, type=int)
    parser.add_argument("-b", "--bases", action="store_true")
    parser.add_argument("-l", default=50000, type=int)
    #
    parser.add_argument("-o", default="", type=str)
    parser.add_argument("--title", default="", type=str)

    args = parser.parse_args()

    ### === PRECISION ===
    pdf = pd.read_csv(args.PT)

    # edges = pdf[pdf["kind"] == "edge"]

    pdf = pdf[pdf["kind"] == "vertex"]

    pdf = pdf[pdf["clen"] == args.l]
    pdf["l"] = pdf["l"].astype(int)
    pdf.loc[pdf["qual"] == -1, "qual"] = 0
    pdf = pdf[pdf["n"].isin([8, 32, 64])]

    print(pdf.head())

    pdf = (
        pdf.groupby(["tool", "n", "type", "coverage"])[["supp", "qual", "l"]]
        # pdf.groupby(["tool", "n", "coverage"])[["supp", "qual", "l"]]
        .apply(
            lambda x: pd.Series(
                {
                    "supported_vertices": (x["supp"] > 0).sum(),
                    "total_vertices": x["supp"].count(),
                    "P_vertices": (x["supp"] > 0).sum() / x["supp"].count(),
                    "supported_bases": (x["qual"] * x["l"]).sum(),
                    "total_bases": x["l"].sum(),
                    "P_bases": (x["qual"] * x["l"]).sum() / x["l"].sum(),
                }
            )
        ).reset_index()
    )

    print(pdf.head())

    ### === RECALL ===
    rdf = pd.read_csv(args.RT)
    rdf = rdf[rdf["cov"] >= 0.9]
    rdf = rdf[rdf["n"].isin([8, 32, 64])]

    rdf = (
        # rdf.groupby(["tool", "n", "coverage"])[["nm"]]
        rdf.groupby(["tool", "n", "coverage", "type"])[["nm"]]
        .apply(
            lambda x: pd.Series(
                {
                    "perfect": (x["nm"] == 0).sum(),
                    "alignments": x["nm"].count(),
                    "R": (x["nm"] == 0).sum() / x["nm"].count(),
                }
            )
        )
        .reset_index()
    )

    df = pd.merge(pdf, rdf, on=["tool", "n", "coverage", "type"], how="inner")
    # df = pd.merge(pdf, rdf, on=["tool", "n", "coverage"], how="inner")

    tools = [
        "mgcactus",
        "mgcactus-real",
        "original-full",
        # "palss-d0.1-w2",
        # "palss-d0.25-w2",
        # "palss-d0.33-w2",
        "palss-d0.5-w2",
        "palss-d0.5",
    ]
    df = df[df["tool"].isin(tools)]

    df.loc[df["tool"].eq("palss-d0.5"), "tool"] = "palss"
    df.loc[df["tool"].eq("palss-d0.5-w2"), "tool"] = "palss"
    df.loc[df["tool"].eq("original-full"), "tool"] = "Truth"
    df.loc[df["tool"].eq("mgcactus"), "tool"] = "MGC"
    df.loc[df["tool"].eq("mgcactus-real"), "tool"] = "MGCr"
    print(df.to_csv())

    Ns = df["n"].unique()
    Ns.sort()
    nn = len(Ns) if len(Ns) > 1 else 2

    print(Ns)

    # PR plot
    fig, axes = plt.subplots(2, nn, sharex=True, sharey=True, figsize=(11, 6))
    for col, n in enumerate(Ns):
        for row, t in enumerate(["Simple", "Complex"]):
            # sub_df = df[(df["n"] == n)]
            sub_df = df[(df["n"] == n) & (df["type"] == t)]
            sns.scatterplot(
                data=sub_df,
                x="P_vertices" if not args.bases else "P_bases",
                y="R",
                hue="tool",
                style="coverage",
                ax=axes[row][col],
                legend=True if row == 0 and col == 0 else False,
            )
            if row == 0:
                axes[row][col].set_title(f"n={n}")
            if col == 0:
                axes[row][col].set_ylabel(f"{t}\nR")
            if row == 1:
                axes[row][col].set_xlabel(
                    "P (vertices)" if not args.bases else "P (bases)"
                )
            if row == 0 and col == 0:
                axes[row][col].legend(loc="upper left", ncol=2)

    if args.title != "":
        plt.suptitle(args.title)
    plt.tight_layout()
    if args.o == "":
        plt.show()
    else:
        plt.savefig(args.o)


if __name__ == "__main__":
    main()
