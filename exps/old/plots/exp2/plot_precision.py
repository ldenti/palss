import argparse

import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import seaborn as sns


def main():
    parser = argparse.ArgumentParser()

    parser.add_argument("CSV")

    # parser.add_argument("-x", type=float, default=0.995)
    parser.add_argument("-s", type=str, choices=["All", "Simple", "Complex"], default="All")
    parser.add_argument("-c", type=int, default=0)
    parser.add_argument("-n", type=int, default=0)
    # parser.add_argument("-m", type=int, default=1000)
    # parser.add_argument("-e", action="store_true")
    parser.add_argument("-t", type=str, default="")
    parser.add_argument("-o", type=str, default="")

    args = parser.parse_args()

    df = pd.read_csv(args.CSV)
    df = df[df["kind"] == "vertex"]
    if args.n > 0:
        df = df[df["n"] == args.n]
    if args.c > 0:
        df = df[df["coverage"] == args.c]
    if args.s != "All":
        # XXX: assuming Simple/Complex in the "type" column
        df = df[df["type"] == args.s]
    # df = df[df["clen"] == args.l]
    df["l"] = df["l"].astype(int)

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

    new_df = (
            df.groupby(["Graph"])[["supp", "l"]]
            .apply(
                lambda x: pd.Series(
                    {
                        "supported_vertices": (x["supp"] > 0).sum(),
                        "total_vertices": x["supp"].count(),
                        "P_vertices": (x["supp"] > 0).mean(),
                        "supported_bases": x.loc[x["supp"] > 0, "l"].sum(),
                        "total_bases": x["l"].sum(),
                        "P_bases": (x.loc[x["supp"] > 0, "l"].sum() / x["l"].sum()),
                    }
                )
            )
            .reset_index()
        )
    new_df["total_vertices"] = new_df["total_vertices"].astype(int)
    new_df["supported_vertices"] = new_df["supported_vertices"].astype(int)
    new_df["total_bases"] = new_df["total_bases"].astype(int)
    new_df["supported_bases"] = new_df["supported_bases"].astype(int)
    print(new_df)

    fig, ax = plt.subplots()
    kinds = ["vertices", "bases"]
    plot_df = pd.concat([
        pd.DataFrame({
            "Graph": new_df["Graph"],
            "kind": kind,
            "total": new_df[f"total_{kind}"],
            "supported": new_df[f"supported_{kind}"],
            "fraction": new_df[f"P_{kind}"],
        })
        for kind in kinds
    ], ignore_index=True)
    # plot_df["combined"] = plot_df["total"] + plot_df["supported"]
    # print(plot_df)

    sns.barplot(data=plot_df, x="Graph", y="total", hue="kind", hue_order=kinds, errorbar=None,
                palette={kind: "steelblue" for kind in kinds}, saturation=1, edgecolor="black",
                ax=ax)
    upper_bars = list(ax.containers)
    sns.barplot(data=plot_df, x="Graph", y="supported", hue="kind", hue_order=kinds, errorbar=None,
                palette={kind: "lightgray" for kind in kinds}, saturation=1, edgecolor="black",
                ax=ax)
    lower_bars = ax.containers[len(upper_bars):]

    for kind, hatch, upper, lower in zip(kinds, ["", "//"], upper_bars, lower_bars):
        rows = plot_df[plot_df["kind"] == kind]
        for bar, top, (_, row) in zip(lower, upper, rows.iterrows()):
            bar.set_hatch(hatch)
            top.set_hatch(hatch)
            # top.set_y(row["total"])
            pos = bar.get_x() + bar.get_width() / 2
            # ax.annotate(f"{row['fraction']:.1%}", (pos, row["supported"]),
            #             xytext=(0, 3), textcoords="offset points", ha="center")
            ax.annotate(f"{row['total']:,.0f}\n({row['fraction']:.1%})", (pos, row["total"]),
                        xytext=(0, 3), textcoords="offset points", ha="center")

    ax.relim()
    ax.autoscale_view()
    ax.set_ylabel("Count")
    ax.legend(handles=[
        Patch(facecolor="lightgray", edgecolor="black", label="Supported"),
        Patch(facecolor="steelblue", edgecolor="black", label="Total"),
        Patch(facecolor="white", edgecolor="black", label="Vertices"),
        Patch(facecolor="white", edgecolor="black", hatch="//", label="Bases"),
    ])
    ax.margins(y=0.15)

    if args.t != "":
        ax.set_title(args.t)

    plt.tight_layout()
    if args.o == "":
        plt.show()
    else:
        plt.savefig(args.o)

if __name__ == "__main__":
    main()
