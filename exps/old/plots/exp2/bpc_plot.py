import argparse
from math import atan2, degrees

import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns


def load_data(f, label):
    data = []
    for line in open(f):
        line = line.strip().split()
        line[1] = int(line[1])
        line[2] = int(line[2])
        line[3] = int(line[3])
        data.append([label] + line)
    return pd.DataFrame(data, columns=["label", "contig", "nm", "nv", "nb"])


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("fn", help="Input CSV file")
    parser.add_argument("--strict", action="store_true")
    parser.add_argument("-n", type=int, default=32)
    parser.add_argument("-c", type=int, default=15)
    parser.add_argument("--title", type=str, default="")
    parser.add_argument("-o", type=str, default="")

    args = parser.parse_args()
    df = pd.read_csv(args.fn, sep=",")
    print(df.head())

    df = df[df["n"] == args.n]
    df = df[df["coverage"] == args.c]
    df = df[df["l"] == 50000]

    df = df[df["tool"].isin(["palss-d0.5-w2", "mgcactus", "original-full"])]
    df["tool"] = df["tool"].replace(
        {
            "palss-d0.5-w2": "palss",
            "mgcactus": "MinigraphCactus",
            "original-full": "HPRC",
        }
    )

    if args.strict:
        df = df[df["nm"] == 0]
    df = df[df["c"] >= 0.995]

    t1 = "palss"
    t2 = "MinigraphCactus"
    df = df[df["tool"].isin([t1, t2])]

    print(df.head())
    df = (
        df.pivot(index="contig", columns="tool", values="nb")
        .dropna()
        .add_prefix("nb_")
        .reset_index()
        .rename_axis(columns=None)
    )
    print(df)

    # df = df[df["nb_palss"] == 1]
    # df = df[df["nb_MinigraphCactus"] != 1]

    sns.histplot(data=df, x="nb_MinigraphCactus", bins=500)
    plt.xlim(0, 40)
    plt.show()

    # r = df[f"nb_MinigraphCactus"].corr(df[f"nb_palss"], method="pearson")
    # print(r)

    # print(df[df["contig"] == "NA18747#1#CM087208.1#2170.1006"])

    col1 = f"nb_{t1}"
    col2 = f"nb_{t2}"
    x = df[col1]
    y = df[col2]
    above_n = (y > x).sum()
    above_sum = int(df.loc[df[col2] > df[col1], col2].sum())
    below_n = (y < x).sum()
    below_sum = int(df.loc[df[col1] > df[col2], col1].sum())
    on_n = (y == x).sum()
    on_percent = round(on_n / len(df) * 100, 1)

    print(f"Above diagonal: {above_n} ({above_sum}bp)")
    print(f"On diagonal: {on_n} ({on_percent}%)")
    print(f"Below diagonal: {below_n} ({below_sum}bp)")

    ax = sns.scatterplot(
        data=df,
        x=col1,
        y=col2,
        # fill=False,
        alpha=0.5,
        marker="o",
        facecolor="none",
        edgecolor="C0",
        linewidth=1,
    )
    ax.axline((0, 0), slope=1, color="gray", linestyle="--")
    ax.text(
        0.75,
        0.95,
        f"Above diagonal: {above_n} ({above_sum}bp)",
        transform=ax.transAxes,
        ha="center",
        va="center",
    )
    on_diagonal = ax.text(
        0.8,
        0.5,
        f"On diagonal: {on_n} ({on_percent}%)",
        transform=ax.transAxes,
        ha="center",
        va="center",
        rotation_mode="anchor",
    )
    ax.figure.canvas.draw()
    (x0, y0), (x1, y1) = ax.transData.transform(
        [(ax.get_xlim()[0], ax.get_xlim()[0]), (ax.get_xlim()[1], ax.get_xlim()[1])]
    )
    on_diagonal.set_rotation(degrees(atan2(y1 - y0, x1 - x0)))

    ax.text(
        0.75,
        0.03,
        f"Below diagonal: {below_n} ({below_sum}bp)",
        transform=ax.transAxes,
        ha="center",
        va="center",
    )

    inset_ax = ax.inset_axes([0.10, 0.6, 0.35, 0.35])
    sns.scatterplot(
        data=df,
        x=col1,
        y=col2,
        alpha=0.5,
        marker="o",
        facecolor="none",
        edgecolor="C0",
        linewidth=1,
        ax=inset_ax,
    )
    inset_ax.axline((0, 0), slope=1, color="gray", linestyle="--")
    inset_ax.set_xlabel("")
    inset_ax.set_ylabel("")
    inset_ax.set_yticks([])
    inset_ax.set_xlim(-10, 100)
    inset_ax.set_ylim(-10, 100)
    ax.indicate_inset_zoom(inset_ax, edgecolor="black")

    ax.set_xlabel(f"Novel bases supported by contigs perfectly aligned to {t1}")
    ax.set_ylabel(f"Novel bases supported by\ncontigs perfectly aligned to {t2}")

    if args.title:
        plt.title(args.title)
    plt.tight_layout()
    if args.o:
        plt.savefig(args.o, dpi=300)
    else:
        plt.show()


if __name__ == "__main__":
    main()
