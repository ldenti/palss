import argparse
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import seaborn as sns

sns.set_theme()
# sns.set_style("whitegrid")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("RT")
    parser.add_argument("-l", default=10000, type=int)
    parser.add_argument("--nm", default=100, type=int)
    parser.add_argument("--steps", default=1, type=int)
    parser.add_argument("--title", default="", type=str)
    parser.add_argument("-o", default="", type=str)
    args = parser.parse_args()

    df = pd.read_csv(args.RT)
    df = df[df["clen"] == args.l]

    grouped_df = df.groupby(["tool", "n", "coverage", "type"])[["nm"]]

    data = []
    for name, grp in grouped_df:
        tool, n, coverage, t = name
        for nm in range(0, args.nm + 1, args.steps):
            R = grp[grp["nm"] <= nm].count().iloc[0] / grp.count().iloc[0]
            data.append([tool, n, coverage, t, nm, round(R * 100, 2)])
    df = pd.DataFrame(data, columns=["tool", "n", "coverage", "type", "nm", "R"])

    Ns = df["n"].unique()
    Ns.sort()
    nn = len(Ns) if len(Ns) > 1 else 2
    fig, axes = plt.subplots(2, nn, sharex=True, sharey=True, figsize=(17, 7))
    for col, n in enumerate(Ns):
        # XXX: hardcoded
        for row, t in enumerate(["Simple", "Complex"]):
            subdf = df[(df["n"] == n) & (df["type"] == t)]
            sns.lineplot(
                data=subdf,
                x="nm",
                y="R",
                hue="tool",
                style="coverage",
                legend=row == 0 and col == nn - 1,
                ax=axes[row][col],
            )
            if row == 0 and col == nn - 1:
                axes[row][col].legend(loc="lower right")
            if row == 0:
                axes[row][col].set_title(f"n={n}")
            if col == 0:
                axes[row][col].set_ylabel(f"{t}\nR")

    # axes[nn - 1].legend(loc="lower right")

    if args.title != "":
        plt.suptitle(args.title)
    plt.tight_layout()
    if args.o == "":
        plt.show()
    else:
        plt.savefig(args.o)


if __name__ == "__main__":
    main()
