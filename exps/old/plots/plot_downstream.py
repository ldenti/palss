import sys
import numpy as np
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt


def main():
    # fn = sys.argv[1]
    # max_nm = 3

    # data = {}
    # for line in open(fn):
    #     if line.startswith("tool"):
    #         continue
    #     tool, n, _, nm = line.strip("\n").split(",")
    #     cov = int(tool.split(".")[-2][3:])
    #     tool = ".".join(tool.split(".")[:-2])
    #     if tool not in data:
    #         data[tool] = {str(x): 0 for x in list(range(3)) + ["3+"]}
    #     nm = nm if int(nm) < 3 else "3+"
    #     data[tool][nm] += 1

    # for t, values in data.items():
    #     print(t, " ".join([str(x) for x in values.values()]))

    df = pd.read_csv(sys.argv[1])
    df["cov"] = df["tool"].str.extract(r"\.cov(\d+)\.")[0].astype(float).astype("Int64")
    df["tool"] = df["tool"].str.replace(r"\.cov\d+\.gaf", "", regex=True)

    df["NM"] = df["nm"].clip(0, 3)
    df["NM"] = df["NM"].map({0: "0", 1: "1", 2: "2", 3: "3+"})

    # counts of each NM value per (tool, n, cov) -> columns are the NM categories
    df = (
        df.groupby(["tool", "n", "cov", "NM"])
        .size()
        .unstack("NM", fill_value=0)
        .reset_index()
    )
    df = df[["tool", "n", "cov", "0", "1", "2", "3+"]]
    print(df.to_csv(index=False))

    # df = df.melt(id_vars=["tool", "n", "cov"], var_name="NM", value_name="count")

    # fig, axes = plt.subplots(3, 3)

    # Ns = np.sort(df["n"].unique())
    # Cs = np.sort(df["cov"].unique())

    # # sns.barplot(data=df, x="tool", y=)
    # for col, n in enumerate(Ns):
    #     for row, c in enumerate(Cs):
    #         ax = axes[row][col]
    #         subdf = df[(df["n"] == n) & (df["cov"] == c)]

    #         sns.barplot(data=subdf, x="tool", y="count", hue="NM", ax=ax)

    # plt.tight_layout()
    # plt.show()


if __name__ == "__main__":
    main()
