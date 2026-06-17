#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
PCA-based ancestry inference using 1000 Genomes reference labels.

This script takes PLINK PCA eigenvec output and a 1000G population file,
then uses KNN classification and centroid-based distance metrics to
assign each sample to a population ancestry group.
"""

import os
import argparse
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from sklearn.neighbors import KNeighborsClassifier
from sklearn.preprocessing import StandardScaler


def read_eigenvec(eigenvec_file):
    pca = pd.read_csv(eigenvec_file, sep=r"\s+", header=None)

    pc_colnames = ["FID", "IID"] + [f"PC{i}" for i in range(1, pca.shape[1] - 1)]
    pca.columns = pc_colnames

    pc_cols = pc_colnames[2:]
    for pc in pc_cols:
        pca[pc] = pd.to_numeric(pca[pc], errors="coerce")

    pca = pca.dropna(subset=pc_cols)
    pca["IID"] = pca["IID"].astype(str).str.strip()

    return pca


def infer_ancestry(
    eigenvec_file,
    pop_file,
    out_prefix,
    n_pc=10,
    k_neighbors=5,
    prob_threshold=0.8,
    dist_ratio_threshold=1.2,
):
    pca = read_eigenvec(eigenvec_file)

    pop = pd.read_csv(
        pop_file,
        sep="\t",
        header=None,
        names=["IID", "POP"],
        dtype=str,
    )

    pop["IID"] = pop["IID"].astype(str).str.strip()

    df = pca.merge(pop, on="IID", how="left")
    df["IS_MY"] = df["POP"].isna()
    df["POP"] = df["POP"].fillna("MY_SAMPLE")

    pcs = [f"PC{i}" for i in range(1, n_pc + 1) if f"PC{i}" in df.columns]

    train = df[df["POP"] != "MY_SAMPLE"].copy()
    test = df[df["POP"] == "MY_SAMPLE"].copy()

    if train.empty:
        raise ValueError(
            "No 1000G reference samples found. "
            "Please check POPFILE and IID matching."
        )

    if test.empty:
        raise ValueError(
            "No target samples found. "
            "Please check whether target sample IDs are absent from POPFILE."
        )

    X_train = train[pcs].values
    y_train = train["POP"].values
    X_test = test[pcs].values

    scaler = StandardScaler().fit(np.vstack([X_train, X_test]))
    X_train_s = scaler.transform(X_train)
    X_test_s = scaler.transform(X_test)

    knn = KNeighborsClassifier(n_neighbors=k_neighbors)
    knn.fit(X_train_s, y_train)

    preds = knn.predict(X_test_s)
    probas = knn.predict_proba(X_test_s)
    classes = knn.classes_

    proba_df = pd.DataFrame(
        probas,
        columns=[f"prob_{c}" for c in classes],
        index=test.index,
    )

    test = pd.concat(
        [test.reset_index(drop=True), proba_df.reset_index(drop=True)],
        axis=1,
    )

    test["pred_knn"] = preds
    test["pred_prob"] = test[[f"prob_{c}" for c in classes]].max(axis=1)

    # Centroid distance
    centroids = train.groupby("POP")[pcs].mean()

    dist_mat = []
    for _, row in test.iterrows():
        x = row[pcs].values.astype(float)
        dists = np.sqrt(((centroids.values - x.reshape(1, -1)) ** 2).sum(axis=1))
        dist_mat.append(dists)

    dist_df = pd.DataFrame(
        dist_mat,
        columns=[f"dist_{c}" for c in centroids.index],
    )

    test = pd.concat(
        [test.reset_index(drop=True), dist_df.reset_index(drop=True)],
        axis=1,
    )

    test["closest_centroid"] = (
        dist_df.idxmin(axis=1).str.replace("dist_", "", regex=False)
    )
    test["closest_dist"] = dist_df.min(axis=1)
    test["second_closest_dist"] = dist_df.apply(
        lambda row: np.sort(row.values)[1], axis=1
    )
    test["dist_ratio"] = test["second_closest_dist"] / test["closest_dist"]

    def decide_row(row):
        if row["pred_prob"] < prob_threshold:
            return "Uncertain"
        if row["dist_ratio"] < dist_ratio_threshold:
            return "Possible_admixed"
        return row["pred_knn"]

    test["Final_pred"] = test.apply(decide_row, axis=1)

    # Output predictions
    out_cols = [
        "FID",
        "IID",
    ] + pcs + [
        "pred_knn",
        "pred_prob",
        "closest_centroid",
        "closest_dist",
        "second_closest_dist",
        "dist_ratio",
        "Final_pred",
    ]

    prediction_file = f"{out_prefix}_predictions.txt"
    prob_file = f"{out_prefix}_knn_probs.txt"

    test[out_cols].to_csv(prediction_file, sep="\t", index=False)
    test[["FID", "IID"] + [f"prob_{c}" for c in classes]].to_csv(
        prob_file,
        sep="\t",
        index=False,
    )

    # Plot PCA
    plot_df = df.copy()
    plot_df = plot_df.merge(test[["IID", "Final_pred"]], on="IID", how="left")

    train_samples = plot_df[plot_df["POP"] != "MY_SAMPLE"]
    my_samples = plot_df[plot_df["POP"] == "MY_SAMPLE"]

    plt.figure(figsize=(8, 6))

    train_pops = sorted(train_samples["POP"].unique())
    colors = plt.cm.tab10.colors
    color_map = {pop: colors[i % len(colors)] for i, pop in enumerate(train_pops)}

    for pop_name in train_pops:
        sub = train_samples[train_samples["POP"] == pop_name]
        plt.scatter(
            sub["PC1"],
            sub["PC2"],
            s=20,
            alpha=0.6,
            label=pop_name,
            color=color_map[pop_name],
        )

    my_sample_colors = {
        "EUR": "lightcoral",
        "EAS": "gold",
        "AFR": "cyan",
        "SAS": "magenta",
        "AMR": "lime",
        "Uncertain": "gray",
        "Possible_admixed": "brown",
    }

    for pred in sorted(my_samples["Final_pred"].dropna().unique()):
        sub = my_samples[my_samples["Final_pred"] == pred]
        plt.scatter(
            sub["PC1"],
            sub["PC2"],
            s=40,
            alpha=0.85,
            label=f"Study samples: {pred}",
            color=my_sample_colors.get(pred, "black"),
            edgecolor="black",
            linewidth=0.3,
        )

    plt.xlabel("PC1")
    plt.ylabel("PC2")
    plt.title("PCA ancestry inference using 1000G reference")
    plt.legend(loc="best", fontsize=8)
    plt.tight_layout()

    plot_file = f"{out_prefix}_PC1_PC2.png"
    plt.savefig(plot_file, dpi=300)
    plt.close()

    print(f"Prediction file: {prediction_file}")
    print(f"KNN probability file: {prob_file}")
    print(f"PCA plot: {plot_file}")


def main():
    parser = argparse.ArgumentParser(
        description="Infer sample ancestry using PCA projection "
                    "and 1000G reference labels."
    )

    parser.add_argument(
        "--eigenvec",
        default="PCA_results.eigenvec",
        help="PLINK PCA eigenvec file.",
    )

    parser.add_argument(
        "--popfile",
        default="1000G_popinfo.txt",
        help="1000G population information file. "
             "Required columns: IID and POP.",
    )

    parser.add_argument(
        "--out-prefix",
        default="ancestry_result",
        help="Output prefix.",
    )

    parser.add_argument(
        "--n-pc",
        type=int,
        default=10,
        help="Number of PCs used for ancestry inference.",
    )

    parser.add_argument(
        "--k",
        type=int,
        default=5,
        help="Number of neighbors for KNN.",
    )

    parser.add_argument(
        "--prob-threshold",
        type=float,
        default=0.8,
        help="Minimum KNN probability for confident ancestry assignment.",
    )

    parser.add_argument(
        "--dist-ratio-threshold",
        type=float,
        default=1.2,
        help="Second closest / closest centroid distance ratio threshold.",
    )

    args = parser.parse_args()

    infer_ancestry(
        eigenvec_file=args.eigenvec,
        pop_file=args.popfile,
        out_prefix=args.out_prefix,
        n_pc=args.n_pc,
        k_neighbors=args.k,
        prob_threshold=args.prob_threshold,
        dist_ratio_threshold=args.dist_ratio_threshold,
    )


if __name__ == "__main__":
    main()
