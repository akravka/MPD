from torch.cuda import is_available as gpu_available
from imblearn.under_sampling import RandomUnderSampler

if gpu_available():
    from imblearn.under_sampling import RandomUnderSampler, ClusterCentroids, NearMiss, TomekLinks, EditedNearestNeighbours, RepeatedEditedNearestNeighbours, AllKNN, CondensedNearestNeighbour, OneSidedSelection, NeighbourhoodCleaningRule
    from imblearn.over_sampling import SMOTE
    from imblearn.combine import SMOTEENN
    from cuml.neighbors import NearestNeighbors, KNeighborsClassifier
    from cuml import KMeans

import polars as pl
import numpy as np

sampling_options = ["random_undersampler"]#, "cluster_centroids", "near_miss_1", "edited_nearest_neighbours", "aknn", "oss"]

def Sample(dataset, sampling_type):

    if sampling_type == "random_undersampler": sampler = RandomUnderSampler(random_state = 42)
    elif sampling_type == "cluster_centroids": sampler = ClusterCentroids(estimator = KMeans())
    elif sampling_type == "near_miss_1": sampler = NearMiss(version = 1, n_neighbors = NearestNeighbors(n_neighbors=500))
    elif sampling_type == "near_miss_2": sampler = NearMiss(version = 2)
    elif sampling_type == "near_miss_3": sampler = NearMiss(version = 3)
    elif sampling_type == "tomek_links": sampler = TomekLinks()
    elif sampling_type == "edited_nearest_neighbours": sampler = EditedNearestNeighbours(n_neighbors = NearestNeighbors(n_neighbors=3))
    elif sampling_type == "repeated_edited_nearest_neighbours": sampler = RepeatedEditedNearestNeighbours(n_neighbors = NearestNeighbors(n_neighbors=3))
    elif sampling_type == "aknn": 
        nn = NearestNeighbors(n_neighbors=3)
        sampler = AllKNN(n_neighbors = nn)
    elif sampling_type == "cnn": 
        knn = KNeighborsClassifier(n_neighbors = 1)
        nn = NearestNeighbors(n_neighbors=3)
        sampler = CondensedNearestNeighbour(n_neighbors = nn, random_state = 42)
        sampler.estimator_ = knn
    elif sampling_type == "oss":
        knn = KNeighborsClassifier(n_neighbors = 1)
        sampler = OneSidedSelection(n_neighbors = knn, random_state = 42)
        sampler.estimator_ = knn
    elif sampling_type == "ncr": 
        nn = NearestNeighbors(n_neighbors=3)
        sampler = NeighbourhoodCleaningRule(n_neighbors = nn)
    elif sampling_type == "smote":
        nn = NearestNeighbors(n_neighbors=5)
        sampler = SMOTE(k_neighbors = nn)
    elif sampling_type == "smoteen":
        nn1 = NearestNeighbors(n_neighbors=3)
        enn = EditedNearestNeighbours(n_neighbors = nn1)
        nn2 = NearestNeighbors(n_neighbors=5)
        smote = SMOTE(k_neighbors = nn2)
        sampler = SMOTEENN(enn = enn, smote = smote)

    #print(dataset.select(pl.exclude("X_cat")).to_pandas())
    #print(dataset.select("X_cat").to_pandas())

    sampled_dataset, _ = sampler.fit_resample(dataset.select(pl.exclude("X_cat")).to_pandas(), dataset.select("X_cat").to_pandas())

    return pl.DataFrame(sampled_dataset)


def Sample_Dataset_Chunks(init_dataset, no_chunks, sampling_type, cutoff, bin_size):

    dataset = init_dataset.with_row_count()

    cut_dataset = dataset.filter(pl.col("XMUADDI") <= cutoff).with_columns(pl.Series(np.digitize(dataset.filter(pl.col("XMUADDI") <= cutoff).get_column("XMUADDI").to_numpy(), bins = np.arange(0, cutoff + bin_size, bin_size))).alias("X_cat"))

    categories, counts = np.unique(np.digitize(cut_dataset.filter(pl.col("XMUADDI") <= cutoff).get_column("XMUADDI").to_numpy(), bins = np.arange(0, cutoff + bin_size, bin_size)), return_counts = True)


    for category, count in zip(categories, counts):

        if count < 6: cut_dataset = cut_dataset.filter(pl.col("X_cat") != category)


    for i in range(no_chunks):

        split_dataset = cut_dataset.filter((pl.col("row_nr") >= i*int(cut_dataset.height/no_chunks)) & (pl.col("row_nr") < (i+1)*int(cut_dataset.height/no_chunks)))

        split_dataset = Sample(split_dataset, sampling_type)

        if i == 0: sampled_cut_dataset = split_dataset
        else: sampled_cut_dataset = pl.concat([sampled_cut_dataset, split_dataset])

    sampled_full_dataset = pl.concat([sampled_cut_dataset, dataset.filter(pl.col("XMUADDI") > cutoff)])

    #print({"Before": init_dataset.height, "After": sampled_full_dataset.height})

    return sampled_full_dataset


