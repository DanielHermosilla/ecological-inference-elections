## Package size

The source package is 9.0 MB and the installed size is 11.0 MB, because this version adds a dataset of 7.6 MB. We kindly ask for an exception to the 5 MB limit for data, for these reasons:

1. The dataset is needed to reproduce the results of the paper on the model with covariates that this version implements. With it in the package, readers can build any instance of the paper with one function (`get_eim_pums()`) and without any download. It would be **really convenient** to cite the library on our upcoming paper, shipping with the dataset.

2. We know of no other R package with data for ecological inference that has both the true cross counts and covariates. The package we found with true cross counts, 'ei.Datasets', have no covariates. Without the cross counts and covariates, it is not possible to benchmark any method in a reliable and replicable way. As of our knowledge, all of the covariate methods do not share their dataset, or uses data that does not have the ground truth available. Hence, we could establish a common dataset for the community that would guarantee open access to every user. 

3. We compressed it as much as we could. The individual records (12,371,774 persons and 40 variables of the American Community Survey 2020-2024) take 1,211 MB as a CSV file, and the data in the package takes 7.6 MB. To get there, we:
    - added up the persons of each of the 2462 areas, so the package has no individual records;
    - merged the categories with less than 5% of the persons in the cross counts;
    - left out the cross counts of variables that nearly determine one another, and those that can be computed by adding or subtracting others;
    - stored the two bytes of each count separately, with the columns sorted by size, and used the highest level of xz compression.

We believe that our preprocessing is good enough, having the data as compressed as posible (~99.4% reduction), without trading interpretability. 
