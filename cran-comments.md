## Package size

The source package is 9.0 MB and the installed size is 11.0 MB, because this version adds a dataset of 7.6 MB. We kindly ask for an exception to the 5 MB limit for data, for these reasons:

1. The dataset is needed to reproduce the results of the paper on the model with covariates that this version implements. With it in the package, readers can build any instance of the paper with one function (`get_eim_pums()`) and without any download.

2. We know of no other R package with data for ecological inference that has both the true cross counts and covariates. The packages we found with true cross counts, such as 'ei.Datasets', 'eiPack' and 'eco', have no covariates. Without the true counts the error of an estimate cannot be measured, and without covariates the new model cannot be tested.

3. We compressed it as much as we could. The individual records (12,371,774 persons and 40 variables of the American Community Survey 2020-2024) take 1,211 MB as a CSV file, and the data in the package takes 7.6 MB. To get there, we:
    - added up the persons of each of the 2462 areas, so the package has no individual records;
    - merged the categories with less than 5% of the persons in the cross counts;
    - left out the cross counts of variables that nearly determine one another, and those that can be computed by adding or subtracting others;
    - stored the two bytes of each count separately, with the columns sorted by size, and used the highest level of xz compression.

The data only changes with a new edition of the survey, so we do not expect to update it often.
