export aggregate_dataset

"""
    aggregate_dataset(ds::TethysDataset; dim::Symbol, func::Function) -> TethysDataset

Reduce every variable along `dim` and return a dataset with that dimension removed.

`func` must accept the array-positional form `func(data; dims=i)`, so `mean`, `sum`,
`maximum`, and `extrema` all work. A variable that does not span `dim` is returned
unchanged rather than dropped, and the reduction is recorded in `attrs["reduced"]`.
"""
aggregate_dataset(ds::TethysDataset; dim::Symbol, func::Function) =
    aggregate(ds; dim = dim, func = func)


