"""
High-level API: spatial/temporal indexing.
"""

export index_dataset

"""
    index_dataset(ds::TethysDataset; spatial::Bool=true, temporal::Bool=true) -> TethysIndex

Build a spatial/temporal index for fast queries. Runs on the generic index in
`Operations.build_index`; backends do not carry their own index.
"""
index_dataset(ds::TethysDataset; spatial::Bool = true, temporal::Bool = true) =
    build_index(ds; spatial = spatial, temporal = temporal)
