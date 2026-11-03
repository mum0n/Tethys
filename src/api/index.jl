"""
High-level API: spatial/temporal indexing.
"""

export index_dataset

"""
    index_dataset(ds::GeoDataset; spatial::Bool=true, temporal::Bool=true) -> GeoIndex

Build a spatial/temporal index for fast queries. Runs on the generic index in
`Operations.build_index`; backends do not carry their own index.
"""
index_dataset(ds::GeoDataset; spatial::Bool = true, temporal::Bool = true) =
    build_index(ds; spatial = spatial, temporal = temporal)
