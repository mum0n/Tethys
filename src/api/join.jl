"""
High-level API: joining datasets.
"""

export join_datasets, merge_datasets

"""
    join_datasets(datasets::Vector{TethysDataset}; on::Vector{Symbol}, how::Symbol=:inner) -> TethysDataset

Join multiple datasets along shared dimensions.

# Arguments
- `datasets`: Datasets to join
- `on`: Dimension names to join on (e.g., `[:time]`, `[:lon, :lat]`)
- `how`: Join type - `:inner` (intersection), `:outer` (union), `:left`, `:right`

# Returns
Joined `TethysDataset`.

# Examples
```julia
ds_joined = join_datasets([ds1, ds2], on=[:time])
ds_joined = join_datasets([ds1, ds2], on=[:lon, :lat], how=:outer)
```
"""
function join_datasets(datasets::Vector{TethysDataset}; on::Vector{Symbol}, how::Symbol=:inner)
    return Operations.join_datasets(datasets; on=on, how=how)
end


# Convenience: merge variables from multiple datasets with same grid
"""
    merge_datasets(datasets::Vector{TethysDataset}) -> TethysDataset

Merge variables from datasets that share the same coordinate grid.
"""
function merge_datasets(datasets::Vector{TethysDataset})
    length(datasets) >= 2 || error("Need at least 2 datasets to merge")
    
    # Check they have compatible coordinates
    ref = datasets[1]
    for ds in datasets[2:end]
        for (dim, d) in ref.dims
            haskey(ds.dims, dim) || error("Dataset missing dimension: $dim")
            ds.dims[dim].size == d.size || error("Dimension $dim size mismatch")
        end
    end
    
    # Merge variables (rename only on collision)
    vars = Dict{String, TethysArray}()
    for (i, ds) in enumerate(datasets)
        for (name, ga) in ds.variables
            target_name = haskey(vars, name) ? "$(name)_ds$i" : name
            vars[target_name] = ga
        end
    end
    
    return TethysDataset(vars, ref.coords, ref.dims, ref.crs, ref.attrs, ref.backend, join([ds.source for ds in datasets], "+"))
end