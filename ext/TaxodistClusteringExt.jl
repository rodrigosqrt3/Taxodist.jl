module TaxodistClusteringExt

# Loaded automatically when both Taxodist and Clustering are loaded. It lets
# the result of `taxo_cluster` (a `Taxodist.Hclust`) be used with
# Clustering.jl without Clustering.jl being a dependency of Taxodist.

using Taxodist
using Clustering

"""
    Clustering.Hclust(h::Taxodist.Hclust)

The same dendrogram as a `Clustering.Hclust`.
"""
Clustering.Hclust(hclust::Taxodist.Hclust) =
    Clustering.Hclust(hclust.merges, hclust.heights, hclust.order, hclust.linkage)

Base.convert(::Type{Clustering.Hclust}, hclust::Taxodist.Hclust) = Clustering.Hclust(hclust)

# Same groups as `Taxodist.cutree`, which follows R's `cutree()`.
Clustering.cutree(hclust::Taxodist.Hclust; k=nothing, h=nothing) =
    Taxodist.cutree(hclust; k=k, h=h)

end
