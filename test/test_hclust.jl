import Clustering

# taxo_cluster() uses a port of the Fortran routines HCLUST and HCASS2 of R's
# stats::hclust(). hclust_r.json holds stats::hclust() results (R 4.6.2) for
# random dissimilarities - taxonomic distances with heavy ties, small
# integers, rounded and continuous values - under all eight methods; merges,
# heights and leaf order must be identical.

@testset "hclust port reproduces R's stats::hclust() exactly" begin
    cases = Taxodist.JSON3.read(read(joinpath(@__DIR__, "fixtures", "hclust_r.json"), String))
    as_vector(x) = x isa AbstractVector ? collect(x) : [x]
    @test length(cases) > 50
    n_checked = 0
    for case in cases
        n = case.n
        dist = Float64.(as_vector(case.dist))
        values = zeros(n, n)
        position = 0
        for j in 1:(n - 1), i in (j + 1):n   # R's dist storage, column by column
            position += 1
            values[i, j] = values[j, i] = dist[position]
        end
        for result in case.results
            hc = Taxodist._hclust(values, String(result.method))
            merges = reduce(vcat, [permutedims(Int.(collect(row))) for row in result.merge])
            @test hc.merges == merges
            @test hc.heights == Float64.(as_vector(result.height))
            @test hc.order == Int.(as_vector(result.order))
            n_checked += 1
        end
    end
    @test n_checked == 8 * length(cases)
end

@testset "taxo_cluster supports all of R's methods" begin
    values = [0 2 6 10 9; 2 0 5 9 8; 6 5 0 4 5; 10 9 4 0 3; 9 8 5 3 0]
    matrix = TaxonomicDistanceMatrix(values, ["a", "b", "c", "d", "e"])
    for (method, linkage) in (
        "ward.D" => :ward_presquared, "single" => :single, "complete" => :complete,
        "average" => :average, "mcquitty" => :mcquitty, "median" => :median,
        "centroid" => :centroid, "ward.D2" => :ward, "ward" => :ward,
        "ward_presquared" => :ward_presquared, "AVERAGE" => :average,
    )
        result = taxo_cluster(matrix; method=method)
        @test result.method === linkage
        @test result.hclust isa Taxodist.Hclust
        @test result.hclust.linkage === linkage
        @test sort(result.hclust.order) == 1:5
        @test size(result.hclust.merges) == (4, 2)
    end
    @test taxo_cluster(matrix; method=:single).method === :single
    @test_throws ArgumentError taxo_cluster(matrix; method="nonsense")
    @test_throws ArgumentError taxo_cluster(matrix; method=1)
    @test_throws ArgumentError Taxodist._hclust(zeros(1, 1), "average")

    # Single linkage on this matrix, checked against R by hand:
    # hclust(as.dist(values), "single") gives merge
    # (-1,-2), (-4,-5), (-3,2), (1,3); heights 2, 3, 4, 5; order 1 2 3 4 5.
    single = taxo_cluster(matrix; method="single").hclust
    @test single.merges == [-1 -2; -4 -5; -3 2; 1 3]
    @test single.heights == [2.0, 3.0, 4.0, 5.0]
    @test single.order == [1, 2, 3, 4, 5]
end

@testset "cutree cuts a dendrogram as R's cutree()" begin
    # The single-linkage tree of the 5x5 matrix above.
    single = Taxodist.Hclust([-1 -2; -4 -5; -3 2; 1 3], [2.0, 3.0, 4.0, 5.0], [1, 2, 3, 4, 5], :single)
    cut(; kwargs...) = Taxodist.cutree(single; kwargs...)
    @test cut(k=5) == [1, 2, 3, 4, 5]
    @test cut(k=4) == [1, 1, 2, 3, 4]
    @test cut(k=3) == [1, 1, 2, 3, 3]
    @test cut(k=2) == [1, 1, 2, 2, 2]
    @test cut(k=1) == [1, 1, 1, 1, 1]
    # By height: merges at a height up to h are applied (R: h = 3 gives k = 3).
    @test cut(h=1.9) == cut(k=5)
    @test cut(h=2) == cut(k=4)
    @test cut(h=3.5) == cut(k=3)
    @test cut(h=3) == cut(k=3)
    @test cut(h=4) == cut(k=2)
    @test cut(h=100) == cut(k=1)
    @test cut(h=2.0f0) == cut(k=4)
    # Groups are numbered in order of first appearance, not by merge order.
    shuffled = Taxodist.Hclust([-2 -3; -1 1; -4 2], [1.0, 2.0, 3.0], [4, 1, 2, 3], :average)
    @test Taxodist.cutree(shuffled; k=3) == [1, 2, 2, 3]
    @test Taxodist.cutree(shuffled; k=2) == [1, 1, 1, 2]
    # Results are integer vectors, also from a clustering of a distance matrix.
    matrix = TaxonomicDistanceMatrix([0 2 6 10 9; 2 0 5 9 8; 6 5 0 4 5; 10 9 4 0 3; 9 8 5 3 0], ["a", "b", "c", "d", "e"])
    hc = taxo_cluster(matrix; method="single").hclust
    @test Taxodist.cutree(hc; k=2) == [1, 1, 2, 2, 2]
    @test Taxodist.cutree(hc; k=2) isa Vector{Int}

    @test_throws ArgumentError cut()
    @test_throws ArgumentError cut(k=2, h=3)
    @test_throws ArgumentError cut(k=0)
    @test_throws ArgumentError cut(k=6)
    # Heights that are not increasing (centroid, median) cannot be cut by height,
    # but can by number of groups, as in R.
    inversion = Taxodist.Hclust([-1 -2; -3 1], [2.0, 1.0], [1, 2, 3], :centroid)
    @test_throws ArgumentError Taxodist.cutree(inversion; h=1.5)
    @test Taxodist.cutree(inversion; k=2) == [1, 1, 2]
end

@testset "The Clustering extension converts and cuts a Taxodist.Hclust" begin
    matrix = TaxonomicDistanceMatrix([0 2 6 10 9; 2 0 5 9 8; 6 5 0 4 5; 10 9 4 0 3; 9 8 5 3 0], ["a", "b", "c", "d", "e"])
    for method in ("single", "average", "ward.D2")
        hc = taxo_cluster(matrix; method=method).hclust
        converted = Clustering.Hclust(hc)
        @test converted isa Clustering.Hclust
        @test converted.merges == hc.merges
        @test converted.heights == hc.heights
        @test converted.order == hc.order
        @test converted.linkage === hc.linkage
        @test convert(Clustering.Hclust, hc) isa Clustering.Hclust
        for k in 1:5
            groups = Clustering.cutree(hc; k=k)
            @test groups == Taxodist.cutree(hc; k=k)
            # Same partition as Clustering.jl's own cut of the converted tree.
            own = Clustering.cutree(converted; k=k)
            @test [a == b for a in groups, b in groups] == [a == b for a in own, b in own]
        end
        @test Clustering.cutree(hc; h=hc.heights[2]) == Taxodist.cutree(hc; h=hc.heights[2])
    end
end