# Live integration tests: every source is asked for a few well-known taxa and
# the answers are checked for structure, not for exact content (classifications
# change). They need network access and are included by runtests.jl only when
# the environment variable TAXODIST_LIVE_TESTS is set (for example
# TAXODIST_LIVE_TESTS=1). Restrict them to some sources with
# TAXODIST_LIVE_SOURCES=gbif,worms. They can also be run on their own:
#
#     TAXODIST_LIVE_TESTS=1 julia --project=. test/test_live.jl

using Test
using Taxodist

live_sources() = begin
    selected = get(ENV, "TAXODIST_LIVE_SOURCES", "")
    isempty(selected) ? [s for s in Taxodist._SOURCE_IDS if s != "taxonomicon"] :
        String.(strip.(split(selected, ",")))
end

# One taxon that every source of the family should know.
const LIVE_NAMES = Dict(
    "ott" => "Homo sapiens", "ncbi" => "Homo sapiens", "gbif" => "Homo sapiens",
    "col" => "Homo sapiens", "worms" => "Delphinus delphis", "itis" => "Homo sapiens",
    "inat" => "Homo sapiens", "pbdb" => "Tyrannosaurus", "gtdb" => "Escherichia coli",
    "irmng" => "Tyrannosaurus", "bold" => "Homo sapiens", "wikidata" => "Homo sapiens",
)

const LIVE_PAIRS = Dict(
    "ott" => ["Homo", "Pan"], "ncbi" => ["Homo", "Pan"], "gbif" => ["Homo", "Pan"],
    "col" => ["Homo", "Pan"], "worms" => ["Delphinus", "Orcinus"], "itis" => ["Homo", "Pan"],
    "inat" => ["Homo", "Pan"], "pbdb" => ["Tyrannosaurus", "Triceratops"],
    "gtdb" => ["Escherichia", "Bacillus"], "irmng" => ["Homo", "Pan"],
    "bold" => ["Homo", "Pan"], "wikidata" => ["Homo", "Pan"],
)

@testset "Live: every source resolves a well-known taxon with a coherent lineage" begin
    for source in live_sources()
        @testset "$(source)" begin
            clear_cache()
            name = LIVE_NAMES[source]
            res = taxo_resolve(name; source=source, progress=false, ambiguity="first")
            @test res.status[1] in ("resolved", "ambiguous")
            lineage = res.lineage[1]
            ranks = res.ranks[1]
            @test lineage !== nothing && length(lineage) >= 4
            @test length(ranks) == length(lineage)
            @test length(unique(lineage)) == length(lineage)
            @test startswith(res.id[1], source * ":")
            @test lowercase(last(lineage)) == lowercase(name)
            # The same taxon is found again by its identifier.
            again = taxo_resolve(res.id[1]; source=source, progress=false)
            @test again.lineage[1] == lineage
            @test !isempty(res.source_url)
        end
    end
end

@testset "Live: two taxa of a source are at a finite distance" begin
    for source in live_sources()
        @testset "$(source)" begin
            clear_cache()
            res = taxo_resolve(LIVE_PAIRS[source]; source=source, progress=false, ambiguity="first")
            @test all(status -> status in ("resolved", "ambiguous"), res.status)
            @test isfinite(distance_matrix(res; progress=false)[1, 2])
        end
    end
end

@testset "Live: an invented name is unresolved, not an error, in every source" begin
    for source in live_sources()
        @testset "$(source)" begin
            clear_cache()
            res = taxo_resolve("Fakeosaurus inventus"; source=source, progress=false)
            @test res.status == ["unresolved"]
        end
    end
end
