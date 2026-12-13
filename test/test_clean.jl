@testset "taxo_clean_names" begin
    clean(x; kwargs...) = taxo_clean_names(x; kwargs...)

    @testset "authorship, years and parentheses are removed" begin
        out = clean(["Panthera leo (Linnaeus, 1758)", "Quercus robur L.",
                     "Canis lupus Linnaeus, 1758", "Rosa canina ex Smith in Jones",
                     "Acer (Sect. Acer) campestre"])
        @test out.name == ["Panthera leo", "Quercus robur", "Canis lupus",
                           "Rosa canina", "Acer campestre"]
        @test all(out.rank .== "species")
        @test all(out.changed)
        @test occursin("authorship removed", out.note[2])
        @test occursin("parenthesised text removed", out.note[1])
    end

    @testset "open nomenclature and bare genera give the genus" begin
        out = clean(["Carex sp.", "Carex spp.", "Carex sp.1", "Carex indet.", "Carex",
                     "Carex Linnaeus"])
        @test out.name == fill("Carex", 6)
        @test all(out.rank .== "genus")
        @test occursin("open nomenclature", out.note[1])
        @test occursin("genus only", out.note[5])
        @test out.changed == [true, true, true, true, false, true]
        @test out.note[5] == "genus only"
    end

    @testset "qualifiers, hybrid signs, underscores and case are handled" begin
        out = clean(["Rana cf. temporaria", "Rana aff temporaria", "Rana temporaria?",
                     "Mentha x piperita", "Mentha × piperita", "×Triticosecale rimpaui",
                     "homo_sapiens", "  PANTHERA   LEO  "])
        @test out.name == [fill("Rana temporaria", 3); "Mentha piperita"; "Mentha piperita";
                           "Triticosecale rimpaui"; "Homo sapiens"; "Panthera leo"]
        @test occursin("qualifier removed", out.note[1])
        @test occursin("hybrid sign removed", out.note[4])
        @test occursin("underscores replaced", out.note[7])
        @test occursin("case fixed", out.note[7])
    end

    @testset "infraspecific parts follow the level" begin
        x = ["Salix alba var. vitellina", "Homo sapiens sapiens", "Salix alba subsp. alba (L.) Jones"]
        @test clean(x).name == ["Salix alba", "Homo sapiens", "Salix alba"]
        @test occursin("infraspecific part dropped", clean(x).note[1])
        out = clean(x; level="infraspecific")
        @test out.name == ["Salix alba vitellina", "Homo sapiens sapiens", "Salix alba alba"]
        @test all(out.rank .== "infraspecific")
        @test clean("Salix alba"; level="infraspecific").rank == ["species"]
        genus = clean(["Salix alba", "Salix sp."]; level="genus")
        @test genus.name == ["Salix", "Salix"]
        @test occursin("reduced to the genus", genus.note[1])
    end

    @testset "empty and unusable names give missing" begin
        out = clean([missing, "", "   ", "123", "()", "x", "cf."])
        @test all(ismissing, out.name)
        @test out.note[1:6] == ["empty", "empty", "empty", "no genus", "no genus", "no genus"]
        @test out.note[7] == "qualifier removed; no genus"
        @test !out.changed[1]
        @test isequal(out.rank[1], missing)
        @test isempty(clean(String[]).name)
        @test_throws ArgumentError clean(1)
        @test_throws ArgumentError clean([1, 2])
        err = try; clean("a"; level="family"); catch e; e; end
        @test err isa ArgumentError
        @test occursin("should be one of", err.msg)
        @test occursin("character vector", try; clean(1); catch e; e.msg; end)
    end

    @testset "trailing commas and a leading hybrid sign are handled" begin
        out = clean(["Canis lupus, Linnaeus 1758", "× Festulolium", "×Festulolium"])
        @test out.name == ["Canis lupus", "Festulolium", "Festulolium"]
        @test out.note[2:3] == fill("hybrid sign removed; genus only", 2)
        @test clean("; ,").note == ["empty"]
    end

    @testset "odd spaces, leading brackets and lone markers are handled" begin
        out = clean(["Aus bus", "Aus bus L.", " ", "Aus bus", "(Aus) bus",
                     "[Aus] bus", "x", "sp.", "Aus X bus", "Aus bus X cus"])
        @test isequal(out.name, ["Aus bus", "Aus bus", missing, "Aus bus", missing, missing,
                                 missing, missing, "Aus bus", "Aus bus"])
        @test out.note[3] == "empty"
        @test out.note[5] == "no genus"
        @test occursin("hybrid sign removed", out.note[9])
    end

    @testset "markup, abbreviated genera, capitalised epithets and a leading x are handled" begin
        out = clean(["*Homo sapiens*", "H. sapiens", "H sapiens", "Homo Sapiens",
                     "x Festulolium", "X Festulolium"])
        # A capitalised second word is read as authorship ("Carex Linnaeus").
        @test isequal(out.name, ["Homo sapiens", missing, missing, "Homo",
                                 "Festulolium", "Festulolium"])
        @test out.note[1] == "markup removed"
        @test out.note[2] == "abbreviated genus"
        @test occursin("authorship removed", out.note[4])
        @test occursin("hybrid sign removed", out.note[5])
        @test out.rank[1] == "species"
    end

    @testset "a clean name is returned unchanged" begin
        out = clean(["Homo sapiens", "Pan"])
        @test !any(out.changed)
        @test out.note == ["", "genus only"]
    end
end
