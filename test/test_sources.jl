# Open Tree Taxonomy and NCBI Taxonomy sources. Requests are answered from
# real responses stored in fixtures/sources, shared with R and Python (see
# tools/record_source_fixtures.R in the R package); a request without a
# stored response behaves as a failed request (a network error).

using Taxodist: JSON3, HTTP
using Taxodist.Random: Xoshiro
using Taxodist.DataFrames: nrow

const SOURCE_FIXTURES = joinpath(@__DIR__, "fixtures", "sources")

source_response(text::AbstractString; status=200) = (status=status, body=Vector{UInt8}(codeunits(text)))

function source_fixture_response(file)
    path = joinpath(SOURCE_FIXTURES, file)
    isfile(path) || throw(Base.IOError("no stored response for $(file)", 0))
    text = read(path, String)
    # An empty file stands for 204 (no content), the answer of WoRMS to an
    # unknown name.
    isempty(strip(text)) && return source_response(""; status=204)
    return source_response(text)
end

fixture_slug(text) = replace(lowercase(HTTP.URIs.unescapeuri(text)), r"[^a-z0-9]+" => "_")
fixture_last(url, pattern) = match(pattern, url).captures[1]

# Fixture of a request to the GBIF, Catalogue of Life, or WoRMS APIs.
function rest_fixture_http(url)
    file = if occursin("api.gbif.org", url)
        if occursin("/species/match?", url)
            "gbif_match_$(fixture_slug(url_parameter(url, "name"))).json"
        elseif occursin("/dataset/", url)
            "gbif_dataset.json"
        elseif occursin(r"/parents$", url)
            "gbif_parents_$(fixture_last(url, r"/species/([0-9]+)/parents$")).json"
        elseif occursin(r"/species\?", url)
            "gbif_species_$(fixture_slug(url_parameter(url, "name"))).json"
        else
            "gbif_info_$(fixture_last(url, r"/species/([0-9]+)$")).json"
        end
    elseif occursin("api.checklistbank.org", url)
        if occursin("/dataset?", url)
            occursin(r"[?&]q=", url) ? "col_datasets_$(fixture_slug(url_parameter(url, "q"))).json" :
            "col_datasets_largest.json"
        elseif occursin("/nameusage/search", url)
            "col_search_$(fixture_slug(url_parameter(url, "q"))).json"
        elseif occursin(r"/classification$", url)
            "col_classification_$(fixture_last(url, r"/taxon/([A-Za-z0-9]+)/classification$")).json"
        elseif occursin("/taxon/", url)
            "col_taxon_$(fixture_last(url, r"/taxon/([A-Za-z0-9]+)$")).json"
        else
            "col_dataset.json"
        end
    elseif occursin("irmng.org", url)
        if occursin("AphiaRecordsByMatchNames", url)
            "irmng_matchnames_$(fixture_slug(url_parameter(url, "scientificnames%5B%5D"))).json"
        elseif occursin("AphiaRecordsByName", url)
            "irmng_records_$(fixture_slug(fixture_last(url, r"/AphiaRecordsByName/([^?]*)\?"))).json"
        else
            "irmng_class_$(fixture_last(url, r"/AphiaClassificationByIRMNG_ID/([0-9]+)$")).json"
        end
    elseif occursin("boldsystems.org", url)
        if occursin("/TaxonSearch?", url)
            "bold_search_$(fixture_slug(url_parameter(url, "taxName"))).json"
        else
            "bold_tree_$(url_parameter(url, "taxId")).json"
        end
    elseif occursin("query.wikidata.org", url)
        query = url_parameter(url, "query")
        if occursin("wdt:P171*", query)
            "wikidata_lineage_$(fixture_last(query, r"wd:(Q[0-9]+) ")).json"
        else
            "wikidata_search_$(fixture_slug(fixture_last(query, r"wdt:P225 \"([^\"]*)\""))).json"
        end
    elseif occursin("AphiaRecordsByMatchNames", url)
        "worms_matchnames_$(fixture_slug(url_parameter(url, "scientificnames%5B%5D"))).json"
    elseif occursin("AphiaRecordsByName", url)
        "worms_records_$(fixture_slug(fixture_last(url, r"/AphiaRecordsByName/([^?]*)\?"))).json"
    elseif occursin("services.itis.gov", url)
        query = url_parameter(url, "q")
        if startswith(query, "tsn:")
            "itis_tsn_$(query[5:end]).json"
        else
            "itis_search_$(fixture_slug(match(r"^nameWOInd:\"(.*)\"$", query).captures[1])).json"
        end
    elseif occursin("api.inaturalist.org", url)
        if occursin("/taxa/autocomplete", url)
            "inat_search_$(fixture_slug(url_parameter(url, "q"))).json"
        else
            "inat_taxon_$(fixture_last(url, r"/taxa/([0-9]+)$")).json"
        end
    elseif occursin("gtdb-api.ecogenomic.org", url)
        # GTDB answers an unknown taxon with 404 and a {"detail": ...} body.
        file = "gtdb_partial_$(fixture_slug(fixture_last(url, r"/taxonomy/partial/(.*)$"))).json"
        response = source_fixture_response(file)
        return startswith(String(copy(response.body)), "{\"detail\"") ?
               source_response(String(response.body); status=404) : response
    elseif occursin("paleobiodb.org", url)
        if occursin("rel=all_parents", url)
            "pbdb_parents_$(replace(url_parameter(url, "id"), "txn:" => "")).json"
        else
            "pbdb_name_$(fixture_slug(url_parameter(url, "name"))).json"
        end
    else
        "worms_class_$(fixture_last(url, r"/AphiaClassificationByAphiaID/([0-9]+)$")).json"
    end
    return source_fixture_response(file)
end

function url_parameter(url, name)
    found = match(Regex("[?&]$(name)=([^&]*)"), url)
    return HTTP.URIs.unescapeuri(found.captures[1])
end

function fixture_http(method, url, headers, body; kwargs...)
    occursin(r"api\.gbif\.org|api\.checklistbank\.org|marinespecies\.org|services\.itis\.gov|api\.inaturalist\.org|paleobiodb\.org|gtdb-api\.ecogenomic\.org|irmng\.org|boldsystems\.org|query\.wikidata\.org", url) &&
        return rest_fixture_http(url)
    endswith(url, "/taxonomy/about") && return source_fixture_response("ott_about.json")
    if endswith(url, "/tnrs/match_names")
        return source_fixture_response(
            JSON3.read(body)[:do_approximate_matching] === true ?
            "ott_match_names_approx.json" : "ott_match_names.json",
        )
    end
    if endswith(url, "/taxonomy/taxon_info")
        return source_fixture_response("ott_taxon_info_$(JSON3.read(body)[:ott_id]).json")
    end
    if occursin("esearch.fcgi", url)
        term = url_parameter(url, "term")
        name = lowercase(match(r"^\"(.*)\"\[", term).captures[1])
        field = occursin("[Scientific Name]", term) ? "scientific" : "all"
        return source_fixture_response(
            "ncbi_esearch_$(replace(name, r"[^a-z0-9]+" => "_"))_$(field).json",
        )
    end
    if occursin("efetch.fcgi", url)
        taxa = map(split(url_parameter(url, "id"), ",")) do id
            path = joinpath(SOURCE_FIXTURES, "ncbi_taxon_$(id).xml")
            isfile(path) || return ""
            return match(r"(?s)<Taxon>.*</Taxon>", read(path, String)).match
        end
        return source_response("<TaxaSet>" * join(taxa) * "</TaxaSet>")
    end
    throw(Base.IOError("no stored response for $(url)", 0))
end

failing_http(method, url, headers, body; kwargs...) = throw(Base.IOError("offline", 0))

# Answers source requests with `request` while running `f`, starting from an
# empty cache.
function with_sources(f, request=fixture_http)
    original = Taxodist._http_request[]
    original_sleep = Taxodist._throttle_sleep[]
    clear_cache()
    try
        Taxodist._http_request[] = request
        # NCBI requests are always spaced (0.4 s); skip the pauses.
        Taxodist._throttle_sleep[] = seconds -> nothing
        return f()
    finally
        Taxodist._http_request[] = original
        Taxodist._throttle_sleep[] = original_sleep
        clear_cache()
    end
end

function capture_stderr(f)
    path, io = mktemp()
    try
        redirect_stderr(f, io)
        close(io)
        return read(path, String)
    finally
        isopen(io) && close(io)
        rm(path; force=true)
    end
end

function capture_stdout(f)
    path, io = mktemp()
    try
        redirect_stdout(f, io)
        close(io)
        return read(path, String)
    finally
        isopen(io) && close(io)
        rm(path; force=true)
    end
end
const SOURCE_NAMES = [
    "Homo", "Pan", "Mus", "Drosophila", "Nereis", "Quercus",
    "Fakeosaurus", "human", "Homo sapiens",
]
const SOURCE_IDS = Dict(
    "ott" => ["ott:770309", "417957"], "ncbi" => ["ncbi:9606", "9598"],
    "gbif" => ["gbif:2436435", "2436437"], "col" => ["col:636X2", "col:6D2G"],
    "worms" => ["worms:1455976", "137094"],
    "itis" => ["itis:180092", "180091"], "inat" => ["inat:43584", "43583"],
    "pbdb" => ["pbdb:38613", "40901"],
    "gtdb" => ["gtdb:g__Escherichia", "gtdb:s__Escherichia coli"],
    "irmng" => ["irmng:1206683", "1035772"], "bold" => ["bold:4523", "12439"],
    "wikidata" => ["wikidata:Q35255", "wikidata:Q15978631", "wikidata:Q5"],
)
const SOURCE_EXTRA = Dict(
    "itis" => ["Felis concolor"], "inat" => ["Felis concolor coryi"], "pbdb" => ["Anatotitan"],
    "irmng" => ["Anatotitan"],
)
# Names used instead of SOURCE_NAMES and SOURCE_EXTRA: GTDB has only Bacteria and Archaea.
const SOURCE_ONLY = Dict("gtdb" => ["Escherichia", "escherichia coli", "Bacillus", "Methanobrevibacter",
                                    "Pseudomonadota", "Fakeosaurus"])

json_or_nothing(value) = value === nothing ? nothing : value

@testset "Resolutions reproduce the recorded expectations (shared fixture)" begin
    expected = JSON3.read(read(joinpath(SOURCE_FIXTURES, "expected_resolutions.json"), String))
    @test sort(String.(collect(keys(expected)))) == sort(vcat(
        ["ott", "ncbi", "gbif", "col", "worms", "itis", "inat", "pbdb", "gtdb", "irmng", "bold", "wikidata"],
        ["ott_within_metazoa", "ncbi_within_metazoa", "gbif_within_animalia",
         "col_within_animalia", "worms_within_animalia", "itis_within_animalia",
         "inat_within_animalia", "pbdb_within_animalia", "gtdb_within_bacteria",
         "irmng_within_animalia", "bold_within_animalia", "wikidata_within_animalia"],
    ))
    for (raw_key, exp) in pairs(expected)
        key = String(raw_key)
        source = replace(key, r"_within_[a-z]+$" => "")
        within = occursin("within", key) ? uppercasefirst(replace(key, r"^.*_within_" => "")) : nothing
        with_sources() do
            res = taxo_resolve(
                vcat(
                    get(SOURCE_ONLY, source, vcat(SOURCE_NAMES, get(SOURCE_EXTRA, source, String[]))),
                    SOURCE_IDS[source],
                );
                source=source, progress=false, ambiguity="first", within=within,
            )
            @test res.source == exp[:source]
            @test res.source_url == exp[:source_url]
            @test length(res) == length(exp[:records])
            for (i, rec) in enumerate(exp[:records])
                @testset "$(key) $(rec[:input])" begin
                    @test res.input[i] == rec[:input]
                    @test res.status[i] == rec[:status]
                    @test res.id[i] == json_or_nothing(rec[:id])
                    @test res.resolved_name[i] == json_or_nothing(rec[:resolved_name])
                    @test res.n_candidates[i] == rec[:n_candidates]
                    @test res.lineage_depth[i] == json_or_nothing(rec[:lineage_depth])
                    if rec[:lineage] === nothing
                        @test res.lineage[i] === nothing
                        @test res.ranks[i] === nothing
                    else
                        @test res.lineage[i] == String.(rec[:lineage])
                        @test isequal(
                            res.ranks[i],
                            [rank === nothing ? missing : rank for rank in rec[:ranks]],
                        )
                    end
                    @test res.candidates[i].id == String[candidate[:id] for candidate in rec[:candidates]]
                    @test res.candidates[i].name == String[candidate[:name] for candidate in rec[:candidates]]
                end
            end
        end
    end
end

@testset "External sources resolve the expected taxa" begin
    with_sources() do
        ott = taxo_resolve(["Homo", "Nereis", "Fakeosaurus"]; source="ott", progress=false)
        @test isequal(ott.id, ["ott:770309", "ott:305738", nothing])
        @test ott.status == ["resolved", "resolved", "unresolved"]
        @test ott.lineage[1][(end - 2):end] == ["Hominidae", "Homininae", "Homo"]
        @test ott.lineage[1][1] == "life"
        @test last(ott.ranks[1]) == "Genus"
        @test startswith(ott.source, "Open Tree Taxonomy 3.7")

        ncbi = @test_logs (:warn, r"Drosophila \(2 candidates\)") taxo_resolve(
            ["Mus", "Drosophila", "human"]; source=:ncbi, progress=false,
        )
        # The nominotypical subgenus Mus (Mus) is not counted as a homonym.
        @test ncbi.id[1] == "ncbi:10088"
        @test ncbi.status[1] == "resolved"
        # Drosophila is a true homonym (a fly and a fungus); the fly has the lower ID.
        @test ncbi.id[2] == "ncbi:7215"
        @test ncbi.status[2] == "ambiguous"
        # A common name is matched through "All Names".
        @test ncbi.resolved_name[3] == "Homo sapiens"
        @test ncbi.lineage[1][1] == "cellular organisms"
        @test ncbi.source == "NCBI Taxonomy"
        @test ncbi.source_url == "https://www.ncbi.nlm.nih.gov/taxonomy"

        # A single name, and identifiers with or without the prefix.
        @test taxo_resolve("Pan"; source="ott", progress=false).id == ["ott:417957"]
        ids = taxo_resolve(["9598", "ncbi:9606"]; source="ncbi", progress=false)
        @test ids.id == ["ncbi:9598", "ncbi:9606"]
        @test ids.resolved_name == ["Pan troglodytes", "Homo sapiens"]
        # An identifier too large to be an OTT id cannot be retrieved.
        @test taxo_resolve(["123456789012345678901234567890"]; source="ott", progress=false).status ==
              ["retrieval_error"]
        output = capture_stderr(() -> taxo_resolve(["Homo"]; source="ott"))
        @test occursin("Resolving taxa [1/1]: Homo", output)
    end
end

@testset "Resolutions from other sources feed every matrix function" begin
    with_sources() do
        res = taxo_resolve(["Homo", "Pan", "Mus", "Quercus"]; source="ott", progress=false)
        d = distance_matrix(res; progress=false)
        @test d isa TaxonomicDistanceMatrix
        @test d["Homo", "Pan"] < d["Homo", "Mus"] < d["Homo", "Quercus"]
        @test taxo_tree(res; progress=false) isa TaxodistTree

        bundle = taxo_bundle(res; progress=false)
        @test startswith(bundle.source["name"], "Open Tree Taxonomy")
        mktempdir() do directory
            file = joinpath(directory, "bundle.json")
            write_taxodist_bundle(bundle, file)
            back = read_taxodist_bundle(file)
            @test back.source["name"] == bundle.source["name"]
            @test back.resolution.id == res.id
            @test back.matrix.values == d.values
        end

        bundle2 = taxo_bundle(["Homo", "Pan"]; source="ncbi", progress=false)
        @test bundle2.source["name"] == "NCBI Taxonomy"
        @test bundle2.resolution.id == ["ncbi:9605", "ncbi:9596"]
    end
end

@testset "Failed requests are retrieval errors" begin
    with_sources(failing_http) do
        ott = taxo_resolve(["Homo", "770309"]; source="ott", progress=false)
        @test ott.status == ["retrieval_error", "retrieval_error"]
        @test ott.source == "Open Tree Taxonomy"
        @test ott.source_url == "https://tree.opentreeoflife.org/about/taxonomy-version"
        ncbi = taxo_resolve("Homo"; source="ncbi", progress=false)
        @test ncbi.status == ["retrieval_error"]
    end
end

@testset "A candidate whose lineage cannot be retrieved is a retrieval error" begin
    function no_lineages(method, url, headers, body; kwargs...)
        occursin("taxon_info", url) && return source_response(""; status=500)
        return fixture_http(method, url, headers, body)
    end
    with_sources(no_lineages) do
        res = taxo_resolve("Homo"; source="ott", progress=false)
        @test res.status == ["retrieval_error"]
        @test res.candidates[1].id == ["ott:770309"]
        @test res.n_candidates == [1]
        inside = taxo_resolve("Homo"; source="ott", progress=false, within="Metazoa")
        @test inside.status == ["retrieval_error"]
        @test inside.candidates[1].id == ["ott:770309"]
    end
end

@testset "within restricts candidates of external sources" begin
    with_sources() do
        plants = taxo_resolve(["Homo", "Quercus"]; source="ott", progress=false, within="Chloroplastida")
        @test plants.status == ["unresolved", "resolved"]
        @test plants.n_candidates == [0, 1]
    end
end

@testset "taxo_sources describes every source" begin
    sources = taxo_sources()
    @test sources.id == ["taxonomicon", "ott", "ncbi", "gbif", "col", "worms", "itis", "inat", "pbdb", "gtdb",
                         "irmng", "bold", "wikidata"]
    @test all(!isempty, sources.citation)
    @test names(sources) == ["id", "name", "url", "id_prefix", "ranks", "licence", "citation"]
    @test sources.id_prefix == ["", "ott:", "ncbi:", "gbif:", "col:", "worms:", "itis:", "inat:", "pbdb:", "gtdb:",
                                "irmng:", "bold:", "wikidata:"]
    @test sources.ranks[11:13] == ["ranked taxa only", "ranked taxa only", "ranked and unranked clades"]
    @test sources.licence[11:13] == ["CC BY 4.0",
                                     "See the BOLD data use policy; cite the database and the date of retrieval",
                                     "CC0"]
    @test sources.name[7:10] == ["Integrated Taxonomic Information System (ITIS)", "iNaturalist Taxonomy",
                                 "The Paleobiology Database", "Genome Taxonomy Database (GTDB)"]
    @test sources.ranks[7:10] == ["ranked taxa only", "ranked taxa only", "ranked and unranked clades",
                                  "ranked taxa only"]
    @test sources.licence[10] == "CC BY-SA 4.0"
    # The names equal those recorded in resolutions.
    for source in ("itis", "inat", "pbdb", "gtdb", "irmng", "bold", "wikidata")
        metadata = Taxodist._source_metadata(source)
        row = findfirst(==(source), sources.id)
        @test metadata.name == sources.name[row]
        @test metadata.url == sources.url[row]
    end
end

@testset "Sources are validated" begin
    @test_throws r"Unknown taxonomic source \"nonsense\"" taxo_resolve("Homo"; source="nonsense")
    @test_throws r"single string" taxo_resolve("Homo"; source=["ott", "ncbi"])
    @test_throws r"single string" taxo_resolve("Homo"; source=missing)
    @test_throws r"Unknown taxonomic source" taxo_bundle(["Homo"]; source="nonsense")
end

@testset "Source ranks follow the Taxonomicon convention" begin
    ranks = [
        Taxodist._normalize_source_rank(rank) for rank in
        ["genus", "no rank", "clade", "cellular root", "", nothing, missing, "Superfamily",
         "no rank - terminal", " acellular root ", "UNRANKED", "unranked"]
    ]
    @test isequal(ranks, ["Genus", missing, "Clade", missing, missing, missing, missing,
                          "Superfamily", missing, missing, missing, missing])
end

@testset "Nested candidates of the same name are not homonyms" begin
    outer = Taxodist._outermost_candidates
    @test outer(Any[["a", "Mus"], ["a", "Mus", "Mus (Mus)"], ["b", "Mus"], nothing]) ==
          [true, false, true, true]
    @test outer(Any[["a", "x"]]) == [true]
end

@testset "The Taxonomicon ignores nominotypical subgenera" begin
    original = Taxodist._http_get[]
    clear_cache()
    search = """
    <table>
      <tr><td>Mus (Mus)</td><td><a class='Valid' href='TaxonTree.aspx?id=2'>t</a></td></tr>
      <tr><td>Mus</td><td><a class='Valid' href='TaxonTree.aspx?id=1'>t</a></td></tr>
    </table>
    """
    try
        Taxodist._http_get[] = (url, headers; kwargs...) -> source_response(search)
        Taxodist._taxodist_cache["lin_1"] = ["Biota", "Rodentia", "Mus"]
        Taxodist._taxodist_cache["lin_2"] = ["Biota", "Rodentia", "Mus", "Mus (Mus)"]
        res = @test_logs taxo_resolve("Mus"; progress=false)
        @test res.status == ["resolved"]
        @test res.id == ["1"]
        @test res.n_candidates == [1]
        @test res.source == "The Taxonomicon"
        @test (@test_logs get_taxonomicon_id("Mus")) == "1"
    finally
        Taxodist._http_get[] = original
        clear_cache()
    end
end

@testset "The NCBI request rate depends on the API key" begin
    original_key = Taxodist.NCBI_API_KEY[]
    original_interval = Taxodist.MIN_INTERVAL[]
    try
        Taxodist.MIN_INTERVAL[] = 0.0
        Taxodist.NCBI_API_KEY[] = ""
        @test Taxodist._source_interval("ncbi") == 0.4
        Taxodist.NCBI_API_KEY[] = "abc"
        @test Taxodist._source_interval("ncbi") == 0.12
        @test occursin("api_key=abc", Taxodist._ncbi_url("esearch.fcgi", ["db" => "taxonomy"]))
        @test Taxodist._source_interval("ott") == 0
        Taxodist.MIN_INTERVAL[] = 0.5
        @test Taxodist._source_interval("ncbi") == 0.5
        Taxodist.MIN_INTERVAL[] = NaN
        @test Taxodist._source_interval("ott") == 0
        Taxodist.NCBI_API_KEY[] = missing
        @test Taxodist._ncbi_api_key() == ""
        Taxodist.NCBI_API_KEY[] = nothing
        withenv("NCBI_API_KEY" => "fromenv") do
            @test Taxodist._ncbi_api_key() == "fromenv"
        end
        withenv("NCBI_API_KEY" => nothing) do
            @test Taxodist._ncbi_api_key() == ""
            url = Taxodist._ncbi_url("esearch.fcgi", ["term" => "\"Homo sapiens\"[All Names]"])
            @test url == "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?" *
                         "term=%22Homo%20sapiens%22%5BAll%20Names%5D&tool=taxodist"
        end
    finally
        Taxodist.NCBI_API_KEY[] = original_key
        Taxodist.MIN_INTERVAL[] = original_interval
    end
end

@testset "Requests to each source are throttled independently" begin
    original_sleep = Taxodist._throttle_sleep[]
    waits = Float64[]
    try
        Taxodist._throttle_sleep[] = seconds -> push!(waits, seconds)
        empty!(Taxodist._last_requests)
        Taxodist._throttle("ncbi", 10.0)
        Taxodist._throttle("ott", 10.0)
        @test isempty(waits)
        Taxodist._throttle("ncbi", 10.0)
        @test length(waits) == 1 && 9 < waits[1] <= 10
        Taxodist._throttle("ott", 0.0)
        Taxodist._throttle("ott", NaN)
        @test length(waits) == 1
    finally
        Taxodist._throttle_sleep[] = original_sleep
        empty!(Taxodist._last_requests)
    end
end

@testset "External requests are built, retried, and parsed" begin
    original = Taxodist._http_request[]
    original_sleep = Taxodist._sleep[]
    pauses = Float64[]
    captured = Any[]
    try
        Taxodist._sleep[] = seconds -> push!(pauses, seconds)
        Taxodist._http_request[] = (method, url, headers, body; kwargs...) -> begin
            push!(captured, (method=method, url=url, headers=headers, body=body))
            source_response("{\"a\":1}")
        end
        res = Taxodist._source_request("ott", "POST", "http://example.org"; body=(a=1,))
        @test res == (status=200, text="{\"a\":1}")
        @test captured[1].method == "POST"
        @test captured[1].body == "{\"a\":1}"
        @test ("User-Agent" => Taxodist._user_agent) in captured[1].headers
        @test ("Content-Type" => "application/json") in captured[1].headers
        Taxodist._source_request("ott", "GET", "http://example.org")
        @test captured[2].body == ""
        @test length(captured[2].headers) == 1

        responses = Any[Base.IOError("offline", 0), source_response(""; status=429), source_response("ok")]
        Taxodist._http_request[] = (method, url, headers, body; kwargs...) -> begin
            next = popfirst!(responses)
            next isa Exception && throw(next)
            next
        end
        @test Taxodist._source_request("ncbi", "GET", "http://example.org") == (status=200, text="ok")
        @test pauses == [1, 2]

        Taxodist._http_request[] = (args...; kwargs...) -> source_response("gone"; status=404)
        empty!(pauses)
        @test Taxodist._source_request("ott", "GET", "http://example.org") == (status=404, text="gone")
        @test isempty(pauses)
        Taxodist._http_request[] = (args...; kwargs...) -> source_response("down"; status=503)
        @test Taxodist._source_request("ott", "GET", "http://example.org").status == 503
        empty!(pauses)
        Taxodist._http_request[] = (args...; kwargs...) -> source_response("slow down"; status=429)
        @test Taxodist._source_request("ncbi", "GET", "http://example.org").status == 429
        @test pauses == [1, 2]
        Taxodist._http_request[] = (args...; kwargs...) -> throw(Base.IOError("offline", 0))
        @test Taxodist._source_request("ott", "GET", "http://example.org") == (status=nothing, text=nothing)
        Taxodist._http_request[] = (args...; kwargs...) -> error("bug")
        @test_throws ErrorException Taxodist._source_request("ott", "GET", "http://example.org")
    finally
        Taxodist._http_request[] = original
        Taxodist._sleep[] = original_sleep
    end

    @test Taxodist._parse_json(nothing) === nothing
    @test Taxodist._parse_json("{not json") === nothing
    @test Taxodist._parse_json("{\"a\": 1}")[:a] == 1
    @test Taxodist._json_get([1, 2], :a) === nothing
end

@testset "NCBI merged identifiers and malformed responses are handled" begin
    clear_cache()
    try
        Taxodist._ncbi_parse_taxa("not xml")
        Taxodist._ncbi_parse_taxa("<Other><Taxon><TaxId>1</TaxId></Taxon></Other>")
        @test Taxodist._source_cache_get("src_ncbi_lin_1") === nothing
        xml = """
        <?xml version="1.0" ?>
        <!DOCTYPE TaxaSet PUBLIC "-//NLM//DTD Taxon, 14th January 2002//EN" "https://www.ncbi.nlm.nih.gov/entrez/query/DTD/taxon.dtd">
        <!-- recorded -->
        <TaxaSet><Taxon><TaxId>2</TaxId><ScientificName>B</ScientificName>
        <Rank>genus</Rank><AkaTaxIds><TaxId>3</TaxId></AkaTaxIds>
        <LineageEx><Taxon><TaxId>1</TaxId><ScientificName>A</ScientificName>
        <Rank>no rank</Rank></Taxon></LineageEx></Taxon></TaxaSet>
        """
        Taxodist._ncbi_parse_taxa(xml)
        merged = Taxodist._source_cache_get("src_ncbi_lin_3")
        @test merged.nodes == ["A", "B"]
        @test isequal(merged.ranks, [missing, "Genus"])
        @test isequal(Taxodist._source_cache_get("src_ncbi_lin_2"), merged)
    finally
        clear_cache()
    end
end

@testset "Minimal XML reader" begin
    parse_xml = Taxodist._parse_xml
    root = parse_xml("""<?xml version="1.0"?><a><!-- c --><?pi x?><b>x &amp; y &lt;&gt; &quot;&apos; &#65;&#x42; é</b><c/><d><![CDATA[<raw> é]]></d><e> <f>1</f>2</e></a>""")
    @test root.name == "a"
    @test Taxodist._xml_child_text(root, "b") == "x & y <> \"' AB é"
    @test Taxodist._xml_child_text(root, "c") == ""
    @test Taxodist._xml_child_text(root, "d") == "<raw> é"
    @test Taxodist._xml_child_text(root, "e") == " 12"
    @test Taxodist._xml_child_text(root, "missing") == ""
    @test isempty(Taxodist._xml_children(root, "missing"))
    @test parse_xml("<é></é>").name == "é"
    @test parse_xml("<a ></a >").name == "a"
    for bad in ["", "text", "<a>", "<a></b>", "<a>&bogus;</a>", "<a></a>trailing", "<a><!-- x</a>",
                "<></>", "<a><![CDATA[x</a>"]
        @test_throws ArgumentError parse_xml(bad)
    end
end

@testset "Source records survive save_cache and load_cache" begin
    with_sources() do
        taxo_resolve(["Homo", "Mus"]; source="ott", progress=false)
        taxo_resolve(["Homo", "Mus"]; source="ncbi", progress=false)
        snapshot = Taxodist._cache_snapshot()
        mktempdir() do directory
            file = joinpath(directory, "cache.json")
            redirect_stderr(devnull) do
                save_cache(file)
                clear_cache()
                load_cache(file)
            end
            for (key, value) in snapshot
                startswith(key, "src_") || continue
                @test isequal(Taxodist._taxodist_cache[key], value)
            end
            # Restored records are used without any request.
            Taxodist._http_request[] = failing_http
            res = taxo_resolve(["Homo", "Mus"]; source="ott", progress=false)
            @test res.status == ["resolved", "resolved"]
            @test startswith(res.source, "Open Tree Taxonomy 3.7")
            ncbi = taxo_resolve(["Homo", "Mus"]; source="ncbi", progress=false)
            @test ncbi.id == ["ncbi:9605", "ncbi:10088"]
        end
    end
    value = Taxodist._source_cache_value
    invalid = r"malformed source entry"
    @test_throws invalid value("src_ott_lin_1", JSON3.read("""{"nodes": ["a"], "ranks": []}"""))
    @test_throws invalid value("src_ncbi_lin_1", JSON3.read("""[1]"""))
    @test_throws invalid value("src_ncbi_search_x", JSON3.read("""[1]"""))
    @test_throws invalid value("src_ott_match_x", JSON3.read("""[{"id": "ott:1", "name": "x"}]"""))
    @test_throws invalid value("src_ott_about", JSON3.read("""{"name": "x"}"""))
    @test value("src_other", 1) == 1
    @test isempty(value("src_ncbi_search_x", JSON3.read("[]")))
end

@testset "compare_sources compares distances across sources" begin
    with_sources() do
        cmp = compare_sources(
            ["Homo", "Pan", "Mus", "Quercus", "Fakeosaurus", "Homo"];
            sources=["ott", "ncbi"], permutations=99, rng=Xoshiro(42), progress=false,
        )
        @test cmp isa TaxodistSourceComparison
        @test cmp.shared == ["Homo", "Pan", "Mus", "Quercus"]
        @test nrow(cmp.taxa) == 6
        @test all(column -> column in names(cmp.taxa), ["status_ott", "id_ncbi", "depth_ncbi"])
        @test ismissing(cmp.taxa.id_ott[5]) && ismissing(cmp.taxa.depth_ncbi[5])
        @test cmp.taxa.status_ncbi == ["resolved", "resolved", "resolved", "resolved", "unresolved", "resolved"]
        @test cmp.agreement.n_taxa == [4]
        @test cmp.agreement.spearman[1] > 0.9
        @test 0 < cmp.agreement.p_value[1] <= 1
        @test size(cmp.matrices["ott"]) == (4, 4)
        @test cmp.matrices["ncbi"].taxa == cmp.shared
        @test cmp.metric == "reciprocal" && cmp.permutations == 99
        @test cmp.resolutions["ncbi"].source == "NCBI Taxonomy"
        shown = sprint(show, MIME"text/plain"(), cmp)
        @test occursin("Taxa resolved in every source: 4 of 6", shown)
        @test occursin("Sources: ott, ncbi", shown)
        @test occursin("Median lineage depth: ott 33, ncbi 30", shown)
        @test occursin("spearman", shown)

        no_test = compare_sources(
            ["Homo", "Pan", "Mus"]; sources=["ott", "ncbi"], permutations=0,
            within=(ott="Metazoa",), progress=false,
        )
        @test ismissing(no_test.agreement.p_value[1])
        shared_within = compare_sources(
            ["Homo", "Pan", "Mus"]; sources=["ott", "ncbi"], permutations=0.5,
            within="Metazoa", progress=false,
        )
        @test shared_within.shared == ["Homo", "Pan", "Mus"]
        @test shared_within.permutations == 0
        by_dict = compare_sources(
            ["Homo", "Pan", "Quercus"]; sources=["ott", "ncbi"], permutations=0,
            within=Dict("ncbi" => "Metazoa"), progress=false, metric="path",
        )
        @test by_dict.shared == ["Homo", "Pan"]
        @test ismissing(by_dict.agreement.spearman[1])
        by_pairs = compare_sources(
            ["Homo", "Pan", "Quercus"]; sources=["ott", "ncbi"], permutations=0,
            within=["ott" => "Metazoa"], progress=false,
        )
        @test by_pairs.taxa.status_ott[3] == "unresolved"
        @test by_pairs.taxa.status_ncbi[3] == "resolved"
        single = compare_sources(
            ["Homo", "Pan", "Quercus"]; sources=["ott", "ncbi"], permutations=0,
            within=["Metazoa"], progress=false,
        )
        @test single.shared == ["Homo", "Pan"]
        none = compare_sources(
            ["Fakeosaurus", "Pan", "Quercus"]; sources=["ott", "ncbi"], permutations=0,
            within="Fungi", progress=false,
        )
        @test isempty(none.shared)
        @test occursin("Median lineage depth: ott NA, ncbi NA", sprint(show, MIME"text/plain"(), none))
    end
end

@testset "compare_sources validates its arguments" begin
    @test_throws r"at least two" compare_sources(["a", "b", "c"]; sources=["ott"])
    @test_throws r"at least two" compare_sources(["a", "b", "c"]; sources=["ott", "ott"])
    @test_throws r"at least two" compare_sources(["a", "b", "c"]; sources="ott")
    @test_throws r"Unknown" compare_sources(["a", "b", "c"]; sources=["ott", "nonsense"])
    @test_throws r"at least three" compare_sources(["a", "b"]; sources=["ott", "ncbi"])
    @test_throws r"non-negative" compare_sources(["a", "b", "c"]; sources=["ott", "ncbi"], permutations=-1)
    @test_throws r"non-negative" compare_sources(["a", "b", "c"]; sources=["ott", "ncbi"], permutations=true)
    @test_throws r"non-negative" compare_sources(["a", "b", "c"]; sources=["ott", "ncbi"], permutations=Inf)
    @test_throws r"named by source" compare_sources(
        ["Homo", "Pan", "Mus"]; sources=["ott", "ncbi"], within=["a", "b"], progress=false,
    )
    @test_throws r"named by source" compare_sources(
        ["Homo", "Pan", "Mus"]; sources=["ott", "ncbi"], within=1, progress=false,
    )
end

@testset "The Mantel statistic handles degenerate inputs" begin
    mantel = Taxodist._mantel
    labels = ["x", "y", "z"]
    a = TaxonomicDistanceMatrix([0 1 2; 1 0 3; 2 3 0], labels)
    b = TaxonomicDistanceMatrix([0 Inf 2; Inf 0 3; 2 3 0], labels)
    @test isequal(mantel(a, b, 10, Xoshiro(1)), (r=missing, p=missing))
    flat = TaxonomicDistanceMatrix([0 1 1; 1 0 1; 1 1 0], labels)
    @test ismissing(mantel(a, flat, 10, Xoshiro(1)).r)
    same = mantel(a, a, 9, Xoshiro(1))
    @test same.r ≈ 1
    @test 0 < same.p <= 1
    @test Taxodist._average_ranks([3.0, 1.0, 3.0, 2.0]) == [3.5, 1.0, 3.5, 2.0]
end

@testset "Verbose resolution reports each request" begin
    with_sources() do
        output = capture_stderr(() -> taxo_resolve(["Homo", "Pan"]; source="ott", progress=false, verbose=true))
        @test occursin("Matching 2 names in the Open Tree Taxonomy", output)
        output = capture_stderr(() -> taxo_resolve("Mus"; source="ott", progress=false, verbose=true))
        @test occursin("Matching 1 name in the Open Tree Taxonomy", output)
        @test occursin("Retrieving lineage of ott:1068778", output)
        output = capture_stderr(() -> taxo_resolve("Quercus"; source="ncbi", progress=false, verbose=true))
        @test occursin("Searching NCBI Taxonomy for Quercus", output)
        @test occursin("Retrieving 1 lineage from NCBI Taxonomy", output)
        output = capture_stderr(() -> taxo_resolve("Homo"; source="ncbi", progress=false, verbose=true))
        @test occursin("Retrieving 1 lineage from NCBI Taxonomy", output)
        output = capture_stderr(() -> Taxodist._ncbi_fetch(["ncbi:9596", "ncbi:9598"]; verbose=true))
        @test occursin("Retrieving 2 lineages from NCBI Taxonomy", output)
    end
end

@testset "Missing metadata and failed lineage batches are tolerated" begin
    function partial(method, url, headers, body; kwargs...)
        endswith(url, "/taxonomy/about") && return source_response("{\"version\": \"9.9\", \"source\": \"ott9.9\"}")
        occursin("efetch.fcgi", url) && return source_response(""; status=503)
        return fixture_http(method, url, headers, body)
    end
    with_sources(partial) do
        about = Taxodist._ott_about()
        @test about.name == "Open Tree Taxonomy 9.9 (ott9.9)"
        @test about.url == "https://tree.opentreeoflife.org/about/taxonomy-version"
        # The name was found but its lineage could not be retrieved.
        res = taxo_resolve("Quercus"; source="ncbi", progress=false)
        @test res.status == ["retrieval_error"]
        @test res.n_candidates == [0]
    end
    function odd(method, url, headers, body; kwargs...)
        endswith(url, "/taxonomy/about") && return source_response("{}")
        endswith(url, "/tnrs/match_names") && return source_response("{\"results\": []}")
        occursin("esearch.fcgi", url) && return source_response("{\"esearchresult\": {}}")
        return fixture_http(method, url, headers, body)
    end
    with_sources(odd) do
        @test Taxodist._ott_about().name == "Open Tree Taxonomy  ()"
        res = taxo_resolve(["Homo"]; source="ott", progress=false)
        @test res.status == ["unresolved"]
        @test taxo_resolve(["Homo"]; source="ncbi", progress=false).status == ["unresolved"]
    end
    # A fungus homonym whose lineage is missing is dropped from the candidates.
    function no_fungus(method, url, headers, body; kwargs...)
        if occursin("efetch.fcgi", url)
            url = replace(url, "%2C2081351" => "", "2081351%2C" => "")
        end
        return fixture_http(method, url, headers, body)
    end
    with_sources(no_fungus) do
        res = taxo_resolve(["Drosophila"]; source="ncbi", progress=false)
        @test res.status == ["resolved"]
        @test res.id == ["ncbi:7215"]
    end
    # A synonym match comes after a direct match.
    function synonyms(method, url, headers, body; kwargs...)
        if endswith(url, "/tnrs/match_names")
            return source_response("""{"results": [{"name": "Homo", "matches": [
                {"is_synonym": true, "taxon": {"ott_id": 417957, "name": "Homo"}},
                {"is_synonym": false, "taxon": {"ott_id": 770309, "name": "Homo"}}]}]}""")
        end
        return fixture_http(method, url, headers, body)
    end
    with_sources(synonyms) do
        res = taxo_resolve(["Homo"]; source="ott", progress=false, ambiguity="first")
        @test res.status == ["ambiguous"]
        @test res.id == ["ott:770309"]
        @test res.candidates[1].id == ["ott:770309", "ott:417957"]
    end
end

# -- GBIF, Catalogue of Life, and WoRMS ---------------------------------------

# A request function answering with the first route whose pattern matches the
# URL: a string is a 200 response, a named tuple `(status, text)` is returned
# as is, and an unmatched URL is a network error.
function route_http(routes)
    return function (method, url, headers, body; kwargs...)
        for (pattern, answer) in routes
            occursin(pattern, url) || continue
            return answer isa AbstractString ? source_response(answer) :
                   source_response(answer.text; status=answer.status)
        end
        throw(Base.IOError("no route for $(url)", 0))
    end
end

@testset "GBIF resolves names, synonyms, and identifiers" begin
    with_sources() do
        res = taxo_resolve(
            ["Homo", "Nereis", "Fakeosaurus", "2436437", "gbif:2436435"];
            source="gbif", progress=false,
        )
        @test res.id[1:2] == ["gbif:2436435", "gbif:2308106"]
        @test res.status == ["resolved", "resolved", "unresolved", "resolved", "resolved"]
        @test res.lineage[1][1] == "Biota"
        @test res.lineage[1][(end - 1):end] == ["Hominidae", "Homo"]
        @test isequal(res.ranks[1][1:2], [missing, "Kingdom"])
        @test last(res.ranks[1]) == "Genus"
        @test res.resolved_name[4] == "Pan"
        @test res.source == "GBIF Backbone Taxonomy (2023-08-28)"
        @test res.source_url == "https://www.gbif.org/dataset/d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"
        # Drosophila is a homonym (fly and others); synonyms point to accepted taxa.
        drosophila = @test_logs (:warn, r"Drosophila \(2 candidates\)") taxo_resolve(
            "Drosophila"; source=:gbif, progress=false,
        )
        @test drosophila.status == ["ambiguous"]
        @test drosophila.n_candidates == [2]
        inside = taxo_resolve("Nereis"; source="gbif", progress=false, within="Animalia")
        @test inside.status == ["resolved"]
    end
end

@testset "GBIF follows synonyms to the accepted taxon and tolerates failures" begin
    routes = [
        r"/species/2/parents$" => """[{"canonicalName":"Animalia","rank":"KINGDOM"}]""",
        r"/species/2$" => """{"canonicalName":"Accepted","rank":"GENUS"}""",
        r"/species/1$" => """{"canonicalName":"Old","rank":"GENUS","acceptedKey":2}""",
    ]
    with_sources(route_http(routes)) do
        res = taxo_resolve("1"; source="gbif", progress=false)
        @test res.resolved_name == ["Accepted"]
        @test res.lineage[1] == ["Biota", "Animalia", "Accepted"]
        @test Taxodist._gbif_info("2").key == "2"
    end
    routes = [
        r"/species/3$" => """{"rank":"GENUS"}""",
        r"/species/4$" => """{"canonicalName":"X"}""",
        r"/species/4/parents$" => """[]""",
    ]
    with_sources(route_http(routes)) do
        # No name, or no parents: the lineage cannot be retrieved.
        @test taxo_resolve("3"; source="gbif", progress=false).status == ["retrieval_error"]
        # A missing rank is a missing rank.
        res = taxo_resolve("4"; source="gbif", progress=false)
        @test res.status == ["resolved"]
        @test isequal(res.ranks[1], [missing, missing])
    end
    with_sources(route_http([r"/species/5$" => """{"canonicalName":"Y","rank":"GENUS"}"""])) do
        @test taxo_resolve("5"; source="gbif", progress=false).status == ["retrieval_error"]
    end
    with_sources(failing_http) do
        res = taxo_resolve("Homo"; source="gbif", progress=false)
        @test res.status == ["retrieval_error"]
        @test res.source == "GBIF Backbone Taxonomy"
    end
end

@testset "GBIF candidates keep the accepted record of an identifier first" begin
    routes = [
        r"/species\?" => """{"results":[
            {"key":10,"taxonomicStatus":"SYNONYM","acceptedKey":20},
            {"key":20,"taxonomicStatus":"ACCEPTED"},
            {"key":30,"taxonomicStatus":"ACCEPTED"}]}""",
        r"/species/20$" => """{"canonicalName":"Zed","rank":"GENUS"}""",
    ]
    with_sources(route_http(routes)) do
        candidates = Taxodist._gbif_candidates("Zed")
        # The synonym 10 points to 20, which is already there; 30 has no name.
        @test [candidate.id for candidate in candidates] == ["gbif:20", "gbif:30"]
        @test [candidate.name for candidate in candidates] == ["Zed", nothing]
        @test [candidate.synonym for candidate in candidates] == [false, false]
        @test isempty(capture_stderr(() -> Taxodist._gbif_candidates("Zed"; verbose=true)))
        clear_cache()
        output = capture_stderr(() -> Taxodist._gbif_candidates("Zed"; verbose=true))
        @test occursin("Searching the GBIF Backbone for Zed", output)
        output = capture_stderr(() -> Taxodist._gbif_lineage("gbif:20"; verbose=true))
        @test occursin("Retrieving lineage of gbif:20", output)
        # Only the candidate with a name is considered.
        res = taxo_resolve("Zed"; source="gbif", progress=false)
        @test res.status == ["retrieval_error"]
    end
    with_sources(route_http([r"/species\?" => """{"results":[{"key":30}]}"""])) do
        @test taxo_resolve("Zed"; source="gbif", progress=false).status == ["retrieval_error"]
    end
    with_sources(route_http([r"/species\?" => """{"results":[]}"""])) do
        @test taxo_resolve("Zed"; source="gbif", progress=false).status == ["unresolved"]
    end
end

@testset "The Catalogue of Life resolves names, synonyms, and identifiers" begin
    with_sources() do
        res = taxo_resolve(["Homo", "Nereis", "Fakeosaurus", "col:636X2"]; source="col", progress=false)
        @test res.id[1] == "col:636X2"
        @test res.status == ["resolved", "resolved", "unresolved", "resolved"]
        @test res.lineage[1][1:3] == ["Biota", "Eukaryota", "Animalia"]
        @test last(res.lineage[1]) == "Homo"
        @test last(res.ranks[1]) == "Genus"
        @test res.source == "Catalogue of Life 2026 Base"
        @test res.source_url == "https://doi.org/10.48580/dgzzv"
        # Synonyms of Mus resolve to the accepted genus only.
        mus = taxo_resolve("Mus"; source="col", progress=false, ambiguity="first")
        @test mus.id == ["col:5VV3"]
    end
    # Without the prefix, an alphanumeric identifier is a name.
    with_sources(route_http([r"nameusage/search" => """{"result":[]}"""])) do
        @test taxo_resolve("636X2"; source="col", progress=false).status == ["unresolved"]
    end
end

@testset "Catalogue of Life lineages, synonyms, metadata, and failures" begin
    usage(id, status, parent=nothing) = JSON3.read(JSON3.write((
        id=id, status=status, parentId=parent, name=(scientificName="n $(id)",),
    )))
    classification = JSON3.read("""[{"id":"r","name":"Root","rank":"kingdom"},{"id":"s","name":"Self"}]""")
    # Accepted: ancestors then the usage; synonym: ends at the accepted taxon.
    accepted = Taxodist._col_lineage_from(classification[1:1], usage("s", "accepted"))
    @test accepted.nodes == ["Biota", "Root", "n s"]
    @test isequal(accepted.ranks, [missing, "Kingdom", missing])
    synonym = Taxodist._col_lineage_from(classification, usage("s", "synonym", "a"))
    @test synonym.nodes == ["Biota", "Root"]

    routes = [
        r"/dataset/3LR/taxon/X1/classification$" => """[{"id":"r","name":"Root","rank":"kingdom"}]""",
        r"/dataset/3LR/taxon/X1$" => """{"id":"X1","status":"accepted","name":{"scientificName":"Xus","rank":"genus"}}""",
        r"/dataset/3LR/taxon/X2/classification$" => "[]",
        r"/dataset/3LR/taxon/X2$" => """{"id":"X2","status":"accepted"}""",
        r"/dataset/3LR$" => """{"title":"Catalogue of Life"}""",
    ]
    with_sources(route_http(routes)) do
        @test taxo_resolve("col:X1"; source="col", progress=false).resolved_name == ["Xus"]
        @test isempty(capture_stderr(() -> Taxodist._col_lineage("col:X1"; verbose=true)))
        clear_cache()
        output = capture_stderr(() -> Taxodist._col_lineage("col:X1"; verbose=true))
        @test occursin("Retrieving lineage of col:X1", output)
        # A usage without a name, and unknown identifiers.
        @test taxo_resolve("col:X2"; source="col", progress=false).status == ["retrieval_error"]
        @test taxo_resolve("col:X3"; source="col", progress=false).status == ["retrieval_error"]
        # Metadata without a version or DOI falls back to the title and site.
        about = Taxodist._col_about()
        @test about.name == "Catalogue of Life"
        @test about.url == "https://www.catalogueoflife.org"
    end
    with_sources(failing_http) do
        @test Taxodist._col_about().name == "Catalogue of Life"
        @test Taxodist._col_candidates("Homo") === nothing
        @test taxo_resolve("Homo"; source="col", progress=false).status == ["retrieval_error"]
        clear_cache()
        output = capture_stderr(() -> Taxodist._col_candidates("Homo"; verbose=true))
        @test occursin("Searching the Catalogue of Life", output)
    end
end

@testset "The Catalogue of Life release can be pinned and is validated" begin
    original = Taxodist.COL_DATASET[]
    try
        Taxodist.COL_DATASET[] = "317052"
        seen = String[]
        request = function (method, url, headers, body; kwargs...)
            push!(seen, url)
            return source_response("""{"result":[]}""")
        end
        with_sources(request) do
            Taxodist._col_candidates("Homo")
        end
        @test any(url -> occursin("/dataset/317052/nameusage/search", url), seen)
        for bad in ["a b", "", missing, 3, ["a", "b"]]
            Taxodist.COL_DATASET[] = bad
            @test_throws r"ChecklistBank dataset key" Taxodist._col_dataset()
        end
    finally
        Taxodist.COL_DATASET[] = original
    end
end

@testset "WoRMS resolves names, synonyms, and identifiers" begin
    with_sources() do
        res = taxo_resolve(
            ["Homo", "Pan", "Mus", "137094", "worms:1455976"]; source="worms", progress=false,
        )
        @test res.status == ["resolved", "unresolved", "resolved", "resolved", "resolved"]
        @test res.id[[1, 3]] == ["worms:1455976", "worms:993615"]
        @test res.lineage[1][1] == "Biota"
        @test res.resolved_name[4] == "Delphinus delphis"
        @test last(res.ranks[4]) == "Species"
        @test res.source == "World Register of Marine Species (WoRMS)"
        @test res.source_url == "https://www.marinespecies.org"
    end
end

@testset "WoRMS handles unaccepted names, missing fields, and failures" begin
    routes = [
        r"AphiaRecordsByName/Old" => """[
            {"AphiaID":1,"scientificname":"Old","status":"unaccepted","valid_AphiaID":2,"valid_name":"New"},
            {"AphiaID":2,"scientificname":"New","status":"accepted"}]""",
        r"AphiaRecordsByName/Bare" => """[{"AphiaID":5,"scientificname":"Bare","status":"accepted"}]""",
        r"AphiaRecordsByName/Bad" => (status=500, text=""),
        r"AphiaRecordsByName/Odd" => "{}",
        r"ByAphiaID/2$" => """{"AphiaID":1,"scientificname":"Biota","child":{"AphiaID":2,"scientificname":"New"}}""",
        r"ByAphiaID/5$" => "{}",
    ]
    with_sources(route_http(routes)) do
        old = Taxodist._worms_candidates("Old")
        @test [candidate.id for candidate in old] == ["worms:2"]
        @test [candidate.name for candidate in old] == ["New"]
        bare = Taxodist._worms_candidates("Bare")
        @test [candidate.id for candidate in bare] == ["worms:5"]
        @test [candidate.name for candidate in bare] == ["Bare"]
        @test Taxodist._worms_candidates("Bad") === nothing
        @test Taxodist._worms_candidates("Odd") === nothing
        resolved = taxo_resolve("Old"; source="worms", progress=false)
        @test resolved.lineage[1] == ["Biota", "New"]
        @test isequal(resolved.ranks[1], [missing, missing])
        @test taxo_resolve("Bare"; source="worms", progress=false).status == ["retrieval_error"]
        @test taxo_resolve("Bad"; source="worms", progress=false).status == ["retrieval_error"]
        clear_cache()
        output = capture_stderr(() -> Taxodist._worms_candidates("Old"; verbose=true))
        @test occursin("Searching WoRMS for Old", output)
        output = capture_stderr(() -> Taxodist._worms_lineage("worms:2"; verbose=true))
        @test occursin("Retrieving lineage of worms:2", output)
    end
end

@testset "Source identifier patterns and helpers" begin
    @test Taxodist._source_id_pattern("col") == "^col:[A-Za-z0-9]+\$"
    @test Taxodist._source_id_pattern("gbif") == "^(gbif:)?[0-9]+\$"
    @test Taxodist._source_id_pattern("gtdb") == "^gtdb:[dpcofgs]__.+\$"
    @test Taxodist._or_else(nothing, 1) == 1
    @test Taxodist._or_else(2, 1) == 2
    @test Taxodist._candidate_frame(["a", "b", "a"], ["x", "y", "z"], [true, false, false]) ==
          [(id="b", name="y", synonym=false), (id="a", name="z", synonym=false)]
end

@testset "Resolutions from the REST sources feed matrices and bundles" begin
    with_sources() do
        for source in ("gbif", "col", "worms")
            res = taxo_resolve(["Homo", "Mus", "Nereis"]; source=source, progress=false)
            d = distance_matrix(res; progress=false)
            @test all(isfinite, d.values)
            bundle = taxo_bundle(res; progress=false)
            @test bundle.source["name"] == res.source
            mktempdir() do directory
                file = joinpath(directory, "bundle.json")
                write_taxodist_bundle(bundle, file)
                @test read_taxodist_bundle(file).resolution.id == res.id
            end
        end
    end
end

@testset "REST source records survive save_cache and load_cache" begin
    # GBIF: a candidate without a name (its record is not retrievable).
    gbif_routes = [
        r"/species\?" => """{"results":[{"key":20,"taxonomicStatus":"ACCEPTED"},{"key":30}]}""",
        r"/species/20$" => """{"canonicalName":"Zed","rank":"GENUS"}""",
        r"/species/20/parents$" => """[{"canonicalName":"Animalia","rank":"KINGDOM"}]""",
        r"/dataset/" => """{"pubDate":"2023-08-28T00:00:00Z"}""",
    ]
    with_sources(fixture_http) do
        for source in ("gbif", "col", "worms")
            taxo_resolve(["Homo", "Mus", "Fakeosaurus"]; source=source, progress=false)
        end
        Taxodist._http_request[] = route_http(gbif_routes)
        taxo_resolve("Zed"; source="gbif", progress=false)
        snapshot = Taxodist._cache_snapshot()
        @test any(key -> startswith(key, "src_gbif_info_"), keys(snapshot))
        mktempdir() do directory
            file = joinpath(directory, "cache.json")
            redirect_stderr(devnull) do
                save_cache(file)
                clear_cache()
                load_cache(file)
            end
            for (key, value) in snapshot
                startswith(key, "src_") || continue
                @test isequal(Taxodist._taxodist_cache[key], value)
            end
            # Restored records are used without any request.
            Taxodist._http_request[] = failing_http
            for source in ("gbif", "col", "worms")
                res = taxo_resolve(["Homo", "Mus"]; source=source, progress=false)
                @test res.status == ["resolved", "resolved"]
            end
            @test taxo_resolve("Zed"; source="gbif", progress=false).status == ["resolved"]
        end
    end
    value = Taxodist._source_cache_value
    invalid = r"malformed source entry"
    @test_throws invalid value("src_gbif_lin_1", JSON3.read("""{"nodes": ["a"], "ranks": []}"""))
    @test_throws invalid value("src_worms_lin_1", JSON3.read("[1]"))
    @test_throws invalid value("src_col_lin_3LR_1", JSON3.read("[1]"))
    @test_throws invalid value("src_gbif_info_1", JSON3.read("""{"key": "1"}"""))
    @test_throws invalid value("src_gbif_info_1", JSON3.read("""{"key": "1", "name": "a", "rank": 1}"""))
    @test_throws invalid value("src_gbif_about", JSON3.read("""{"name": "x"}"""))
    @test_throws invalid value("src_col_about_3LR", JSON3.read("""{"url": "x"}"""))
    @test_throws invalid value("src_worms_cand_x", JSON3.read("""[{"id": "worms:1", "name": null, "synonym": false}]"""))
    @test_throws invalid value("src_col_cand_3LR_x", JSON3.read("""[{"id": "col:1", "name": "a"}]"""))
    @test value("src_gbif_info_1", JSON3.read("""{"key": "1", "name": "a"}""")).rank === nothing
    @test value("src_gbif_cand_x", JSON3.read("""[{"id": "gbif:1", "name": null, "synonym": true}]"""))[1].name === nothing
end

# -- Malformed responses are failed requests ------------------------------------

# Resolves `input` in `source` with the routes answering the requests, and
# returns the status.
function malformed_status(source, input, routes)
    return with_sources(route_http(routes)) do
        taxo_resolve(input; source=source, progress=false).status
    end
end

@testset "Malformed OTT responses are retrieval errors" begin
    match(body) = [r"/tnrs/match_names$" => body]
    bad_matches = [
        "[]", "\"text\"", """{"results": "x"}""", """{"results": [{"matches": []}]}""",
        """{"results": [{"name": "Homo", "matches": {}}]}""",
        """{"results": [{"name": "Homo", "matches": [{"taxon": {"name": "Homo"}}]}]}""",
        """{"results": [{"name": "Homo", "matches": [{"taxon": {"ott_id": 1}}]}]}""",
        """{"results": [{"name": "Homo", "matches": [{"taxon": {"ott_id": 1, "name": 5}}]}]}""",
        """{"results": [{"name": "Homo", "matches": [{}]}]}""",
        """{"results": [{"name": "Homo", "matches": [{"taxon": {"ott_id": true, "name": "Homo"}}]}]}""",
    ]
    for body in bad_matches
        @test malformed_status("ott", "Homo", match(body)) == ["retrieval_error"]
    end
    # Well-formed: a string identifier is accepted, no matches are unresolved.
    ok = """{"results": [{"name": "Homo", "matches": [{"taxon": {"ott_id": "7", "name": "Homo"}}]}]}"""
    with_sources(route_http(match(ok))) do
        @test Taxodist._ott_match_names(["Homo"])["Homo"][1].id == "ott:7"
    end
    @test malformed_status("ott", "Homo", match("""{"results": []}""")) == ["unresolved"]

    info(body) = [r"/taxonomy/taxon_info$" => body]
    bad_info = [
        "[]", "{}", """{"name": 3}""", """{"name": "A", "lineage": {}}""",
        """{"name": "A", "rank": 3}""", """{"name": "A", "lineage": [{}]}""",
        """{"name": "A", "lineage": [{"name": "B", "rank": 3}]}""", """{"name": "A", "lineage": [3]}""",
    ]
    for body in bad_info
        @test malformed_status("ott", "ott:1", info(body)) == ["retrieval_error"]
    end
    # A missing rank is a missing rank.
    with_sources(route_http(info("""{"name": "A", "lineage": [{"name": "B"}]}"""))) do
        lineage = Taxodist._ott_lineage("ott:1")
        @test lineage.nodes == ["B", "A"]
        @test isequal(lineage.ranks, [missing, missing])
    end
end

@testset "Malformed NCBI responses are retrieval errors" begin
    for body in ("""{"esearchresult": {"idlist": {}}}""", """{"esearchresult": {"idlist": [[1]]}}""",
                 """{"esearchresult": {"idlist": [true]}}""", """{"esearchresult": 3}""", "[]")
        @test malformed_status("ncbi", "Homo", [r"esearch" => body]) == ["retrieval_error"]
    end
    taxon(id, name, ancestors="") = """<Taxon><TaxId>$(id)</TaxId><ScientificName>$(name)</ScientificName>
        <Rank>genus</Rank><LineageEx>$(ancestors)</LineageEx></Taxon>"""
    ancestor(name) = "<Taxon><ScientificName>$(name)</ScientificName><Rank>kingdom</Rank></Taxon>"
    search = """{"esearchresult": {"idlist": [1]}}"""
    for body in (
        "<TaxaSet>" * taxon("", "A") * "</TaxaSet>",
        "<TaxaSet>" * taxon(1, "") * "</TaxaSet>",
        "<TaxaSet>" * taxon(1, "A", ancestor("")) * "</TaxaSet>",
    )
        @test malformed_status("ncbi", "A", [r"esearch" => search, r"efetch" => body]) == ["retrieval_error"]
    end
    good = "<TaxaSet>" * taxon(1, "A", ancestor("Root")) * "</TaxaSet>"
    @test malformed_status("ncbi", "A", [r"esearch" => search, r"efetch" => good]) == ["resolved"]
end

@testset "Malformed GBIF responses are retrieval errors" begin
    for body in ("[]", "\"x\"", """{"results": {}}""", """{"results": [{"taxonomicStatus": "ACCEPTED"}]}""",
                 """{"results": [{"key": "a b", "acceptedKey": []}]}""", """{"results": [3]}""")
        @test malformed_status("gbif", "Zed", [r"/species\?" => body]) == ["retrieval_error"]
    end
    for body in ("[]", """{"canonicalName": 5}""", """{"canonicalName": "A", "rank": 5}""",
                 """{"canonicalName": "A", "acceptedKey": []}""", """{"canonicalName": ""}""")
        @test malformed_status("gbif", "gbif:9", [r"/species/9$" => body]) == ["retrieval_error"]
    end
    info = r"/species/9$" => """{"canonicalName": "A", "rank": "GENUS"}"""
    for body in ("{}", """[{"rank": "KINGDOM"}]""", """[{"canonicalName": "B", "rank": 3}]""", "[3]")
        @test malformed_status("gbif", "gbif:9", [info, r"/parents$" => body]) == ["retrieval_error"]
    end
    # A missing optional rank is a missing rank.
    with_sources(route_http([info, r"/parents$" => """[{"canonicalName": "B"}]"""])) do
        @test isequal(Taxodist._gbif_lineage("gbif:9").ranks, [missing, missing, "Genus"])
    end
end

@testset "Malformed Catalogue of Life responses are retrieval errors" begin
    usage(; id="1", status="accepted", extra="") =
        """{"id": "$(id)", "status": "$(status)", "name": {"scientificName": "Xus"}$(extra)}"""
    row(usage_text; classification="[]") = """{"usage": $(usage_text), "classification": $(classification)}"""
    search(rows) = [r"nameusage/search" => """{"result": [$(rows)]}"""]
    bad = [
        row("[]"), row("3"), row(usage(); classification="{}"),
        row("""{"id": "1", "status": 3, "name": {"scientificName": "Xus"}}"""),
        row("""{"id": "1", "status": "accepted", "name": 3}"""),
        row("""{"id": "1", "status": "accepted", "name": {}}"""),
        row("""{"id": "1", "status": "accepted", "name": {"scientificName": "Xus", "rank": 3}}"""),
        row(usage(); classification="""[{"id": "r"}]"""),
        row(usage(); classification="""[{"name": "Root"}]"""),
        row(usage(); classification="""[{"id": "r", "name": "Root", "rank": 3}]"""),
        row(usage(; id="1", status="synonym")),   # synonym without parentId
        row(usage(; id="1", status="synonym", extra=""","parentId": []""")),
    ]
    for body in bad
        @test malformed_status("col", "Xus", search(body)) == ["retrieval_error"]
    end
    for body in ("[]", """{"result": {}}""", """{"result": [3]}""")
        @test malformed_status("col", "Xus", [r"nameusage/search" => body]) == ["retrieval_error"]
    end
    # A well-formed synonym points to its accepted taxon.
    syn = row(usage(; id="2", status="synonym", extra=""","parentId": "1" """);
              classification="""[{"id": "r", "name": "Root"}]""")
    with_sources(route_http(search(syn))) do
        candidate = only(Taxodist._col_candidates("Xus"))
        @test candidate.id == "col:1" && candidate.synonym
    end

    taxon = r"/taxon/X1$"
    classification = r"/taxon/X1/classification$"
    good_usage = """{"id": "X1", "status": "accepted", "name": {"scientificName": "Xus"}}"""
    for (usage_body, class_body) in (
        ("[]", "[]"), (good_usage, "{}"), (good_usage, """[{"id": "r"}]"""),
        (good_usage, "[3]"), ("""{"id": "X1", "status": "accepted", "name": {}}""", "[]"),
        ("""{"id": "X1", "name": {"scientificName": "Xus"}}""", "[]"),
    )
        @test malformed_status("col", "col:X1", [classification => class_body, taxon => usage_body]) ==
              ["retrieval_error"]
    end
end

@testset "Malformed WoRMS responses are retrieval errors" begin
    for body in ("{}", "\"x\"", """[{"scientificname": "A"}]""", """[{"AphiaID": 1}]""", "[3]",
                 """[{"AphiaID": 1, "scientificname": 7}]""")
        @test malformed_status("worms", "Zed", [r"AphiaRecordsByName" => body]) == ["retrieval_error"]
    end
    for body in ("[]", "{}", """{"scientificname": 3}""", """{"scientificname": "A", "child": []}""",
                 """{"scientificname": "A", "child": {"rank": "Genus"}}""",
                 """{"scientificname": "A", "rank": 3}""",
                 """{"scientificname": "A", "child": {"scientificname": "B", "rank": 3}}""")
        @test malformed_status("worms", "worms:9", [r"ByAphiaID/9$" => body]) == ["retrieval_error"]
    end
    ok = """{"scientificname": "A", "child": {"scientificname": "B"}}"""
    with_sources(route_http([r"ByAphiaID/9$" => ok])) do
        lineage = Taxodist._worms_lineage("worms:9")
        @test lineage.nodes == ["A", "B"]
        @test isequal(lineage.ranks, [missing, missing])
    end
end

@testset "IRMNG resolves names, synonyms, and identifiers like WoRMS" begin
    with_sources() do
        res = taxo_resolve(
            ["Homo", "Anatotitan", "Fakeosaurus", "irmng:1206683", "1035772"];
            source="irmng", progress=false,
        )
        @test res.status[[1, 3, 4, 5]] == ["resolved", "unresolved", "resolved", "resolved"]
        @test res.status[2] in ("resolved", "ambiguous")
        @test res.lineage[1][1:2] == ["Biota", "Animalia"]
        @test last(res.ranks[5]) == "Genus"
        @test res.source == "Interim Register of Marine and Nonmarine Genera (IRMNG)"
        @test res.source_url == "https://www.irmng.org"
        clear_cache()
        output = capture_stderr(() -> Taxodist._irmng_candidates("Homo"; verbose=true))
        @test occursin("Searching IRMNG for Homo", output)
        output = capture_stderr(() -> Taxodist._irmng_lineage("irmng:1035772"; verbose=true))
        @test occursin("Retrieving lineage of irmng:1035772", output)
    end
    # The identifier fields and the classification service are those of IRMNG.
    routes = [
        r"irmng\.org/rest/AphiaRecordsByName/Old\?like=false&marine_only=false$" => """[
            {"IRMNG_ID":1,"scientificname":"Old","status":"unaccepted","valid_IRMNG_ID":2,"valid_name":"New"}]""",
        r"AphiaRecordsByName/Bare" => """[{"AphiaID":5,"scientificname":"Bare","status":"accepted"}]""",
        r"irmng\.org/rest/AphiaClassificationByIRMNG_ID/2$" =>
            """{"scientificname":"Biota","rank":"Superdomain","child":{"scientificname":"New","rank":"Genus"}}""",
    ]
    with_sources(route_http(routes)) do
        @test [candidate.id for candidate in Taxodist._irmng_candidates("Old")] == ["irmng:2"]
        @test Taxodist._irmng_candidates("Bare") === nothing
        @test Taxodist._irmng_lineage("2").nodes == ["Biota", "New"]
        @test isequal(Taxodist._irmng_lineage("irmng:2").ranks, ["Superdomain", "Genus"])
    end
end

@testset "BOLD resolves names and identifiers, with the division below the root" begin
    with_sources() do
        res = taxo_resolve(
            ["Homo", "Homo sapiens", "Fakeosaurus", "bold:4523", "12439"]; source="bold", progress=false,
        )
        @test res.status == ["resolved", "resolved", "unresolved", "resolved", "resolved"]
        @test res.lineage[1][1:3] == ["Biota", "Animalia", "Chordata"]
        # The division has no rank, and BOLD's own ranks are kept.
        @test isequal(res.ranks[1][1:3], [missing, missing, "Phylum"])
        @test res.ranks[2][(end - 1):end] == ["Genus", "Species"]
        @test res.source == "Barcode of Life Data System (BOLD)"
        @test res.source_url == "https://boldsystems.org"
    end
    urls = String[]
    recording = (method, url, headers, body; kwargs...) -> (push!(urls, url); fixture_http(method, url, headers, body))
    with_sources(recording) do
        taxo_resolve("Homo"; source="bold", progress=false)
    end
    @test "https://v4.boldsystems.org/index.php/API_Tax/TaxonSearch?taxName=Homo&fuzzy=false" in urls
    @test "https://v4.boldsystems.org/index.php/API_Tax/TaxonData?taxId=4523&dataTypes=basic&includeTree=true" in urls
end

@testset "BOLD handles unexpected answers and verbose messages" begin
    routes = [
        r"taxName=Odd" => """{"top_matched_names":[{"taxon":"Odd"}]}""",
        r"taxName=Typed" => """{"top_matched_names":[{"taxid":1,"taxon":5}]}""",
        r"taxName=Lost" => """{"total_matched_names":0}""",
        r"taxName=Empty" => """{"top_matched_names":[]}""",
        r"taxId=1&" => "[]",
        r"taxId=2&" => """{"2":{"taxon":"Loop","parentid":3},"3":{"taxon":"Back","parentid":2}}""",
        r"taxId=3&" => """{"3":{"taxon":"Top"}}""",
        r"taxId=4&" => """{"4":{"taxon":"Same","tax_division":"Same"}}""",
        r"taxId=5&" => """{"5":"text"}""",
        r"taxId=6&" => """{"6":{"taxon":"A","tax_rank":3}}""",
        r"taxId=7&" => """{"7":{"taxon":"Leaf","tax_rank":"species","parentid":"8","tax_division":"Animalia"},"8":{"taxon":"Mid","parentid":null}}""",
    ]
    with_sources(route_http(routes)) do
        @test Taxodist._bold_candidates("Odd") === nothing
        @test Taxodist._bold_candidates("Typed") === nothing
        @test Taxodist._bold_candidates("Lost") === nothing
        @test isempty(Taxodist._bold_candidates("Empty"))
        @test Taxodist._bold_lineage("bold:1") === nothing
        # A cycle is not a lineage.
        @test Taxodist._bold_lineage("bold:2") === nothing
        @test Taxodist._bold_lineage("bold:5") === nothing
        @test Taxodist._bold_lineage("bold:6") === nothing
        # Without a division the lineage starts below the root; a taxon named as
        # its division is not repeated.
        @test Taxodist._bold_lineage("bold:3").nodes == ["Biota", "Top"]
        @test Taxodist._bold_lineage("bold:4").nodes == ["Biota", "Same"]
        lineage = Taxodist._bold_lineage("bold:7")
        @test lineage.nodes == ["Biota", "Animalia", "Mid", "Leaf"]
        @test isequal(lineage.ranks, [missing, missing, missing, "Species"])
        # A request that failed has no lineage.
        @test Taxodist._bold_lineage("bold:9") === nothing
        clear_cache()
        output = capture_stderr(() -> Taxodist._bold_candidates("Odd"; verbose=true))
        @test occursin("Searching BOLD for Odd", output)
        output = capture_stderr(() -> Taxodist._bold_lineage("bold:3"; verbose=true))
        @test occursin("Retrieving lineage of bold:3", output)
    end
    # A chain of 100 taxa is the longest lineage; 101 are a cycle.
    chain(n) = "{" * join(("\"$(i)\":{\"taxon\":\"T$(i)\"" * (i < n ? ",\"parentid\":$(i + 1)" : "") * "}"
                           for i in 1:n), ",") * "}"
    for (n, ok) in ((100, true), (101, false))
        with_sources(route_http([r"taxId=1&" => chain(n)])) do
            lineage = Taxodist._bold_lineage("bold:1")
            @test (lineage !== nothing) == ok
            ok && @test length(lineage.nodes) == 101
        end
    end
end

@testset "Wikidata resolves names, homonyms, and identifiers" begin
    with_sources() do
        res = taxo_resolve(
            ["Homo", "Mus", "Fakeosaurus", "wikidata:Q35255", "wikidata:Q5"];
            source="wikidata", progress=false, ambiguity="first",
        )
        @test res.status == ["resolved", "ambiguous", "unresolved", "resolved", "retrieval_error"]
        @test res.n_candidates[2] == 2
        @test res.lineage[1][1:2] == ["Biota", "Eukaryota"]
        @test last(res.lineage[4]) == "Puma concolor"
        # Wikidata has many unranked clades.
        @test count(ismissing, res.ranks[1]) > 10
        @test last(res.ranks[1]) == "Genus"
        @test Taxodist._source_interval("wikidata") == 1.0
        @test res.source == "Wikidata"
        @test res.source_url == "https://www.wikidata.org"
        # The identifier must be an item.
        @test Taxodist._wikidata_lineage("wikidata:Q1; DROP") === nothing
        @test Taxodist._source_id_pattern("wikidata") == "^wikidata:Q[0-9]+\$"
    end
    # The SPARQL text is sent in the query parameter, encoded like URLencode(reserved = TRUE).
    urls = String[]
    recording = (method, url, headers, body; kwargs...) -> (push!(urls, url); fixture_http(method, url, headers, body))
    with_sources(recording) do
        taxo_resolve("homo"; source="wikidata", progress=false)
    end
    @test urls[1] == "https://query.wikidata.org/sparql?format=json&query=" * Taxodist._url_encode_reserved(
        "SELECT DISTINCT ?item WHERE { ?item wdt:P225 \"Homo\" . ?item wdt:P171 [] . } LIMIT 50",
    )
    @test occursin("wd%3AQ", urls[2])
    @test occursin("wdt%3AP171%2A%20%3Ft%20.", urls[2])
end

@testset "Wikidata handles unexpected answers, several parents, and verbose messages" begin
    function row(t, name; parent=nothing, rank=nothing)
        item(q) = """{"type":"uri","value":"http://www.wikidata.org/entity/$(q)"}"""
        lit(x) = """{"type":"literal","value":"$(x)"}"""
        fields = ["\"t\":" * item(t), "\"name\":" * lit(name)]
        parent === nothing || push!(fields, "\"parent\":" * item(parent))
        rank === nothing || push!(fields, "\"rank\":" * lit(rank))
        return "{" * join(fields, ",") * "}"
    end
    answer(rows) = """{"results":{"bindings":[$(join(rows, ","))]}}"""
    lineage_rows = [
        row("Q10", "Leaf"; parent="Q30", rank="species"), row("Q10", "Leaf"; parent="Q20", rank="species"),
        row("Q20", "Mid"; parent="Q40", rank="clade"), row("Q30", "Other"; parent="Q40"), row("Q40", "Biota"),
    ]
    routes = [
        r"wdt%3AP225%20%22Odd%22" => """{"results":{"bindings":[{"item":{"value":"http://x/notanitem"}}]}}""",
        r"wdt%3AP225%20%22Typed%22" => """{"results":{"bindings":[{"item":{"value":5}}]}}""",
        r"wdt%3AP225%20%22Nothing%22" => """{"results":{"bindings":[{}]}}""",
        r"wdt%3AP225%20%22Lost%22" => """{"results":{}}""",
        r"wdt%3AP225%20%22Quote%22" => """{"results":{"bindings":[{"item":{"value":"http://x/Q7"}}]}}""",
        r"wd%3AQ10%20" => answer(lineage_rows),
        r"wd%3AQ11%20" => answer([row("Q99", "Elsewhere")]),
        r"wd%3AQ12%20" => answer(["""{"t":{"value":"http://x/Q12"}}"""]),
        r"wd%3AQ13%20" => """{"results":{"bindings":{}}}""",
        # A cycle of parents ends the lineage, which has no "Biota": a root is added.
        r"wd%3AQ14%20" => answer([row("Q14", "A"; parent="Q15", rank="genus"), row("Q15", "B"; parent="Q14")]),
        r"wd%3AQ16%20" => answer([row("Q16", "Odd"; parent="Q17"), row("not-an-item", "X"; parent="Q16")]),
    ]
    with_sources(route_http(routes)) do
        @test Taxodist._wikidata_candidates("Odd") === nothing
        @test Taxodist._wikidata_candidates("Typed") === nothing
        @test Taxodist._wikidata_candidates("Nothing") === nothing
        @test Taxodist._wikidata_candidates("Lost") === nothing
        # Quotes are removed from the name, which is capitalised.
        found = Taxodist._wikidata_candidates("q\"uo\\te")
        @test [(candidate.id, candidate.name) for candidate in found] == [("wikidata:Q7", "Quote")]
        # Of several parents the lowest item number is followed; the clade has no
        # rank; the chain reaches "Biota", so no root is added.
        lineage = Taxodist._wikidata_lineage("wikidata:Q10")
        @test lineage.nodes == ["Biota", "Mid", "Leaf"]
        @test isequal(lineage.ranks, [missing, missing, "Species"])
        # The taxon must be in its own lineage; rows must be complete.
        @test Taxodist._wikidata_lineage("wikidata:Q11") === nothing
        @test Taxodist._wikidata_lineage("wikidata:Q12") === nothing
        @test Taxodist._wikidata_lineage("wikidata:Q13") === nothing
        @test Taxodist._wikidata_lineage("wikidata:Q99") === nothing   # a failed request
        cyclic = Taxodist._wikidata_lineage("wikidata:Q14")
        @test cyclic.nodes == ["Biota", "B", "A"]
        @test Taxodist._wikidata_lineage("wikidata:Q16").nodes == ["Biota", "Odd"]
        clear_cache()
        output = capture_stderr(() -> Taxodist._wikidata_candidates("Odd"; verbose=true))
        @test occursin("Searching Wikidata for Odd", output)
        output = capture_stderr(() -> Taxodist._wikidata_lineage("wikidata:Q10"; verbose=true))
        @test occursin("Retrieving lineage of wikidata:Q10", output)
    end
end

@testset "IRMNG, BOLD, and Wikidata records survive save_cache and load_cache" begin
    with_sources(fixture_http) do
        taxo_resolve(["Homo", "Anatotitan"]; source="irmng", progress=false)
        taxo_resolve(["Homo", "Homo sapiens"]; source="bold", progress=false)
        taxo_resolve(["Homo", "Mus"]; source="wikidata", progress=false)
        snapshot = Taxodist._cache_snapshot()
        for kind in ("irmng_cand", "irmng_lin", "bold_cand", "bold_lin", "wikidata_cand", "wikidata_lin")
            @test any(key -> startswith(key, "src_$(kind)_"), keys(snapshot))
        end
        mktempdir() do directory
            file = joinpath(directory, "cache.json")
            redirect_stderr(devnull) do
                save_cache(file)
                clear_cache()
                load_cache(file)
            end
            for (key, value) in snapshot
                startswith(key, "src_") || continue
                @test isequal(Taxodist._taxodist_cache[key], value)
            end
            Taxodist._http_request[] = failing_http
            for source in ("irmng", "bold", "wikidata")
                res = taxo_resolve(["Homo"]; source=source, progress=false, ambiguity="first")
                @test res.status == ["resolved"]
            end
        end
    end
    value = Taxodist._source_cache_value
    for source in ("irmng", "bold", "wikidata")
        @test_throws r"malformed source entry" value("src_$(source)_lin_1", JSON3.read("[1]"))
        @test_throws r"malformed source entry" value(
            "src_$(source)_cand_x", JSON3.read("""[{"id": "$(source):1", "name": null, "synonym": false}]"""),
        )
    end
end

@testset "Malformed IRMNG, BOLD, and Wikidata responses are retrieval errors" begin
    for body in ("{}", "\"x\"", "42", "[1, 2]", """{"results": "x"}""", """{"results": [{"key": null}]}""",
                 """{"result": 5}""", """{"top_matched_names": {}}""")
        for source in ("irmng", "bold", "wikidata")
            @test malformed_status(source, "Homo", [r"." => body]) == ["retrieval_error"]
        end
    end
    for id in ("irmng:1", "bold:1", "wikidata:Q1")
        source = first(split(id, ":"))
        for body in ("[]", "{}", "\"x\"", "42")
            @test malformed_status(source, id, [r"." => body]) == ["retrieval_error"]
        end
    end
    # A failed request is a retrieval error too.
    for source in ("irmng", "bold", "wikidata")
        @test malformed_status(source, "Homo", [r"." => (status=500, text="")]) == ["retrieval_error"]
    end
end

@testset "Malformed responses never throw out of a mixed resolution" begin
    routes = [
        r"AphiaRecordsByName/Bad" => """[{"AphiaID": 1}]""",
        r"AphiaRecordsByName/Fine" => """[{"AphiaID": 2, "scientificname": "Fine", "status": "accepted"}]""",
        r"ByAphiaID/2$" => """{"scientificname": "Fine"}""",
    ]
    with_sources(route_http(routes)) do
        res = taxo_resolve(["Bad", "Fine"]; source="worms", progress=false)
        @test res.status == ["retrieval_error", "resolved"]
    end
end

@testset "The Catalogue of Life release also comes from TAXODIST_COL_DATASET" begin
    original_setting = Taxodist.COL_DATASET[]
    original_env = get(ENV, "TAXODIST_COL_DATASET", nothing)
    try
        delete!(ENV, "TAXODIST_COL_DATASET")
        Taxodist.COL_DATASET[] = "3LR"
        @test Taxodist._col_dataset() == "3LR"
        Taxodist.COL_DATASET[] = "317052"
        @test Taxodist._col_dataset() == "317052"
        # The environment variable wins over the setting, unless it is empty.
        ENV["TAXODIST_COL_DATASET"] = "ABC1"
        @test Taxodist._col_dataset() == "ABC1"
        ENV["TAXODIST_COL_DATASET"] = ""
        @test Taxodist._col_dataset() == "317052"
        # The same validation applies to the variable.
        ENV["TAXODIST_COL_DATASET"] = "not a key"
        @test_throws r"must be one ChecklistBank dataset key" Taxodist._col_dataset()
        # Short names become the numeric key, whatever the case; keys are unchanged.
        delete!(ENV, "TAXODIST_COL_DATASET")
        for (alias, key) in ("wfo" => "2004", "fungorum" => "2073", "lpsn" => "2015",
                             "unite" => "30477", "algaebase" => "304756", "ioc" => "2036",
                             "clements" => "2013", "mdd" => "9802", "reptiles" => "1008",
                             "fishbase" => "1010", "eschmeyer" => "316854", "ictv" => "1014",
                             "osf" => "1021", "nemys" => "2302", "spiders" => "56185",
                             "ants" => "54937", "odonata" => "1020", "collembola" => "316842",
                             "forams" => "1157", "ostracoda" => "1175", "plecoptera" => "1065",
                             "mollusca" => "1130")
            Taxodist.COL_DATASET[] = alias
            @test Taxodist._col_dataset() == key
            Taxodist.COL_DATASET[] = uppercase(alias)
            @test Taxodist._col_dataset() == key
            ENV["TAXODIST_COL_DATASET"] = titlecase(alias)
            @test Taxodist._col_dataset() == key
            delete!(ENV, "TAXODIST_COL_DATASET")
        end
        Taxodist.COL_DATASET[] = "3LR"
        @test Taxodist._col_dataset() == "3LR"
        Taxodist.COL_DATASET[] = "317052"
        ENV["TAXODIST_COL_DATASET"] = "ABC1"
        seen = String[]
        request = function (method, url, headers, body; kwargs...)
            push!(seen, url)
            return source_response("""{"result":[]}""")
        end
        with_sources(request) do
            Taxodist._col_candidates("Homo")
        end
        @test any(url -> occursin("/dataset/ABC1/nameusage/search", url), seen)
    finally
        Taxodist.COL_DATASET[] = original_setting
        original_env === nothing ? delete!(ENV, "TAXODIST_COL_DATASET") : (ENV["TAXODIST_COL_DATASET"] = original_env)
    end
end

@testset "Diagnostics go to stderr, displays to stdout" begin
    with_sources() do
        stdout_text = capture_stdout(() -> capture_stderr(() -> taxo_resolve("Homo"; source="gbif", verbose=true)))
        @test isempty(stdout_text)
        text = capture_stderr(() -> taxo_resolve("Mus"; source="col", verbose=true))
        @test occursin("Searching the Catalogue of Life for Mus", text)
        @test occursin("Resolving taxa [1/1]: Mus", text)
    end
    res = taxo_from_lineages(["a" => ["Root", "A"], "b" => ["Root", "B"]])
    shown = capture_stdout(() -> show(stdout, MIME"text/plain"(), res))
    @test occursin("TaxodistResolution", shown)
end

@testset "The user agent names the package, its version, and the language" begin
    @test Taxodist._user_agent == "taxodist/$(Taxodist.TAXODIST_VERSION) (Julia; +https://taxodist.github.io)"
    @test occursin(r"^taxodist/\d+\.\d+\.\d+\S* \(Julia; \+https://taxodist\.github\.io\)$", Taxodist._user_agent)
end

@testset "The NCBI API key comes from the setting, then NCBI_API_KEY" begin
    original_setting = Taxodist.NCBI_API_KEY[]
    original_env = get(ENV, "NCBI_API_KEY", nothing)
    try
        Taxodist.NCBI_API_KEY[] = nothing
        ENV["NCBI_API_KEY"] = "from-env"
        @test Taxodist._ncbi_api_key() == "from-env"
        Taxodist.NCBI_API_KEY[] = "from-setting"
        @test Taxodist._ncbi_api_key() == "from-setting"
        Taxodist.NCBI_API_KEY[] = nothing
        delete!(ENV, "NCBI_API_KEY")
        @test Taxodist._ncbi_api_key() == ""
    finally
        Taxodist.NCBI_API_KEY[] = original_setting
        original_env === nothing ? delete!(ENV, "NCBI_API_KEY") : (ENV["NCBI_API_KEY"] = original_env)
    end
end
# -- ITIS, iNaturalist, and the Paleobiology Database -------------------------

@testset "ITIS, iNaturalist, and PBDB resolve names, synonyms, and identifiers" begin
    with_sources() do
        itis = taxo_resolve(["Homo", "Felis concolor", "180092", "itis:180091"]; source="itis", progress=false)
        @test itis.status == ["resolved", "resolved", "resolved", "resolved"]
        @test itis.id[2] == "itis:552479"           # the synonym resolves to its accepted taxon
        @test itis.lineage[3][1] == "Biota"
        @test last(itis.lineage[3]) == "Homo sapiens"
        @test itis.source == "Integrated Taxonomic Information System (ITIS)"
        inat = taxo_resolve(["Felis concolor coryi", "inat:43584", "43583"]; source="inat", progress=false)
        @test inat.id[1] == "inat:143589"           # an inactive taxon stands for its replacement
        @test inat.resolved_name[1] == "Puma concolor couguar"
        @test inat.source == "iNaturalist Taxonomy"
        @test inat.lineage[2][1] == "Biota"
        pbdb = taxo_resolve(["Homo", "Anatotitan", "pbdb:38613"]; source="pbdb", progress=false)
        @test pbdb.lineage[1][1] == "Biota"
        @test !("Life" in pbdb.lineage[1])
        @test any(ismissing, pbdb.ranks[3])         # unranked clades have a missing rank
        @test pbdb.source == "The Paleobiology Database"
        @test pbdb.source_url == "https://paleobiodb.org"
    end
end

@testset "The new sources follow the contract: URLs, intervals, messages" begin
    urls = String[]
    request = function (method, url, headers, body; kwargs...)
        push!(urls, url)
        return fixture_http(method, url, headers, body; kwargs...)
    end
    with_sources(request) do
        taxo_resolve(["Homo", "itis:180092"]; source="itis", progress=false)
        taxo_resolve("Homo"; source="inat", progress=false)
        taxo_resolve("Homo"; source="pbdb", progress=false)
    end
    @test any(==("https://services.itis.gov/?wt=json&rows=100&fl=tsn%2CnameWInd%2Cusage%2CacceptedTSN&q=nameWOInd%3A%22Homo%22"), urls)
    @test any(==("https://services.itis.gov/?wt=json&rows=100&fl=tsn%2ChierarchySoFarWRanks&q=tsn%3A180092"), urls)
    @test any(==("https://api.inaturalist.org/v1/taxa/autocomplete?q=Homo&per_page=30&is_active=any"), urls)
    @test any(==("https://paleobiodb.org/data1.2/taxa/list.json?name=Homo&rel=exact&vocab=pbdb"), urls)
    @test any(==("https://paleobiodb.org/data1.2/taxa/list.json?id=txn%3A40901&rel=all_parents&vocab=pbdb"), urls)
    original = Taxodist.MIN_INTERVAL[]
    try
        Taxodist.MIN_INTERVAL[] = 0.0
        @test Taxodist._source_interval("inat") == 1.0
        @test Taxodist._source_interval("pbdb") == 0.0
        Taxodist.MIN_INTERVAL[] = 2.5
        @test Taxodist._source_interval("inat") == 2.5
    finally
        Taxodist.MIN_INTERVAL[] = original
    end
    with_sources() do
        text = capture_stderr(() -> taxo_resolve("Homo"; source="itis", progress=false, verbose=true))
        @test occursin("Searching ITIS for Homo...", text)
        @test occursin("Retrieving lineage of itis:", text)
        text = capture_stderr(() -> taxo_resolve("Homo"; source="inat", progress=false, verbose=true))
        @test occursin("Searching iNaturalist for Homo...", text)
        @test occursin("Retrieving lineage of inat:", text)
        text = capture_stderr(() -> taxo_resolve("Homo"; source="pbdb", progress=false, verbose=true))
        @test occursin("Searching the Paleobiology Database for Homo...", text)
        @test occursin("Retrieving lineage of pbdb:", text)
        # A double quote in a name does not break the ITIS query.
        @test taxo_resolve("Ho\"mo"; source="itis", progress=false).status == ["resolved"]
    end
end

@testset "Malformed ITIS responses are retrieval errors" begin
    docs(body) = """{"response": {"docs": $(body)}}"""
    for body in ("[]", "{}", "\"x\"", """{"response": []}""", "{\"response\": {\"docs\": {}}}",
                 docs("""[{"nameWInd": "A"}]"""), docs("""[{"tsn": "1"}]"""), docs("[3]"),
                 docs("""[{"tsn": "1", "nameWInd": "A", "acceptedTSN": []}]"""),
                 docs("""[{"tsn": "1", "nameWInd": "A", "acceptedTSN": [{}]}]"""),
                 docs("""[{"tsn": "1", "nameWInd": "A", "acceptedTSN": "2"}]"""))
        @test malformed_status("itis", "A", [r"nameWOInd" => body]) == ["retrieval_error"]
    end
    @test malformed_status("itis", "A", [r"nameWOInd" => docs("[]")]) == ["unresolved"]
    for body in ("[]", docs("[]"), docs("[3]"), docs("""[{"tsn": "1"}]"""),
                 docs("""[{"hierarchySoFarWRanks": []}]"""), docs("""[{"hierarchySoFarWRanks": [3]}]"""),
                 docs("""[{"hierarchySoFarWRanks": ["1:\$"]}]"""), docs("""[{"hierarchySoFarWRanks": [""]}]"""),
                 docs("""[{"hierarchySoFarWRanks": ["1:\$Kingdom:Animalia\$Nocolon\$"]}]"""),
                 docs("""[{"hierarchySoFarWRanks": ["1:\$Kingdom:Animalia\$\$Genus:A\$"]}]"""))
        @test malformed_status("itis", "itis:1", [r"q=tsn" => body]) == ["retrieval_error"]
    end
    good = docs("""[{"hierarchySoFarWRanks": ["1:\$Kingdom:Animalia\$Genus:Homo: x\$"]}]""")
    with_sources(route_http([r"q=tsn" => good])) do
        lineage = Taxodist._itis_lineage("itis:1")
        @test lineage.nodes == ["Biota", "Animalia", "Homo: x"]
        @test isequal(lineage.ranks, [missing, "Kingdom", "Genus"])
    end
end

@testset "Malformed iNaturalist responses are retrieval errors" begin
    for body in ("[]", "{}", """{"results": {}}""", """{"results": [3]}""", """{"results": [{"id": 1}]}""",
                 """{"results": [{"name": "A", "is_active": true}]}""",
                 """{"results": [{"name": "A", "is_active": true, "id": "x"}]}""",
                 """{"results": [{"name": "A", "is_active": true, "id": true}]}""",
                 """{"results": [{"name": "A", "is_active": false, "current_synonymous_taxon_ids": "7"}]}""",
                 """{"results": [{"name": "A", "is_active": false, "current_synonymous_taxon_ids": ["x"]}]}""")
        @test malformed_status("inat", "A", [r"autocomplete" => body]) == ["retrieval_error"]
    end
    # Inactive taxa without a replacement are dropped; float identifiers work.
    rows = """{"results": [{"name": "A", "is_active": false, "current_synonymous_taxon_ids": null},
                           {"name": "B", "is_active": true, "id": 5.0}]}"""
    with_sources(route_http([r"autocomplete" => rows])) do
        @test [candidate.id for candidate in Taxodist._inat_candidates("A")] == ["inat:5"]
    end
    @test malformed_status("inat", "A", [r"autocomplete" => """{"results": []}"""]) == ["unresolved"]
    taxon(body) = [r"/taxa/1$" => body]
    for body in ("[]", "{}", """{"results": {}}""", """{"results": []}""", """{"results": [3]}""",
                 """{"results": [{"rank": "genus"}]}""", """{"results": [{"name": "A", "ancestors": {}}]}""",
                 """{"results": [{"name": "A", "rank": 3}]}""",
                 """{"results": [{"name": "A", "ancestors": [{"rank": "kingdom"}]}]}""",
                 """{"results": [{"name": "A", "ancestors": [{"name": "B", "rank": 3}]}]}""")
        @test malformed_status("inat", "inat:1", taxon(body)) == ["retrieval_error"]
    end
    with_sources(route_http(taxon("""{"results": [{"name": "A", "ancestors": [{"name": "B"}]}]}"""))) do
        lineage = Taxodist._inat_lineage("inat:1")
        @test lineage.nodes == ["Biota", "B", "A"]
        @test isequal(lineage.ranks, [missing, missing, missing])
    end
end

@testset "Malformed PBDB responses are retrieval errors" begin
    for body in ("[]", "{}", """{"records": {}}""", """{"records": [3]}""", """{"records": [{"orig_no": "1"}]}""",
                 """{"records": [{"taxon_name": "A"}]}""",
                 """{"records": [{"orig_no": "1", "accepted_no": [], "taxon_name": "A"}]}""")
        @test malformed_status("pbdb", "A", [r"name=" => body]) == ["retrieval_error"]
    end
    with_sources(route_http([r"name=" => """{"records": [{"orig_no": 1, "taxon_name": "A"},
                                                          {"orig_no": "2", "accepted_no": 1, "taxon_name": "B"}]}"""])) do
        @test [candidate.id for candidate in Taxodist._pbdb_candidates("A")] == ["pbdb:1"]
    end
    parents(body) = [r"rel=all_parents" => body]
    row(no, name, rank="genus") = """{"orig_no": "$(no)", "taxon_name": "$(name)", "taxon_rank": "$(rank)"}"""
    for body in ("[]", "{}", """{"records": {}}""", """{"records": []}""", """{"records": [3]}""",
                 # the last record is not the taxon
                 """{"records": [$(row(2, "A"))]}""",
                 # only PBDB's root: a lineage of just "Biota" would be bogus
                 """{"records": [$(row(1, "Life", "unranked clade"))]}""",
                 """{"records": [$(row(0, "X")), {"orig_no": "1"}]}""",
                 """{"records": [$(row(0, "X")), {"orig_no": "1", "taxon_name": "A", "taxon_rank": 3}]}""")
        @test malformed_status("pbdb", "pbdb:1", parents(body)) == ["retrieval_error"]
    end
    good = """{"records": [$(row(0, "Life", "unranked clade")), $(row(5, "Dinosauria", "unranked clade")),
                           $(row(6, "Aves", "informal")), {"orig_no": "1", "taxon_name": "A"}]}"""
    with_sources(route_http(parents(good))) do
        lineage = Taxodist._pbdb_lineage("pbdb:1")
        @test lineage.nodes == ["Biota", "Dinosauria", "Aves", "A"]
        @test isequal(lineage.ranks, [missing, missing, missing, missing])
    end
    # Without PBDB's own root the records are used as they are.
    with_sources(route_http(parents("""{"records": [$(row(1, "A"))]}"""))) do
        @test Taxodist._pbdb_lineage("pbdb:1").nodes == ["Biota", "A"]
    end
end

@testset "Records of ITIS, iNaturalist, and PBDB survive save_cache and load_cache" begin
    with_sources() do
        for source in ("itis", "inat", "pbdb")
            taxo_resolve(["Homo", "Fakeosaurus"]; source=source, progress=false)
        end
        snapshot = Taxodist._cache_snapshot()
        mktempdir() do directory
            file = joinpath(directory, "cache.json")
            redirect_stderr(devnull) do
                save_cache(file)
                clear_cache()
                load_cache(file)
            end
            for (key, value) in snapshot
                startswith(key, "src_") || continue
                @test isequal(Taxodist._taxodist_cache[key], value)
            end
            Taxodist._http_request[] = failing_http
            for source in ("itis", "inat", "pbdb")
                @test taxo_resolve("Homo"; source=source, progress=false).status == ["resolved"]
            end
        end
    end
end
# -- Genome Taxonomy Database --------------------------------------------------

@testset "GTDB resolves names at every rank and identifiers" begin
    urls = String[]
    request = function (method, url, headers, body; kwargs...)
        push!(urls, url)
        return fixture_http(method, url, headers, body; kwargs...)
    end
    with_sources(request) do
        res = taxo_resolve(
            ["escherichia", "Escherichia coli", "Pseudomonadota", "Fakeosaurus", "gtdb:g__Bacillus"];
            source="gtdb", progress=false,
        )
        @test res.status == ["resolved", "resolved", "resolved", "unresolved", "resolved"]
        @test res.id[[1, 2, 3, 5]] == ["gtdb:g__Escherichia", "gtdb:s__Escherichia coli",
                                       "gtdb:p__Pseudomonadota", "gtdb:g__Bacillus"]
        @test res.lineage[1][1:3] == ["Biota", "Bacteria", "Pseudomonadota"]
        @test isequal(res.ranks[2], [missing, "Domain", "Phylum", "Class", "Order", "Family", "Genus", "Species"])
        @test res.resolved_name[3] == "Pseudomonadota"
        @test res.source == "Genome Taxonomy Database (GTDB)"
        @test res.source_url == "https://gtdb.ecogenomic.org"
        # Names are looked up directly, from the genus up; a space means a species.
        @test "https://gtdb-api.ecogenomic.org/taxonomy/partial/g__Escherichia" in urls
        @test "https://gtdb-api.ecogenomic.org/taxonomy/partial/s__Escherichia%20coli" in urls
        @test "https://gtdb-api.ecogenomic.org/taxonomy/partial/p__Pseudomonadota" in urls
        @test !any(url -> occursin("s__Escherichia%20coli", url) && occursin("g__Escherichia%20", url), urls)
    end
    @test Taxodist._url_encode_reserved("a b/c_d-e.f~g\u00e9") == "a%20b%2Fc_d-e.f~g%C3%A9"
end

@testset "GTDB handles unexpected answers and verbose messages" begin
    nothing_json = """{"d":null,"p":null,"c":null,"o":null,"f":null,"g":null,"s":null}"""
    missing_name = (status=404, text="""{"detail":"Not Found"}""")
    routes = [
        r"partial/g__Odd$" => """{"d":"Bacteria"}""",
        r"partial/g__Typed$" => """{"d":1,"p":null,"c":null,"o":null,"f":null,"g":null,"s":null}""",
        r"partial/g__Broken$" => (status=500, text=""),
        r"partial/g__Notjson$" => "[1, 2]",
        r"partial/d__Dom$" => nothing_json,
        r"partial/g__Dom$" => missing_name,
        r"partial/f__Dom$" => missing_name,
        r"partial/o__Dom$" => missing_name,
        r"partial/c__Dom$" => missing_name,
        r"partial/p__Dom$" => missing_name,
    ]
    with_sources(route_http(routes)) do
        @test Taxodist._gtdb_candidates("Odd") === nothing
        @test Taxodist._gtdb_candidates("Typed") === nothing
        @test Taxodist._gtdb_candidates("Broken") === nothing
        @test Taxodist._gtdb_candidates("Notjson") === nothing
        @test Taxodist._gtdb_lineage("gtdb:g__Odd") === nothing
        @test Taxodist._gtdb_lineage("gtdb:g__Missing") === nothing   # no route: a failed request
        # A domain has no partial taxonomy: the taxon itself is added.
        res = taxo_resolve("Dom"; source="gtdb", progress=false)
        @test res.id == ["gtdb:d__Dom"]
        @test res.lineage[1] == ["Biota", "Dom"]
        @test isequal(res.ranks[1], [missing, "Domain"])
        clear_cache()
        output = capture_stderr(() -> Taxodist._gtdb_candidates("Dom"; verbose=true))
        @test occursin("Searching the Genome Taxonomy Database for Dom", output)
        output = capture_stderr(() -> Taxodist._gtdb_lineage("gtdb:d__Dom"; verbose=true))
        @test occursin("Retrieving lineage of gtdb:d__Dom", output)
    end
    for body in ("[]", "{}", "\"x\"", "42")
        @test malformed_status("gtdb", "Homo", [r"partial/" => body]) == ["retrieval_error"]
        @test malformed_status("gtdb", "gtdb:g__X", [r"partial/" => body]) == ["retrieval_error"]
    end
    # Unknown at every rank, whatever the body of the 404.
    @test malformed_status("gtdb", "Homo", [r"partial/" => missing_name]) == ["unresolved"]
    # A lineage that ends with the taxon is not extended.
    with_sources(fixture_http) do
        @test Taxodist._gtdb_lineage("gtdb:g__Escherichia").nodes[end] == "Escherichia"
        @test count(==("Escherichia"), Taxodist._gtdb_lineage("gtdb:g__Escherichia").nodes) == 1
    end
end

@testset "GTDB records survive save_cache and load_cache" begin
    with_sources() do
        taxo_resolve(["Escherichia", "Fakeosaurus"]; source="gtdb", progress=false)
        snapshot = Taxodist._cache_snapshot()
        mktempdir() do directory
            file = joinpath(directory, "cache.json")
            redirect_stderr(devnull) do
                save_cache(file)
                clear_cache()
                load_cache(file)
            end
            for (key, value) in snapshot
                startswith(key, "src_") || continue
                @test isequal(Taxodist._taxodist_cache[key], value)
            end
            Taxodist._http_request[] = failing_http
            @test taxo_resolve("Escherichia"; source="gtdb", progress=false).status == ["resolved"]
        end
    end
end

# -- Fuzzy matching of names ---------------------------------------------------

@testset "fuzzy=true resolves misspelled names in the sources that match them" begin
    cases = [
        (source="gbif", typo="Homo sapiem", fixed="Homo sapiens", id="gbif:2436436"),
        (source="worms", typo="Delphinus delfis", fixed="Delphinus delphis", id="worms:137094"),
        (source="irmng", typo="Tyrannosaurus rexx", fixed="Tyrannosaurus rex", id="irmng:11241064"),
        (source="ott", typo="Quercus roburr", fixed="Quercus robur", id="ott:239659"),
    ]
    for case in cases
        with_sources() do
            names = [case.typo, "Fakeosaurus inventus"]
            res = taxo_resolve(names; source=case.source, progress=false, fuzzy=true, ambiguity="first")
            @test res.status == ["resolved", "unresolved"]
            @test res.input[1] == case.typo
            @test res.id[1] == case.id
            @test res.resolved_name[1] == case.fixed
            @test res.fuzzy.input == [case.typo]
            @test res.fuzzy.matched == [case.fixed]
            @test 1 <= res.fuzzy.distance[1] <= 2
            # Without fuzzy, the misspelled name is unknown; with a smaller
            # distance the match is refused.
            plain = taxo_resolve(names; source=case.source, progress=false)
            @test plain.status == ["unresolved", "unresolved"]
            @test plain.fuzzy === nothing
            strict = taxo_resolve(
                names; source=case.source, progress=false, fuzzy=true, max_distance=0,
            )
            @test strict.status == ["unresolved", "unresolved"]
            @test nrow(strict.fuzzy) == 0
        end
    end
end

@testset "fuzzy=true in sources without approximate matching goes through the GBIF Backbone" begin
    for source in ("col", "itis", "inat", "pbdb", "bold", "wikidata")
        with_sources() do
            res = taxo_resolve("Homo sapiem"; source=source, progress=false, fuzzy=true, ambiguity="first")
            @test res.status == ["resolved"]
            @test res.resolved_name[1] == "Homo sapiens"
            @test res.fuzzy.matched == ["Homo sapiens"]
            @test res.fuzzy.distance == [2]
            plain = taxo_resolve("Homo sapiem"; source=source, progress=false)
            @test plain.status == ["unresolved"]
        end
    end
end

@testset "name correction through GBIF handles failures and empty proposals" begin
    with_sources() do
        # GBIF proposes nothing: no candidates, and no error.
        none = Taxodist._corrected_candidates("col", ["Fakeosaurus inventus"], 2)
        @test isempty(none["Fakeosaurus inventus"])
        # GBIF fails: the name is absent.
        Taxodist._http_request[] = failing_http
        @test !haskey(Taxodist._corrected_candidates("col", ["Homo sapiem2"], 2), "Homo sapiem2")
    end
    # The source fails for every proposed name.
    routes = ["/species/match?" => """{"usageKey":1,"canonicalName":"Homo sapiens","matchType":"FUZZY","status":"ACCEPTED"}"""]
    with_sources(route_http(routes)) do
        @test !haskey(Taxodist._corrected_candidates("col", ["Homo sapiem"], 2), "Homo sapiem")
    end
end

@testset "name correction keeps unique candidates with a name within the distance" begin
    match_answer = """{"usageKey":1,"canonicalName":"Homo sapiens","matchType":"FUZZY","status":"ACCEPTED","alternatives":[{"usageKey":2,"canonicalName":"Homo sapient","matchType":"FUZZY","status":"ACCEPTED"}]}"""
    search(ids) = """{"esearchresult":{"idlist":$(ids)}}"""
    taxon(id, name) = "<Taxon><TaxId>$(id)</TaxId><ScientificName>$(name)</ScientificName><Rank>species</Rank></Taxon>"
    routes = [
        "/species/match?" => match_answer,
        "sapiens%22" => search("[\"1\",\"2\",\"4\"]"),
        "sapient%22" => search("[\"1\"]"),
        "efetch.fcgi" => "<TaxaSet>" * taxon(1, "Homo sapiens") * taxon(4, "Elsewhere") * "</TaxaSet>",
    ]
    # Both proposed names find the same taxon (listed once); a taxon without
    # a retrievable name and one too far from the original name are dropped.
    with_sources(route_http(routes)) do
        found = Taxodist._corrected_candidates("ncbi", ["Homo sapiem"], 2)["Homo sapiem"]
        @test [c.id for c in found] == ["ncbi:1"]
        @test found[1].distance == 2
    end
end

@testset "fuzzy matching leaves exact names alone and validates its arguments" begin
    with_sources() do
        output = capture_stderr() do
            res = taxo_resolve(
                ["Homo sapiem", "gbif:2436436"]; source="gbif", progress=false, fuzzy=true,
                verbose=true,
            )
            @test res.status == ["resolved", "resolved"]
            @test nrow(res.fuzzy) == 1
        end
        @test occursin("Matched \"Homo sapiem\" approximately to \"Homo sapiens\"", output)
        # A match outside the clade asked for is not a resolution.
        outside = taxo_resolve(
            "Homo sapiem"; source="gbif", progress=false, fuzzy=true, within="Plantae",
        )
        @test outside.status == ["unresolved"]
        @test nrow(outside.fuzzy) == 0
        # The same input twice is matched once and reported twice.
        twice = taxo_resolve(
            ["Homo sapiem", "Homo sapiem"]; source="gbif", progress=false, fuzzy=true,
        )
        @test twice.fuzzy.input == ["Homo sapiem", "Homo sapiem"]
        @test_throws ArgumentError taxo_resolve("Homo"; fuzzy=nothing)
        @test_throws r"fuzzy must be true or false" taxo_resolve("Homo"; fuzzy=1)
        @test_throws r"non-negative" taxo_resolve("Homo"; source="gbif", max_distance=-1)
        @test_throws r"non-negative" taxo_resolve("Homo"; source="gbif", max_distance="a")
        @test_throws r"non-negative" taxo_resolve("Homo"; source="gbif", max_distance=NaN)
        # GTDB has no fixture for the corrected name: the source fails, and
        # the name is a retrieval error (as without fuzzy), not an exception.
        gtdb = taxo_resolve("Homo sapiem"; source="gtdb", progress=false, fuzzy=true)
        @test gtdb.status == ["retrieval_error"]
        @test nrow(gtdb.fuzzy) == 0
        @test_throws r"not available for the source \"taxonomicon\"" taxo_resolve("Homo"; fuzzy=true)
    end
end

@testset "fuzzy matching ignores unexpected answers and matches of other names" begin
    routes = [
        "name=Bad%20name" => """{"matchType":"NONE"}""",
        "name=Far%20away" => """{"usageKey":1,"canonicalName":"Something else","matchType":"FUZZY","status":"ACCEPTED","alternatives":[{"usageKey":2,"canonicalName":"Far awaay","status":"SYNONYM","acceptedUsageKey":3,"matchType":"FUZZY"}]}""",
        "name=Odd" => """{"usageKey":"x","canonicalName":1}""",
        "name=Typed" => """{"usageKey":true,"canonicalName":"Typed"}""",
        "name=Lost" => (status=500, text=""),
        "name=List" => "[1]",
        "scientificnames%5B%5D=Gone" => (status=204, text=""),
        "scientificnames%5B%5D=Odd" => """[[{"AphiaID":1}]]""",
        "scientificnames%5B%5D=Null" => "[null]",
        "scientificnames%5B%5D=Empty" => "[]",
        "scientificnames%5B%5D=Scalar" => "[1]",
        "scientificnames%5B%5D=Broken" => (status=500, text=""),
    ]
    with_sources(route_http(routes)) do
        @test isempty(Taxodist._gbif_fuzzy("Bad name"))
        # The match of another name is refused by distance; a synonym's match
        # counts with the accepted taxon's identifier.
        far = Taxodist._fuzzy_candidates("gbif", ["Far away"], 2)["Far away"]
        @test [c.id for c in far] == ["gbif:3"]
        @test far[1].distance == 1
        @test isempty(Taxodist._gbif_fuzzy("Odd"))
        @test Taxodist._gbif_fuzzy("Typed") === nothing
        @test Taxodist._gbif_fuzzy("Lost") === nothing
        @test Taxodist._gbif_fuzzy("List") === nothing
        for source in ("worms", "irmng")
            @test isempty(Taxodist._aphia_fuzzy(source, "Gone"))
            @test Taxodist._aphia_fuzzy(source, "Odd") === nothing
            @test isempty(Taxodist._aphia_fuzzy(source, "Null"))
            @test Taxodist._aphia_fuzzy(source, "Empty") === nothing
            @test Taxodist._aphia_fuzzy(source, "Scalar") === nothing
            @test Taxodist._aphia_fuzzy(source, "Broken") === nothing
        end
        @test !haskey(Taxodist._fuzzy_candidates("gbif", ["Lost"], 2), "Lost")
    end
    # An alternative that is not a record makes the answer unusable.
    weird = ["name=Weird" => """{"usageKey":1,"canonicalName":"Weird","alternatives":[1]}"""]
    with_sources(route_http(weird)) do
        @test Taxodist._gbif_fuzzy("Weird") === nothing
    end
    with_sources(route_http(routes)) do
        output = capture_stderr(() -> Taxodist._gbif_fuzzy("Bad name"; verbose=true))
        @test occursin("approximately in the GBIF", output)
        output = capture_stderr(() -> Taxodist._aphia_fuzzy("irmng", "Gone"; verbose=true))
        @test occursin("approximately in IRMNG", output)
    end
    @test Taxodist._name_distance("Homo sapiem", "homo SAPIENS") == 2
    @test Taxodist._name_distance("", "abc") == 3
    @test Taxodist._name_distance("kitten", "sitting") == 3
end

@testset "the distance of an approximate match is measured against the synonym written" begin
    routes = [
        "scientificnames%5B%5D=Homo%20sapiens" => """[[
            {"AphiaID":5,"valid_AphiaID":6,"scientificname":"Homo sapien","valid_name":"Quite another taxon","status":"unaccepted"},
            {"AphiaID":7,"valid_AphiaID":6,"scientificname":"Homo sapienss","valid_name":"Quite another taxon","status":"unaccepted"},
            {"AphiaID":8,"valid_AphiaID":8,"status":"accepted","scientificname":"Quite far","valid_name":"Quite far"}
        ]]""",
    ]
    with_sources(route_http(routes)) do
        found = Taxodist._fuzzy_candidates("worms", ["Homo sapiens"], 2)["Homo sapiens"]
        @test [c.id for c in found] == ["worms:6"]
        @test found[1].name == "Quite another taxon"
        @test found[1].distance == 1
        raw = Taxodist._aphia_fuzzy("worms", "Homo sapiens")
        # Accepted names come first; of the two records of an id the nearer is kept.
        @test [(c.id, c.matched) for c in raw] == [("worms:8", "Quite far"), ("worms:6", "Homo sapien")]
        # The name of the record is kept in the cache file.
        mktempdir() do directory
            file = joinpath(directory, "cache.json")
            redirect_stderr(devnull) do
                save_cache(file)
                clear_cache()
                load_cache(file)
            end
            @test Taxodist._aphia_fuzzy("worms", "Homo sapiens") == raw
        end
    end
    value = Taxodist._source_cache_value
    old = value("src_worms_fuzzy_x", JSON3.read("""[{"id": "worms:1", "name": "A b", "synonym": false}]"""))
    @test old[1].matched === nothing
    @test Taxodist._candidate_distance("A c", old[1]) == 1
    @test_throws ArgumentError value(
        "src_irmng_fuzzy_x", JSON3.read("""[{"id": "irmng:1", "name": "A b", "synonym": false, "matched": 3}]"""),
    )
end

@testset "approximate matches are cached" begin
    with_sources() do
        first_gbif = Taxodist._gbif_fuzzy("Homo sapiem")
        @test length(first_gbif) == 1
        first_worms = Taxodist._aphia_fuzzy("worms", "Delphinus delfis")
        @test length(first_worms) >= 1
        first_ott = Taxodist._ott_match_names(["Quercus roburr"]; approximate=true)
        # Exact and approximate matches of OTT are cached apart.
        @test Taxodist._source_cache_get("src_ott_match_quercus roburr") === nothing
        Taxodist._http_request[] = failing_http
        @test Taxodist._gbif_fuzzy("Homo sapiem") == first_gbif
        @test Taxodist._aphia_fuzzy("worms", "Delphinus delfis") == first_worms
        @test Taxodist._ott_match_names(["Quercus roburr"]; approximate=true) == first_ott
        # The entries survive save_cache and load_cache.
        mktempdir() do directory
            file = joinpath(directory, "cache.json")
            redirect_stderr(devnull) do
                save_cache(file)
                clear_cache()
                load_cache(file)
            end
            @test Taxodist._gbif_fuzzy("Homo sapiem") == first_gbif
            @test Taxodist._ott_match_names(["Quercus roburr"]; approximate=true) == first_ott
        end
    end
end

@testset "taxo_checklists lists ChecklistBank datasets" begin
    with_sources() do
        found = taxo_checklists("fungorum")
        @test names(found) == ["key", "title", "alias", "version", "issued", "size",
                               "type", "license", "doi"]
        @test "2073" in found.key
        @test eltype(skipmissing(found.size)) == Float64
        largest = taxo_checklists()
        @test nrow(largest) >= 1
        @test issorted(collect(skipmissing(largest.size)); rev=true)
        @test nrow(taxo_checklists("fungorum"; limit=1.5)) >= 1
    end
end

@testset "taxo_checklists validates its arguments and the answer" begin
    with_sources() do
        @test_throws r"query" taxo_checklists(" ")
        @test_throws r"query must be NULL or one non-empty string" taxo_checklists(1)
        @test_throws r"query must be NULL or one non-empty string" taxo_checklists(["a", "b"])
        @test_throws r"limit" taxo_checklists(; limit=0)
        @test_throws r"limit" taxo_checklists(; limit=NaN)
        @test_throws r"limit must be one positive number" taxo_checklists(; limit="a")
        @test_throws r"limit must be one positive number" taxo_checklists(; limit=true)
        # A request without a stored response is a failed request.
        @test_throws r"did not answer" taxo_checklists("unknown query without fixture")
    end
    with_sources(route_http(["/dataset?" => """{"result":"none"}"""])) do
        @test_throws r"did not answer" taxo_checklists()
    end
    with_sources(route_http(["/dataset?" => """{"result":[]}"""])) do
        @test nrow(taxo_checklists()) == 0
    end
    with_sources(route_http(["/dataset?" => """{"result":[{"key":1,"size":3}]}"""])) do
        one = taxo_checklists()
        @test one.key == ["1"]
        @test ismissing(one.title[1])
        @test one.size == [3.0]
    end
end


@testset "fuzzy matching keeps the closest names, and only for names the source does not know" begin
    match_answer = """{"usageKey":1,"canonicalName":"Mesa","matchType":"FUZZY","status":"ACCEPTED","alternatives":[{"usageKey":2,"canonicalName":"Musa","matchType":"FUZZY","status":"ACCEPTED"},{"usageKey":3,"canonicalName":"Mas","matchType":"FUZZY","status":"ACCEPTED"}]}"""
    info(id, name) = """{"key":$(id),"canonicalName":"$(name)","rank":"GENUS","taxonomicStatus":"ACCEPTED"}"""
    parents(kingdom) = """[{"key":1,"canonicalName":"$(kingdom)","rank":"KINGDOM"}]"""
    routes = [
        "/species/match?" => match_answer,
        "/species?" => """{"results":[]}""",
        "/species/1/parents" => parents("Plantae"), "/species/1" => info(1, "Mesa"),
        "/species/2/parents" => parents("Plantae"), "/species/2" => info(2, "Musa"),
        "/species/3/parents" => parents("Plantae"), "/species/3" => info(3, "Mas"),
    ]
    # Only the candidates with the smallest distance stay; ties are ambiguous.
    with_sources(route_http(routes)) do
        res = taxo_resolve("Mus"; source="gbif", progress=false, fuzzy=true, ambiguity="first")
        @test res.n_candidates == [2]
        @test res.id == ["gbif:2"]
        @test res.fuzzy.distance == [1.0]
        @test eltype(res.fuzzy.distance) == Float64
        @test res.fuzzy.matched == ["Musa"]
    end
    # A name that is known but lies outside the clade is not a misspelling.
    asked = Ref(false)
    known = [
        "/species?" => """{"results":[{"key":9,"taxonomicStatus":"ACCEPTED"}]}""",
        "/species/9/parents" => parents("Animalia"), "/species/9" => info(9, "Mus"),
    ]
    spy(method, url, args...; kwargs...) = begin
        occursin("/species/match?", url) && (asked[] = true)
        route_http([routes[1:1]; known; routes[3:end]])(method, url, args...; kwargs...)
    end
    with_sources(spy) do
        outside = taxo_resolve(
            "Mus"; source="gbif", progress=false, fuzzy=true, within="Plantae",
        )
        @test outside.status == ["unresolved"]
        @test nrow(outside.fuzzy) == 0
        @test !asked[]
    end
end

@testset "clean=true keeps GTDB placeholders and leaves identifiers alone in any case" begin
    with_sources() do
        res = taxo_resolve(
            [" Escherichia coli_E ", "Homo_sapiens", "Escherichia coli_E"];
            source="gtdb", clean=true, progress=false,
        )
        @test res.cleaning.name == ["Escherichia coli_E", "Homo sapiens", "Escherichia coli_E"]
        @test res.cleaning.note[1] == "GTDB placeholder kept"
        @test res.cleaning.changed == [true, true, false]
        @test !res.cleaning.changed[3]
        @test res.input[3] == "Escherichia coli_E"
        ids = taxo_resolve("NCBI:9606"; source="ncbi", clean=true, progress=false)
        @test ids.input == ["NCBI:9606"]
        # Taken as an identifier (no fixture for it), not searched as a name.
        @test ids.status == ["retrieval_error"]
    end
end

@testset "taxo_resolve validates ambiguity, missing taxa and within like R" begin
    @test_throws r"taxa cannot contain missing or empty values" taxo_resolve(["Homo", missing])
    @test_throws r"taxa cannot contain missing or empty values" taxo_resolve(["Homo", " "])
    @test_throws r"taxa must be a vector of strings" taxo_resolve(["Homo", 1])
    @test_throws r"within must be NULL or one non-empty clade name" taxo_resolve("Homo"; within=1)
    @test_throws r"within must be NULL or one non-empty clade name" taxo_resolve("Homo"; within=["a", "b"])
    @test_throws r"within must be NULL or one non-empty clade name" taxo_resolve("Homo"; within=" ")
end
