# Taxonomic sources other than The Taxonomicon.
#
# Every source resolves names to records with the same structure as
# taxo_resolve() uses for The Taxonomicon, so the resulting
# `TaxodistResolution` works with every matrix, tree, bundle, and
# distinctness function. Identifiers carry a source prefix ("ott:770309",
# "ncbi:9606") so they are never confused with Taxonomicon IDs. Mirrors R's
# R/sources.R.

const _SOURCE_IDS = ("taxonomicon", "ott", "ncbi", "gbif", "col", "worms", "itis", "inat", "pbdb", "gtdb",
                     "irmng", "bold", "wikidata")

const _OTT_API = "https://api.opentreeoflife.org/v3"
const _OTT_TAXONOMY_URL = "https://tree.opentreeoflife.org/about/taxonomy-version"
const _NCBI_EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
const _GBIF_API = "https://api.gbif.org/v1"
const _GBIF_BACKBONE = "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"
const _COL_API = "https://api.checklistbank.org"
const _WORMS_API = "https://www.marinespecies.org/rest"
const _ITIS_API = "https://services.itis.gov"
const _INAT_API = "https://api.inaturalist.org/v1"
const _PBDB_API = "https://paleobiodb.org/data1.2"
const _GTDB_API = "https://gtdb-api.ecogenomic.org"
const _IRMNG_API = "https://www.irmng.org/rest"
const _BOLD_API = "https://v4.boldsystems.org/index.php/API_Tax"
const _WIKIDATA_API = "https://query.wikidata.org/sparql"

# Root added above the kingdoms of the sources that have none (GBIF and the
# Catalogue of Life), so every lineage of one source is connected.
const _SYNTHETIC_ROOT = "Biota"

"""
    COL_DATASET

Key of the ChecklistBank dataset (release of the Catalogue of Life) queried by
`source="col"`. The default `"3LR"` is the latest release; set a release key,
for example `Taxodist.COL_DATASET[] = "317052"`, to pin one. The key must be
alphanumeric. Short names are accepted too (case-insensitive): `"wfo"` (World
Flora Online, 2004), `"fungorum"` (Species Fungorum Plus, 2073), `"lpsn"`
(prokaryotes, 2015), `"unite"` (DNA-based fungal species, 30477, CC BY),
`"algaebase"` (2021 release, 304756, CC BY-NC), `"ioc"` (IOC World Bird List,
2036), `"clements"` (eBird/Clements, 2013), `"mdd"` (mammals, 9802),
`"reptiles"` (Reptile Database, 1008), `"fishbase"` (1010), `"eschmeyer"`
(Catalog of Fishes, 316854), `"ictv"` (virus species, 1014), `"osf"`
(Orthoptera Species File, 1021), `"nemys"` (nematodes, 2302) and `"spiders"`
(World Spider Catalog, 56185), `"ants"` (AntCat, 54937), `"odonata"` (1020),
`"collembola"` (316842), `"forams"` (1157), `"ostracoda"` (1175), `"plecoptera"`
(1065) and `"mollusca"` (MolluscaBase, 1130). The `TAXODIST_COL_DATASET`
environment variable, when set and non-empty, takes precedence over
`COL_DATASET[]`.
"""
const COL_DATASET = Ref{Any}("3LR")

"""
    NCBI_API_KEY

API key sent with requests to the NCBI E-utilities, which raises their rate
limit from three to ten requests per second. With the default `nothing`, the
`NCBI_API_KEY` environment variable is used. Set it with
`Taxodist.NCBI_API_KEY[] = "your key"`.
"""
const NCBI_API_KEY = Ref{Any}(nothing)

# Performs an HTTP request: `(method, url, headers, body; kwargs...)`.
# Replaced in tests.
const _http_request = Ref{Function}(HTTP.request)

# Name candidate of an external source; `name` is `nothing` for an NCBI
# identifier whose lineage could not be retrieved.
const _SourceCandidate = NamedTuple{(:id, :name, :synonym),Tuple{String,Union{Nothing,String},Bool}}

# A candidate of WoRMS/IRMNG approximate matching, with the name of the record
# matched (the synonym written), which is `nothing` when unknown.
const _FuzzyCandidate = NamedTuple{
    (:id, :name, :synonym, :matched),Tuple{String,Union{Nothing,String},Bool,Union{Nothing,String}},
}

# Distance of a candidate to the name asked: the nearer of its name and, when
# known, the name of the record matched.
function _candidate_distance(name::AbstractString, candidate)
    distance = _name_distance(name, candidate.name)
    matched = hasproperty(candidate, :matched) ? candidate.matched : nothing
    matched === nothing || (distance = min(distance, _name_distance(name, matched)))
    return distance
end

"""
    taxo_sources()

List the taxonomic sources from which `taxo_resolve` can retrieve lineages,
as a `DataFrame` with one row per source and columns `id` (the value of the
`source` keyword), `name`, `url`, `id_prefix` (prefix of the identifiers
stored in resolutions), `ranks`, `licence`, and `citation`.

- `"taxonomicon"`: The Taxonomicon (Brands 1989-present), a single curated
  classification with very deep lineages, many unranked clades, and extensive
  fossil coverage. Retrieved from its web pages.
- `"ott"`: the Open Tree of Life reference taxonomy (Rees and Cranston
  2017), a synthesis of NCBI, GBIF, WoRMS, IRMNG, and other taxonomies,
  retrieved from the Open Tree of Life API. Its version is recorded in the
  resolution.
- `"ncbi"`: the NCBI Taxonomy database (Schoch et al. 2020), covering
  organisms with sequence data, retrieved from the NCBI E-utilities. Requests
  are limited to three per second, or ten with an API key (`NCBI_API_KEY`
  environment variable or `Taxodist.NCBI_API_KEY[]`); requests are spaced by
  at least 0.4 s (0.12 s with a key), and refused requests (HTTP 429) are
  retried. For large sets of taxa, or without network, set `Taxodist.NCBI_TAXDUMP[]`
  (or the `TAXODIST_NCBI_TAXDUMP` environment variable) to an NCBI taxdump
  (the directory with `nodes.dmp`, `names.dmp` and `merged.dmp`, or the archive
  `taxdump.tar.gz`/`.zip`): `source="ncbi"` is then answered offline, with the
  same names, lineages and ranks, no rate limit, and the date of the dump in the
  source name. The dump is read once per session (about 7 s for the complete
  taxdump).
- `"gbif"`: the GBIF Backbone Taxonomy (GBIF Secretariat 2023), the taxonomy
  behind GBIF occurrence data, retrieved from the GBIF API. Names are matched
  exactly (case-insensitively); synonyms resolve to their accepted taxon. GBIF
  has no root above the kingdoms, so lineages start at a synthetic `"Biota"`
  node.
- `"col"`: the Catalogue of Life (Banki et al.), the consolidated global
  species checklist, retrieved from the ChecklistBank API. The release is
  recorded in the resolution; set `Taxodist.COL_DATASET[]` to a release key
  (for example `"317052"`) to pin a release instead of the latest one.
  Identifiers are alphanumeric and must keep their `"col:"` prefix. Like GBIF,
  lineages start at a synthetic `"Biota"` node.
- `"itis"`: the Integrated Taxonomic Information System, the authoritative
  classification of the United States government, strong for North American
  taxa, retrieved from the ITIS Solr service. Only exact matches of the
  scientific name are considered; synonyms resolve to their accepted taxon.
  Lineages start at a synthetic `"Biota"` node above the kingdoms.
- `"inat"`: the iNaturalist taxonomy, the classification used by the
  iNaturalist community, retrieved from the iNaturalist API. The API is meant
  for light use: requests are spaced by at least one second, as iNaturalist
  asks. Inactive taxa resolve to their replacements. Lineages start at a
  synthetic `"Biota"` node.
- `"pbdb"`: the Paleobiology Database, with extensive coverage of fossil and
  extinct taxa, retrieved from the PBDB data service. Its classification
  includes unranked clades; synonyms resolve to their accepted taxon. Lineages
  start at a synthetic `"Biota"` node (PBDB's own root, `"Life"`, is replaced
  by it).
- `"gtdb"`: the Genome Taxonomy Database (Parks et al. 2022), the
  phylogenomic classification of Bacteria and Archaea, retrieved from the GTDB
  API. Names are matched exactly, with the first letter in upper case; GTDB's
  own suffixes are part of the name (`Escherichia coli_E`). Its search is by
  substring and incomplete, so each name is looked up as a genus, family,
  order, class, phylum or domain (names with a space, as a species).
  Identifiers are the GTDB names with their rank prefix (`gtdb:g__Escherichia`)
  and must keep the `gtdb:` prefix. Eukaryotes are not in GTDB. Lineages start
  at a synthetic `"Biota"` node.
- `"worms"`: the World Register of Marine Species (WoRMS Editorial Board),
  retrieved from the WoRMS REST API. It covers marine and many non-marine
  taxa, with an authoritative classification rooted at `"Biota"`. Synonyms
  resolve to their accepted taxon.
- `"irmng"`: the Interim Register of Marine and Nonmarine Genera (Rees), a
  catalogue of genera, with many species, of all organisms, living and
  extinct, marine and not, retrieved from the IRMNG REST API (the same
  platform as WoRMS). It is the broadest source for genera of fossil and
  non-marine groups. Synonyms resolve to their accepted taxon. Lineages start
  at IRMNG's own root, `"Biota"`.
- `"bold"`: the taxonomy of the Barcode of Life Data System (Ratnasingham and
  Hebert 2007), the taxa with DNA barcodes, retrieved from the BOLD taxonomy
  API (version 4). BOLD classifies from the phylum down; the division of the
  taxon (`"Animalia"`, `"Plantae"`, `"Fungi"`...) is added above it, without
  a rank, below a synthetic `"Biota"` node. The service is being replaced by a
  new BOLD portal, and may be withdrawn.
- `"wikidata"`: Wikidata, the free knowledge base, whose taxon items
  (scientific name, parent taxon and rank) form a very deep classification
  with many unranked clades, retrieved from the Wikidata Query Service
  (requests are spaced by at least one second). Names are matched exactly (the
  genus is capitalised); items without a parent taxon, mostly synonyms, are
  not candidates, and where a taxon has several parents the one with the
  lowest item number is followed. Identifiers are item numbers
  (`wikidata:Q35255`) and must keep their prefix. Lineages start at a
  synthetic `"Biota"` node.

Lineages are ordered from the root of each source (`"Biota"`, `"life"`, and
`"cellular organisms"` for The Taxonomicon, the Open Tree Taxonomy, and NCBI,
and `"Biota"` for the others) to the taxon. Clade names differ between
sources: animals are `"Animalia"` in The Taxonomicon, GBIF, the Catalogue of
Life, and WoRMS, but `"Metazoa"` in the Open Tree and NCBI taxonomies, which
matters for the `within` keyword of `taxo_resolve`. Only scientific names are
matched, except in NCBI, which also matches common names. Distances are only
comparable within one source; see `compare_sources`.

Identifiers of the sources other than The Taxonomicon carry a prefix
(`"gbif:5219404"`, `"col:4CGXP"`, `"worms:137094"`, `"itis:180092"`,
`"inat:43584"`, `"pbdb:38613"`, `"gtdb:g__Escherichia"`, `"irmng:1206683"`,
`"bold:4523"`, `"wikidata:Q35255"`). The prefix is optional for the numeric
identifiers when `source` is set.
"""
function taxo_sources()
    return DataFrame(
        id=collect(_SOURCE_IDS),
        name=[
            "The Taxonomicon", "Open Tree Taxonomy", "NCBI Taxonomy",
            "GBIF Backbone Taxonomy", "Catalogue of Life",
            "World Register of Marine Species",
            "Integrated Taxonomic Information System (ITIS)", "iNaturalist Taxonomy",
            "The Paleobiology Database", "Genome Taxonomy Database (GTDB)",
            "Interim Register of Marine and Nonmarine Genera (IRMNG)",
            "Barcode of Life Data System (BOLD)", "Wikidata",
        ],
        url=[
            "http://taxonomicon.taxonomy.nl",
            _OTT_TAXONOMY_URL,
            "https://www.ncbi.nlm.nih.gov/taxonomy",
            "https://www.gbif.org/dataset/$(_GBIF_BACKBONE)",
            "https://www.catalogueoflife.org",
            "https://www.marinespecies.org",
            "https://www.itis.gov",
            "https://www.inaturalist.org/taxa",
            "https://paleobiodb.org",
            "https://gtdb.ecogenomic.org",
            "https://www.irmng.org",
            "https://boldsystems.org",
            "https://www.wikidata.org",
        ],
        id_prefix=["", "ott:", "ncbi:", "gbif:", "col:", "worms:", "itis:", "inat:", "pbdb:", "gtdb:", "irmng:", "bold:", "wikidata:"],
        ranks=[
            "ranked and unranked clades",
            "ranked and unranked clades",
            "ranked and unranked clades",
            "ranked taxa only",
            "ranked taxa only",
            "ranked taxa only",
            "ranked taxa only",
            "ranked taxa only",
            "ranked and unranked clades",
            "ranked taxa only",
            "ranked taxa only",
            "ranked taxa only",
            "ranked and unranked clades",
        ],
        licence=[
            "All rights reserved; cite the source",
            "CC0 (Open Tree of Life); underlying sources keep their terms",
            "Public domain (US government work)",
            "CC BY 4.0",
            "CC BY 4.0",
            "CC BY 4.0",
            "Public domain (US government work)",
            "See the iNaturalist Terms of Use; the API is meant for light use",
            "CC BY 4.0",
            "CC BY-SA 4.0",
            "CC BY 4.0",
            "See the BOLD data use policy; cite the database and the date of retrieval",
            "CC0",
        ],
        citation=[
            "Brands, S.J. (ed.) 1989-present. The Taxonomicon. Universal Taxonomic Services, Zwaag, The Netherlands.",
            "Rees, J.A. & Cranston, K. (2017). Automated assembly of a reference taxonomy for phylogenetic data synthesis. Biodiversity Data Journal 5: e12581.",
            "Schoch, C.L. et al. (2020). NCBI Taxonomy: a comprehensive update on curation, resources and tools. Database 2020: baaa062.",
            "GBIF Secretariat (2023). GBIF Backbone Taxonomy. Checklist dataset https://doi.org/10.15468/39omei.",
            "Banki, O. et al. Catalogue of Life. Catalogue of Life Foundation, Amsterdam, Netherlands. https://www.catalogueoflife.org (cite the release DOI recorded in the resolution).",
            "WoRMS Editorial Board. World Register of Marine Species. https://www.marinespecies.org, doi:10.14284/170.",
            "Integrated Taxonomic Information System (ITIS). https://www.itis.gov, doi:10.5066/F7KH0KBK.",
            "iNaturalist. Taxonomy. https://www.inaturalist.org/taxa (cite the date of retrieval; the taxonomy changes continually).",
            "The Paleobiology Database. https://paleobiodb.org (cite the date of retrieval and the contributors of the data used).",
            "Parks, D.H. et al. (2022). GTDB: an ongoing census of bacterial and archaeal diversity through a phylogenetically consistent, rank normalized and complete genome-based taxonomy. Nucleic Acids Research 50: D785-D794.",
            "Rees, T. (ed.) Interim Register of Marine and Nonmarine Genera (IRMNG). https://www.irmng.org, doi:10.14284/350.",
            "Ratnasingham, S. & Hebert, P.D.N. (2007). BOLD: The Barcode of Life Data System. Molecular Ecology Notes 7: 355-364.",
            "Wikidata contributors. Wikidata. https://www.wikidata.org (cite the date of retrieval; the data change continually).",
        ],
    )
end

const _SOURCE_CHOICES = join(repr.(_SOURCE_IDS), ", ", ", or ")

function _match_source(source)
    source isa Union{AbstractString,Symbol} || throw(ArgumentError(
        "source must be a single string, one of $(_SOURCE_CHOICES).",
    ))
    name = String(source)
    name in _SOURCE_IDS || throw(ArgumentError(
        "Unknown taxonomic source $(repr(name)). Use one of $(_SOURCE_CHOICES); " *
        "see taxo_sources().",
    ))
    return name
end

# -- HTTP ------------------------------------------------------------------

# Minimum interval between requests to each source. NCBI allows at most
# three requests per second without an API key and ten with one.
function _source_interval(source::AbstractString)
    interval = MIN_INTERVAL[]
    (isnan(interval) || interval < 0) && (interval = 0.0)
    if source == "ncbi"
        # NCBI counts requests in a sliding window, and bursts at exactly the
        # limit are refused with HTTP 429, so the floor is above 1/3 (1/10) s.
        interval = max(interval, isempty(_ncbi_api_key()) ? 0.4 : 0.12)
    end
    # iNaturalist asks for about one request per second, and so does the
    # Wikidata Query Service.
    source in ("inat", "wikidata") && (interval = max(interval, 1.0))
    return interval
end

function _ncbi_api_key()
    key = NCBI_API_KEY[]
    key === nothing && (key = get(ENV, "NCBI_API_KEY", ""))
    return key isa AbstractString ? String(key) : ""
end

"""
    _source_request(source, method, url; body=nothing)

Perform one request to an external source and return `(status, text)`.
`status` is `nothing` when the request failed without a response. Requests
to each source are throttled independently, and transient failures (network
errors, 5xx responses, and HTTP 429) are retried with backoff; other client
errors are final. A
`body` is sent as JSON.
"""
function _source_request(source::AbstractString, method::AbstractString, url::AbstractString; body=nothing)
    headers = ["User-Agent" => _user_agent]
    payload = ""
    if body !== nothing
        payload = JSON3.write(body)
        push!(headers, "Content-Type" => "application/json")
    end
    interval = _source_interval(source)
    tries = max(MAX_TRIES[], 1)
    for attempt in 1:tries
        _throttle(source, interval)
        response = try
            _http_request[](
                method,
                url,
                headers,
                payload;
                status_exception=false,
                retry=false,
                readtimeout=30,
                connect_timeout=30,
            )
        catch error
            _is_network_error(error) || rethrow()
            attempt == tries && return (status=nothing, text=nothing)
            _sleep[](min(2^(attempt - 1), 5))
            continue
        end
        # Client errors are final, except 429 (too many requests), which is
        # retried like server errors.
        if (response.status >= 500 || response.status == 429) && attempt < tries
            _sleep[](min(2^(attempt - 1), 5))
            continue
        end
        return (status=Int(response.status), text=String(response.body))
    end
end

function _parse_json(text)
    text === nothing && return nothing
    try
        return JSON3.read(text)
    catch error
        error isa InterruptException && rethrow()
        return nothing
    end
end

# JSON body of a successful response, or `nothing`.
_response_json(response) = response.status == 200 ? _parse_json(response.text) : nothing

_json_get(data, key::Symbol) = data isa AbstractDict ? get(data, key, nothing) : nothing

# Text of a required name field: a non-empty string, else `nothing`.
_json_name(data, key::Symbol) = (value = _json_get(data, key); value isa AbstractString && !isempty(value) ? String(value) : nothing)

# Text of a required identifier field: a non-empty string or an integer, else
# `nothing`.
_json_id(data, key::Symbol) = _id_text(_json_get(data, key))

function _id_text(value)
    value isa Integer && !(value isa Bool) && return string(value)
    return value isa AbstractString && !isempty(value) ? String(value) : nothing
end

# An optional rank is absent (`nothing`) or a string.
_rank_valid(rank) = rank === nothing || rank isa AbstractString

# An optional list: `[]` when absent, `nothing` when present but not an array.
_json_list(data, key::Symbol) = (
    value = _json_get(data, key);
    value === nothing ? Any[] : value isa AbstractVector ? value : nothing
)

const _UNRANKED_SOURCE_RANKS = Set([
    "no rank", "no rank - terminal", "cellular root", "acellular root", "unranked",
])

"""
    _normalize_source_rank(rank)

Rank labels as used by The Taxonomicon: capitalised, with unranked nodes
(other than explicit clades) as `missing`.
"""
function _normalize_source_rank(rank)
    (rank === nothing || ismissing(rank)) && return missing
    text = lowercase(String(_trimws(string(rank))))
    (isempty(text) || text in _UNRANKED_SOURCE_RANKS) && return missing
    return uppercasefirst(text)
end

function _source_cache_get(key::AbstractString)
    value = _cache_lookup(key)
    return value === _absent ? nothing : value
end

"""
    _source_cache_value(key, value)

Validate and convert a source entry of a cache file read by `load_cache` to
the form stored in the session cache.
"""
function _source_cache_value(key::AbstractString, value)
    invalid = ArgumentError("Invalid cache file: malformed source entry '$(key)'.")
    if occursin(r"^src_(ott|ncbi|gbif|col|worms|itis|inat|pbdb|gtdb|irmng|bold|wikidata)_lin_", key)
        nodes = _json_get(value, :nodes)
        ranks = _json_get(value, :ranks)
        valid = nodes isa AbstractVector && all(node -> node isa AbstractString, nodes) &&
                ranks isa AbstractVector && length(ranks) == length(nodes) &&
                all(rank -> rank === nothing || rank isa AbstractString, ranks)
        valid || throw(invalid)
        return (nodes=String[String(node) for node in nodes], ranks=_rank_vector(ranks))
    elseif startswith(key, "src_ncbi_search_")
        (value isa AbstractVector && all(id -> id isa AbstractString, value)) || throw(invalid)
        return String[String(id) for id in value]
    elseif occursin(r"^src_(ott_match|ott_approx|gbif_cand|gbif_fuzzy|col_cand|worms_cand|worms_fuzzy|itis_cand|inat_cand|pbdb_cand|gtdb_cand|irmng_cand|irmng_fuzzy|bold_cand|wikidata_cand)_", key)
        # A GBIF candidate whose name could not be retrieved has a null name.
        nameless = startswith(key, "src_gbif_cand_")
        valid = value isa AbstractVector && all(
            candidate -> _json_get(candidate, :id) isa AbstractString &&
                (_json_get(candidate, :name) isa AbstractString ||
                 (nameless && _json_get(candidate, :name) === nothing)) &&
                _json_get(candidate, :synonym) isa Bool,
            value,
        )
        valid || throw(invalid)
        if occursin(r"^src_(worms|irmng)_fuzzy_", key)
            # The name of the record matched; files written before it was kept lack it.
            all(candidate -> _json_get(candidate, :matched) isa Union{Nothing,AbstractString}, value) ||
                throw(invalid)
            return _FuzzyCandidate[
                (
                    id=String(candidate[:id]),
                    name=String(candidate[:name]),
                    synonym=candidate[:synonym],
                    matched=_json_name(candidate, :matched),
                )
                for candidate in value
            ]
        end
        return _SourceCandidate[
            (
                id=String(candidate[:id]),
                name=candidate[:name] === nothing ? nothing : String(candidate[:name]),
                synonym=candidate[:synonym],
            )
            for candidate in value
        ]
    elseif key == "src_ott_about" || key == "src_gbif_about" || startswith(key, "src_col_about_")
        (_json_get(value, :name) isa AbstractString && _json_get(value, :url) isa AbstractString) ||
            throw(invalid)
        return (name=String(value[:name]), url=String(value[:url]))
    elseif startswith(key, "src_gbif_info_")
        rank = _json_get(value, :rank)
        valid = _json_get(value, :key) isa AbstractString && _json_get(value, :name) isa AbstractString &&
                (rank === nothing || rank isa AbstractString)
        valid || throw(invalid)
        return (
            key=String(value[:key]),
            name=String(value[:name]),
            rank=rank === nothing ? nothing : String(rank),
        )
    end
    return value
end

# -- Open Tree Taxonomy ----------------------------------------------------

# Version of the Open Tree Taxonomy served by the API, as
# `(name="Open Tree Taxonomy 3.7 (ott3.7draft3)", url=...)`. Not cached when
# the request fails.
function _ott_about()
    cached = _source_cache_get("src_ott_about")
    cached === nothing || return cached
    data = _response_json(
        _source_request("ott", "POST", "$(_OTT_API)/taxonomy/about"; body=Dict{String,Any}()),
    )
    data isa AbstractDict || return (name="Open Tree Taxonomy", url=_OTT_TAXONOMY_URL)
    text(value) = value === nothing ? "" : string(value)
    weburl = _json_get(data, :weburl)
    about = (
        name="Open Tree Taxonomy $(text(_json_get(data, :version))) ($(text(_json_get(data, :source))))",
        url=weburl === nothing ? _OTT_TAXONOMY_URL : string(weburl),
    )
    _cache_set!("src_ott_about", about)
    return about
end

_plural(n::Integer, word::AbstractString) = n == 1 ? word : word * "s"

"""
    _ott_parse_matches(data)

Candidates by lower-cased query name from the response of `match_names`, or
`nothing` when the response is malformed (a result without a name, matches
that are not an array, a taxon without `ott_id` or `name`).
"""
function _ott_parse_matches(data)
    data isa AbstractDict || return nothing
    results = _json_list(data, :results)
    results === nothing && return nothing
    by_query = Dict{String,Vector{_SourceCandidate}}()
    for result in results
        query = _json_name(result, :name)
        matches = _json_list(result, :matches)
        (query === nothing || matches === nothing) && return nothing
        candidates = _SourceCandidate[]
        for hit in matches
            taxon = _json_get(hit, :taxon)
            id = _json_id(taxon, :ott_id)
            name = _json_name(taxon, :name)
            (id === nothing || name === nothing) && return nothing
            push!(candidates, (id="ott:" * id, name=name, synonym=_json_get(hit, :is_synonym) === true))
        end
        by_query[lowercase(query)] = candidates
    end
    return by_query
end

"""
    _ott_match_names(names; verbose=false, approximate=false)

Candidates of each name in the Open Tree Taxonomy, as a dictionary from name
to a vector of `(id, name, synonym)` (empty when the name is unknown); names
whose request failed are absent. Names are sent in batches of 250, with
approximate matching (cached apart, as `src_ott_approx_*`) when `approximate`.
"""
function _ott_match_names(names; verbose::Bool=false, approximate::Bool=false)
    out = Dict{String,Vector{_SourceCandidate}}()
    todo = String[]
    prefix = approximate ? "src_ott_approx_" : "src_ott_match_"
    for name in names
        cached = _source_cache_get(prefix * lowercase(name))
        cached === nothing ? push!(todo, name) : (out[name] = cached)
    end
    for batch in Iterators.partition(todo, 250)
        verbose && println(stderr,
            "Matching $(length(batch)) $(_plural(length(batch), "name")) in the Open Tree Taxonomy...",
        )
        data = _response_json(_source_request(
            "ott", "POST", "$(_OTT_API)/tnrs/match_names";
            body=(names=collect(batch), do_approximate_matching=approximate),
        ))
        by_query = _ott_parse_matches(data)
        by_query === nothing && continue
        for name in batch
            candidates = get(by_query, lowercase(name), _SourceCandidate[])
            _cache_set!(prefix * lowercase(name), candidates)
            out[name] = candidates
        end
    end
    return out
end

"""
    _ott_lineage(id; verbose=false)

Lineage of an OTT taxon from the root (`"life"`) to the taxon, as
`(nodes, ranks)`, or `nothing` when it cannot be retrieved.
"""
function _ott_lineage(id::AbstractString; verbose::Bool=false)
    number = replace(id, r"^ott:" => "")
    key = "src_ott_lin_" * number
    cached = _source_cache_get(key)
    cached === nothing || return cached
    verbose && println(stderr, "Retrieving lineage of ott:$(number)...")
    ott_id = tryparse(Int, number)
    ott_id === nothing && return nothing
    data = _response_json(_source_request(
        "ott", "POST", "$(_OTT_API)/taxonomy/taxon_info";
        body=(ott_id=ott_id, include_lineage=true),
    ))
    name = _json_name(data, :name)
    ancestors = _json_list(data, :lineage)
    (name === nothing || ancestors === nothing || !_rank_valid(_json_get(data, :rank))) && return nothing
    ancestors = reverse(collect(ancestors))
    all(node -> _json_name(node, :name) !== nothing && _rank_valid(_json_get(node, :rank)), ancestors) ||
        return nothing
    nodes = String[[String(node[:name]) for node in ancestors]; name]
    ranks = RankVector([_normalize_source_rank(_json_get(node, :rank)) for node in ancestors])
    push!(ranks, _normalize_source_rank(_json_get(data, :rank)))
    lineage = (nodes=nodes, ranks=ranks)
    _cache_set!(key, lineage)
    return lineage
end

# -- NCBI Taxonomy ---------------------------------------------------------

function _ncbi_url(endpoint::AbstractString, query::Vector{Pair{String,String}})
    query = vcat(query, ["tool" => "taxodist"])
    key = _ncbi_api_key()
    isempty(key) || push!(query, "api_key" => key)
    return "$(_NCBI_EUTILS)/$(endpoint)?" *
           join(["$(name)=$(HTTP.URIs.escapeuri(value))" for (name, value) in query], "&")
end

"""
    _ncbi_search(name; verbose=false)

NCBI identifiers (`"ncbi:<taxid>"`) matching a name: by scientific name,
then by any name (synonyms, common names). Empty when the name is unknown;
`nothing` when a request failed.
"""
function _ncbi_search(name::AbstractString; verbose::Bool=false)
    key = "src_ncbi_search_" * lowercase(name)
    cached = _source_cache_get(key)
    cached === nothing || return cached
    verbose && println(stderr, "Searching NCBI Taxonomy for $(name)...")
    for field in ("Scientific Name", "All Names")
        term = "\"" * replace(name, "\"" => "") * "\"[" * field * "]"
        data = _response_json(_source_request(
            "ncbi", "GET",
            _ncbi_url("esearch.fcgi", [
                "db" => "taxonomy", "term" => term, "retmode" => "json", "retmax" => "50",
            ]),
        ))
        result = _json_get(data, :esearchresult)
        result isa AbstractDict || return nothing
        idlist = _json_list(result, :idlist)
        (idlist === nothing || any(id -> !(id isa AbstractString || id isa Integer) || id isa Bool, idlist)) &&
            return nothing
        ids = String["ncbi:" * string(id) for id in idlist]
        if !isempty(ids)
            _cache_set!(key, ids)
            return ids
        end
    end
    _cache_set!(key, String[])
    return String[]
end

# Retrieves and caches the lineages of NCBI taxa, in batches of 200.
function _ncbi_fetch(ids; verbose::Bool=false)
    numbers = unique([replace(id, r"^ncbi:" => "") for id in ids])
    todo = [number for number in numbers if _cache_lookup("src_ncbi_lin_" * number) === _absent]
    for batch in Iterators.partition(todo, 200)
        verbose && println(stderr,
            "Retrieving $(length(batch)) $(_plural(length(batch), "lineage")) from NCBI Taxonomy...",
        )
        response = _source_request(
            "ncbi", "GET",
            _ncbi_url("efetch.fcgi", [
                "db" => "taxonomy", "id" => join(batch, ","), "retmode" => "xml",
            ]),
        )
        response.status == 200 || continue
        _ncbi_parse_taxa(response.text)
    end
    return nothing
end

"""
    _ncbi_parse_taxa(text)

Parse an efetch `TaxaSet` and cache the lineage of every taxon in it, from
its `LineageEx` and itself. Merged identifiers (`AkaTaxIds`) answer with the
taxon they were merged into. Malformed XML is ignored.
"""
function _ncbi_parse_taxa(text::AbstractString)
    root = try
        _parse_xml(text)
    catch error
        error isa ArgumentError || rethrow()
        return nothing
    end
    root.name == "TaxaSet" || return nothing
    for taxon in _xml_children(root, "Taxon")
        ancestors = [
            ancestor for container in _xml_children(taxon, "LineageEx")
            for ancestor in _xml_children(container, "Taxon")
        ]
        nodes = String[
            [_xml_child_text(ancestor, "ScientificName") for ancestor in ancestors];
            _xml_child_text(taxon, "ScientificName")
        ]
        # A taxon without identifier, or with an unnamed node, is malformed.
        (isempty(_xml_child_text(taxon, "TaxId")) || any(isempty, nodes)) && continue
        ranks = RankVector([_normalize_source_rank(_xml_child_text(ancestor, "Rank")) for ancestor in ancestors])
        push!(ranks, _normalize_source_rank(_xml_child_text(taxon, "Rank")))
        lineage = (nodes=nodes, ranks=ranks)
        _cache_set!("src_ncbi_lin_" * _xml_child_text(taxon, "TaxId"), lineage)
        for container in _xml_children(taxon, "AkaTaxIds"), old in _xml_children(container, "TaxId")
            _cache_set!("src_ncbi_lin_" * _xml_text(old), lineage)
        end
    end
    return nothing
end

function _ncbi_lineage(id::AbstractString; verbose::Bool=false)
    number = replace(id, r"^ncbi:" => "")
    key = "src_ncbi_lin_" * number
    _cache_lookup(key) === _absent && _ncbi_fetch([number]; verbose=verbose)
    return _source_cache_get(key)
end

# -- Shared helpers of the REST sources ------------------------------------

_or_else(value, default) = value === nothing ? default : value

# Query string with encoded values.
_query_string(query::Vector{Pair{String,String}}) =
    join(["$(name)=$(HTTP.URIs.escapeuri(value))" for (name, value) in query], "&")

# GET request answered with parsed JSON; `nothing` when the request failed.
_source_get_json(source::AbstractString, url::AbstractString) =
    _response_json(_source_request(source, "GET", url))

"""
    _candidate_frame(ids, names, synonym)

Candidates of a name as used by `_resolve_external_name`: accepted records
(`synonym == false`) before synonyms, in input order within each group, and
only the first record of every identifier.
"""
function _candidate_frame(ids, names, synonym)
    seen = Set{String}()
    candidates = _SourceCandidate[]
    for index in sortperm(synonym; alg=Base.Sort.DEFAULT_STABLE)
        ids[index] in seen && continue
        push!(seen, ids[index])
        push!(candidates, (id=ids[index], name=names[index], synonym=synonym[index]))
    end
    return candidates
end

# Lineage with ranks, below the synthetic root when requested.
function _lineage_with_ranks(nodes, ranks; root::Bool=false)
    nodes = String[String(node) for node in nodes]
    ranks = Any[ranks...]
    if root
        pushfirst!(nodes, _SYNTHETIC_ROOT)
        pushfirst!(ranks, nothing)
    end
    return (nodes=nodes, ranks=RankVector([_normalize_source_rank(rank) for rank in ranks]))
end

# -- GBIF Backbone Taxonomy ------------------------------------------------

# Name and rank of a GBIF taxon, as `(key, name, rank)`; a synonym answers
# with its accepted taxon. `nothing` when it cannot be retrieved.
function _gbif_info(key::AbstractString)
    cache_key = "src_gbif_info_" * key
    cached = _source_cache_get(cache_key)
    cached === nothing || return cached
    data = _source_get_json("gbif", "$(_GBIF_API)/species/$(key)")
    name = _json_name(data, :canonicalName)
    (name === nothing || !_rank_valid(_json_get(data, :rank))) && return nothing
    accepted = _json_get(data, :acceptedKey)
    if accepted !== nothing
        accepted = _json_id(data, :acceptedKey)
        accepted === nothing && return nothing
        return _gbif_info(accepted)
    end
    info = (key=String(key), name=name, rank=_rank_text(_json_get(data, :rank)))
    _cache_set!(cache_key, info)
    return info
end

_rank_text(rank) = rank === nothing ? nothing : String(rank)

"""
    _gbif_candidates(name; verbose=false)

Candidates of a name in the GBIF Backbone, as a vector of `(id, name,
synonym)` (empty when the name is unknown); `nothing` when the request
failed. A candidate whose name cannot be retrieved has `nothing` as name.
"""
function _gbif_candidates(name::AbstractString; verbose::Bool=false)
    cache_key = "src_gbif_cand_" * lowercase(name)
    cached = _source_cache_get(cache_key)
    cached === nothing || return cached
    verbose && println(stderr, "Searching the GBIF Backbone for $(name)...")
    data = _source_get_json("gbif", "$(_GBIF_API)/species?" * _query_string([
        "name" => name, "datasetKey" => _GBIF_BACKBONE, "limit" => "100",
    ]))
    data isa AbstractDict || return nothing
    rows = _json_list(data, :results)
    rows === nothing && return nothing
    ids = String[]
    for row in rows
        id = _json_id(row, _json_get(row, :acceptedKey) === nothing ? :key : :acceptedKey)
        id === nothing && return nothing
        push!(ids, id)
    end
    synonym = Bool[_json_get(row, :taxonomicStatus) != "ACCEPTED" for row in rows]
    candidates = _candidate_frame(ids, ids, synonym)
    named = _SourceCandidate[]
    for candidate in candidates
        info = _gbif_info(candidate.id)
        push!(named, (
            id="gbif:" * candidate.id,
            name=info === nothing ? nothing : info.name,
            synonym=candidate.synonym,
        ))
    end
    _cache_set!(cache_key, named)
    return named
end

function _gbif_lineage(id::AbstractString; verbose::Bool=false)
    key = replace(id, r"^gbif:" => "")
    cache_key = "src_gbif_lin_" * key
    cached = _source_cache_get(cache_key)
    cached === nothing || return cached
    verbose && println(stderr, "Retrieving lineage of gbif:$(key)...")
    info = _gbif_info(key)
    info === nothing && return nothing
    parents = _source_get_json("gbif", "$(_GBIF_API)/species/$(info.key)/parents")
    parents isa AbstractVector || return nothing
    all(parent -> _json_name(parent, :canonicalName) !== nothing && _rank_valid(_json_get(parent, :rank)), parents) ||
        return nothing
    lineage = _lineage_with_ranks(
        String[[String(parent[:canonicalName]) for parent in parents]; info.name],
        Any[[_json_get(parent, :rank) for parent in parents]; info.rank];
        root=true,
    )
    _cache_set!(cache_key, lineage)
    return lineage
end

# Version label of the GBIF backbone: its publication date. Cached even when
# the request fails, as in R.
function _gbif_about()
    cached = _source_cache_get("src_gbif_about")
    cached === nothing || return cached
    data = _source_get_json("gbif", "$(_GBIF_API)/dataset/$(_GBIF_BACKBONE)")
    about = (
        name="GBIF Backbone Taxonomy",
        url="https://www.gbif.org/dataset/$(_GBIF_BACKBONE)",
    )
    pub_date = _json_get(data, :pubDate)
    if pub_date !== nothing
        about = merge(about, (name="GBIF Backbone Taxonomy ($(first(string(pub_date), 10)))",))
    end
    _cache_set!("src_gbif_about", about)
    return about
end

# -- Catalogue of Life (ChecklistBank) -------------------------------------

# Short names of well-known ChecklistBank datasets, accepted wherever a dataset
# key is: the World Flora Online Plant List, Species Fungorum Plus, the List of
# Prokaryotic names with Standing in Nomenclature, UNITE (DNA-based fungal
# species), AlgaeBase (2021 release), the IOC World Bird List, the
# eBird/Clements checklist, the Mammal Diversity Database, the Reptile
# Database, FishBase, Eschmeyer's Catalog of Fishes, the ICTV virus master
# species list, the Orthoptera Species File, Nemys (nematodes), the World Spider
# Catalog, AntCat, Odonata, Collembola, foraminifera, Ostracoda, Plecoptera and
# MolluscaBase.
const _COL_ALIASES = Dict(
    "wfo" => "2004", "fungorum" => "2073", "lpsn" => "2015",
    "unite" => "30477", "algaebase" => "304756", "ioc" => "2036",
    "clements" => "2013", "mdd" => "9802", "reptiles" => "1008",
    "fishbase" => "1010", "eschmeyer" => "316854", "ictv" => "1014",
    "osf" => "1021", "nemys" => "2302", "spiders" => "56185", "ants" => "54937",
    "odonata" => "1020", "collembola" => "316842", "forams" => "1157",
    "ostracoda" => "1175", "plecoptera" => "1065", "mollusca" => "1130",
)

function _col_dataset()
    dataset = get(ENV, "TAXODIST_COL_DATASET", "")
    isempty(dataset) && (dataset = COL_DATASET[])
    (dataset isa AbstractString && occursin(r"^[A-Za-z0-9]+$", dataset)) || throw(ArgumentError(
        "Taxodist.COL_DATASET[] (or TAXODIST_COL_DATASET) must be one ChecklistBank dataset key.",
    ))
    return get(_COL_ALIASES, lowercase(dataset), String(dataset))
end

"""
    taxo_checklists(query=nothing; limit=20)

Search the checklists of ChecklistBank. `taxo_resolve` with `source="col"`
is not limited to the Catalogue of Life: ChecklistBank, which serves it,
holds hundreds of other taxonomic checklists, among them the World Flora
Online Plant List, Species Fungorum and the List of Prokaryotic names with
Standing in Nomenclature. `query` is text to look for in the title and
description of the checklists (`nothing` for the largest ones); `limit` is
the maximum number of checklists returned.

Returns a `DataFrame` with one row per checklist and columns `key` (the
value for `Taxodist.COL_DATASET[]` or `TAXODIST_COL_DATASET`; some also work
by short name: `"wfo"`, `"fungorum"`, `"lpsn"`, `"unite"`, `"algaebase"`,
`"ioc"`, `"clements"`, `"mdd"`, `"reptiles"`, `"fishbase"`, `"eschmeyer"`,
`"ictv"`, `"osf"`, `"nemys"`, `"spiders"`, `"ants"`, `"odonata"`, `"collembola"`,
`"forams"`, `"ostracoda"`, `"plecoptera"`, `"mollusca"`), `title`,
`alias`, `version`, `issued`, `size` (number of names, `Float64`), `type`,
`license`, and `doi`; absent fields are `missing`.
"""
function taxo_checklists(query=nothing; limit=20)
    (query === nothing || (query isa AbstractString && !isempty(strip(query)))) || throw(ArgumentError(
        "query must be NULL or one non-empty string.",
    ))
    (limit isa Real && !(limit isa Bool) && !isnan(limit) && limit >= 1) ||
        throw(ArgumentError("limit must be one positive number."))
    params = ["limit" => string(floor(Int, limit))]
    append!(params, query === nothing ? ["sortBy" => "size", "reverse" => "true"] :
                    ["q" => String(strip(query))])
    data = _source_get_json("col", "$(_COL_API)/dataset?" * _query_string(params))
    rows = _json_get(data, :result)
    rows isa AbstractVector || throw(ErrorException(
        "ChecklistBank did not answer with a list of checklists.",
    ))
    text(row, key) = (value = _json_get(row, key); value === nothing ? missing : string(value))
    number(row, key) = (value = _json_get(row, key); value isa Real ? Float64(value) : missing)
    return DataFrame(
        key=Union{Missing,String}[text(row, :key) for row in rows],
        title=Union{Missing,String}[text(row, :title) for row in rows],
        alias=Union{Missing,String}[text(row, :alias) for row in rows],
        version=Union{Missing,String}[text(row, :version) for row in rows],
        issued=Union{Missing,String}[text(row, :issued) for row in rows],
        size=Union{Missing,Float64}[number(row, :size) for row in rows],
        type=Union{Missing,String}[text(row, :type) for row in rows],
        license=Union{Missing,String}[text(row, :license) for row in rows],
        doi=Union{Missing,String}[text(row, :doi) for row in rows],
    )
end

const _COL_ACCEPTED_STATUS = ("accepted", "provisionally accepted")

# Lineage from a ChecklistBank classification (ancestors, the entry of the
# usage itself last, which is dropped) and the usage.
function _col_lineage_from(classification, usage)
    status = _json_get(usage, :status)
    usage_name = _json_get(usage, :name)
    (classification isa AbstractVector && status isa AbstractString && usage_name isa AbstractDict) ||
        return nothing
    all(
        node -> _json_name(node, :name) !== nothing && _json_id(node, :id) !== nothing &&
                _rank_valid(_json_get(node, :rank)),
        classification,
    ) || return nothing
    usage_id = _json_id(usage, :id)
    ancestors = [node for node in classification if _json_id(node, :id) != usage_id]
    nodes = String[String(node[:name]) for node in ancestors]
    ranks = Any[_json_get(node, :rank) for node in ancestors]
    if status in _COL_ACCEPTED_STATUS
        scientific = _json_name(usage_name, :scientificName)
        (scientific === nothing || !_rank_valid(_json_get(usage_name, :rank))) && return nothing
        push!(nodes, scientific)
        push!(ranks, _json_get(usage_name, :rank))
    end
    return _lineage_with_ranks(nodes, ranks; root=true)
end

function _col_candidates(name::AbstractString; verbose::Bool=false)
    dataset = _col_dataset()
    cache_key = "src_col_cand_$(dataset)_" * lowercase(name)
    cached = _source_cache_get(cache_key)
    cached === nothing || return cached
    verbose && println(stderr, "Searching the Catalogue of Life for $(name)...")
    data = _source_get_json("col", "$(_COL_API)/dataset/$(dataset)/nameusage/search?" * _query_string([
        "q" => name, "content" => "SCIENTIFIC_NAME", "type" => "EXACT", "limit" => "100",
    ]))
    data isa AbstractDict || return nothing
    rows = _json_list(data, :result)
    rows === nothing && return nothing
    accepted = Bool[]
    ids = String[]
    lineages = []
    for row in rows
        usage = _json_get(row, :usage)
        classification = _json_list(row, :classification)
        usage isa AbstractDict && classification !== nothing || return nothing
        isaccepted = _json_get(usage, :status) in _COL_ACCEPTED_STATUS
        # A synonym is represented by the accepted taxon it points to.
        id = _json_id(usage, isaccepted ? :id : :parentId)
        lineage = _col_lineage_from(classification, usage)
        (id === nothing || lineage === nothing) && return nothing
        push!(accepted, isaccepted)
        push!(ids, id)
        push!(lineages, lineage)
    end
    names = Union{Nothing,String}[last(lineage.nodes) for lineage in lineages]
    candidates = _candidate_frame(ids, names, .!accepted)
    for (id, lineage) in zip(ids, lineages)
        _cache_set!("src_col_lin_$(dataset)_$(id)", lineage)
    end
    candidates = _SourceCandidate[
        (id="col:" * candidate.id, name=candidate.name, synonym=candidate.synonym)
        for candidate in candidates
    ]
    _cache_set!(cache_key, candidates)
    return candidates
end

function _col_lineage(id::AbstractString; verbose::Bool=false)
    dataset = _col_dataset()
    number = replace(id, r"^col:" => "")
    cache_key = "src_col_lin_$(dataset)_$(number)"
    cached = _source_cache_get(cache_key)
    cached === nothing || return cached
    verbose && println(stderr, "Retrieving lineage of col:$(number)...")
    base = "$(_COL_API)/dataset/$(dataset)/taxon/$(number)"
    usage = _source_get_json("col", base)
    classification = _source_get_json("col", base * "/classification")
    (usage === nothing || classification === nothing) && return nothing
    lineage = _col_lineage_from(classification, usage)
    lineage === nothing && return nothing
    _cache_set!(cache_key, lineage)
    return lineage
end

# Title, version, and DOI of the dataset (release) queried. Cached even when
# the request fails, as in R.
function _col_about()
    dataset = _col_dataset()
    cache_key = "src_col_about_" * dataset
    cached = _source_cache_get(cache_key)
    cached === nothing || return cached
    data = _source_get_json("col", "$(_COL_API)/dataset/$(dataset)")
    about = (name="Catalogue of Life", url="https://www.catalogueoflife.org")
    title = _json_get(data, :title)
    if title !== nothing
        version = _or_else(_json_get(data, :version), "")
        about = merge(about, (name=String(_trimws("$(title) $(version)")),))
    end
    doi = _json_get(data, :doi)
    doi === nothing || (about = merge(about, (url="https://doi.org/$(doi)",)))
    _cache_set!(cache_key, about)
    return about
end

# -- World Register of Marine Species and IRMNG ----------------------------

# WoRMS and the Interim Register of Marine and Nonmarine Genera (IRMNG) run on
# the same Aphia platform: the same REST API, with the names of the
# identifier fields and of the classification service changed.
const _APHIA = Dict(
    "worms" => (
        api=_WORMS_API, label="WoRMS", id=:AphiaID, valid=:valid_AphiaID,
        classification="AphiaClassificationByAphiaID",
    ),
    "irmng" => (
        api=_IRMNG_API, label="IRMNG", id=:IRMNG_ID, valid=:valid_IRMNG_ID,
        classification="AphiaClassificationByIRMNG_ID",
    ),
)

function _aphia_candidates(source::AbstractString, name::AbstractString; verbose::Bool=false)
    aphia = _APHIA[source]
    cache_key = "src_$(source)_cand_" * lowercase(name)
    cached = _source_cache_get(cache_key)
    cached === nothing || return cached
    verbose && println(stderr, "Searching $(aphia.label) for $(name)...")
    response = _source_request(
        source, "GET",
        "$(aphia.api)/AphiaRecordsByName/$(HTTP.URIs.escapeuri(name))?like=false&marine_only=false",
    )
    # Aphia answers an unknown name with 204 (no content).
    rows = response.status == 204 ? [] : _response_json(response)
    rows === nothing && return nothing
    rows isa AbstractVector || return nothing
    candidates = _aphia_frame(source, rows)
    candidates === nothing && return nothing
    _cache_set!(cache_key, candidates)
    return candidates
end

# Candidates of Aphia records (`nothing` when they have an unexpected shape).
function _aphia_frame(source::AbstractString, rows)
    aphia = _APHIA[source]
    ids = String[]
    names = Union{Nothing,String}[]
    for row in rows
        id = _json_id(row, _json_get(row, aphia.valid) === nothing ? aphia.id : aphia.valid)
        name = _json_name(row, _json_get(row, :valid_name) === nothing ? :scientificname : :valid_name)
        (id === nothing || name === nothing) && return nothing
        push!(ids, id)
        push!(names, name)
    end
    synonym = Bool[_json_get(row, :status) != "accepted" for row in rows]
    return _SourceCandidate[
        (id=source * ":" * candidate.id, name=candidate.name, synonym=candidate.synonym)
        for candidate in _candidate_frame(ids, names, synonym)
    ]
end

function _aphia_lineage(source::AbstractString, id::AbstractString; verbose::Bool=false)
    aphia = _APHIA[source]
    number = replace(id, Regex("^" * source * ":") => "")
    cache_key = "src_$(source)_lin_" * number
    cached = _source_cache_get(cache_key)
    cached === nothing || return cached
    verbose && println(stderr, "Retrieving lineage of $(source):$(number)...")
    data = _source_get_json(source, "$(aphia.api)/$(aphia.classification)/$(number)")
    nodes = String[]
    ranks = Any[]
    # The classification is nested: every node holds its child.
    node = data
    while node !== nothing
        name = _json_name(node, :scientificname)
        (name === nothing || !_rank_valid(_json_get(node, :rank))) && return nothing
        push!(nodes, name)
        push!(ranks, _json_get(node, :rank))
        node = _json_get(node, :child)
    end
    lineage = _lineage_with_ranks(nodes, ranks)
    _cache_set!(cache_key, lineage)
    return lineage
end

_worms_candidates(name::AbstractString; verbose::Bool=false) = _aphia_candidates("worms", name; verbose=verbose)
_worms_lineage(id::AbstractString; verbose::Bool=false) = _aphia_lineage("worms", id; verbose=verbose)
_irmng_candidates(name::AbstractString; verbose::Bool=false) = _aphia_candidates("irmng", name; verbose=verbose)
_irmng_lineage(id::AbstractString; verbose::Bool=false) = _aphia_lineage("irmng", id; verbose=verbose)

# -- Barcode of Life Data System -------------------------------------------

# The taxonomy of BOLD, retrieved from its v4 taxonomy API. BOLD ranks its
# taxa from the phylum down and gives the division (Animalia, Plantae, Fungi,
# ...) of every taxon, which is added below the synthetic root, without a rank.
_bold_url(endpoint::AbstractString, query::Vector{Pair{String,String}}) =
    "$(_BOLD_API)/$(endpoint)?" * _query_string(query)

function _bold_candidates(name::AbstractString; verbose::Bool=false)
    cache_key = "src_bold_cand_" * lowercase(name)
    cached = _source_cache_get(cache_key)
    cached === nothing || return cached
    verbose && println(stderr, "Searching BOLD for $(name)...")
    data = _source_get_json("bold", _bold_url("TaxonSearch", ["taxName" => name, "fuzzy" => "false"]))
    rows = _json_get(data, :top_matched_names)
    rows isa AbstractVector || return nothing
    ids = String[]
    names = Union{Nothing,String}[]
    for row in rows
        id = _json_id(row, :taxid)
        label = _json_get(row, :taxon)
        (id === nothing || !(label isa AbstractString)) && return nothing
        push!(ids, id)
        push!(names, String(label))
    end
    candidates = _SourceCandidate[
        (id="bold:" * candidate.id, name=candidate.name, synonym=candidate.synonym)
        for candidate in _candidate_frame(ids, names, fill(false, length(ids)))
    ]
    _cache_set!(cache_key, candidates)
    return candidates
end

function _bold_lineage(id::AbstractString; verbose::Bool=false)
    number = replace(id, r"^bold:" => "")
    cache_key = "src_bold_lin_" * number
    cached = _source_cache_get(cache_key)
    cached === nothing || return cached
    verbose && println(stderr, "Retrieving lineage of bold:$(number)...")
    data = _source_get_json(
        "bold", _bold_url("TaxonData", ["taxId" => number, "dataTypes" => "basic", "includeTree" => "true"]),
    )
    data isa AbstractDict || return nothing
    # Every taxon of the tree names its parent; the tree ends at the phylum.
    nodes = String[]
    ranks = Any[]
    node = _json_get(data, Symbol(number))
    division = node isa AbstractDict ? _json_get(node, :tax_division) : nothing
    while node !== nothing
        # A tree of a hundred taxa or more is a cycle.
        length(nodes) >= 100 && return nothing
        label = _json_get(node, :taxon)
        (label isa AbstractString && _rank_valid(_json_get(node, :tax_rank))) || return nothing
        pushfirst!(nodes, String(label))
        pushfirst!(ranks, _json_get(node, :tax_rank))
        parent = _json_get(node, :parentid)
        node = parent isa Union{Integer,AbstractString} ? _json_get(data, Symbol(string(parent))) : nothing
    end
    isempty(nodes) && return nothing
    if division isa AbstractString && division != first(nodes)
        pushfirst!(nodes, String(division))
        pushfirst!(ranks, nothing)
    end
    lineage = _lineage_with_ranks(nodes, ranks; root=true)
    _cache_set!(cache_key, lineage)
    return lineage
end

# -- Wikidata --------------------------------------------------------------

# Taxa of Wikidata: the scientific name (P225), the parent taxon (P171) and
# the rank (P105), read with the SPARQL service. A name is a candidate when an
# item with that taxon name has a parent taxon (items without one are mostly
# synonyms).
function _wikidata_rows(query::AbstractString)
    data = _source_get_json(
        "wikidata", "$(_WIKIDATA_API)?format=json&query=" * _url_encode_reserved(query),
    )
    bindings = _json_get(_json_get(data, :results), :bindings)
    return bindings isa AbstractVector ? bindings : nothing
end

_wikidata_item(uri) = replace(uri, r"^.*/" => "")

# Number of an item ("Q42"), for ordering.
_wikidata_number(item::AbstractString) = something(tryparse(Float64, item[2:end]), Inf)

# Text of a field of a result row (`{"value": ...}`), `nothing` when absent.
function _wikidata_value(row, field::Symbol)
    value = _json_get(_json_get(row, field), :value)
    return value isa AbstractString ? String(value) : nothing
end

function _wikidata_candidates(name::AbstractString; verbose::Bool=false)
    cache_key = "src_wikidata_cand_" * lowercase(name)
    cached = _source_cache_get(cache_key)
    cached === nothing || return cached
    verbose && println(stderr, "Searching Wikidata for $(name)...")
    # Taxon names are case-sensitive: the genus is capitalised.
    clean = uppercasefirst(replace(name, r"[\"\\]" => ""))
    rows = _wikidata_rows(
        "SELECT DISTINCT ?item WHERE { ?item wdt:P225 \"" * clean *
        "\" . ?item wdt:P171 [] . } LIMIT 50",
    )
    rows === nothing && return nothing
    ids = String[]
    for row in rows
        value = _wikidata_value(row, :item)
        value === nothing && return nothing
        item = _wikidata_item(value)
        occursin(r"^Q[0-9]+$", item) || return nothing
        push!(ids, item)
    end
    ids = ids[sortperm(_wikidata_number.(ids); alg=Base.Sort.DEFAULT_STABLE)]
    candidates = _SourceCandidate[(id="wikidata:" * item, name=clean, synonym=false) for item in ids]
    _cache_set!(cache_key, candidates)
    return candidates
end

function _wikidata_lineage(id::AbstractString; verbose::Bool=false)
    item = replace(id, r"^wikidata:" => "")
    occursin(r"^Q[0-9]+$", item) || return nothing
    cache_key = "src_wikidata_lin_" * item
    cached = _source_cache_get(cache_key)
    cached === nothing || return cached
    verbose && println(stderr, "Retrieving lineage of wikidata:$(item)...")
    rows = _wikidata_rows(
        "SELECT ?t ?name ?rank ?parent WHERE { wd:" * item * " wdt:P171* ?t . ?t wdt:P225 ?name . " *
        "OPTIONAL { ?t wdt:P105 ?r . ?r rdfs:label ?rank . FILTER(LANG(?rank) = \"en\") } " *
        "OPTIONAL { ?t wdt:P171 ?parent } }",
    )
    rows === nothing && return nothing
    names = Dict{String,String}()
    ranks = Dict{String,Union{Nothing,String}}()
    parents = Dict{String,Vector{String}}()
    for row in rows
        value = _wikidata_value(row, :t)
        label = _wikidata_value(row, :name)
        (value === nothing || label === nothing) && return nothing
        taxon = _wikidata_item(value)
        # The name and the rank are those of the first row of the taxon.
        if !haskey(names, taxon)
            names[taxon] = label
            ranks[taxon] = _wikidata_value(row, :rank)
        end
        parent = _wikidata_value(row, :parent)
        parent === nothing || push!(get!(parents, taxon, String[]), _wikidata_item(parent))
    end
    haskey(names, item) || return nothing
    # A taxon may have several parents: the lowest item number is followed.
    chain = String[]
    current = item
    while current !== nothing && !(current in chain)
        push!(chain, current)
        up = filter(parent -> haskey(names, parent), get(parents, current, String[]))
        current = isempty(up) ? nothing : up[argmin(_wikidata_number.(up))]
    end
    reverse!(chain)
    # "clade" is not a rank.
    taxon_ranks = Any[ranks[taxon] == "clade" ? nothing : ranks[taxon] for taxon in chain]
    lineage = _lineage_with_ranks(
        String[names[taxon] for taxon in chain], taxon_ranks; root=names[first(chain)] != "Biota",
    )
    _cache_set!(cache_key, lineage)
    return lineage
end

# -- Integrated Taxonomic Information System -------------------------------

# Query to the Solr service of ITIS, which matches whole names (the web
# service matches by prefix and answers megabytes for a genus such as Mus).
_itis_url(query::AbstractString, fields::AbstractString) = "$(_ITIS_API)/?" * _query_string([
    "wt" => "json", "rows" => "100", "fl" => fields, "q" => query,
])

# The documents of a Solr response, or `nothing` when it has none.
_itis_docs(data) = (docs = _json_get(_json_get(data, :response), :docs); docs isa AbstractVector ? docs : nothing)

function _itis_candidates(name::AbstractString; verbose::Bool=false)
    cache_key = "src_itis_cand_" * lowercase(name)
    cached = _source_cache_get(cache_key)
    cached === nothing || return cached
    verbose && println(stderr, "Searching ITIS for $(name)...")
    data = _source_get_json("itis", _itis_url(
        "nameWOInd:\"" * replace(name, "\"" => "") * "\"", "tsn,nameWInd,usage,acceptedTSN",
    ))
    docs = _itis_docs(data)
    docs === nothing && return nothing
    ids = String[]
    names = Union{Nothing,String}[]
    synonym = Bool[]
    for doc in docs
        # A synonym carries the TSN of its accepted taxon.
        accepted = _json_get(doc, :acceptedTSN)
        id = accepted === nothing ? _json_id(doc, :tsn) :
             accepted isa AbstractVector && !isempty(accepted) ? _id_text(first(accepted)) : nothing
        label = _json_name(doc, :nameWInd)
        (id === nothing || label === nothing) && return nothing
        push!(ids, id)
        push!(names, label)
        push!(synonym, accepted !== nothing)
    end
    candidates = _SourceCandidate[
        (id="itis:" * candidate.id, name=candidate.name, synonym=candidate.synonym)
        for candidate in _candidate_frame(ids, names, synonym)
    ]
    _cache_set!(cache_key, candidates)
    return candidates
end

function _itis_lineage(id::AbstractString; verbose::Bool=false)
    tsn = replace(id, r"^itis:" => "")
    cache_key = "src_itis_lin_" * tsn
    cached = _source_cache_get(cache_key)
    cached === nothing || return cached
    verbose && println(stderr, "Retrieving lineage of itis:$(tsn)...")
    data = _source_get_json("itis", _itis_url("tsn:" * tsn, "tsn,hierarchySoFarWRanks"))
    docs = _itis_docs(data)
    (docs === nothing || isempty(docs)) && return nothing
    # "180092:\$Kingdom:Animalia\$...\$Species:Homo sapiens\$": ranked names
    # from the kingdom to the taxon.
    hierarchy = _json_get(first(docs), :hierarchySoFarWRanks)
    (hierarchy isa AbstractVector && !isempty(hierarchy) && first(hierarchy) isa AbstractString) ||
        return nothing
    nodes = split(replace(first(hierarchy), r"^[0-9]+:\$" => ""), '$')
    !isempty(nodes) && isempty(last(nodes)) && pop!(nodes)
    (isempty(nodes) || !all(node -> occursin(':', node), nodes)) && return nothing
    lineage = _lineage_with_ranks(
        [replace(node, r"^[^:]*:" => "") for node in nodes],
        [replace(node, r":.*$" => "") for node in nodes];
        root=true,
    )
    _cache_set!(cache_key, lineage)
    return lineage
end

# -- iNaturalist -----------------------------------------------------------

# Identifier of a JSON number (integer-valued), else `nothing`.
function _numeric_id(value)
    value isa Integer && !(value isa Bool) && return string(value)
    value isa AbstractFloat && isfinite(value) && isinteger(value) && return string(Int(value))
    return nothing
end

function _inat_candidates(name::AbstractString; verbose::Bool=false)
    cache_key = "src_inat_cand_" * lowercase(name)
    cached = _source_cache_get(cache_key)
    cached === nothing || return cached
    verbose && println(stderr, "Searching iNaturalist for $(name)...")
    data = _source_get_json("inat", "$(_INAT_API)/taxa/autocomplete?" * _query_string([
        "q" => name, "per_page" => "30", "is_active" => "any",
    ]))
    results = _json_get(data, :results)
    (results isa AbstractVector && all(row -> _json_name(row, :name) !== nothing, results)) ||
        return nothing
    # An inactive taxon was replaced by another (split, lump, renaming) and has
    # no classification of its own: it stands for its replacement, or is
    # dropped when there is none.
    ids = String[]
    names = Union{Nothing,String}[]
    synonym = Bool[]
    for row in results
        active = _json_get(row, :is_active) === true
        replacements = _json_get(row, :current_synonymous_taxon_ids)
        replacements === nothing && (replacements = Any[])
        replacements isa AbstractVector || return nothing
        (active || !isempty(replacements)) || continue
        id = _numeric_id(active ? _json_get(row, :id) : first(replacements))
        id === nothing && return nothing
        push!(ids, id)
        push!(names, String(row[:name]))
        push!(synonym, !active)
    end
    candidates = _SourceCandidate[
        (id="inat:" * candidate.id, name=candidate.name, synonym=candidate.synonym)
        for candidate in _candidate_frame(ids, names, synonym)
    ]
    _cache_set!(cache_key, candidates)
    return candidates
end

function _inat_lineage(id::AbstractString; verbose::Bool=false)
    number = replace(id, r"^inat:" => "")
    cache_key = "src_inat_lin_" * number
    cached = _source_cache_get(cache_key)
    cached === nothing || return cached
    verbose && println(stderr, "Retrieving lineage of inat:$(number)...")
    data = _source_get_json("inat", "$(_INAT_API)/taxa/$(number)")
    results = _json_get(data, :results)
    (results isa AbstractVector && !isempty(results)) || return nothing
    taxon = first(results)
    name = _json_name(taxon, :name)
    ancestors = _json_list(taxon, :ancestors)
    (name === nothing || ancestors === nothing || !_rank_valid(_json_get(taxon, :rank))) && return nothing
    all(node -> _json_name(node, :name) !== nothing && _rank_valid(_json_get(node, :rank)), ancestors) ||
        return nothing
    lineage = _lineage_with_ranks(
        String[[String(node[:name]) for node in ancestors]; name],
        Any[[_json_get(node, :rank) for node in ancestors]; _json_get(taxon, :rank)];
        root=true,
    )
    _cache_set!(cache_key, lineage)
    return lineage
end

# -- Paleobiology Database -------------------------------------------------

_pbdb_url(endpoint::AbstractString, query::Vector{Pair{String,String}}) =
    "$(_PBDB_API)/taxa/$(endpoint).json?" * _query_string(vcat(query, ["vocab" => "pbdb"]))

function _pbdb_candidates(name::AbstractString; verbose::Bool=false)
    cache_key = "src_pbdb_cand_" * lowercase(name)
    cached = _source_cache_get(cache_key)
    cached === nothing || return cached
    verbose && println(stderr, "Searching the Paleobiology Database for $(name)...")
    data = _source_get_json("pbdb", _pbdb_url("list", ["name" => name, "rel" => "exact"]))
    rows = _json_get(data, :records)
    rows isa AbstractVector || return nothing
    ids = String[]
    names = Union{Nothing,String}[]
    synonym = Bool[]
    for row in rows
        accepted = _json_get(row, :accepted_no) !== nothing
        id = _json_id(row, accepted ? :accepted_no : :orig_no)
        label = _json_name(row, :taxon_name)
        (id === nothing || label === nothing) && return nothing
        push!(ids, id)
        push!(names, label)
        push!(synonym, accepted)
    end
    candidates = _SourceCandidate[
        (id="pbdb:" * candidate.id, name=candidate.name, synonym=candidate.synonym)
        for candidate in _candidate_frame(ids, names, synonym)
    ]
    _cache_set!(cache_key, candidates)
    return candidates
end

function _pbdb_lineage(id::AbstractString; verbose::Bool=false)
    number = replace(id, r"^pbdb:" => "")
    cache_key = "src_pbdb_lin_" * number
    cached = _source_cache_get(cache_key)
    cached === nothing || return cached
    verbose && println(stderr, "Retrieving lineage of pbdb:$(number)...")
    data = _source_get_json(
        "pbdb", _pbdb_url("list", ["id" => "txn:" * number, "rel" => "all_parents"]),
    )
    rows = _json_get(data, :records)
    (rows isa AbstractVector && !isempty(rows)) || return nothing
    # The parents are listed from the root, and end with the taxon itself.
    _json_id(last(rows), :orig_no) == number || return nothing
    # PBDB's own root, "Life", is replaced by the synthetic root.
    _json_get(first(rows), :taxon_name) == "Life" && (rows = rows[2:end])
    isempty(rows) && return nothing
    all(row -> _json_name(row, :taxon_name) !== nothing && _rank_valid(_json_get(row, :taxon_rank)), rows) ||
        return nothing
    ranks = Any[
        _json_get(row, :taxon_rank) in ("unranked clade", "informal") ? nothing : _json_get(row, :taxon_rank)
        for row in rows
    ]
    lineage = _lineage_with_ranks(String[row[:taxon_name] for row in rows], ranks; root=true)
    _cache_set!(cache_key, lineage)
    return lineage
end

# -- Genome Taxonomy Database ----------------------------------------------

# GTDB names its taxa with a rank prefix ("g__Escherichia", "s__Escherichia
# coli"), which is the identifier. Its search finds names by substring and
# cuts the answer at 100 per rank, so it cannot be trusted to list an exact
# name; the taxon is asked for directly, from the genus up (a name with a
# space is a species).
const _GTDB_RANKS = (
    d="Domain", p="Phylum", c="Class", o="Order", f="Family", g="Genus", s="Species",
)

# Percent-encoding of every byte but the unreserved characters, like R's
# `URLencode(reserved = TRUE)`.
function _url_encode_reserved(text::AbstractString)
    out = IOBuffer()
    for byte in codeunits(text)
        if (UInt8('A') <= byte <= UInt8('Z')) || (UInt8('a') <= byte <= UInt8('z')) ||
           (UInt8('0') <= byte <= UInt8('9')) || byte in UInt8.(('-', '.', '_', '~'))
            write(out, byte)
        else
            write(out, '%', uppercase(string(byte; base=16, pad=2)))
        end
    end
    return String(take!(out))
end

# Partial taxonomy of an identifier without prefix: `(status, data)`, where
# `status` is the HTTP status (`nothing` when the request failed) and `data`
# the answer, an object with an entry per rank (a name or null), or `nothing`
# when the answer is not one.
function _gtdb_partial(taxon::AbstractString)
    response = _source_request(
        "gtdb", "GET", "$(_GTDB_API)/taxonomy/partial/" * _url_encode_reserved(taxon),
    )
    data = response.status == 200 ? _parse_json(response.text) : nothing
    valid = data isa AbstractDict && all(
        key -> haskey(data, key) && (data[key] === nothing || data[key] isa AbstractString),
        keys(_GTDB_RANKS),
    )
    return (status=response.status, data=valid ? data : nothing)
end

function _gtdb_candidates(name::AbstractString; verbose::Bool=false)
    cache_key = "src_gtdb_cand_" * lowercase(name)
    cached = _source_cache_get(cache_key)
    cached === nothing || return cached
    verbose && println(stderr, "Searching the Genome Taxonomy Database for $(name)...")
    name = uppercasefirst(name)
    prefixes = occursin(' ', name) ? ("s",) : ("g", "f", "o", "c", "p", "d")
    candidates = _SourceCandidate[]
    for prefix in prefixes
        taxon = prefix * "__" * name
        found = _gtdb_partial(taxon)
        found.status == 404 && continue
        found.data === nothing && return nothing
        push!(candidates, (id="gtdb:" * taxon, name=name, synonym=false))
        break
    end
    _cache_set!(cache_key, candidates)
    return candidates
end

function _gtdb_lineage(id::AbstractString; verbose::Bool=false)
    taxon = replace(id, r"^gtdb:" => "")
    cache_key = "src_gtdb_lin_" * taxon
    cached = _source_cache_get(cache_key)
    cached === nothing || return cached
    verbose && println(stderr, "Retrieving lineage of gtdb:$(taxon)...")
    found = _gtdb_partial(taxon)
    found.data === nothing && return nothing
    nodes = String[]
    ranks = Any[]
    for key in keys(_GTDB_RANKS)
        found.data[key] === nothing && continue
        push!(nodes, String(found.data[key]))
        push!(ranks, _GTDB_RANKS[key])
    end
    # The partial taxonomy of a domain, or of a taxon whose own rank it leaves
    # out, does not end with the taxon: it is added.
    own = replace(taxon, r"^[a-z]__" => "")
    if isempty(nodes) || last(nodes) != own
        push!(nodes, own)
        push!(ranks, get(_GTDB_RANKS, Symbol(first(taxon)), nothing))
    end
    lineage = _lineage_with_ranks(nodes, ranks; root=true)
    _cache_set!(cache_key, lineage)
    return lineage
end
# -- Minimal XML reader ----------------------------------------------------
#
# Enough of XML 1.0 for the NCBI E-utilities: elements, text, character and
# predefined entity references, CDATA, comments, processing instructions, and
# a document type declaration (skipped). Attributes are ignored. Malformed
# documents throw an ArgumentError.

struct _XmlElement
    name::String
    children::Vector{Any}  # _XmlElement or String
end

const _XML_ENTITIES = Dict("lt" => "<", "gt" => ">", "amp" => "&", "quot" => "\"", "apos" => "'")

function _xml_entity(reference::AbstractString)
    body = reference[2:(end - 1)]
    startswith(body, "#x") && return string(Char(parse(UInt32, body[3:end]; base=16)))
    startswith(body, "#") && return string(Char(parse(UInt32, body[2:end])))
    haskey(_XML_ENTITIES, body) || throw(ArgumentError("Unknown XML entity &$(body);"))
    return _XML_ENTITIES[body]
end

_xml_unescape(text::AbstractString) =
    replace(text, r"&(#x[0-9A-Fa-f]+|#[0-9]+|[A-Za-z]+);" => _xml_entity)

# Index just after the next `delimiter` at or after `i`.
function _xml_after(s::String, i::Int, delimiter::AbstractString)
    found = findnext(delimiter, s, i)
    found === nothing && throw(ArgumentError("Malformed XML: missing $(repr(delimiter))."))
    return last(found) + 1
end

_xml_at(s::String, i::Int, prefix::AbstractString) = startswith(SubString(s, i), prefix)

# Skips whitespace, comments, processing instructions, and document type
# declarations outside the root element.
function _xml_skip_misc(s::String, i::Int)
    while i <= ncodeunits(s)
        if codeunit(s, i) in (0x20, 0x09, 0x0a, 0x0d)
            i += 1
        elseif _xml_at(s, i, "<?")
            i = _xml_after(s, i, "?>")
        elseif _xml_at(s, i, "<!--")
            i = _xml_after(s, i, "-->")
        elseif _xml_at(s, i, "<!DOCTYPE")
            i = _xml_after(s, i, ">")
        else
            break
        end
    end
    return i
end

function _parse_xml(text::AbstractString)
    s = String(text)
    i = _xml_skip_misc(s, 1)
    (i <= ncodeunits(s) && codeunit(s, i) == UInt8('<')) ||
        throw(ArgumentError("Malformed XML: no root element."))
    root, i = _xml_element(s, i)
    _xml_skip_misc(s, i) > ncodeunits(s) ||
        throw(ArgumentError("Malformed XML: content after the root element."))
    return root
end

function _xml_flush!(element::_XmlElement, buffer::IOBuffer)
    text = String(take!(buffer))
    isempty(text) || push!(element.children, text)
    return nothing
end

# Parses the element starting at `s[i] == '<'`; returns it and the index
# after its end.
function _xml_element(s::String, i::Int)
    close = _xml_after(s, i, ">")
    tag = SubString(s, i + 1, prevind(s, close - 1))
    self_closing = endswith(tag, "/")
    found = match(r"^[^\s/>]+", tag)
    found === nothing && throw(ArgumentError("Malformed XML: invalid tag <$(tag)>."))
    element = _XmlElement(String(found.match), Any[])
    self_closing && return element, close
    i = close
    buffer = IOBuffer()
    while true
        i > ncodeunits(s) && throw(ArgumentError("Malformed XML: unclosed <$(element.name)>."))
        if codeunit(s, i) == UInt8('<')
            if _xml_at(s, i, "</")
                close = _xml_after(s, i, ">")
                strip(SubString(s, i + 2, prevind(s, close - 1))) == element.name ||
                    throw(ArgumentError("Malformed XML: mismatched </$(element.name)>."))
                _xml_flush!(element, buffer)
                return element, close
            elseif _xml_at(s, i, "<!--")
                i = _xml_after(s, i, "-->")
            elseif _xml_at(s, i, "<![CDATA[")
                stop = _xml_after(s, i, "]]>")
                write(buffer, SubString(s, i + 9, prevind(s, stop - 3)))
                i = stop
            elseif _xml_at(s, i, "<?")
                i = _xml_after(s, i, "?>")
            else
                _xml_flush!(element, buffer)
                child, i = _xml_element(s, i)
                push!(element.children, child)
            end
        else
            stop = something(findnext('<', s, i), ncodeunits(s) + 1)
            write(buffer, _xml_unescape(SubString(s, i, prevind(s, stop))))
            i = stop
        end
    end
end

_xml_children(element::_XmlElement, name::AbstractString) =
    [child for child in element.children if child isa _XmlElement && child.name == name]

# Text of an element and its descendants, as xml2's xml_text().
_xml_text(element::_XmlElement) =
    join(child isa _XmlElement ? _xml_text(child) : child for child in element.children)

# Text of the first child element named `name`; "" when there is none.
function _xml_child_text(element::_XmlElement, name::AbstractString)
    children = _xml_children(element, name)
    return isempty(children) ? "" : _xml_text(first(children))
end

# -- Fuzzy matching of names -----------------------------------------------

# Sources with a service that matches misspelled names. In the others the GBIF
# Backbone corrects the name, which the source then looks up exactly.
const _FUZZY_NATIVE = ("ott", "gbif", "worms", "irmng")
const _FUZZY_SOURCES = Tuple(source for source in _SOURCE_IDS if source != "taxonomicon")

"""
    _name_distance(a, b)

Edit distance (insertions, deletions and substitutions of characters)
between two names, ignoring case.
"""
function _name_distance(a::AbstractString, b::AbstractString)
    x = collect(lowercase(a))
    y = collect(lowercase(b))
    previous = collect(0:length(y))
    for i in 1:length(x)
        current = [i; zeros(Int, length(y))]
        for j in 1:length(y)
            current[j + 1] = min(
                previous[j + 1] + 1, current[j] + 1, previous[j] + (x[i] == y[j] ? 0 : 1),
            )
        end
        previous = current
    end
    return previous[end]
end

"""
    _gbif_fuzzy(name; verbose=false)

Candidates of a name in the approximate matching of the GBIF Backbone (the
best match and its alternatives, without the answers of type `NONE`), as a
vector of `(id, name, synonym)` (empty when there is no match); `nothing`
when the request failed or the answer is unusable.
"""
function _gbif_fuzzy(name::AbstractString; verbose::Bool=false)
    cache_key = "src_gbif_fuzzy_" * lowercase(name)
    cached = _source_cache_get(cache_key)
    cached === nothing || return cached
    verbose && println(stderr, "Matching $(name) approximately in the GBIF Backbone...")
    data = _source_get_json("gbif", "$(_GBIF_API)/species/match?" * _query_string([
        "name" => name, "strict" => "false", "verbose" => "true",
    ]))
    data isa AbstractDict || return nothing
    alternatives = _json_get(data, :alternatives)
    rows = Any[data]
    alternatives isa AbstractVector && append!(rows, alternatives)
    all(row -> row isa AbstractDict, rows) || return nothing
    rows = filter(rows) do row
        _json_get(row, :matchType) != "NONE" && _json_get(row, :usageKey) !== nothing &&
            _json_get(row, :canonicalName) isa AbstractString
    end
    ids = String[]
    for row in rows
        id = _json_id(row, _json_get(row, :acceptedUsageKey) === nothing ? :usageKey : :acceptedUsageKey)
        id === nothing && return nothing
        push!(ids, id)
    end
    names = String[String(row[:canonicalName]) for row in rows]
    synonym = Bool[_json_get(row, :status) != "ACCEPTED" for row in rows]
    candidates = _SourceCandidate[
        (id="gbif:" * candidate.id, name=candidate.name, synonym=candidate.synonym)
        for candidate in _candidate_frame(ids, names, synonym)
    ]
    _cache_set!(cache_key, candidates)
    return candidates
end

"""
    _aphia_fuzzy(source, name; verbose=false)

Candidates of a name in the approximate matching of WoRMS or IRMNG, as a
vector of `(id, name, synonym)` (empty when there is no match); `nothing`
when the request failed or the answer is unusable.
"""
function _aphia_fuzzy(source::AbstractString, name::AbstractString; verbose::Bool=false)
    aphia = _APHIA[source]
    cache_key = "src_$(source)_fuzzy_" * lowercase(name)
    cached = _source_cache_get(cache_key)
    cached === nothing || return cached
    verbose && println(stderr, "Matching $(name) approximately in $(aphia.label)...")
    response = _source_request(
        source, "GET",
        "$(aphia.api)/AphiaRecordsByMatchNames?scientificnames%5B%5D=" *
        "$(HTTP.URIs.escapeuri(name))&marine_only=false",
    )
    # The answer has a list of records for every name asked; 204 means none.
    rows = if response.status == 204
        Any[]
    else
        data = _response_json(response)
        data isa AbstractVector && !isempty(data) ? _or_else(first(data), Any[]) : nothing
    end
    rows isa AbstractVector || return nothing
    candidates = _aphia_frame(source, rows)
    candidates === nothing && return nothing
    # The match may be a synonym of the accepted name: keep the name of the
    # record, so that the distance is measured against what was written.
    own = Dict{String,Vector{String}}()
    for row in rows
        id = _json_id(row, _json_get(row, aphia.valid) === nothing ? aphia.id : aphia.valid)
        written = _json_name(row, :scientificname)
        written === nothing || push!(get!(own, source * ":" * id, String[]), written)
    end
    candidates = _FuzzyCandidate[
        (id=candidate.id, name=candidate.name, synonym=candidate.synonym,
         matched=_closest_name(name, get(own, candidate.id, String[])))
        for candidate in candidates
    ]
    _cache_set!(cache_key, candidates)
    return candidates
end

# The name nearest to `name` among `options`, `nothing` when there is none.
function _closest_name(name::AbstractString, options::AbstractVector{String})
    isempty(options) && return nothing
    return options[argmin([_name_distance(name, option) for option in options])]
end

"""
    _fuzzy_candidates(source, names, max_distance; verbose=false)

Candidates of misspelled names: those of the source's approximate matching
whose name is at most `max_distance` edits from the name asked, which keeps
out the matches of a higher rank or of another name altogether. A dictionary
from name to a vector of `(id, name, synonym, distance)`; names whose request
failed are absent.
"""
function _fuzzy_candidates(source::AbstractString, names, max_distance; verbose::Bool=false)
    offline = source == "ncbi" && _taxdump_active()
    offline || source in _FUZZY_NATIVE ||
        return _corrected_candidates(source, names, max_distance; verbose=verbose)
    found = if offline
        Dict{String,Any}(zip(names, _taxdump_fuzzy(names, max_distance)))
    elseif source == "ott"
        _ott_match_names(names; verbose=verbose, approximate=true)
    else
        by_name = Dict{String,Any}()
        for name in names
            candidates = source == "gbif" ? _gbif_fuzzy(name; verbose=verbose) :
                         _aphia_fuzzy(source, name; verbose=verbose)
            candidates === nothing || (by_name[name] = candidates)
        end
        by_name
    end
    out = Dict{String,Any}()
    for name in names
        candidates = get(found, name, nothing)
        candidates === nothing && continue
        measured = [
            (id=candidate.id, name=candidate.name, synonym=candidate.synonym,
             distance=_candidate_distance(name, candidate))
            for candidate in candidates
        ]
        out[name] = filter(candidate -> candidate.distance <= max_distance, measured)
    end
    return out
end

"""
    _corrected_candidates(source, names, max_distance; verbose=false)

Fuzzy candidates for a source without approximate matching: the GBIF Backbone
proposes names within `max_distance` edits, and the source looks them up
exactly. Candidates are unique by identifier, have a name, and are within
`max_distance` edits of the original name. A name is absent when the GBIF
request failed or the source failed for every proposed name; it has no
candidates when the GBIF proposed nothing.
"""
function _corrected_candidates(source::AbstractString, names, max_distance; verbose::Bool=false)
    proposals = _fuzzy_candidates("gbif", names, max_distance; verbose=verbose)
    out = Dict{String,Any}()
    for name in names
        proposed = get(proposals, name, nothing)
        proposed === nothing && continue
        fixed = unique(String[candidate.name for candidate in proposed])
        if isempty(fixed)
            out[name] = proposed
            continue
        end
        found = _source_candidates(source, fixed; verbose=verbose)
        isempty(found) && continue
        seen = Set{String}()
        candidates = []
        for fix in fixed
            for candidate in get(found, fix, _SourceCandidate[])
                (candidate.name === nothing || candidate.id in seen) && continue
                push!(seen, candidate.id)
                distance = _name_distance(name, candidate.name)
                distance <= max_distance && push!(candidates, (
                    id=candidate.id, name=candidate.name, synonym=candidate.synonym, distance=distance,
                ))
            end
        end
        out[name] = candidates
    end
    return out
end

# -- Resolution ------------------------------------------------------------

_source_lineage(source::AbstractString, id::AbstractString; verbose::Bool=false) =
    source == "ott" ? _ott_lineage(id; verbose=verbose) :
    source == "ncbi" ? (_taxdump_active() ? _taxdump_lineage(id) : _ncbi_lineage(id; verbose=verbose)) :
    source == "gbif" ? _gbif_lineage(id; verbose=verbose) :
    source == "col" ? _col_lineage(id; verbose=verbose) :
    source == "itis" ? _itis_lineage(id; verbose=verbose) :
    source == "inat" ? _inat_lineage(id; verbose=verbose) :
    source == "pbdb" ? _pbdb_lineage(id; verbose=verbose) :
    source == "gtdb" ? _gtdb_lineage(id; verbose=verbose) :
    source == "irmng" ? _irmng_lineage(id; verbose=verbose) :
    source == "bold" ? _bold_lineage(id; verbose=verbose) :
    source == "wikidata" ? _wikidata_lineage(id; verbose=verbose) :
    _worms_lineage(id; verbose=verbose)

# Identifiers are numeric, with an optional source prefix, except those of
# the Catalogue of Life, which are alphanumeric and always prefixed, those
# of GTDB, which are names with a mandatory rank prefix, and those of
# Wikidata, which are items ("Q35255") with a mandatory prefix.
_source_id_pattern(source::AbstractString) =
    source == "col" ? "^col:[A-Za-z0-9]+\$" :
    source == "gtdb" ? "^gtdb:[dpcofgs]__.+\$" :
    source == "wikidata" ? "^wikidata:Q[0-9]+\$" : "^($(source):)?[0-9]+\$"

"""
    _source_candidates(source, names; verbose=false)

Candidates of exact names in an external source, as a dictionary from name to
a vector of `(id, name, synonym)` (empty when the name is unknown); names
whose request failed are absent.
"""
function _source_candidates(source::AbstractString, names; verbose::Bool=false)
    if source == "ott"
        return _ott_match_names(names; verbose=verbose)
    elseif source == "ncbi"
        if _taxdump_active()
            return Dict{String,Vector{_SourceCandidate}}(zip(names, _taxdump_candidates(names)))
        end
        found = [_ncbi_search(name; verbose=verbose) for name in names]
        ids = reduce(vcat, [ids for ids in found if ids !== nothing]; init=String[])
        isempty(ids) || _ncbi_fetch(ids; verbose=verbose)
        by_name = Dict{String,Vector{_SourceCandidate}}()
        for (name, ids) in zip(names, found)
            ids === nothing && continue
            by_name[name] = _SourceCandidate[
                (id=id, name=_ncbi_candidate_name(id), synonym=false) for id in ids
            ]
        end
        return by_name
    end
    finder = source == "gbif" ? _gbif_candidates :
             source == "col" ? _col_candidates :
             source == "itis" ? _itis_candidates :
             source == "inat" ? _inat_candidates :
             source == "gtdb" ? _gtdb_candidates :
             source == "irmng" ? _irmng_candidates :
             source == "bold" ? _bold_candidates :
             source == "wikidata" ? _wikidata_candidates :
             source == "pbdb" ? _pbdb_candidates : _worms_candidates
    by_name = Dict{String,Vector{_SourceCandidate}}()
    for name in names
        found = finder(name; verbose=verbose)
        found === nothing || (by_name[name] = found)
    end
    return by_name
end

"""
    _resolve_external(names, source, within_clade, verbose, progress, failed;
                      fuzzy=false, max_distance=2)

Resolve unique, normalized names (or identifiers) in an external source.
Returns `(records, matches)`: one record per name, with the fields used by
`taxo_resolve`, and the names matched approximately (only with `fuzzy`) as a
vector of `(key, matched, distance)`. Names the source does not know
(`unresolved`, not identifiers) are matched approximately in a second pass;
a match that is not resolved or ambiguous (for instance outside `within`)
is ignored.
"""
function _resolve_external(
    names, source, within_clade, verbose, progress, failed; fuzzy::Bool=false, max_distance=2,
)
    id_pattern = Regex(_source_id_pattern(source))
    is_id = [occursin(id_pattern, name) for name in names]
    search_names = names[.!is_id]

    candidates_by_name = _source_candidates(source, search_names; verbose=verbose)

    records = Vector{Any}(undef, length(names))
    for (index, name) in enumerate(names)
        records[index] = if is_id[index]
            _resolve_external_id(name, source, verbose, failed)
        else
            _resolve_external_name(
                name, get(candidates_by_name, name, nothing), source, within_clade, verbose, failed,
            )
        end
        progress && println(stderr, "Resolving taxa [$(index)/$(length(names))]: $(name)")
    end

    matches = NamedTuple{(:key, :matched, :distance),Tuple{String,String,Float64}}[]
    if fuzzy
        # Only names the source does not know at all: a name that was found
        # but lies outside `within` is not a misspelling.
        known(name) = !isempty(get(candidates_by_name, name, _SourceCandidate[]))
        pending = [
            index for index in eachindex(names)
            if !is_id[index] && !known(names[index]) && records[index].status == "unresolved"
        ]
        if !isempty(pending)
            found = _fuzzy_candidates(source, names[pending], max_distance; verbose=verbose)
            for index in pending
                candidates = get(found, names[index], nothing)
                (candidates === nothing || isempty(candidates)) && continue
                # The closest names only; ties stay ambiguous.
                best = minimum(c.distance for c in candidates)
                candidates = filter(c -> c.distance == best, candidates)
                record = _resolve_external_name(
                    names[index],
                    _SourceCandidate[(id=c.id, name=c.name, synonym=c.synonym) for c in candidates],
                    source, within_clade, verbose, failed,
                )
                record.status in ("resolved", "ambiguous") || continue
                records[index] = record
                hit = candidates[findfirst(c -> c.id == record.id, candidates)]
                push!(matches, (key=names[index], matched=hit.name, distance=Float64(hit.distance)))
                verbose && println(stderr, "Matched \"$(names[index])\" approximately to \"$(hit.name)\".")
            end
        end
    end
    return records, matches
end

function _ncbi_candidate_name(id::AbstractString)
    lineage = _source_cache_get("src_ncbi_lin_" * replace(id, r"^ncbi:" => ""))
    return lineage === nothing ? nothing : last(lineage.nodes)
end

function _external_record(input, lineage, candidates::DataFrame)
    n_candidates = nrow(candidates)
    return (
        input=input,
        resolved_name=last(lineage.nodes),
        id=candidates.id[1],
        status=n_candidates > 1 ? "ambiguous" : "resolved",
        n_candidates=n_candidates,
        lineage_depth=length(lineage.nodes),
        lineage=copy(lineage.nodes),
        candidates=candidates,
        ranks=copy(lineage.ranks),
    )
end

function _resolve_external_id(input, source, verbose, failed)
    id = startswith(input, source * ":") ? input : source * ":" * input
    lineage = _source_lineage(source, id; verbose=verbose)
    lineage === nothing && return failed(input, "retrieval_error")
    return _external_record(input, lineage, DataFrame(id=[id], name=[last(lineage.nodes)]))
end

_candidate_table(candidates) = DataFrame(
    id=String[candidate.id for candidate in candidates],
    name=String[candidate.name for candidate in candidates],
)

function _resolve_external_name(input, candidates, source, within_clade, verbose, failed)
    candidates === nothing && return failed(input, "retrieval_error")
    # NCBI candidates have no name when their lineage could not be retrieved.
    named = filter(candidate -> candidate.name !== nothing, candidates)
    !isempty(candidates) && isempty(named) && return failed(input, "retrieval_error")
    candidates = named
    isempty(candidates) && return failed(input, "unresolved")

    # Exact matches of the queried name take precedence over matches through
    # synonyms or other names, as the lineage match does for The Taxonomicon.
    exact = filter(candidate -> lowercase(candidate.name) == lowercase(input), candidates)
    isempty(exact) || (candidates = exact)
    # NCBI returns identifiers in no particular order; lower (older)
    # identifiers come first, which is deterministic and usually puts the
    # best-known taxon first.
    if source == "ncbi"
        candidates = sort(
            candidates;
            by=candidate -> parse(Float64, replace(candidate.id, r"^ncbi:" => "")),
            alg=Base.Sort.DEFAULT_STABLE,
        )
    end
    candidates = sort(candidates; by=candidate -> candidate.synonym, alg=Base.Sort.DEFAULT_STABLE)

    needs_all = within_clade !== nothing || length(candidates) > 1
    lineages = Any[
        (needs_all || index == 1) ? _source_lineage(source, candidate.id; verbose=verbose) : nothing
        for (index, candidate) in enumerate(candidates)
    ]
    if length(candidates) > 1
        keep = _outermost_candidates([lineage === nothing ? nothing : lineage.nodes for lineage in lineages])
        candidates = candidates[keep]
        lineages = lineages[keep]
    end
    if within_clade !== nothing
        any(lineage -> lineage !== nothing, lineages) ||
            return failed(input, "retrieval_error", _candidate_table(candidates))
        inside = [
            lineage !== nothing && within_clade in lowercase.(lineage.nodes)
            for lineage in lineages
        ]
        any(inside) || return failed(input, "unresolved")
        candidates = candidates[inside]
        lineages = lineages[inside]
    end
    lineage = first(lineages)
    lineage === nothing && return failed(input, "retrieval_error", _candidate_table(candidates))
    return _external_record(input, lineage, _candidate_table(candidates))
end

"""
    _outermost_candidates(lineages)

Candidates nested in another candidate of the same name, such as the
nominotypical subgenus *Mus (Mus)* inside the genus *Mus*, are not homonyms:
only the outermost is kept. A candidate is dropped when the lineage of
another candidate is a proper prefix of its own. Candidates without a
lineage (`nothing`) are kept. Returns a `Bool` mask.
"""
function _outermost_candidates(lineages)
    n = length(lineages)
    return Bool[
        lineages[i] === nothing || !any(
            j -> j != i && lineages[j] !== nothing &&
                length(lineages[j]) < length(lineages[i]) &&
                lineages[i][1:length(lineages[j])] == lineages[j],
            1:n,
        )
        for i in 1:n
    ]
end

function _source_metadata(source::AbstractString)
    source == "taxonomicon" && return (name="The Taxonomicon", url="http://taxonomicon.taxonomy.nl")
    source == "ott" && return _ott_about()
    source == "gbif" && return _gbif_about()
    source == "col" && return _col_about()
    source == "worms" && return (
        name="World Register of Marine Species (WoRMS)", url="https://www.marinespecies.org",
    )
    source == "itis" && return (
        name="Integrated Taxonomic Information System (ITIS)", url="https://www.itis.gov",
    )
    source == "inat" && return (name="iNaturalist Taxonomy", url="https://www.inaturalist.org/taxa")
    source == "pbdb" && return (name="The Paleobiology Database", url="https://paleobiodb.org")
    source == "gtdb" && return (name="Genome Taxonomy Database (GTDB)", url="https://gtdb.ecogenomic.org")
    source == "irmng" && return (
        name="Interim Register of Marine and Nonmarine Genera (IRMNG)", url="https://www.irmng.org",
    )
    source == "bold" && return (name="Barcode of Life Data System (BOLD)", url="https://boldsystems.org")
    source == "wikidata" && return (name="Wikidata", url="https://www.wikidata.org")
    _taxdump_active() && return _taxdump_about()
    return (name="NCBI Taxonomy", url="https://www.ncbi.nlm.nih.gov/taxonomy")
end

# -- Comparison of sources -------------------------------------------------

"""
    TaxodistSourceComparison

Result of `compare_sources`, with fields `sources`, `resolutions` and
`matrices` (dictionaries keyed by source), `shared`, `taxa`, `agreement`,
`metric`, and `permutations`.
"""
struct TaxodistSourceComparison
    sources::Vector{String}
    resolutions::Dict{String,TaxodistResolution}
    matrices::Dict{String,TaxonomicDistanceMatrix}
    shared::Vector{String}
    taxa::DataFrame
    agreement::DataFrame
    metric::String
    permutations::Int
end

"""
    compare_sources(taxa; sources=["taxonomicon", "ott", "ncbi"], metric="reciprocal",
                    ambiguity="first", within=nothing, permutations=999,
                    verbose=false, progress=true, rng=Random.default_rng())

Resolve the same taxa (a vector of at least three names; identifiers are
specific to one source) in several taxonomic sources (see `taxo_sources`)
and compare the resulting classifications: the depth of every lineage in each
source and the agreement between the distance matrices, measured by rank
correlation and a Mantel permutation test. This shows how much an analysis
depends on the classification it is based on.

`ambiguity`, `verbose`, and `progress` are passed to `taxo_resolve`
(`ambiguity="first"` reports ambiguity in the result rather than as
warnings). `within` is one clade name used for every source, or a dictionary
(or named tuple, or vector of pairs) with one clade name per source, since
clade names differ between sources (e.g. `"Animalia"` and `"Metazoa"`).
`permutations=0` skips the Mantel test. Pass `rng` (e.g. `Random.Xoshiro(1)`)
for reproducible p-values.

Returns a `TaxodistSourceComparison` with:

- `resolutions`: the `TaxodistResolution` of every source;
- `matrices`: distance matrices restricted to `shared`, the taxa resolved
  (or ambiguous) in every source, each input once;
- `taxa`: a `DataFrame` with one row per input and, for every source, its
  status (`status_<source>`), identifier (`id_<source>`), and lineage depth
  (`depth_<source>`);
- `agreement`: a `DataFrame` with one row per pair of sources (`source_a`,
  `source_b`), the number of taxa (`n_taxa`), the Spearman correlation
  between their distances (`spearman`), and the Mantel p-value (`p_value`,
  `missing` when not computed).

The Mantel test permutes the taxa of one matrix and reports the proportion
of permutations whose correlation is at least the observed one, counting the
observed arrangement, i.e. `(1 + count) / (1 + permutations)`. Lineage depths
are not comparable across sources in absolute terms; correlations of
distances are.
"""
function compare_sources(
    taxa;
    sources=["taxonomicon", "ott", "ncbi"],
    metric="reciprocal",
    ambiguity="first",
    within=nothing,
    permutations=999,
    verbose::Bool=false,
    progress::Bool=true,
    rng::AbstractRNG=Random.default_rng(),
)
    metric = _match_metric(metric)
    valid_sources = sources isa AbstractVector && length(sources) >= 2 &&
                    all(source -> source isa Union{AbstractString,Symbol}, sources) &&
                    allunique(String.(sources))
    valid_sources || throw(ArgumentError("sources must name at least two different sources."))
    sources = String[_match_source(source) for source in sources]
    (taxa isa AbstractVector && length(taxa) >= 3 && all(taxon -> taxon isa AbstractString, taxa)) ||
        throw(ArgumentError("taxa must be a character vector of at least three names."))
    (permutations isa Real && !(permutations isa Bool) && isfinite(permutations) && permutations >= 0) ||
        throw(ArgumentError("permutations must be a single non-negative number."))
    permutations = trunc(Int, permutations)
    within_by_source = _within_by_source(within, sources)
    taxa = String.(taxa)

    resolutions = Dict{String,TaxodistResolution}()
    for source in sources
        resolutions[source] = taxo_resolve(
            taxa;
            ambiguity=ambiguity,
            verbose=verbose,
            progress=progress,
            within=within_by_source[source],
            source=source,
        )
    end

    usable(resolution) = [status in ("resolved", "ambiguous") for status in resolution.status]
    shared_rows = reduce(.&, [usable(resolutions[source]) for source in sources])
    # Identical inputs are compared once.
    seen = Set{String}()
    keep = falses(length(taxa))
    for (index, taxon) in enumerate(taxa)
        keep[index] = shared_rows[index] && !(taxon in seen)
        push!(seen, taxon)
    end
    shared = taxa[keep]

    matrices = Dict{String,TaxonomicDistanceMatrix}()
    for source in sources
        resolution = resolutions[source]
        subset = TaxodistResolution(
            resolution.data[keep, :], resolution.source, resolution.source_url, resolution.retrieved_at,
        )
        matrices[source] = distance_matrix(subset; progress=false, metric=metric)
    end

    table = DataFrame(input=taxa)
    for source in sources
        resolution = resolutions[source]
        table[!, "status_$(source)"] = String.(resolution.status)
        table[!, "id_$(source)"] = [id === nothing ? missing : id for id in resolution.id]
        table[!, "depth_$(source)"] = [depth === nothing ? missing : depth for depth in resolution.lineage_depth]
    end

    agreement = DataFrame(
        source_a=String[],
        source_b=String[],
        n_taxa=Int[],
        spearman=Union{Missing,Float64}[],
        p_value=Union{Missing,Float64}[],
    )
    for i in 1:(length(sources) - 1), j in (i + 1):length(sources)
        stats = _mantel(matrices[sources[i]], matrices[sources[j]], permutations, rng)
        push!(agreement, (sources[i], sources[j], length(shared), stats.r, stats.p))
    end

    return TaxodistSourceComparison(
        sources, resolutions, matrices, shared, table, agreement, metric, permutations,
    )
end

# The clade name passed as `within` to every source.
function _within_by_source(within, sources)
    within === nothing && return Dict{String,Any}(source => nothing for source in sources)
    within isa AbstractString && return Dict{String,Any}(source => String(within) for source in sources)
    entries = if within isa Union{AbstractDict,NamedTuple}
        collect(pairs(within))
    elseif within isa AbstractVector{<:Pair}
        within
    elseif within isa AbstractVector && length(within) == 1
        return _within_by_source(only(within), sources)
    else
        throw(ArgumentError("within must be one clade name or a vector named by source."))
    end
    lookup = Dict(string(first(entry)) => last(entry) for entry in entries)
    return Dict{String,Any}(source => get(lookup, source, nothing) for source in sources)
end

# Ranks with ties averaged, as R's rank().
function _average_ranks(values::AbstractVector)
    order = sortperm(values)
    ranks = Vector{Float64}(undef, length(values))
    i = 1
    while i <= length(values)
        j = i
        while j < length(values) && values[order[j + 1]] == values[order[i]]
            j += 1
        end
        ranks[order[i:j]] .= (i + j) / 2
        i = j + 1
    end
    return ranks
end

function _spearman(x::AbstractVector, y::AbstractVector)
    r = cor(_average_ranks(x), _average_ranks(y))
    return isnan(r) ? missing : r
end

"""
    _mantel(a, b, permutations, rng)

Spearman Mantel statistic between two distance matrices over the same taxa,
with a one-sided permutation p-value. Pairs with a non-finite distance in
either matrix are excluded. Returns `(r, p)`, `missing` when not computed.
"""
function _mantel(a::TaxonomicDistanceMatrix, b::TaxonomicDistanceMatrix, permutations::Integer, rng::AbstractRNG)
    x = _lower_triangle(a.values)
    y = _lower_triangle(b.values)
    ok = isfinite.(x) .& isfinite.(y)
    count(ok) < 3 && return (r=missing, p=missing)
    r = _spearman(x[ok], y[ok])
    (r === missing || permutations == 0) && return (r=r, p=missing)
    n = size(b.values, 1)
    hits = 0
    for _ in 1:permutations
        perm = randperm(rng, n)
        yp = _lower_triangle(b.values[perm, perm])
        okp = isfinite.(x) .& isfinite.(yp)
        rp = _spearman(x[okp], yp[okp])
        rp !== missing && rp >= r && (hits += 1)
    end
    return (r=r, p=(1 + hits) / (1 + permutations))
end

_format_median(value) = value === missing ? "NA" : isinteger(value) ? string(Int(value)) : string(value)

function Base.show(io::IO, ::MIME"text/plain", comparison::TaxodistSourceComparison)
    sources = comparison.sources
    println(io, "Comparison of taxonomic sources")
    println(io, "* Sources: ", join(sources, ", "))
    println(io, "* Metric: ", comparison.metric)
    println(
        io,
        "* Taxa resolved in every source: $(length(comparison.shared)) of $(nrow(comparison.taxa))",
    )
    medians = map(sources) do source
        depths = collect(skipmissing(comparison.taxa[!, "depth_$(source)"]))
        "$(source) $(_format_median(isempty(depths) ? missing : median(depths)))"
    end
    println(io, "Median lineage depth: ", join(medians, ", "))
    println(io)
    out = copy(comparison.agreement)
    out.spearman = [value === missing ? missing : round(value; digits=3) for value in out.spearman]
    show(io, MIME"text/plain"(), out; summary=false, eltypes=false, show_row_number=false)
end
