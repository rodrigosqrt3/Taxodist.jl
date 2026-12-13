# Offline NCBI Taxonomy from a taxdump (nodes.dmp, names.dmp, merged.dmp).
#
# When `Taxodist.NCBI_TAXDUMP[]` or the environment variable
# TAXODIST_NCBI_TAXDUMP names a taxdump, `source="ncbi"` is answered from it
# instead of the NCBI E-utilities: no network, no rate limit, and lineages
# identical to the online ones (they start at "cellular organisms"). Mirrors
# R's R/taxdump.R.

"""
    NCBI_TAXDUMP

Path of an NCBI taxdump that answers `source="ncbi"` offline: the directory
with `nodes.dmp`, `names.dmp` and (optionally) `merged.dmp`, or the archive
`taxdump.tar.gz`, `taxdump.tgz` or `taxdump.zip` from
<https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/>. The `TAXODIST_NCBI_TAXDUMP`
environment variable, when set and non-empty, takes precedence. The default
`""` uses the NCBI E-utilities. Archives are extracted with the system `tar`
(or `unzip`) into a temporary directory that is removed after reading.
"""
const NCBI_TAXDUMP = Ref{Any}("")

# The index of the taxdump in use, and the version of the files it was read
# from (path, modification times, and sizes).
const _taxdump_cache = Ref{Any}(nothing)
const _taxdump_cache_key = Ref{Any}(nothing)

# Name classes that are not names of taxa.
const _TAXDUMP_IGNORED_CLASSES = ("authority", "type material")

# The taxdump set by the environment variable (shared by the R, Python, and
# Julia implementations), or by `NCBI_TAXDUMP[]`; `""` when none is set.
function _taxdump_path()
    path = get(ENV, "TAXODIST_NCBI_TAXDUMP", "")
    isempty(path) && (path = NCBI_TAXDUMP[])
    path isa AbstractString || throw(ArgumentError(
        "Taxodist.NCBI_TAXDUMP[] (or TAXODIST_NCBI_TAXDUMP) must be one path.",
    ))
    return String(path)
end

_taxdump_active() = !isempty(_taxdump_path())

# Runs a command silently; false when it fails or cannot be started.
_taxdump_run(command::Base.AbstractCmd) = try success(pipeline(command; stdout=devnull, stderr=devnull)) catch; false end

# Directory with the .dmp files and whether it is temporary: the given
# directory, or the directory where an archive was extracted.
function _taxdump_files(path::AbstractString)
    needed = ["nodes.dmp", "names.dmp"]
    temporary = false
    dir = path
    if isdir(path)
        dir = path
    elseif isfile(path) && occursin(r"\.(tar\.gz|tgz|zip)$"i, path)
        dir = mktempdir()
        temporary = true
        # With and without merged.dmp, which older archives may lack; `tar`
        # reads gzip archives (and zip archives in bsdtar), `unzip` the rest.
        # `tar` runs in the target folder and reads the archive from stdin:
        # GNU tar (Git Bash, MSYS) takes "C:\..." after -f as a remote
        # "host:file" and rejects it after -C, and needs -z on a pipe.
        for files in (vcat(needed, "merged.dmp"), needed)
            any(_taxdump_run, Base.AbstractCmd[
                pipeline(Cmd(`tar -xf - $(files)`; dir=dir); stdin=path),
                pipeline(Cmd(`tar -xzf - $(files)`; dir=dir); stdin=path),
                `unzip -o -q $(path) $(files) -d $(dir)`,
            ]) && break
        end
    else
        throw(ArgumentError("The NCBI taxdump '$(path)' is not a directory or an archive."))
    end
    if !all(file -> isfile(joinpath(dir, file)), needed)
        temporary && rm(dir; recursive=true, force=true)
        throw(ArgumentError("The NCBI taxdump '$(path)' has no nodes.dmp and names.dmp."))
    end
    return dir, temporary
end

# Position of the first byte after the "\t|\t" that follows the field
# starting at `p`, and the end of the field; `line_end` is the last byte of
# the line.
@inline function _dmp_field_end(data::Vector{UInt8}, p::Int, line_end::Int)
    q = findnext(isequal(0x09), data, p)
    return (q === nothing || q > line_end) ? line_end + 1 : q
end

"""
    _each_dmp_line(f, data, nfields)

Calls `f(starts, stops)` for every line of a .dmp file with at least `nfields`
fields (fields are separated by "\\t|\\t"; `starts` and `stops` hold the first
and last byte of each), and returns the number of lines that have fewer fields.
"""
function _each_dmp_line(f, data::Vector{UInt8}, nfields::Int)
    starts = Vector{Int}(undef, nfields)
    stops = Vector{Int}(undef, nfields)
    malformed = 0
    p = 1
    n = length(data)
    while p <= n
        newline = findnext(isequal(0x0a), data, p)
        line_end = newline === nothing ? n : newline - 1
        stop = line_end
        stop >= p && data[stop] == 0x0d && (stop -= 1)
        if stop >= p
            q = p
            found = 0
            while found < nfields
                e = _dmp_field_end(data, q, stop)
                found += 1
                starts[found] = q
                stops[found] = e - 1
                e > stop && break
                q = e + 3
            end
            found == nfields ? f(starts, stops) : (malformed += 1)
        end
        p = line_end + 2
    end
    return malformed
end

# Integer in data[a:b], or -1 when it is not a non-negative integer that fits.
function _dmp_int(data::Vector{UInt8}, a::Int, b::Int)
    b < a && return -1
    value = 0
    @inbounds for i in a:b
        digit = Int(data[i]) - 0x30
        (digit < 0 || digit > 9 || value > 100_000_000_000) && return -1
        value = value * 10 + digit
    end
    return value
end

const _HASH_SEED_1 = 0xcbf29ce484222325
const _HASH_MULT_1 = 0x00000100000001b3
const _HASH_SEED_2 = 0x9e3779b97f4a7c15
const _HASH_MULT_2 = 0xff51afd7ed558ccd

# Two 64-bit hashes of the lower-case form of data[a:b] (together they take
# the place of the name itself in the index).
function _hash_lower(data::AbstractVector{UInt8}, a::Int, b::Int)
    ascii = true
    @inbounds for i in a:b
        data[i] >= 0x80 && (ascii = false; break)
    end
    if !ascii
        lower = codeunits(lowercase(String(data[a:b])))
        return _hash_lower(lower, 1, length(lower), true)
    end
    return _hash_lower(data, a, b, true)
end

function _hash_lower(data::AbstractVector{UInt8}, a::Int, b::Int, ::Bool)
    h1 = _HASH_SEED_1
    h2 = _HASH_SEED_2
    @inbounds for i in a:b
        c = data[i]
        c = (0x41 <= c <= 0x5a) ? c + 0x20 : c
        h1 = (h1 ⊻ c) * _HASH_MULT_1
        h2 = (h2 ⊻ c) * _HASH_MULT_2
    end
    return h1, h2
end

_hash_name(name::AbstractString) = (lower = codeunits(lowercase(name)); _hash_lower(lower, 1, length(lower), true))

# Compares data[a:b] with a literal.
_dmp_is(data::Vector{UInt8}, a::Int, b::Int, literal::AbstractString) =
    b - a + 1 == ncodeunits(literal) && view(data, a:b) == codeunits(literal)

struct _Taxdump
    id::Vector{Int32}                # taxon of every row
    parent::Vector{Int32}
    rank::Vector{UInt8}              # index into `ranks`
    ranks::Vector{String}
    sci::Vector{String}              # scientific name of every row
    position::Vector{Int32}          # row of every identifier (0: absent)
    hash_1::Vector{UInt64}           # names sorted by their first hash
    hash_2::Vector{UInt64}
    name_id::Vector{Int32}
    name_scientific::Vector{Bool}
    merged::Dict{Int32,Int32}
    date::String
end

_taxdump_malformed(path) = ArgumentError(
    "The NCBI taxdump '$(path)' is empty or not in the dump format.",
)

# Reads the taxdump into the index used to resolve names and lineages.
function _taxdump_load(path::AbstractString)
    dir, temporary = _taxdump_files(path)
    try
        return _taxdump_read(path, dir)
    finally
        temporary && rm(dir; recursive=true, force=true)
    end
end

function _taxdump_read(path::AbstractString, dir::AbstractString)
    nodes_file = joinpath(dir, "nodes.dmp")
    ids = Int32[]
    parents = Int32[]
    rank_codes = UInt8[]
    ranks = String[]
    rank_index = Dict{UInt64,UInt8}()
    data = read(nodes_file)
    sizehint!(ids, length(data) ÷ 80)
    malformed = _each_dmp_line(data, 3) do starts, stops
        id = _dmp_int(data, starts[1], stops[1])
        parent = _dmp_int(data, starts[2], stops[2])
        (id < 1 || parent < 0) && return nothing
        hash = _hash_lower(data, starts[3], stops[3])[1]
        code = get(rank_index, hash, 0x00)
        if code == 0x00
            push!(ranks, String(data[starts[3]:stops[3]]))
            code = UInt8(length(ranks))
            rank_index[hash] = code
        end
        push!(ids, id)
        push!(parents, parent)
        push!(rank_codes, code)
        return nothing
    end
    (malformed > 0 || isempty(ids)) && throw(_taxdump_malformed(path))
    position = zeros(Int32, maximum(ids))
    for (row, id) in enumerate(ids)
        position[id] = row
    end

    # Names: the scientific name of every taxon, and an index of the hashes of
    # the lower-case names, sorted, for the lookups.
    data = read(joinpath(dir, "names.dmp"))
    sci = fill("", length(ids))
    hash_1 = UInt64[]
    hash_2 = UInt64[]
    name_id = Int32[]
    name_scientific = Bool[]
    guess = length(data) ÷ 60
    sizehint!(hash_1, guess); sizehint!(hash_2, guess)
    sizehint!(name_id, guess); sizehint!(name_scientific, guess)
    count = Ref(0)
    malformed = _each_dmp_line(data, 4) do starts, stops
        id = _dmp_int(data, starts[1], stops[1])
        (id < 1 || id > length(position) || position[id] == 0) && return nothing
        count[] += 1
        scientific = _dmp_is(data, starts[4], stops[4], "scientific name")
        ignored = any(class -> _dmp_is(data, starts[4], stops[4], class), _TAXDUMP_IGNORED_CLASSES)
        if scientific && isempty(sci[position[id]])
            sci[position[id]] = String(data[starts[2]:stops[2]])
        end
        ignored && return nothing
        h1, h2 = _hash_lower(data, starts[2], stops[2])
        push!(hash_1, h1)
        push!(hash_2, h2)
        push!(name_id, id)
        push!(name_scientific, scientific)
        return nothing
    end
    (malformed > 0 || count[] == 0) && throw(_taxdump_malformed(path))
    order = sortperm(hash_1)

    merged = Dict{Int32,Int32}()
    merged_file = joinpath(dir, "merged.dmp")
    if isfile(merged_file)
        data = read(merged_file)
        _each_dmp_line(data, 2) do starts, stops
            old = _dmp_int(data, starts[1], stops[1])
            new = _dmp_int(data, starts[2], stops[2])
            old < 1 || new < 1 || (merged[old] = new)
            return nothing
        end
    end
    return _Taxdump(
        ids, parents, rank_codes, ranks, sci, position,
        hash_1[order], hash_2[order], name_id[order], name_scientific[order],
        merged, Libc.strftime("%Y-%m-%d", mtime(nodes_file)),
    )
end

# Version of the taxdump files, to read them again when they change.
function _taxdump_version(path::AbstractString)
    files = isdir(path) ? [joinpath(path, file) for file in ("nodes.dmp", "names.dmp", "merged.dmp")] : [path]
    return (abspath(path), [(isfile(file) ? (mtime(file), filesize(file)) : nothing) for file in files])
end

# The index of the taxdump in use (only called when one is set), loaded once
# per file version.
function _taxdump_index()
    path = _taxdump_path()
    version = _taxdump_version(path)
    if _taxdump_cache_key[] != version || _taxdump_cache[] === nothing
        println(stderr, "Reading the NCBI taxdump $(path)...")
        _taxdump_cache[] = _taxdump_load(path)
        _taxdump_cache_key[] = version
    end
    return _taxdump_cache[]
end

# Row of an identifier; merged identifiers answer with the taxon they were
# merged into. 0 when unknown.
function _taxdump_row(index::_Taxdump, number::AbstractString)
    id = tryparse(Int, number)
    (id === nothing || id < 1) && return 0
    id <= typemax(Int32) && (id = Int(get(index.merged, Int32(id), Int32(id))))
    return id > length(index.position) ? 0 : Int(index.position[id])
end

function _taxdump_name_candidates(index::_Taxdump, name::AbstractString)
    h1, h2 = _hash_name(name)
    rows = [row for row in searchsorted(index.hash_1, h1) if index.hash_2[row] == h2]
    scientific = [row for row in rows if index.name_scientific[row]]
    isempty(scientific) || (rows = scientific)
    ids = first(sort!(unique!(Int32[index.name_id[row] for row in rows])), 50)
    return _SourceCandidate[
        (id="ncbi:$(id)", name=index.sci[index.position[id]], synonym=false) for id in ids
    ]
end

"""
    _taxdump_candidates(names)

Candidates of every name, as a vector of `(id, name, synonym)` vectors: the
identifiers whose scientific name is the name (case-insensitively), or, when
there are none, those with any other name (synonyms, common names, ...), as the
E-utilities do. Identifiers are sorted, unique, and at most fifty.
"""
function _taxdump_candidates(names)
    index = _taxdump_index()
    return Vector{_SourceCandidate}[_taxdump_name_candidates(index, name) for name in names]
end

# Lower-case scientific names of all taxa, their first characters and lengths,
# built once per index (a new index, read after the files changed, replaces
# them): `(index, lower, first, size)`.
const _taxdump_lower = Ref{Any}(nothing)

function _taxdump_lower_names(index::_Taxdump)
    cached = _taxdump_lower[]
    (cached === nothing || cached.index !== index) || return cached
    lower = String[lowercase(name) for name in index.sci]
    first_char = Char[isempty(name) ? '\0' : first(name) for name in lower]
    sizes = Int[length(name) for name in lower]
    _taxdump_lower[] = (index=index, lower=lower, first=first_char, size=sizes)
    return _taxdump_lower[]
end

"""
    _taxdump_fuzzy(names, max_distance)

Misspelled names, offline: for every name, the taxa whose scientific name is
within `max_distance` edits of it (ignoring case), among those that start with
the same letter and whose length differs by at most `max_distance`, as a vector
of `(id, name, synonym, distance)`. The lower-case names of all taxa are kept
after the first use.
"""
function _taxdump_fuzzy(names, max_distance)
    index = _taxdump_index()
    cache = _taxdump_lower_names(index)
    out = Vector{Any}()
    for name in names
        query = lowercase(name)
        initial = isempty(query) ? '\0' : first(query)
        size = length(query)
        candidates = []
        for row in eachindex(cache.lower)
            (cache.first[row] == initial && abs(cache.size[row] - size) <= max_distance) || continue
            distance = _name_distance(query, cache.lower[row])
            distance <= max_distance && push!(candidates, (
                id="ncbi:$(index.id[row])", name=index.sci[row], synonym=false, distance=distance,
            ))
        end
        push!(out, candidates)
    end
    return out
end

"""
    _taxdump_lineage(id)

Lineage of an identifier, from "cellular organisms" (the root is not part of
the lineages of the E-utilities either) to the taxon, as `(nodes, ranks)`;
`nothing` when it is unknown or its chain of parents does not reach the root.
"""
function _taxdump_lineage(id::AbstractString)
    index = _taxdump_index()
    row = _taxdump_row(index, replace(id, r"^ncbi:" => ""))
    row == 0 && return nothing
    rows = [row]
    # The walk ends at the root (its own parent). A chain that does not reach
    # it (a cycle, or a parent that is not in the dump) is not a lineage.
    while index.id[row] != 1
        parent = Int(index.parent[row])
        (length(rows) >= 256 || parent < 1 || parent > length(index.position)) && return nothing
        row = Int(index.position[parent])
        row == 0 && return nothing
        push!(rows, row)
    end
    reverse!(rows)
    length(rows) > 1 && popfirst!(rows)
    return _lineage_with_ranks(index.sci[rows], [index.ranks[index.rank[row]] for row in rows])
end

function _taxdump_about()
    index = _taxdump_index()
    return (name="NCBI Taxonomy (taxdump $(index.date))", url="https://www.ncbi.nlm.nih.gov/taxonomy")
end
