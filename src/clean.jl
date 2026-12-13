const _CLEAN_LEVELS = ("species", "genus", "infraspecific")

# Words that are not epithets: rank markers, and the connectors and particles
# of authorship ("ex", "in", "de", "van"...).
const _RANK_MARKERS = ("subsp", "ssp", "var", "subvar", "f", "fo", "forma", "nothosubsp", "morph")
const _AUTHOR_WORDS = ("et", "ex", "in", "and", "de", "der", "den", "van", "von", "du", "le",
                       "la", "del", "di", "da", "dos", "d'")
# White space: the ASCII set, the no-break space, and the typographic spaces.
const _CLEAN_SPACE = r"[\s\u00a0\u2000-\u200a\u0085]+"

"""
    taxo_clean_names(x; level="species")

Clean scientific names before resolving them.

Field data, spreadsheets and old checklists write names with more than the
name: authorship (`"Quercus robur L."`), years (`"Panthera leo (Linnaeus,
1758)"`), open nomenclature (`"Carex sp."`, `"Rana cf. temporaria"`), rank
markers (`"Salix alba var. vitellina"`), hybrid signs, underscores
(`"Homo_sapiens"`) and wrong capitalisation. The taxonomic sources match a
clean name, so `taxo_clean_names` reduces each name to the part they can
resolve, and says what it changed. It works offline, in plain text, and does
not check that the name exists.

`x` is a vector of strings (or a single string); `missing` and blank values
give `missing`. `level` is what to keep: `"species"` (default) is the genus
and the specific epithet (`"Panthera leo"`); `"genus"` only the genus;
`"infraspecific"` also keeps a subspecies, variety or form (`"Salix alba
vitellina"`, without the rank marker).

Names in open nomenclature (`sp.`, `spp.`, `indet.`), and names that have only
a genus, are reduced to the genus. Qualifiers (`cf.`, `aff.`, `nr.`, `?`) are
dropped and the name is kept. A hybrid sign before the genus or between the
epithets is dropped. Anything after the epithets that is not an epithet, such
as an author, a year, or a parenthesised subgenus or author, is dropped. Markdown emphasis (`*`) is
removed. A name with an abbreviated genus (`H. sapiens`) cannot be expanded and
gives `missing`. A second word with a capital letter is read as authorship
(`Carex Linnaeus` gives `Carex`, and so does `Homo Sapiens`; the `note` says
"authorship removed").

Returns a `DataFrame` with one row per name: `input`, `name` (the clean name),
`rank` (`"genus"`, `"species"`, `"infraspecific"` or `missing`), `changed`
(whether `name` differs from `input`) and `note` (what was done, separated by
`"; "`; empty when nothing was).

# Examples
```julia
taxo_clean_names([
    "Panthera leo (Linnaeus, 1758)", "Quercus robur L.", "Carex sp.",
    "Rana cf. temporaria", "homo_sapiens", "Salix alba var. vitellina",
])
taxo_clean_names("Salix alba var. vitellina"; level="infraspecific")
```
"""
function taxo_clean_names(x::AbstractVector; level::AbstractString="species")
    level in _CLEAN_LEVELS || throw(ArgumentError(
        "`level` should be one of \"species\", \"genus\", \"infraspecific\"."))
    all(v -> v isa AbstractString || ismissing(v), x) ||
        throw(ArgumentError("`x` must be a character vector."))
    n = length(x)
    input = Vector{Union{Missing,String}}(undef, n)
    name = Vector{Union{Missing,String}}(undef, n)
    rank = Vector{Union{Missing,String}}(undef, n)
    changed = Vector{Bool}(undef, n)
    note = Vector{String}(undef, n)
    for i in 1:n
        v = x[i]
        input[i] = ismissing(v) ? missing : String(v)
        cleaned = _clean_one(input[i], String(level))
        name[i] = cleaned.name
        rank[i] = cleaned.rank
        changed[i] = !ismissing(v) && (ismissing(cleaned.name) || cleaned.name != v)
        note[i] = join(cleaned.notes, "; ")
    end
    return DataFrame(input=input, name=name, rank=rank, changed=changed, note=note)
end

taxo_clean_names(x::AbstractString; level::AbstractString="species") =
    taxo_clean_names([x]; level=level)

taxo_clean_names(x; level::AbstractString="species") =
    throw(ArgumentError("`x` must be a character vector."))

_clean_empty(notes) = (name=missing, rank=missing, notes=notes)

function _clean_one(x::Union{Missing,String}, level::String)
    (ismissing(x) || !occursin(r"[^\s\u00a0\u2000-\u200a\u0085]", x)) &&
        return _clean_empty(["empty"])
    notes = String[]
    s = x
    if occursin('_', s)
        s = replace(s, '_' => ' ')
        push!(notes, "underscores replaced")
    end
    if occursin('*', s)
        s = replace(s, '*' => ' ')
        push!(notes, "markup removed")
    end
    if occursin(r"[A-Z]{2}", s) && s == uppercase(s)
        s = lowercase(s)
        push!(notes, "case fixed")
    end
    # A name that starts with a bracket has no genus to keep.
    if occursin(r"^[\s\u00a0\u2000-\u200a\u0085]*[(\[]", s)
        push!(notes, "no genus")
        return _clean_empty(notes)
    end
    bracketed = r"[(\[][^)\]]*[)\]]"
    if occursin(bracketed, s)
        s = replace(s, bracketed => " ")
        push!(notes, "parenthesised text removed")
    end
    if occursin('?', s)
        s = replace(s, '?' => ' ')
        push!(notes, "qualifier removed")
    end
    tokens = String.(filter(!isempty, split(s, _CLEAN_SPACE)))
    # Commas and semicolons that separate the name from its authorship.
    tokens = filter(!isempty, [replace(t, r"[,;]+$" => "") for t in tokens])
    isempty(tokens) && return _clean_empty(["empty"])

    if startswith(tokens[1], "×")
        tokens[1] = replace(tokens[1], r"^×" => "")
        tokens = filter(!isempty, tokens)
        push!(notes, "hybrid sign removed")
    elseif length(tokens) > 1 && (tokens[1] == "x" || tokens[1] == "X")
        tokens = tokens[2:end]
        push!(notes, "hybrid sign removed")
    end
    qualifier = [
        lowercase(t) in ("cf", "cf.", "aff", "aff.", "nr", "nr.", "×") ||
            (i > 1 && (t == "x" || t == "X"))
        for (i, t) in enumerate(tokens)
    ]
    if any(qualifier)
        hybrid = [t in ("x", "X", "×") for t in tokens[qualifier]]
        !all(hybrid) && push!(notes, "qualifier removed")
        any(hybrid) && push!(notes, "hybrid sign removed")
        tokens = tokens[.!qualifier]
    end
    # An abbreviated genus ("H. sapiens") cannot be expanded.
    if length(tokens) > 1 && occursin(r"^\p{L}\.?$", tokens[1])
        push!(notes, "abbreviated genus")
        return _clean_empty(notes)
    end
    genus = isempty(tokens) ? "" : replace(tokens[1], r"[^\p{L}-]" => "")
    if isempty(genus) || lowercase(genus) in ("x", "sp", "spp", "indet")
        push!(notes, "no genus")
        return _clean_empty(notes)
    end
    clean_genus = string(uppercase(first(genus)), lowercase(genus[nextind(genus, 1):end]))
    clean_genus != tokens[1] && push!(notes, "case fixed")

    rest = tokens[2:end]
    open = !isempty(rest) && occursin(r"^(sp|spp|indet|gen)(\.|[0-9]|$)", rest[1])
    is_epithet(token) = occursin(r"^[a-z][a-z-]*$", token) && !(token in _AUTHOR_WORDS)
    is_marker(token) = replace(token, r"\.$" => "") in _RANK_MARKERS
    epithet = nothing
    infra = String[]
    if open
        push!(notes, "open nomenclature: genus only")
        empty!(rest)
    elseif !isempty(rest) && is_epithet(rest[1])
        epithet = rest[1]
        rest = rest[2:end]
        # Infraspecific part: "var. x", "subsp. x", or a trinomial.
        while !isempty(rest)
            candidate = is_marker(rest[1]) ? rest[2:end] : rest
            (isempty(candidate) || !is_epithet(candidate[1]) || is_marker(candidate[1])) && break
            push!(infra, candidate[1])
            rest = candidate[2:end]
        end
        !isempty(infra) && level != "infraspecific" && push!(notes, "infraspecific part dropped")
        !isempty(rest) && push!(notes, "authorship removed")
    elseif !isempty(rest)
        push!(notes, "authorship removed")
    end

    if level == "genus" || epithet === nothing
        level != "genus" && !open && epithet === nothing && push!(notes, "genus only")
        level == "genus" && epithet !== nothing && push!(notes, "reduced to the genus")
        return (name=clean_genus, rank="genus", notes=unique(notes))
    end
    parts = [clean_genus, epithet]
    rnk = "species"
    if level == "infraspecific" && !isempty(infra)
        append!(parts, infra)
        rnk = "infraspecific"
    end
    return (name=join(parts, " "), rank=rnk, notes=unique(notes))
end
