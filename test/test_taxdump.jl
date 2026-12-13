# Offline NCBI Taxonomy from a taxdump (src/taxdump.jl). The fixture in
# fixtures/taxdump is a small real extract of the NCBI taxdump, shared with R
# and Python.

const TAXDUMP_FIXTURE = joinpath(@__DIR__, "fixtures", "taxdump")

# Runs `f` with the taxdump `path` configured (the index is reloaded), and
# restores the configuration afterwards; messages go to stderr and are hidden.
function with_taxdump(f, path)
    original_setting = Taxodist.NCBI_TAXDUMP[]
    original_env = get(ENV, "TAXODIST_NCBI_TAXDUMP", nothing)
    delete!(ENV, "TAXODIST_NCBI_TAXDUMP")
    Taxodist.NCBI_TAXDUMP[] = path
    Taxodist._taxdump_cache[] = nothing
    Taxodist._taxdump_cache_key[] = nothing
    try
        return with_sources(failing_http) do
            redirect_stderr(devnull) do
                f()
            end
        end
    finally
        Taxodist.NCBI_TAXDUMP[] = original_setting
        original_env === nothing || (ENV["TAXODIST_NCBI_TAXDUMP"] = original_env)
        Taxodist._taxdump_cache[] = nothing
        Taxodist._taxdump_cache_key[] = nothing
    end
end

# A taxdump written from `nodes` (id, parent, rank), `names` (id, name, class)
# and, optionally, `merged` (old, new) tuples.
function write_taxdump(nodes, names, merged=nothing; newline="\n")
    dir = mktempdir()
    tail = join(fill("0", 8), "\t|\t")
    write(joinpath(dir, "nodes.dmp"), join(
        ["$(id)\t|\t$(parent)\t|\t$(rank)\t|\t\t|\t$(tail)\t|$(newline)" for (id, parent, rank) in nodes],
    ))
    write(joinpath(dir, "names.dmp"), join(
        ["$(id)\t|\t$(name)\t|\t\t|\t$(class)\t|$(newline)" for (id, name, class) in names],
    ))
    merged === nothing || write(joinpath(dir, "merged.dmp"), join(
        ["$(old)\t|\t$(new)\t|$(newline)" for (old, new) in merged],
    ))
    return dir
end

# root > cellular organisms > Gen > Gen alpha / Gen beta, with synonyms.
function small_taxdump(; merged=nothing, newline="\n")
    return write_taxdump(
        [(1, 1, "no rank"), (10, 1, "no rank"), (20, 10, "genus"), (30, 20, "species"), (31, 20, "species"),
         (40, 10, "genus")],
        [(1, "root", "scientific name"), (10, "cellular organisms", "scientific name"),
         (20, "Gen", "scientific name"), (30, "Gen alpha", "scientific name"),
         (31, "Gen beta", "scientific name"), (30, "alpha", "common name"), (31, "alpha", "synonym"),
         (20, "Gen", "authority"), (40, "Caf\u00e9 \u00c9tude", "scientific name"),
         (99, "Orphan", "scientific name"), (40, "type", "type material")],
        merged; newline=newline,
    )
end

@testset "fuzzy matching works offline in the NCBI taxdump" begin
    dump = small_taxdump()
    with_taxdump(dump) do
        res = taxo_resolve(
            ["Gen alpa", "Gen alpha", "Xen alpha", "Gen"]; source="ncbi", progress=false, fuzzy=true,
        )
        @test res.status == ["resolved", "resolved", "unresolved", "resolved"]
        @test res.resolved_name[1] == "Gen alpha"
        @test res.fuzzy.input == ["Gen alpa"]
        @test res.fuzzy.matched == ["Gen alpha"]
        @test res.fuzzy.distance == [1]
        # A smaller distance refuses the match; an empty name matches nothing.
        strict = taxo_resolve("Gen alpa"; source="ncbi", progress=false, fuzzy=true, max_distance=0)
        @test strict.status == ["unresolved"]
        @test Taxodist._taxdump_fuzzy([""], 0) == [[]]
        # The lower-case names are built once for each index.
        first_cache = Taxodist._taxdump_lower[]
        Taxodist._taxdump_fuzzy(["Gen alpa"], 2)
        @test Taxodist._taxdump_lower[] === first_cache
    end
    # The index of another taxdump is not reused.
    with_taxdump(TAXDUMP_FIXTURE) do
        again = Taxodist._taxdump_fuzzy(["Homo sapien"], 2)[1]
        @test "Homo sapiens" in [c.name for c in again]
    end
end

@testset "The offline NCBI Taxonomy reproduces the recorded online resolutions" begin
    expected = JSON3.read(read(joinpath(SOURCE_FIXTURES, "expected_resolutions.json"), String))
    for key in ("ncbi", "ncbi_within_metazoa")
        within = occursin("within", key) ? "Metazoa" : nothing
        res = with_taxdump(TAXDUMP_FIXTURE) do
            taxo_resolve(
                vcat(SOURCE_NAMES, SOURCE_IDS["ncbi"]);
                source="ncbi", progress=false, ambiguity="first", within=within,
            )
        end
        exp = expected[Symbol(key)]
        @test length(res) == length(exp[:records])
        for (i, rec) in enumerate(exp[:records])
            @testset "$(key) $(rec[:input])" begin
                @test res.status[i] == rec[:status]
                @test res.id[i] == json_or_nothing(rec[:id])
                @test res.n_candidates[i] == rec[:n_candidates]
                if rec[:lineage] === nothing
                    @test res.lineage[i] === nothing
                    @test res.ranks[i] === nothing
                else
                    @test res.lineage[i] == String.(rec[:lineage])
                    @test isequal(res.ranks[i], [rank === nothing ? missing : rank for rank in rec[:ranks]])
                end
                @test res.candidates[i].id == String[candidate[:id] for candidate in rec[:candidates]]
            end
        end
        @test occursin(r"^NCBI Taxonomy \(taxdump \d{4}-\d{2}-\d{2}\)$", res.source)
        @test res.source_url == "https://www.ncbi.nlm.nih.gov/taxonomy"
    end
end

@testset "The taxdump is set by the environment variable first, then by the setting" begin
    @test with_taxdump(() -> Taxodist._taxdump_path(), "") == ""
    @test !with_taxdump(() -> Taxodist._taxdump_active(), "")
    @test with_taxdump(() -> Taxodist._taxdump_active(), "somewhere")
    with_taxdump("setting") do
        @test Taxodist._taxdump_path() == "setting"
        ENV["TAXODIST_NCBI_TAXDUMP"] = "from-env"
        try
            @test Taxodist._taxdump_path() == "from-env"
            ENV["TAXODIST_NCBI_TAXDUMP"] = ""
            @test Taxodist._taxdump_path() == "setting"
        finally
            delete!(ENV, "TAXODIST_NCBI_TAXDUMP")
        end
    end
    for bad in (3, missing, ["a", "b"], nothing)
        with_taxdump(bad) do
            @test_throws r"must be one path" Taxodist._taxdump_path()
        end
    end
end

@testset "A missing, incomplete, or empty taxdump is an error" begin
    nowhere = joinpath(tempdir(), "no-such-taxdump")
    with_taxdump(nowhere) do
        @test_throws r"not a directory or an archive" Taxodist._taxdump_index()
        @test_throws r"not a directory or an archive" taxo_resolve("Homo"; source="ncbi", progress=false)
    end
    with_taxdump(joinpath(tempdir(), "x.tar.gz")) do
        @test_throws r"not a directory or an archive" Taxodist._taxdump_index()
    end
    empty_dir = mktempdir()
    with_taxdump(empty_dir) do
        @test_throws r"has no nodes.dmp and names.dmp" Taxodist._taxdump_index()
    end
    blank = mktempdir()
    for file in ("nodes.dmp", "names.dmp")
        write(joinpath(blank, file), "")
    end
    with_taxdump(blank) do
        @test_throws r"empty or not in the dump format" Taxodist._taxdump_index()
    end
    # Lines with too few fields, and files without a single valid row.
    broken = small_taxdump()
    write(joinpath(broken, "nodes.dmp"), "1\t|\t1\n")
    with_taxdump(broken) do
        @test_throws r"empty or not in the dump format" Taxodist._taxdump_index()
    end
    broken = small_taxdump()
    write(joinpath(broken, "nodes.dmp"), "x\t|\t1\t|\tno rank\t|\t\n")
    with_taxdump(broken) do
        @test_throws r"empty or not in the dump format" Taxodist._taxdump_index()
    end
    broken = small_taxdump()
    write(joinpath(broken, "names.dmp"), "1\t|\troot\n")
    with_taxdump(broken) do
        @test_throws r"empty or not in the dump format" Taxodist._taxdump_index()
    end
    broken = small_taxdump()
    write(joinpath(broken, "names.dmp"), "777\t|\tnobody\t|\t\t|\tscientific name\t|\n")
    with_taxdump(broken) do
        @test_throws r"empty or not in the dump format" Taxodist._taxdump_index()
    end
end

@testset "The index is read once, and again when the taxdump changes" begin
    dir = small_taxdump()
    text = Ref("")
    with_taxdump(dir) do
        text[] = capture_stderr() do
            Taxodist._taxdump_index()
            Taxodist._taxdump_index()
        end
    end
    # (with_taxdump hides stderr; count the messages with a direct run)
    original = Taxodist.NCBI_TAXDUMP[]
    try
        Taxodist._taxdump_cache[] = nothing
        Taxodist._taxdump_cache_key[] = nothing
        Taxodist.NCBI_TAXDUMP[] = dir
        output = capture_stderr() do
            Taxodist._taxdump_index()
            Taxodist._taxdump_index()
        end
        @test count("Reading the NCBI taxdump", output) == 1
        @test occursin(dir, output)
        # Another taxdump is read.
        Taxodist.NCBI_TAXDUMP[] = TAXDUMP_FIXTURE
        output = capture_stderr(() -> Taxodist._taxdump_index())
        @test count("Reading the NCBI taxdump", output) == 1
        # The same path is read again when a file changes.
        Taxodist.NCBI_TAXDUMP[] = dir
        output = capture_stderr(() -> Taxodist._taxdump_index())
        @test count("Reading the NCBI taxdump", output) == 1
        write(joinpath(dir, "merged.dmp"), "50\t|\t30\t|\n")
        output = capture_stderr(() -> Taxodist._taxdump_index())
        @test count("Reading the NCBI taxdump", output) == 1
        @test Taxodist._taxdump_lineage("ncbi:50").nodes == ["cellular organisms", "Gen", "Gen alpha"]
        @test isempty(capture_stderr(() -> Taxodist._taxdump_index()))
    finally
        Taxodist.NCBI_TAXDUMP[] = original
        Taxodist._taxdump_cache[] = nothing
        Taxodist._taxdump_cache_key[] = nothing
    end
end

@testset "Archives of the taxdump are read" begin
    if Sys.which("tar") === nothing
        @info "No tar program: archive tests skipped."
    else
        files = ["nodes.dmp", "names.dmp", "merged.dmp"]
        direct = with_taxdump(() -> Taxodist._taxdump_lineage("ncbi:9606"), TAXDUMP_FIXTURE)
        directory = mktempdir()
        tarfile = joinpath(directory, "taxdump.tar.gz")
        run(Cmd(`tar -czf $(basename(tarfile)) -C $(TAXDUMP_FIXTURE) $(files)`; dir=directory))
        @test isequal(with_taxdump(() -> Taxodist._taxdump_lineage("ncbi:9606"), tarfile), direct)
        tgz = joinpath(directory, "taxdump.TGZ")
        cp(tarfile, tgz)
        @test isequal(with_taxdump(() -> Taxodist._taxdump_lineage("ncbi:9606"), tgz), direct)
        # An archive without merged.dmp.
        short = joinpath(directory, "short.tar.gz")
        run(Cmd(`tar -czf $(basename(short)) -C $(TAXDUMP_FIXTURE) nodes.dmp names.dmp`; dir=directory))
        @test isequal(with_taxdump(() -> Taxodist._taxdump_lineage("ncbi:9606"), short), direct)
        # The date of the dump is that of the extracted nodes.dmp.
        @test occursin(r"taxdump \d{4}-\d{2}-\d{2}\)",
                       with_taxdump(() -> Taxodist._taxdump_about().name, short))
        # zip archives, when the system tar writes and reads them (bsdtar).
        zipfile = joinpath(directory, "taxdump.zip")
        made = try
            success(pipeline(Cmd(`tar -a -cf $(zipfile) $(files)`; dir=TAXDUMP_FIXTURE); stderr=devnull))
        catch
            false
        end
        made && @test isequal(with_taxdump(() -> Taxodist._taxdump_lineage("ncbi:9606"), zipfile), direct)
        # An archive that cannot be extracted, or has other files.
        garbage = joinpath(directory, "garbage.tar.gz")
        write(garbage, "not an archive")
        with_taxdump(garbage) do
            @test_throws r"has no nodes.dmp and names.dmp" Taxodist._taxdump_index()
        end
        other = joinpath(directory, "other.tar.gz")
        run(Cmd(`tar -czf $(basename(other)) -C $(TAXDUMP_FIXTURE) names.dmp`; dir=directory))
        with_taxdump(other) do
            @test_throws r"has no nodes.dmp and names.dmp" Taxodist._taxdump_index()
        end
    end
end

@testset "Lineages follow NCBI: no root, merged identifiers, unknown identifiers" begin
    with_taxdump(TAXDUMP_FIXTURE) do
        human = Taxodist._taxdump_lineage("ncbi:9606")
        @test human.nodes[1] == "cellular organisms"
        @test last(human.nodes) == "Homo sapiens"
        @test last(human.ranks) == "Species"
        @test ismissing(human.ranks[1])
        # A merged identifier answers with the taxon it was merged into.
        first_line = first(eachline(joinpath(TAXDUMP_FIXTURE, "merged.dmp")))
        old, new = split(first_line, r"\s*\|\s*"; keepempty=false)
        @test isequal(Taxodist._taxdump_lineage("ncbi:$(old)"), Taxodist._taxdump_lineage("ncbi:$(new)"))
        @test Taxodist._taxdump_lineage("$(old)") !== nothing
        # The root has a lineage of its own.
        @test Taxodist._taxdump_lineage("ncbi:1").nodes == ["root"]
        for unknown in ("ncbi:99999999", "ncbi:2", "ncbi:abc", "ncbi:0", "ncbi:-5", "ncbi:",
                        "ncbi:99999999999999999999", "ncbi:5000000000")
            @test Taxodist._taxdump_lineage(unknown) === nothing
        end
        @test taxo_resolve("ncbi:99999999"; source="ncbi", progress=false).status == ["retrieval_error"]
    end
end

@testset "Broken parent chains are not lineages" begin
    nodes = [(1, 1, "no rank"), (2, 3, "no rank"), (3, 2, "no rank"), (4, 99, "no rank"),
             (5, 0, "no rank"), (7, 6, "no rank"), (9, 1, "no rank")]
    names = [(id, "n$(id)", "scientific name") for (id, _, _) in nodes]
    # Node 6 is within the range of identifiers but absent from the dump.
    with_taxdump(write_taxdump(nodes, names)) do
        # A cycle, a parent beyond the dump, no parent, and a missing parent.
        for id in ("ncbi:2", "ncbi:4", "ncbi:5", "ncbi:7")
            @test Taxodist._taxdump_lineage(id) === nothing
        end
        @test Taxodist._taxdump_lineage("ncbi:9").nodes == ["n9"]
        @test Taxodist._taxdump_lineage("ncbi:6") === nothing
    end
    # A chain of more than 256 taxa is cut.
    long = [(1, 1, "no rank"); [(id, id - 1, "no rank") for id in 2:300]]
    with_taxdump(write_taxdump(long, [(id, "n$(id)", "scientific name") for (id, _, _) in long])) do
        @test Taxodist._taxdump_lineage("ncbi:300") === nothing
        @test length(Taxodist._taxdump_lineage("ncbi:200").nodes) == 199
    end
end

@testset "Names match the scientific name first, then the other names" begin
    with_taxdump(small_taxdump(; newline="\r\n")) do
        # "Gen" has an authority row too; authorities are not names of taxa.
        gen = Taxodist._taxdump_candidates(["gen"])[1]
        @test [candidate.id for candidate in gen] == ["ncbi:20"]
        @test [candidate.name for candidate in gen] == ["Gen"]
        @test !gen[1].synonym
        # "alpha" is no scientific name: the common name and the synonym match.
        alpha = Taxodist._taxdump_candidates(["ALPHA", "nothing"])
        @test [candidate.id for candidate in alpha[1]] == ["ncbi:30", "ncbi:31"]
        @test [candidate.name for candidate in alpha[1]] == ["Gen alpha", "Gen beta"]
        @test isempty(alpha[2])
        # Non-ASCII names are matched case-insensitively; type material is not a name.
        @test [c.id for c in Taxodist._taxdump_candidates(["CAF\u00c9 \u00c9TUDE"])[1]] == ["ncbi:40"]
        @test isempty(Taxodist._taxdump_candidates(["type"])[1])
        # A name of a taxon that is not in nodes.dmp is ignored.
        @test isempty(Taxodist._taxdump_candidates(["orphan"])[1])
        res = @test_logs (:warn, r"alpha") taxo_resolve(["Gen beta", "alpha", "9"]; source="ncbi", progress=false)
        @test res.status == ["resolved", "ambiguous", "retrieval_error"]
        @test res.lineage[1] == ["cellular organisms", "Gen", "Gen beta"]
        @test occursin(r"^NCBI Taxonomy \(taxdump \d{4}-\d{2}-\d{2}\)$", res.source)
        expected_date = Libc.strftime("%Y-%m-%d", mtime(joinpath(Taxodist._taxdump_path(), "nodes.dmp")))
        @test res.source == "NCBI Taxonomy (taxdump $(expected_date))"
    end
    # No trailing newline, blank lines, and an invalid merged line.
    dir = small_taxdump(; merged=[(0, 5), (50, 30)])
    write(joinpath(dir, "nodes.dmp"), "\n" * read(joinpath(dir, "nodes.dmp"), String) * "\n\n")
    names_text = read(joinpath(dir, "names.dmp"), String)
    write(joinpath(dir, "names.dmp"), rstrip(names_text))
    with_taxdump(dir) do
        @test Taxodist._taxdump_lineage("ncbi:50").nodes[end] == "Gen alpha"
        @test [c.id for c in Taxodist._taxdump_candidates(["gen beta"])[1]] == ["ncbi:31"]
    end
end

@testset "At most fifty candidates are kept, the lowest identifiers" begin
    n = 60
    nodes = [(1, 1, "no rank"); [(100 + i, 1, "genus") for i in 1:n]]
    names = [(1, "root", "scientific name"); [(100 + i, "Same", "scientific name") for i in 1:n]]
    with_taxdump(write_taxdump(nodes, names)) do
        same = Taxodist._taxdump_candidates(["same"])[1]
        @test length(same) == 50
        @test [candidate.id for candidate in same] == ["ncbi:$(100 + i)" for i in 1:50]
    end
end

@testset "Hashes of names ignore case" begin
    @test Taxodist._hash_name("Caf\u00e9") == Taxodist._hash_name("CAF\u00c9")
    @test Taxodist._hash_name("Homo") == Taxodist._hash_lower(Vector{UInt8}("hOMO"), 1, 4)
    @test Taxodist._hash_name("Homo") != Taxodist._hash_name("Hom")
end
@testset "clean=true searches the cleaned names and keeps the inputs" begin
    with_taxdump(TAXDUMP_FIXTURE) do
        dirty = ["Homo sapiens (Linnaeus, 1758)", "PAN sp.", "MUS L.", "9606", "ncbi:9598", "Fakeosaurus cf. rex"]
        res = taxo_resolve(dirty; source="ncbi", progress=false, ambiguity="first", clean=true)
        @test res.input == dirty
        @test res.status[1:5] == fill("resolved", 5)
        @test res.id[[1, 4, 5]] == ["ncbi:9606", "ncbi:9606", "ncbi:9598"]
        @test res.resolved_name[2] == "Pan"
        @test res.status[6] == "unresolved"
        @test res.cleaning.name[1:3] == ["Homo sapiens", "Pan", "Mus"]
        # Without clean, the dirty names are not found and nothing is recorded.
        plain = taxo_resolve(dirty[1:2]; source="ncbi", progress=false, ambiguity="first")
        @test plain.status == ["unresolved", "unresolved"]
        @test plain.cleaning === nothing
        # A name that cannot be cleaned is searched as written.
        odd = taxo_resolve("()"; source="ncbi", progress=false, clean=true)
        @test odd.status == ["unresolved"]
    end
    @test_throws ArgumentError taxo_resolve("Homo"; clean=missing)
    @test_throws r"must be true or false" taxo_resolve("Homo"; clean="yes")
end

@testset "the taxdump is read again when its files are rewritten in place" begin
    dump = small_taxdump()
    with_taxdump(dump) do
        @test Taxodist._taxdump_candidates(["Gen alpha"])[1][1].id == "ncbi:30"
        names_file = joinpath(dump, "names.dmp")
        write(names_file, read(names_file, String) * "31\t|\tGen gamma\t|\t\t|\tsynonym\t|\n")
        @test Taxodist._taxdump_candidates(["Gen gamma"])[1][1].id == "ncbi:31"
    end
end