# Taxodist.jl 1.2.0

## Breaking changes

- `taxo_cluster()` returns a `Taxodist.Hclust` instead of a
  `Clustering.Hclust`, because Clustering.jl is no longer a dependency (see
  Dependencies). The fields are the same (`merges`, `heights`, `order`,
  `linkage`), so code that reads them is unaffected. Code that dispatches on
  `Clustering.Hclust` or passes the result to other Clustering.jl functions
  should load Clustering.jl and convert it with `Clustering.Hclust(h)` (or
  `convert(Clustering.Hclust, h)`). `Clustering.cutree(h; k=, h=)` works on
  the result directly, and `Taxodist.cutree()` cuts it without Clustering.jl
  (see Clustering).

## Fuzzy matching, ChecklistBank checklists and live tests

- `taxo_clean_names()` removes Markdown emphasis, reads a lone `x`/`X` before
  the genus as a hybrid sign and gives missing ("abbreviated genus") for names
  such as `H. sapiens`.
- `taxo_resolve(...; fuzzy=false, max_distance=2)`: with `fuzzy=true`, names
  that the source does not know are matched approximately in every source but
  The Taxonomicon (an error there), as in R: `"ott"`, `"gbif"`, `"worms"` and
  `"irmng"` through their own services, the others by having the GBIF
  Backbone propose the corrected name, which the source then looks up exactly.
  With an offline NCBI taxdump, `source="ncbi"` matches approximately by
  itself, among the names that start with the same letter and whose length
  differs by at most `max_distance` (the first use builds a cache of the
  lower-case names). A match is accepted only within `max_distance` edits of the name
  (case-insensitive edit distance), which keeps out the higher taxa and
  unrelated names the services also answer with, and it must resolve (also
  within `within`). The
  names matched this way are listed in `resolution.fuzzy` (`input`, `matched`,
  `distance`; `nothing` when `fuzzy=false`, empty when none matched).
  `TaxodistResolution` gains the field `fuzzy`. The argument messages say
  "true or false" instead of R's "TRUE or FALSE".
- `taxo_checklists(query=nothing; limit=20)` lists the checklists of
  ChecklistBank (title, version, size, licence, DOI...), to choose a value of
  `Taxodist.COL_DATASET[]`.
- `Taxodist.COL_DATASET[]` (and `TAXODIST_COL_DATASET`) accepts short names:
  "wfo", "fungorum", "lpsn", "unite" (DNA-based fungal species, CC BY),
  "algaebase" (2021 release, CC BY-NC), "ioc" (IOC World Bird List),
  "clements" (eBird/Clements), "mdd" (mammals), "reptiles", "fishbase",
  "eschmeyer" (Catalog of Fishes), "ictv" (virus species), "osf" (Orthoptera
  Species File) and "nemys" (nematodes)
  and "spiders" (World Spider Catalog), "ants" (AntCat), "odonata", "collembola", "forams", "ostracoda", "plecoptera" and "mollusca" (MolluscaBase).
- Opt-in live tests (`test/test_live.jl`, run with `TAXODIST_LIVE_TESTS=1`,
  optionally `TAXODIST_LIVE_SOURCES=gbif,worms`); see the README.
- The shared test fixtures are synchronised with R's.
- Parity fixes with R: fuzzy matching runs only for names the source does not
  know (a name found outside `within` is not a misspelling) and keeps only the
  closest candidates (ties stay ambiguous); `resolution.fuzzy$distance` is a
  `Float64`. With `clean=true` and `source="gtdb"`, placeholder suffixes such
  as `Escherichia coli_E` are kept (note `GTDB placeholder kept`) and the
  identifier check is case-insensitive. `taxo_clean_names()` treats NBSP and
  the typographic spaces as spaces, gives `missing` ("no genus") for names that
  start with a bracket or whose genus is `x`, `sp`, `spp` or `indet`, drops
  trailing commas and semicolons, removes a leading or lone `×` and an
  upper-case `X` hybrid sign (note `hybrid sign removed`). The taxdump index
  watches `nodes.dmp`, `names.dmp` and `merged.dmp`. `ambiguity="error"` uses
  R's message; `missing` in `taxa` and invalid `query`, `limit` and `within`
  give an `ArgumentError` with R's messages.

### Fixes

- Fuzzy matching in WoRMS and IRMNG measures the distance also against the
  name of the record matched (the synonym written), not only against the
  accepted name: `distance` is the smaller of the two, so a misspelled
  synonym of a very different accepted name is no longer discarded. The
  candidate is still the accepted taxon. The record name is kept in the cache
  (`src_worms_fuzzy_*`, `src_irmng_fuzzy_*`); cache files written before this
  fix still load, and measure the accepted name only.

## IRMNG, BOLD and Wikidata sources

- `source="irmng"` (Interim Register of Marine and Nonmarine Genera, with
  fossil and non-marine genera that WoRMS lacks), `"bold"` (Barcode of Life
  Data System, through the v4 taxonomy API, which BOLD plans to replace) and
  `"wikidata"` (the taxon items of Wikidata, a very deep classification with
  many unranked clades, read with the Wikidata Query Service) in
  `taxo_resolve()`, `taxo_bundle()`, `compare_sources()` and `taxo_sources()`
  (now 13 rows), as in R. WoRMS and IRMNG share one Aphia implementation, with
  the same behaviour and messages as before for WoRMS. IRMNG lineages start at
  its own root `"Biota"`; BOLD lineages add the division of the taxon, without
  a rank, below a synthetic `"Biota"` node; Wikidata lineages follow the
  lowest item number among several parents, treat the rank `"clade"` as no
  rank, and get the synthetic root only when the top node is not `"Biota"`.
  Wikidata identifiers (`wikidata:Q35255`) must keep their prefix, and
  Wikidata requests are spaced by at least one second. The shared fixtures
  cover the new sources.

## GTDB source

- `source="gtdb"` (Genome Taxonomy Database, Bacteria and Archaea) in
  `taxo_resolve()`, `taxo_bundle()`, `compare_sources()` and `taxo_sources()`
  (now ten rows), as in R. Names are looked up directly in the GTDB API (its
  search is by substring and truncated) as genus, family, order, class, phylum
  or domain (a name with a space, as a species); an HTTP 404 means the name is
  absent, any other failure or malformed answer is a `retrieval_error`.
  Identifiers keep their rank prefix (`gtdb:g__Escherichia`) and `gtdb:`;
  lineages start at a synthetic `"Biota"` node. Licence CC BY-SA 4.0.

## Cleaning names in resolutions

- `taxo_resolve(...; clean=false)`: with `clean=true`, names are reduced with
  `taxo_clean_names()` before they are searched, as in R. Identifiers are not
  cleaned and a name that cannot be cleaned is searched as written. The
  `input` column keeps the original inputs and `resolution.cleaning` holds the
  table of changes (`nothing` when `clean=false`).

## Cleaning names

- `taxo_clean_names(x; level="species")` cleans scientific names before they
  are resolved, as R's `taxo_clean_names()`: it removes authorship, years,
  parenthesised text, qualifiers (`cf.`, `aff.`, `nr.`, `?`), hybrid signs and
  underscores, fixes capitalisation, and reduces open nomenclature (`sp.`,
  `spp.`, `indet.`) and bare genera to the genus. `level` is `"species"`,
  `"genus"` or `"infraspecific"` (keeps the subspecies/variety epithet without
  the rank marker). It returns a `DataFrame` with `input`, `name`, `rank`,
  `changed` and `note` (same strings as R); `missing`, blank and unusable names
  give a `missing` name. Offline; it does not check that the name exists.

## New taxonomic sources

- `source="gbif"` (GBIF Backbone Taxonomy), `"col"` (Catalogue of Life, through
  ChecklistBank) and `"worms"` (World Register of Marine Species) in
  `taxo_resolve()`, `taxo_bundle()`, `compare_sources()` and `taxo_sources()`
  (now six rows), as in R. Identifiers carry the prefixes `gbif:`, `col:` and
  `worms:`; the prefix is optional for the numeric GBIF and WoRMS identifiers,
  but Catalogue of Life identifiers are alphanumeric and always need `col:`
  (otherwise the input is a name). GBIF and the Catalogue of Life lineages
  start at a synthetic `"Biota"` node; WoRMS is rooted at `"Biota"`. Synonyms
  resolve to their accepted taxon. The GBIF backbone version (publication
  date) and the Catalogue of Life release (title, version, DOI) are recorded in
  the resolution. `Taxodist.COL_DATASET[]` (default `"3LR"`) pins a Catalogue
  of Life release. The shared fixtures (`test/fixtures/sources`) now cover
  these sources and check R, Python and Julia.
- Source ranks recorded as `"unranked"` are `missing`, like `"no rank"`.

## Three more sources: ITIS, iNaturalist and the Paleobiology Database

- `source="itis"` (Integrated Taxonomic Information System, Solr service),
  `"inat"` (iNaturalist taxonomy; requests are spaced by at least one second)
  and `"pbdb"` (Paleobiology Database, with unranked clades) in
  `taxo_resolve()`, `taxo_bundle()`, `compare_sources()` and `taxo_sources()`
  (now nine rows), as in R. Identifiers carry the prefixes `itis:`, `inat:`
  and `pbdb:` (optional for the numeric identifiers); lineages start at a
  synthetic `"Biota"` node. Synonyms (ITIS, PBDB) and inactive taxa
  (iNaturalist) resolve to their accepted or replacement taxon. Malformed
  answers are failed requests (`"retrieval_error"`). The shared fixtures cover
  the new sources.
## Offline NCBI Taxonomy

- `source="ncbi"` is answered offline from an NCBI taxdump when the
  `TAXODIST_NCBI_TAXDUMP` environment variable or `Taxodist.NCBI_TAXDUMP[]`
  names one: the directory with `nodes.dmp`, `names.dmp` (and `merged.dmp`), or a
  `taxdump.tar.gz`/`.tgz`/`.zip` archive (extracted with the system `tar` or
  `unzip` into a temporary directory, so no dependency is added). No network, no
  rate limit; names, lineages, ranks and candidates equal the online ones (shared
  fixture), merged identifiers answer with the taxon they were merged into, and
  the source is "NCBI Taxonomy (taxdump YYYY-MM-DD)". The complete dump (3.0
  million taxa, 5.3 million names) is read in about 7 s, once per session (again
  when a file changes).

## Speed

- `taxo_from_lineages()` builds its table column by column instead of pushing
  one row at a time (about 3 times faster for 2000 lineages), with identical
  results.
- `distance_matrix()` fills the lower triangle with sequential writes, a
  compile-time metric and a table of reciprocals (as R's C kernel does) and
  mirrors it in blocks: about twice as fast for 2000 to 4000 taxa, with
  identical values.

## Dependencies

- Clustering.jl is no longer a dependency: it was only used for the result
  type of `taxo_cluster()`, which is now `Taxodist.Hclust` with the same
  fields (`merges`, `heights`, `order`, `linkage`); see Breaking changes.
  Clustering.jl is a weak dependency instead (see Clustering below).

## Standardization with the R package

- The Catalogue of Life release is also read from the `TAXODIST_COL_DATASET`
  environment variable (when set and non-empty, it takes precedence over
  `Taxodist.COL_DATASET[]`; default `"3LR"`), with the same validation.
- Malformed or unexpected JSON from OTT, NCBI, GBIF, the Catalogue of Life and
  WoRMS (a wrong type, a missing required field such as `scientificname`,
  `parentId` or `canonicalName`, a classification entry without name or id, a
  body that is not an array where a list is expected) is a failed request: the
  candidates or lineage are `nothing` and the status is `"retrieval_error"`;
  no `KeyError` or `MethodError` escapes `taxo_resolve()`. A missing optional
  `rank` is a missing rank.
- Diagnostic output (`verbose` and `progress` messages, the "Could not retrieve
  lineages" notice, `save_cache()` and `load_cache()` messages) is written to
  `stderr`, like R's cli messages; displays (`show`, `cache_info()`,
  `compare_lineages()`) stay on `stdout`.
- The user agent is `taxodist/<version> (Julia; +https://taxodist.github.io)`,
  as R's `taxodist/<version> (R; +https://taxodist.github.io)`.
- p-values of `compare_sources()` come from Mantel permutations that cannot
  reproduce R's (or Python's) random number streams: for the same seed they are
  not equal across languages (the correlations are).

## Clustering

- `Taxodist.cutree(h; k=, h=)` cuts a `Taxodist.Hclust` as R's `cutree()`
  (groups numbered by first appearance; cutting by height needs increasing
  heights). It is not exported, to avoid a clash with `Clustering.cutree`.
- With Clustering.jl loaded (a weak dependency, through the package extension
  `TaxodistClusteringExt`), `Clustering.Hclust(h)` and
  `convert(Clustering.Hclust, h)` convert a result of `taxo_cluster()`, and
  `Clustering.cutree(h; k=, h=)` works on it directly.

# Taxodist.jl 1.1.0

## New taxonomic sources

- `taxo_resolve()` and `taxo_bundle()` gain a `source` keyword. Besides The
  Taxonomicon (`"taxonomicon"`, the default), lineages can be retrieved from
  the Open Tree of Life reference taxonomy (`"ott"`) and the NCBI Taxonomy
  (`"ncbi"`), through their public APIs, as in R. The resulting resolutions
  work with every function that accepts one: `distance_matrix()`,
  `cross_distances()`, `taxo_tree()`, `taxo_bundle()`, and, through the
  matrix, `taxo_distinctness()`. Identifiers carry a source prefix
  (`"ott:770309"`, `"ncbi:9606"`), ranks are recorded in the same form as for
  The Taxonomicon, and the resolution and its bundles record the source and,
  for the Open Tree Taxonomy, its version. Requests to each source are spaced
  independently; NCBI requests respect its limit of three per second, or ten
  with an API key (`NCBI_API_KEY` environment variable or
  `Taxodist.NCBI_API_KEY[]`): they are spaced by at least 0.4 s (0.12 s with a
  key), and refused requests (HTTP 429) are retried like server errors, while
  other client errors are final. Shared fixtures (real API responses and the
  expected resolutions, `test/fixtures/sources`) check R, Python, and Julia.
  NCBI's XML is read by a small internal reader, so no dependency was added.
- `taxo_sources()` lists the supported sources with their licence and
  citation.
- `compare_sources()` resolves the same taxa in several sources and reports
  the lineage depth of every taxon in each, and the agreement between their
  distance matrices (Spearman correlation and Mantel permutation test; pass
  `rng` for reproducible p-values), i.e. how much an analysis depends on the
  classification it is based on. It returns a `TaxodistSourceComparison`.

## Community analyses

- `taxo_dissimilarity()` computes the taxonomic dissimilarities Î“+ and Î˜+ of
  Clarke, Somerfield and Chapman (2006) between samples, returned as a
  `TaxonomicDistanceMatrix` between samples whose new `method` field records
  the index and whose `metric` records the metric of the taxon distances. They
  credit closely related taxa as near matches, so samples without any taxon in
  common can still be compared; on a flat classification they reduce to the
  presence/absence Bray-Curtis (Sorensen) and Kulczynski dissimilarities, which
  the tests verify. A shared fixture (`expected_community.json`) checks R,
  Python, and Julia.
- `taxo_ses()` computes the standardized effect sizes of the mean pairwise
  distance (NRI) and the mean nearest-taxon distance (NTI) of Webb et al.
  (2002) on taxonomic distances, under a species-pool null model or the
  independent swap, optionally weighted by abundance as in the picante
  package. It returns a `TaxodistSES`; pass `rng` for reproducible results.

## Name resolution

- A candidate nested in another candidate of the same name, such as the
  nominotypical subgenus *Mus (Mus)* inside the genus *Mus*, is no longer
  counted as a homonym, in `taxo_resolve()` and in name-based functions
  (`get_taxonomicon_id()`, `get_lineage()`, ...), as in R. Such names are
  therefore resolved instead of ambiguous, and no homonym warning is emitted
  for them. The lineage is unchanged.

## Performance

- `distance_matrix()` and `cross_distances()`, and therefore `taxo_cluster()`,
  `taxo_ordinate()`, `taxo_heatmap()`, `taxo_bundle()`, and
  `taxo_distinctness()`, compute common-ancestor depths with a sorted index of
  the lineages, as in R: in lexicographic order of the node identifiers, the
  common prefix of two lineages is the minimum of the common prefixes of the
  neighbouring lineages between them, so the depths from one taxon to all
  others take two running minima instead of a node-by-node comparison of
  every pair. Results are identical. On 5000 synthetic taxa a square matrix
  takes about 0.22-0.25 s instead of 0.41-0.65 s, and a 2500 Ã— 2500
  `cross_distances()` 0.2 s instead of 1.7 s.

## Clustering

- `taxo_cluster()` uses a port of the Fortran routines of R's
  `stats::hclust()` instead of Clustering.jl's `hclust()`, so merges, heights,
  and leaf order equal R's for every method, also when distances are tied
  (Clustering.jl matched R's heights but could order tied merges and leaves
  differently). R's `"mcquitty"`, `"median"`, and `"centroid"` methods are now
  available, and R's names (`"ward.D"`, `"ward.D2"`) are accepted alongside
  `"ward_presquared"` and `"ward"`. The result is still a `Clustering.Hclust`
  in the `hclust` field. `taxo_heatmap()` orders its rows with the same
  algorithm (average linkage).

## Bug fixes

- The plain-text fallback parser, used for pages without the structured
  hierarchy block, kept the no-break spaces that indent The Taxonomicon tree,
  so rank labels were not removed and nodes such as `"Clade"` or `"Domain"`
  could enter the lineage (the same bug as in R). Lines are now trimmed of
  Unicode whitespace, and the shared fixture `expected_text_fallback.json`
  (lineages and ranks) checks R, Python, and Julia.
- Taxon names are normalized with Unicode whitespace (no-break space, thin
  space, tabs, line breaks), trimmed and collapsed to one ASCII space, as in R.
- `focal_distances()` gives a `missing` `mrca_depth` (R's `NA`) for a
  community taxon that cannot be found, instead of 0.

## Behavior changes

- `metric` must be a single string (a single `Symbol` such as `:path` is still
  accepted); vectors and other values are rejected with the same messages as
  in R ("metric must be a single string, one of ...", "Unknown distance
  metric ...").
- `ambiguity` in `taxo_resolve()` and `taxo_bundle()` must be exactly
  `"warn"`, `"first"`, or `"error"` (as in Python); other capitalizations are
  no longer accepted.
- `compare_bundles()` reports the metric of each bundle (`metric_old`,
  `metric_new`) and whether it changed (`metric_changed`, also when the
  `"ranked"` metric uses different rank levels); its display warns when the
  distances are not comparable.
- `taxo_distinctness()` returns a `TaxodistDistinctness`, displayed like R's
  `print.taxodist_distinctness()`. Its `metric` and `data` fields, indexing by
  name, and destructuring work as with the named tuple returned before.
- The HTTP user agent follows a format shared by the three implementations:
  `taxodist/<version> (Julia; +https://taxodist.github.io)`.

## Documentation

- The README and the new module docstring (`?Taxodist`) describe the three
  taxonomic sources (how to choose one with `source=`, identifier prefixes,
  request limits and the NCBI API key, `compare_sources()`), the community
  functions, and cite The Taxonomicon, the Open Tree Taxonomy, and the NCBI
  Taxonomy. The README links to the R and Python implementations, and its
  examples of the community functions run offline.
- Every exported name has a docstring (`clear_cache`, `taxo_search`, and
  `summary_counts` had none). The docstrings of the name-based functions state
  that names are looked up in The Taxonomicon and point to
  `taxo_resolve(...; source=...)` for the other sources.
- README and `CITATION.cff` point to the registered repository
  (`https://github.com/rodrigosqrt3/Taxodist.jl`); the README installs the
  registered package with `Pkg.add("Taxodist")`. `CITATION.cff` gains
  `date-released`, `preferred-citation`, references for the three sources,
  and the website `https://taxodist.github.io/`.

# Taxodist.jl 1.0.0

First stable release, matching taxodist 1.0.0 for R. The default distance
metric, the other metrics, and the bundle format (schema 1.1) are now stable:
later 1.x releases will keep their definitions and continue to read bundles
written by this version.

## New features

- **Ranks.** The rank of every lineage node (e.g. `"Kingdom"`, `"Clade"`,
  `"Superfamily"`, `"Genus"`) is read from The Taxonomicon (structured and
  text parsers) and cached with the lineage (`ranks_<id>` / `rawranks_<id>`;
  missing ranks are `null` in cache files). The new `lineage_ranks()` returns
  a `DataFrame` of `node`, `rank` (`missing` when unknown), and `depth`.
  `taxo_resolve()` results gain a `ranks` column, and `taxo_from_lineages()`
  accepts a `ranks` keyword.
- **Distance metrics.** `taxo_distance()`, `distance_matrix()`,
  `cross_distances()`, `closest_relative()`, `focal_distances()`,
  `taxo_heatmap()`, and `taxo_bundle()` gain a `metric` keyword, also passed
  through by `taxo_cluster()` and `taxo_ordinate()`: `"reciprocal"` (default,
  `1/depth(MRCA)`), `"path"` (edges between the nodes), `"wu_palmer"`
  (`1 - 2 depth(MRCA) / (depth(A) + depth(B))`), and `"ranked"` (half the
  path through the standard Linnaean ranks, configurable with
  `Taxodist.RANK_LEVELS[]`; the step weights of Clarke and Warwick).
  `TaxonomicDistanceMatrix` gains a `metric` field (R's `"method"`
  attribute), and `taxo_distance()` results a `metric` element.
- **Taxonomic distinctness.** `taxo_distinctness()` computes Warwick and
  Clarke's Î”, Î”*, Î”+, Î›+, and SÎ”+ from presence or abundance data (agreeing
  with `vegan::taxondive()`); `taxo_distinctness_test()` compares Î”+ and Î›+
  of a sample with random samples from a master list (`rng` keyword).
- `taxonomicon_available()` reports whether The Taxonomicon can be reached,
  with a short timeout, as in R.
- **Bundle schema 1.1.** Bundles record the metric (and, for `"ranked"`, its
  rank levels) and the lineage ranks (`lineage_ranks`, `null` for missing
  ranks). Distances are verified with the stored metric. Schema 1.0 bundles
  are still read but must use the reciprocal metric, and a bundle's `metric`
  must name a known metric.
- New dependencies: the `Random` and `Statistics` standard libraries.

## Breaking changes: lineage parsing

- Lineages are read from the structure of the Taxonomicon page
  (`#ctl00_cphTabContent_divHierarchy`) instead of its text: each node is the
  bold scientific name of a row, rows after the page's own taxon are dropped,
  and the page subject is appended when its own row is missing. Author
  strings, rank labels, `[plesion]`/`Anamorph genus` labels, and the `â€¡`
  marker no longer leak into or remove nodes (e.g. `"Passeres (C."`), and
  clades such as `Terrestrornithes` are no longer lost. **Distances can
  differ from earlier versions.**
- Species are kept as nodes of a queried subspecies, and `Genus (Subgenus)`
  nodes of a queried species of the same genus; other multi-word nodes and
  `[...]` nodes are dropped, and the lineage is truncated at the last match of
  the queried name.
- Pages without the hierarchy block are parsed from text exactly as in R:
  the scientific name is extracted from the start of each line (handling
  `de`, `van der`, `d'`, `Ã–zdikmen`, `R.Br. ex`, ...), qualified prefixes
  (`[crown]`, `[plesion]`, `[stem]`) and rank prefixes require whitespace
  after the rank, the cutoff at the page subject is case-sensitive, and the
  page text is split into lines like R/libxml2 (the extra line breaks Julia
  used to insert at block tags were removed).
- Search results take the ID from the first TaxonTree link whose class is
  exactly `Valid`, and "astronomy" is no longer an astronomical keyword
  (matching R).
- The packaged `taxobase` data was rebuilt with the new parser.

## Bug fixes

- Names with regular-expression metacharacters (e.g. `"Microtus (Agricola)"`)
  are matched literally, and whole-word matching uses Unicode-aware
  lookarounds instead of `\b`.
- `taxo_resolve()` reports names whose candidates were all retrieved but none
  is biological as `"unresolved"` instead of `"retrieval_error"`.
- Among several biological candidates, names marked `nom. inval.`,
  `nom. rej.`, `nom. nud.`, or `nom. illeg.` are considered last (in
  `get_taxonomicon_id()` and `taxo_resolve()`).
- `save_cache()` records the parser version (`meta_parser_version`);
  `load_cache()` keeps only taxon IDs from caches written by older versions,
  with a warning.

## Julia-specific fixes

- The 30 s HTTP timeout was ignored (`request_timeout` exists only in
  HTTP.jl 2); requests now use `readtimeout` and `connect_timeout`.
- `_request_html` retries only network errors; interrupts and programming
  errors are rethrown.
- `taxo_from_lineages()` accepts an ordered vector of `label => lineage`
  pairs (or any ordered dictionary). A plain `Dict` is sorted by label and
  positional `ids` are rejected, because they could previously be assigned to
  the wrong taxa.
- Numeric taxa (`50841`, `50841.0`) no longer crash `taxo_distance()`,
  `mrca()`, `compare_lineages()`, `shared_clades()`, `taxo_path()`,
  `closest_relative()`, `focal_distances()`, `filter_clade()`, or
  `distance_matrix()`; integral floats are treated as integer IDs.
- `closest_relative()` and `focal_distances()` sort unresolved taxa (`NaN`)
  after taxa without a common ancestor (`Inf`), like R's `na.last`.
- `distance_matrix()` accepts `missing` entries (NaN rows, like R's `NA`).
- `taxo_resolve()` accepts a single string; `focal_distances()` gains
  `progress`.
- `taxo_cluster()` accepts R's `"ward.D2"`/`"ward.D"` names and lists the
  supported methods when given an unsupported one.
- Bundle reading rejects booleans as distances or counts, reports
  non-integral counts as `ArgumentError`, and checks that `candidates` (and
  `taxa`) are arrays.
- `summary_taxodist_ord()` reports `eig[1:k]` like R.
- The session cache is guarded by a lock, so lineages can be retrieved from
  several tasks or threads.
- `cophenetic()` no longer rebuilds a set per pair of tips.

## Network

- Consecutive requests are spaced by at least `Taxodist.MIN_INTERVAL[]`
  seconds (default 0.25; 0 disables it).

## Packaging

- Plots.jl is now a weak dependency loaded through the `TaxodistPlotsExt`
  extension: `using Taxodist` no longer loads Plots; run `using Plots` to
  enable plotting.
- Compat bounds for every dependency (including stdlibs and the test-only
  Test); `Plots = "1"`.
- `TAXODIST_VERSION` is taken from `Project.toml` via `pkgversion`.
- Added `LICENSE` (GPL-3) and `.gitignore`; removed stray coverage files.
- Shared parser fixtures (`test/fixtures`) with tests mirroring R's
  `test-parser.R`, plus `expected_text_fallback.json` generated with R to
  check the text fallback parser against R.

# Taxodist.jl 0.9.0

This release mirrors taxodist 0.9.0 for R. See `PORTING-0.9.0.md` for the
correspondence between the three implementations.

## Bug fixes

- `taxo_resolve()` now truncates each selected lineage at the queried taxon
  exactly as `get_lineage()` does, so `distance_matrix(taxo_resolve(x))`
  equals `distance_matrix(x)` and `resolved_name` reports the queried taxon
  (previously the family for genera such as *Periplaneta*).
- Cleaned and uncleaned lineages are cached separately (`lin_<id>` /
  `rawlin_<id>`); `get_lineage_by_id(id; clean=false)` no longer poisons later
  cleaned lookups. One request fills both entries.
- Taxon names are normalized before lookup and located case-insensitively when
  truncating the lineage; `get_lineage("tyrannosaurus")` no longer appends a
  spurious node.
- `taxo_heatmap()` passes plot keyword arguments to `Plots.heatmap` (where they
  override the defaults) instead of to `distance_matrix`, which rejected them;
  `verbose` and `progress` are explicit and resolutions are accepted.
- `cache_info()` reports the names of cached taxa and their IDs (`ids`).
- `get_lineage_by_id()` accepts integer IDs and `nothing`, and raises an
  `ArgumentError` for a vector of IDs; `get_lineage()` likewise rejects
  vectors and returns `nothing` for `nothing`/`missing`.
- `get_taxonomicon_id()` now warns when The Taxonomicon cannot be reached, as
  in R and Python.

## Behavior changes

- `check_coverage()` reports `missing` in `covered` when the server could not
  be reached, instead of `false`.
- `save_cache()` returns the path of the written file.
- Displaying a bundle or passing it to `distance_matrix()` validates its
  structure only; `write_taxodist_bundle()` and `read_taxodist_bundle()` still
  recompute every distance (`validate_taxodist_bundle(bundle;
  check_distances=true)`).

## Performance

- Distance matrices compare integer prefix identifiers instead of strings,
  with type-stable loops.
- HTTP requests are retried with exponential backoff after network errors and
  server errors (5xx); `Taxodist.MAX_TRIES[]` sets the number of attempts
  (default 3).
- Each candidate lineage is retrieved once while resolving a name.

## New features

- `taxo_tree()` builds a `TaxodistTree` directly from lineages, with named
  clades as internal nodes; `newick(tree)` exports it and `cophenetic(tree)`
  reproduces `distance_matrix()` exactly.
- `cross_distances(x, y)` returns a labeled `TaxonomicCrossDistances` matrix
  between two sets of taxa.
- `compare_bundles(old, new)` reports which taxa changed status, identifier,
  or lineage between two bundles (or bundle files) and which distances changed.
- `taxo_resolve()` and `taxo_bundle()` gain `within` to restrict candidates to
  a clade.
- `save_cache()` and `load_cache()` default to a persistent per-user cache
  file (`TAXODIST_CACHE_DIR` overrides the directory).

# Taxodist.jl 0.8.0

- Added `taxo_resolve()` with explicit resolved, ambiguous, unresolved, and
  retrieval-error states, retained candidates, selected identifiers, stored
  lineages, duplicate-input reuse, and configurable ambiguity policies.
- Added `taxo_from_lineages()` for curated, frozen, and fully offline
  classifications with source provenance.
- Extended `distance_matrix()` to consume `TaxodistResolution` objects without
  further retrieval and to return matrices stored in `TaxodistBundle` objects.
- Added `taxo_bundle()`, `validate_taxodist_bundle()`,
  `write_taxodist_bundle()`, and `read_taxodist_bundle()` using the same JSON
  schema version 1.0 as the R and Python implementations.
- Added portable handling for missing distances and positive/negative infinity,
  plus cross-language bundle reconstruction and scientific consistency checks.
- Updated the package version, user agent, citation metadata, documentation,
  and deterministic tests for the complete 0.8 API.

# Taxodist.jl 0.7.0

- Aligned live Taxonomicon lineage parsing with the R and Python
  implementations by reading the complete hierarchy content, including
  intermediate nodes that are rendered as plain text rather than hyperlinks.
- Aligned ambiguous-name candidate matching with the case-insensitive
  whole-word behavior used by R and Python.
- Added deterministic tests for structured hierarchy pages and exclusion of
  descendant taxa after the requested page subject.
- Added a numeric-only pairwise path for distance-matrix construction and a
  cache for final name-resolved lineages, avoiding repeated result allocation,
  filtering, and regular-expression work in warm calls.
- Preserved labeled matrix output and the continuous-prefix MRCA distance
  semantics shared with R and Python.
- Expanded deterministic coverage of cache validation and Gumbo node handling;
  the package test suite now reports complete source-line coverage.

# Taxodist.jl 0.6.0

## Initial Julia implementation

- Ported taxon search, identifier resolution, lineage retrieval, and validated
  JSON cache management from the R and Python packages.
- Implemented the shared continuous-prefix MRCA distance definition, including
  identity, ancestor--descendant, disconnected-hierarchy, symmetry, and
  ultrametric edge cases.
- Added labeled distance matrices, focal comparisons, closest relatives,
  lineage depth, coverage checks, clade membership, lineage comparison, and
  taxonomic paths.
- Added hierarchical clustering, PCoA ordination, dendrograms, ordination
  plots, summaries, and taxonomic-distance heatmaps.
- Added `load_taxobase()` using the same exported reference JSON distributed
  with the Python implementation and generated from the R `taxobase` object.
- Added cross-platform GitHub Actions, Codecov reporting, and citation
  metadata.

