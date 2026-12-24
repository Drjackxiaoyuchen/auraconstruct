# Annotation engines

## Existing annotations

Biopython reads the sequence and feature tables. AuraConstruct keeps feature types, qualifiers, ordered location segments, strands and source names. `source` features are omitted from the drawing. Label preference is `label`, `gene`, `standard_name`, `product`, `note`, then feature type.

Glyph-role priority is explicit saved-project role, feature type, regulatory class, Sequence Ontology qualifier, label heuristic, then Unspecified. Label heuristics are illustration hints and remain visibly labeled. No novel CDSs or interactions are inferred.

From v0.7.16, GenBank exports carry an `ac_unknown_strands` qualifier when a feature or one of its ordered segments has unknown orientation. Native GenBank locations cannot distinguish an uncomplemented unknown strand from a known forward strand. This versioned, wrapped-text-safe transport qualifier restores only unknown values on reimport into AuraConstruct; it never assigns a known direction. It is bound to the complete DNA checksum and the ordered native locations, including their strands. Invalid, unsupported or stale metadata produces a warning and retains the parsed native locations. Editing all strands to known values removes the marker on export. The input model and original source qualifiers remain unchanged. Other software may ignore this extension, and uncertainty already lost in older files without the marker cannot be recovered. Project JSON retains the explicit strand values directly. [INSDC feature-table specification](https://www.insdc.org/submitting-standards/feature-table/) and [Biopython location semantics](https://biopython.org/docs/latest/api/Bio.SeqFeature.html) describe the underlying location representation.

From v0.7.21, GenBank exports also carry `ac_fuzzy_bounds` for features with uncertain boundaries. This versioned, wrapped-text-safe qualifier binds the uncertainty flag to the complete DNA checksum and ordered native locations/strands. Reimport restores only `fuzzy=True`; it does not move integer drawing bounds or invent which endpoint was uncertain, a `<`/`>` sign, or a fuzzy endpoint class. Original location syntax remains in `ac_original_location`; raw source bytes remain the primary evidence. Invalid, unsupported or stale metadata warns and keeps the parsed boundary status. When the model flag is true, export regenerates this application marker for the current DNA and drawing locations; the input model and raw source stay unchanged. When the flag is false, any existing marker, including invalid/stale metadata, is kept so export cannot silently turn an uncertain reference into an eligible exact part. A deliberate correction requires clearing both the flag and this qualifier in a revised reference. Project JSON retains the flag directly; other software may ignore the extension. Uncertainty already lost in older exports cannot be reconstructed from integer bounds alone.

From v0.7.17, GenBank reimport removes ASCII whitespace from a single `ac_db_fingerprint` value only when the result is exactly 64 hexadecimal characters. This repairs spaces introduced by wrapping in older exported files; it preserves letter case, DNA, geometry and other qualifiers. Empty, duplicate, non-hex, wrong-length and non-ASCII-whitespace values remain as parsed. A repair adds a warning and records the original parsed value, restored value and source feature index in project `provenance.import_repairs`. This restores a checksum **claim**; it does not verify a database or establish that the current installed bundle was used. Project JSON retains this audit record. The original input bytes remain the primary source for exact flat-file formatting; this audit records the parser's value, not its original line breaks. Library part identifiers and arbitrary source qualifiers keep their existing separate handling.

From v0.7.19, native cookie recognition works even with a renamed extension. Native SnapGene imports retain each Features-packet entry's raw `directionality` attribute (including an absent attribute), source feature ordinal and native-file checksum in `ac_snapgene_native`. Explicit `1` and `2` keep the parsed forward/reverse locations. `0`, missing and other unsupported single-direction values use model strand `0`, preserving the raw value rather than supplying a forward direction. This is annotation/display metadata, not verified biology. Primers packets retain the public Biopython reader's separate binding-site behavior. Ordered coordinates, DNA, topology and existing qualifiers are preserved.

The importer tags native XML entries in a private in-memory buffer before using public `SeqIO`; it never rewrites the source file or matches features by potentially duplicate labels/coordinates. Tag association is checked exactly and fails clearly if entries are lost or ambiguous. Internal tags are removed, existing application/source qualifiers are retained, and project `provenance.snapgene_import` records the policy, original native-byte checksum and counts. Prior GenBank uncertainty qualifiers copied into a native file remain source evidence; native directionality controls that import. GenBank exports use the existing uncertainty transport to preserve model strand `0` on reimport. Raw native metadata and project/PowerPoint notes retain evidence; a GenBank roundtrip does not carry the full root import history. Legacy projects/previously ingested observations are not rewritten. For gzip input, the native checksum identifies the decompressed `.dna` bytes. Unsupported numeric directions are not expanded into inferred biological interactions. [SnapGene directionality guidance](https://support.snapgene.com/hc/en-us/articles/10242682237588-What-is-Genbank-SnapGene-Format) describes the distinction between displayed directionality and strand orientation.

## Exact reference matching

Choose **Match reference parts** and provide a local FASTA, GenBank, SnapGene or EMBL library. FASTA records act as individual parts. For annotated reference files, individual annotated features act as reference parts. Both strands are searched. Circular queries also search across the sequence origin.

Only unambiguous A/C/G/T reference sequences of at least 12 bases are matched. Matches require 100% sequence identity across the entire reference feature. Repeated matches remain separate. This method is intentionally incomplete for diverged sequences. It is useful for trusted local construct-part libraries, not a general functional annotation engine.

From v0.7.18, annotated references must have a known aggregate strand and the same known strand on every ordered segment. Unknown, mixed or inconsistent orientations and any `ac_unknown_strands` marker (including invalid/stale metadata) are excluded before feature extraction. Exclusion never falls back to matching the entire annotated record. A warning and project `provenance.reference_exclusion_reviews` retain each excluded feature's label/type, coordinates, strands, record identity/DNA checksum and reason, with the query identity, policy, timestamp and raw reference-file checksum when available. These are exclusion reviews, not a complete history of all searches; in-memory references have no raw-file checksum. Existing query annotations and the supplied references remain unchanged. A search with no resulting features retains its unannotated warning. Known consistent joins and featureless references keep their existing matching behavior. FASTA/featureless orientation is relative to the sequence as written; this does not establish biological direction. Palindromic-hit ambiguity is retained from v0.7.20. From v0.7.21, fuzzy source features and any `ac_fuzzy_bounds` marker, including invalid/stale metadata, are excluded too. The versioned exclusion review includes the parsed fuzzy flag; uncertain boundaries are not promoted to new exact hits. Known exact-boundary references retain their matching behavior. Eligibility uses the parsed model and cannot recover uncertainty already lost in legacy imports. Native SnapGene directionality is retained from v0.7.19 as described above.

From v0.7.20, an exact reference sequence identical to its reverse complement produces one hit per query placement with strand `0` on the feature and every segment. Both orientations have the same sequence evidence, so neither is selected. Circular-origin segments use query-forward coordinate order without assigning biological direction. Single-line maps keep a readable question mark beside oriented role glyphs; native PowerPoint group names retain the feature label. Notes explain the ambiguity; a warning and `provenance.reference_orientation_reviews` record the policy, new hit IDs/coordinates, source record/feature identity, reference-part checksum, query identity and raw reference-file checksum when available. In-memory references have no raw-file checksum. These reviews describe newly added ambiguous hits, not every search. Project JSON and PowerPoint notes retain the reviews; GenBank retains strand uncertainty through the existing transport qualifier and the per-feature note.

Previously saved directional annotations and supplied references remain unchanged. A new unknown-strand match can coexist with a saved directional annotation at the same coordinates for review; subsequent reruns do not duplicate the new hit. Existing unknown-strand annotations at the same label/location keep the current deduplication behavior. Non-palindromic matching retains its previous orientation handling. No current/private source evidence is rewritten or claimed biologically verified.

From v0.7.22, direct exact-reference deduplication uses feature type as well as label, ordered query segments and strand. A `gene` and `CDS` at the same placement keep separate features, original qualifiers and role evidence regardless of source order. Existing query annotations remain unchanged. Newly added types that coincide with a different type create `provenance.reference_type_reviews` with the policy, query and raw reference-file identity (when available), group members and their types/sources, plus new matches' source record/feature identity and DNA/part checksums. A warning requests review: coincident coordinates do not establish a biological relationship. These are reviews of newly retained type collisions, not a complete matching or deduplication history. Reruns adding no new types do not append another type review. Project JSON and PowerPoint notes retain it; GenBank retains separate features and qualifiers, not the root review.

Same-type/label/placement duplicates retain the previous first-match behavior; their qualifiers are not merged or claimed equivalent. Different labels remain separate as before. Previously collapsed annotations are not reconstructed without searching the source again. Glyph roles are unchanged, so coincident features can overlap visually; visibility can be adjusted without deleting their data. Canonical private-library exports still use the documented semantic consensus and keep source observations/type alternatives separately; this change does not turn canonical parts into multiple biological assertions. This type policy does not change pLannotate matching, evidence classes, fuzzy/strand eligibility or uncertainty transport. The [INSDC feature keys](https://www.insdc.org/submitting-standards/feature-table/) distinguish gene regions and coding sequence annotations.

Matches append with source `exact-reference:<filename>` and never overwrite imported features. A sequence match supports identity to the supplied reference; it does not verify function in the current construct.

## pLannotate

The supported integration uses **pLannotate 2.0.0**, BLAST, DIAMOND, Infernal and database bundle v2. Install it in a separate managed environment using mamba/micromamba/conda and curl:

```bash
.venv/bin/python scripts/setup_plannotate.py
.venv/bin/auraconstruct serve
```

The setup script creates `~/.local/share/auraconstruct/plannotate-env` (override the root with `AURACONSTRUCT_DATA_DIR`), downloads the official 256 MB release archive, verifies its published SHA-256, and lets pLannotate validate the individual database files. It leaves the app virtual environment and other Python installations unchanged. It does not run or download databases merely because a sequence is uploaded. Follow the [official installation documentation](https://github.com/mmcguffi/pLannotate) for alternatives. `AURACONSTRUCT_PLANNOTATE` can point to an existing executable.

Open the studio, upload a GenBank/FASTA file containing DNA, set **Circular** or **Linear**, and choose **Run pLannotate**. Uploading alone does not start annotation. The button is enabled only after the executable, external search tools, database manifest and required database files pass readiness checks. A truly empty file has no sequence to annotate.

Run `auraconstruct doctor --verify-databases` after installation, a database change, or suspected corruption. It prints JSON, reads every database file and compares its SHA-256 with the manifest; `database_integrity: "verified"` means all listed files passed. Missing files, malformed manifests and checksum mismatches make the check fail with exit status 1. The reported manifest fingerprint identifies the bundle metadata; it is not a fresh content-integrity check. Normal studio/API readiness and `auraconstruct doctor` check the reported database directory, manifest and file availability, with `database_integrity: "unchecked"`, so page loads and annotations do not repeatedly hash the full bundle. Verification checks local files against the manifest, not the biological correctness of its entries.

The adapter writes one temporary FASTA, invokes `plannotate batch -i INPUT -o OUTPUT -f annotated --cores 2`, adds `--linear` for linear DNA, and reads its annotated GenBank output. It requires explicit linear/circular topology. Temporary files are deleted after the operation. The default timeout is 600 seconds. The child process prepends its own search-tool directory and disables unrelated Python user-site packages; processing stays on the machine running the app.

From v0.7.3, CLI validation/export can request `--annotation-mode detailed`. This probes the installed engine's isolated `batch --help` and adds the legacy `--detailed` flag only when it is advertised as an option. Engines without that flag produce an explicit error; absence does not establish what their default nested-feature policy does. `--annotation-mode default` adds no mode flag and keeps existing studio/default behavior. The requested mode and flags are recorded in run provenance, and new GenBank predictions retain `ac_annotation_mode`. Illustration `--detail` controls figure callouts separately from engine annotation mode.

```bash
auraconstruct validate-annotation source.gb -o PRIVATE_NEW_DIRECTORY --annotation-mode detailed
auraconstruct export source.gb --annotate plannotate --annotation-mode detailed -o map.pptx
```

Legacy detailed mode can retain overlapping annotations of different source types, including additional fragments that need review. More calls do not establish better biological accuracy. Compare runs with original annotations withheld and preserve imported features rather than replacing them.

From v0.7.4, the studio's **pLannotate search** selector offers **Default search** and **Include overlapping features**. Default remains selected initially. `/api/status` reports base readiness and per-mode availability separately, using the installed capability gate; inability to verify detailed mode leaves default search usable. The selector and run button are disabled during a run, and the chosen mode is sent explicitly to `/api/annotate`. That endpoint defaults older requests to `default`, rejects unknown modes and rechecks support before search. Mode selection affects the next requested annotation, while the applied mode remains in the resulting project/GenBank provenance. Figure detail continues to control callouts independently.

From v0.7.5, **Recorded annotation history** beside the construct shows the last saved pLannotate mode, engine/database version, time and predictions added when those fields exist. It compares the saved query hash/topology with the current record and flags differences without deleting features or rerunning annotation. Missing legacy metadata remains unknown; imports with no run history can still contain annotations. This describes saved metadata, not independent verification of a historical run or biological function. Changing the next-search selector does not rewrite the applied mode. The same mode/query summary appears in native PowerPoint notes alongside the full saved provenance.

The input and output sequence must match exactly before features are merged. Predictions append with source `pLannotate-prediction`; imported features remain. Engine version, database version/fingerprint, query sequence hash and run timestamp are recorded in project provenance. Generated GenBank features retain engine/database identifiers and the search evidence supplied by pLannotate. Single-line editable PPTX export works on the resulting model.

## Live validation, 2026-11-14

The actual engine and full default database search were run locally, with original feature annotations withheld:

| Sequence-only input | Length | Predicted features | Observation |
| --- | ---: | ---: | --- |
| pYTK001, circular | 2,676 bp | 7 | GFP, cat resistance CDS/promoter, origin and terminators detected |
| pMYT095, circular | 12,866 bp | 18 | Cas9, reporters, selection, origins, gRNA scaffold and tRNAs detected; some calls are marked fragments |
| pYTK001 rotated through the cat CDS | 2,676 bp | 7 | cat retained as a joined feature across the circular origin |
| pYTK001 treated as linear | 2,676 bp | 7 | Linear mode completed without changing the sequence |

Every output retained the exact input DNA and exported as one editable PowerPoint slide. These counts describe predictions, not annotation accuracy or complete recovery of deposited features. The database bundle manifest is v2, built 2026-07-05; its sources have their own dates and versions. Missed features, fragments and conflicting labels need review. Runtime measurements and raw outputs stay in the local validation directory rather than the public repository.

## Repeatable annotation-withheld validation

```bash
auraconstruct validate-annotation deposited.gb -o /private/path/validation-run --topology circular
```

This local command requires exactly one input record and runs pLannotate on its DNA with zero input features and no imported annotation provenance. It retains the raw source, feature-free query FASTA, predicted GenBank/project JSON, Aureka single-line SVG/native PPTX, artifact checksums, engine/database identifiers and UTC timestamps. A failed run records its error instead of a completed result. Use a new output directory each time; these artifacts contain DNA and should remain private.

After annotation, `report.json` compares the original and predicted features of one GenBank type (`--feature-type CDS` by default). Candidates require the same known strand and at least 90% coverage of **both** interval unions (`--minimum-overlap 0.9`). Joined/circular-origin intervals retain their original ordered segments; union coverage prevents counting overlapping segments twice. Names are not matching criteria. Exact interval coverage does not establish identical coding interpretation or function. No rotation or realignment is performed, and DNA or topology changes reject the comparison.

The report keeps reference and prediction denominators separate, lists unmatched features, and exposes multiple candidates. An unambiguous pair requires exactly one candidate in each direction; duplicate annotations are not silently assigned to a preferred match. Fuzzy boundaries and unknown/mixed strands remain listed but are excluded from agreement counts. Zero eligible source features means no agreement assessment is available. Deposited annotations may be incomplete or wrong, so unmatched predictions are not established false positives and the output is not a measured accuracy, precision or recall score.

From v0.7.31, `unmatched_reference_overlap_review` explains positive coordinate overlaps that failed the unchanged candidate rules. For each eligible reference feature without candidates, it reports up to three otherwise eligible predictions of the selected type/role, with overlap bases, both interval-union lengths, both coverage fractions and explicit strand/coverage rejection reasons. Ranking uses descending minimum reciprocal coverage, then maximum coverage, then prediction index; labels and strand agreement do not change the order. Total overlaps, omissions and empty results remain explicit. Uncertain or semantically excluded features are not ranked. These diagnostics neither align sequences nor infer equivalent function, and do not promote rejected overlaps to matches or change agreement counts. The diagnostic policy is versioned separately from the unchanged comparison policy. New live validations and saved-result reviews include it; older reports and engine outputs are not rewritten.

The report also records source/prediction feature-type counts. Some deposited files encode every feature as `misc_feature`; those have zero CDS reference features even when the illustration assigns CDS glyphs from labels. The report explicitly marks a CDS assessment unavailable in that case. Illustration heuristics do not rewrite the deposited feature types for evaluation.

## Private library foundation

`auraconstruct library seed-demos` ingests the six already bundled source files into the local SQLite library; it is not a new Addgene download. `library stats`, `library ingest ... --source-url ... --license ...`, and `library export -o references.gb` support provenance-preserving reference management. Raw files, the database, aliases and source observations stay under the local data directory. The library currently provides exact reference matching, distinct from pLannotate's similarity search; broader acquisition is queued while pLannotate is prioritized.

Ingestion retains predictions, reference matches, manual/unknown-tool annotations and historical sequence annotations as separate evidence classes. They remain in the raw files and observation table, but cannot supply reference labels, provenance or glyph roles for subsequent matches. Reference export and `matchable_parts` require an unambiguous, non-fuzzy source annotation of at least 12 bp; `old_sequence`, `misc_difference`, `variation` and `unsure` entries are excluded. Legacy rows are rechecked from their saved source/engine metadata without deleting or rewriting observations. From v0.7.21, `source-semantics-v4` also excludes any retained `ac_fuzzy_bounds` marker even if the stored fuzzy flag is false; this changes reference revisions without modifying source observations. Reimporting an AuraConstruct library export does not turn it into an independent source. Counts can therefore decrease after an eligibility change while all observations remain intact. Imported source evidence is still unverified and may contain errors; this filter cannot identify predictions whose provenance was stripped before import.

Reference export revisions in v0.6.4 hash the exact exported GenBank bytes with the version prefix `auraconstruct-reference-v2` followed by a newline. The export records its eligibility-policy identifier, also retained in matched-project provenance. Changes to exported aliases, roles, source URLs or license notices therefore change the revision even when no new observations are added. Identical export content remains stable; excluded prediction-only sources do not affect it. This replaces the earlier observation-ID-only hash, so existing libraries receive a new revision without changing their DNA or deleting observations. It identifies the exported reference snapshot, not every field in SQLite: private retrieval notes and timestamps remain stored separately and are not included unless exported.

From v0.7.1, policy `source-semantics-v2` resolves generic context using explicit source feature types, regulatory classes or Sequence Ontology terms. For example, a `gene` context and a `CDS` covering the same part can supply a CDS role. This is not a majority vote: repeated generic observations cannot outweigh explicit semantics. Different functional roles, or saved glyph roles contradicting explicit source semantics, remain unresolved. Export qualifiers retain the role/type alternatives, conflict flags and resolution method; no raw observation is rewritten. This resolves representation differences, not biological function. [NCBI feature-table guidance](https://www.ncbi.nlm.nih.gov/genbank/feature_table/) distinguishes gene context from CDS annotations.

From v0.7.16, reference policy `source-semantics-v3` additionally excludes observations with unknown aggregate strand or an `ac_unknown_strands` marker from private-library reference exports and custom-index inputs. This includes mixed-strand joins and conservatively excludes invalid uncertainty markers. Raw observations, coordinates, aliases and conflicts remain in SQLite. The policy revision intentionally changes reference snapshot fingerprints; previously built indexes remain immutable and must be checked separately for integrity and freshness.

## Private custom search index

```bash
auraconstruct library build-index -o ~/.local/share/auraconstruct/indexes/source-v1
auraconstruct library index-status ~/.local/share/auraconstruct/indexes/source-v1
# Optional independent experiment; keep both snapshots for comparison:
auraconstruct library build-index --profile parts -o ~/.local/share/auraconstruct/indexes/parts-v1
```

`build-index` reads the eligible source-reference export, converts each reference to its biological strand, and invokes the isolated engine's `plannotate makedb` with nucleotide FASTA/description CSV, BLAST and `--no-builtins`. It requires pLannotate and `makeblastdb`. The 180-second build timeout is configurable with `--timeout`; failed builds retain a failed manifest and diagnostics. Existing output directories are never overwritten.

Unresolved role conflicts and all strand conflicts are omitted from the search index and listed in the manifest, while their raw observations remain in SQLite and the retained reference GenBank. Context resolved by explicit source semantics can be included; entries keep the resolution method and alternative roles/types alongside aliases, source URLs, license notices, part hashes and the reference revision/policy. Input and compiled-index hashes form a versioned bundle fingerprint. Everything in this directory contains private reference data and should stay outside public GitHub. Existing index snapshots remain immutable and verifiable; adopting a new policy requires a build in a new directory.

The default `--profile source` retains eligible context entries. Optional `--profile parts` omits roles `generic`, `region` and `engineered_region` before searching. This can reduce competition from broad contextual intervals over nested feature calls; it also removes potentially useful annotations. All exclusions remain in the manifest with their reasons and source metadata, and the full reference export remains byte-identical between profiles built from the same library snapshot. Other roles may still come from illustration label heuristics; this profile does not establish function, rewrite source types, or guarantee that pLannotate will report a particular hit. Both profiles exclude unresolved role/strand conflicts. Compare both runs and review omissions before adopting the smaller index.

From v0.7.2, index manifest schema 2 records the profile in its integrity fingerprint. `index-status` still verifies schema 1 snapshots using their original hash contract and reports their full-source profile. Neither a new profile nor a successful integrity check activates a custom index in the studio.

Single-line SVG/PPTX display labels retain an explicit trailing `(fragment)` qualifier when shortening long names. Full source labels remain in the project and slide notes; this display rule adds no biological interpretation.

`index-status` checks every manifest-listed file and the manifest fingerprint; it reports integrity readiness, not biological accuracy, search coverage, or agreement with the newest library revision. Later acquisitions require a build in a new directory. The saved `databases.yml` can be passed with `-y` to a separate, isolated pLannotate batch run. Its output remains similarity predictions and must not be ingested as independent source evidence. The studio's **Run pLannotate** button continues using the default builtin bundle.

This standalone index is intended for evaluation. Deposited labels can be incomplete or contextual, and the conflict filter can omit useful markers. It is not a replacement for the builtin database. Compare source/prediction denominators and review missing/fragment calls before using a custom configuration for presentation annotation. Custom search was tested separately from the default engine; index verification alone does not establish a successful query.

## Interpretation

Imported annotations may themselves be wrong. Exact matches and pLannotate calls produce sequence-based assignments. User edits are manual decisions. None is an experimentally validated function, expression result, or binding measurement merely because a figure displays it.

## Structured local-library exact matching

The local-library annotation route now passes validated structured reference
records directly to the exact matcher. It preserves exact source URLs, aliases,
terms and canonical part IDs without reparsing a GenBank export. The result
records both the eligible-reference revision and the exact metadata revision/
policy. Feature sources use `exact-reference:local-library-…json`; this describes
the structured reference identity, not a pLannotate run or validated function.
The studio summary and PowerPoint notes describe the latest local-library search
separately from any pLannotate history. New searches save their actual query DNA
hash/topology, time, number of added matches (including zero) and reference
revisions in `local_library_last_run`. Render checks recompute query identity;
legacy reference revisions without a saved query are reported as incomplete.
The summary does not check the current library or prove retained feature validity.
Each new hit also records its own reference/metadata revisions. A later rerun
retains existing hits and their original provenance; construct-level revisions
describe the most recently used reference snapshot, not every existing feature.

Sequence matching, strand handling, circular joins and duplicate handling retain
the existing exact-match rules. Imported annotations remain intact, each added
hit owns its qualifier data, and reference/input records are not modified.
Project JSON and native PowerPoint notes retain exact metadata. GenBank exports
can still wrap long qualifiers; they are not a lossless machine-provenance store.
Reimported exact matches remain derived reference evidence, not independent
source observations. The user-supplied reference-file route stays available.

## Preserve structured source metadata in private indexes

New schema-5 bundles include `references.json`, built directly from one read-only
SQLite snapshot alongside the GenBank export. The builder uses these structured
records for exact aliases, source URLs, license notices and other source fields;
it does not recover machine metadata by reparsing wrapped GenBank qualifiers.
Long URLs, Unicode text and intentional spaces survive in the manifest and CSV.
Raw source files/observations and the existing GenBank export contract are retained.

`reference_metadata: verified` means the recorded structured source fields agree
with the manifest and CSV descriptions supplied to the engine. DNA/part identity
is checked independently against JSON, GenBank and oriented search FASTA. The
metadata policy and deterministic metadata revision are fingerprinted. Explicit
freshness checks compare both the eligible GenBank export and the exact structured
metadata, so metadata-only changes cannot be hidden by text wrapping.

Schema 1-4 snapshots retain their original verification contracts and report
structured metadata as not verified. New snapshots require a new directory. This
checks recorded provenance consistency, not source truth, licensing permission,
compiled-engine semantic equivalence or biological function. Engine-generated
GenBank notes can still wrap; use the structured sidecar/manifest for machine
provenance. The studio continues to use its builtin database.

## Verify canonical part identities

New indexes use manifest schema 4. GenBank line wrapping can insert whitespace
inside long machine identifiers when a reader rejoins qualifier lines. The builder
normalizes whitespace only in the library part SHA-256 identifier, then requires
64 hex digits and verifies the value against the canonical reference DNA before
calling an external builder. Malformed, multiple or DNA-mismatched values fail.

The manifest records the verified `part_sha256` and the untouched parsed qualifier
as `part_sha256_raw`. Source files, sequence, coordinates and other qualifiers are
not rewritten. Schema-4 status checks independently bind every indexed and
excluded entry to its recorded reference sequence, including completeness,
unique entry IDs and indexed FASTA sequences in their biological orientation.
`part_identity: verified` is separate from reference freshness,
query coverage and biological validity. The identity policy is fingerprinted.

Schema 1/2/3 snapshots keep their original byte-integrity contracts and report
`part_identity: not_verified` / `part_identity_policy: legacy-unchecked`.
Previously built private snapshots may contain whitespace in their part-ID fields;
they are retained unchanged. Rebuild in a new directory for verified identities.
Structured manifests/CSV metadata are authoritative for these identifiers;
free-text GenBank notes may be wrapped again and should not be treated as a
lossless machine-ID store. No custom index is automatically activated.

## Preserve explicit regulatory semantics in custom indexes

New indexes use manifest schema 3 and record the integrity-protected
`explicit-regulatory-role-v1` search-type policy. pLannotate's descriptions CSV
accepts a feature type without a `regulatory_class` field. For source features of
type `regulatory`, the builder therefore encodes an equivalent engine type only
when the reference role was resolved from explicit source semantics: promoter,
terminator, RBS, operator or polyA signal. Neutral labels work; label heuristics
and manual display assignments do not trigger conversion. The regulatory-class
parser also handles `polyA_signal_sequence` after case normalization.

Each manifest entry and engine description retains the source `type`, the
`engine_type` actually sent to the builder, its basis, reference part hash, source
URLs, aliases and alternatives. Source observations and `references.gb` are not
rewritten. Hits remain predictions carrying source-derived semantics, including
fragment calls; the type conversion does not establish functional completeness.

Schema 1/2 snapshots retain their original hash contracts and report the legacy
source-type passthrough policy. Adopting schema 3 requires a new private directory;
existing snapshots are not modified. Reference freshness describes source-export
identity and is separate from this recorded search-type policy. No new index is
automatically activated in the studio.

## Compare a private index with the current library

```bash
auraconstruct library index-status /path/to/private/index --check-current-library
# Compare an explicitly selected library:
auraconstruct library index-status /path/to/private/index --check-current-library --db /path/to/library.sqlite3
```

`ready` and the command's exit status describe the recorded bundle's integrity.
The separate `freshness` field is `not_checked` by default. With the explicit
comparison it is `current`, `stale`, or `unavailable`. A stale snapshot can still
pass integrity; an absent, empty or unreadable current library is unavailable,
not proof that the snapshot is invalid. An unverified bundle is not compared.
The comparison opens the library read-only and never creates a missing library,
rebuilds an index, or changes the studio database.

Freshness compares the complete eligible source-reference export, including its
source URLs, terms, aliases and annotation alternatives. A newly recorded source
context can change the revision without adding a DNA part. `current` means this
reference snapshot matches; it does not establish query coverage, annotation
accuracy, absence of excluded conflicts, or biological validity. Selection-profile
exclusions remain in the versioned manifest.

## Per-feature evidence review

Choose **Review evidence** in the feature table to inspect the original type,
annotation source, glyph assignment, explicit fragment flag and all recorded
qualifiers. Values retain their original units: a score named `identity` is not
automatically converted into a percentage or interpreted as biological function.
Missing or unfamiliar fragment flags stay unknown; `False` does not verify completeness.

The review lists annotations sharing occupied sequence intervals, including hidden
and opposite-strand features. Joined gaps and touching boundaries do not count.
“Within”, “contains” and “same span” describe coordinates only; they do not infer
regulation, component identity or parent/child biological relationships. Reviewing
does not change the sequence, annotations or illustration visibility.

PowerPoint notes retain the visible features' raw qualifiers alongside their source
and coordinates. The construct remains a single line with native editable glyphs.


## Review regulatory coordinates across feature types

`auraconstruct validate-annotation source.gb -o NEW_PRIVATE_DIR --feature-role promoter`
compares explicit promoter semantics in both `promoter` features and INSDC
`regulatory` features with `/regulatory_class="promoter"`. Other selections are
`rbs`, `terminator`, `operator`, `polya_signal` and `polya_site`. Use either
`--feature-role` or `--feature-type`; the default remains exact `CDS` type.

The role comparison recomputes semantics from original feature types,
`regulatory_class` and exact SO identifiers in `SO`, `SO_terms` or `db_xref`.
Label guesses and saved display-role overrides cannot establish eligibility.
Relevant label/display-only features and conflicting explicit semantics remain
listed with exclusion reasons. Fuzzy, unknown/mixed-strand features remain
excluded from coordinate agreement. Source and prediction denominators,
ambiguous overlaps, unmatched features and original ordered segments stay
separate. This selects annotations for review; it does not run motif prediction,
change glyphs, validate function or improve engine database coverage.

Polyadenylation signals (SO:0000551) and cleavage sites (SO:0000553) are distinct
comparison selections, even though the existing illustration role groups them.
No coordinates are rotated or realigned. For another selection on an existing
private result, call `compare_annotations` with `feature_role=` to avoid rerunning
the external search. The CLI still withholds all source features before searching.

Primary semantics: [INSDC feature table](https://www.insdc.org/submitting-standards/feature-table/),
[polyA signal](https://www.sequenceontology.org/browser/current_release/term/SO:0000551/),
[polyA site](https://www.sequenceontology.org/browser/current_release/term/SO:0000553/).


## Review a saved result without another search

`auraconstruct review-annotation SOURCE.gb SAVED_RESULT.json -o NEW_PRIVATE_REVIEW_DIR`
compares CDS plus all six regulatory selections in one report. Both inputs may
be a supported sequence file, a construct JSON or a single-record project JSON.
The command does not run pLannotate, query a database, ingest predictions into the
library or redraw/export a figure. It rejects changed DNA/topology and multiple
records; existing review directories are never overwritten.

The private directory retains the two original input byte streams, SHA-256
checksums, source/prediction feature counts and full separate comparisons in
`report.json`. Recorded prediction provenance is retained as a saved claim,
not independently verified engine execution. Missing source annotations leave
assessment unavailable, rather than treating predictions as established truth.
Use `validate-annotation` for a new annotation-withheld external-engine run.
This review command is useful when checking another feature class or comparing
existing default/detailed results without rerunning expensive searches.


## Choose visible annotations from the evidence dialog

The studio evidence dialog has **Hide from figure / Show in figure** controls
for the selected feature and every overlapping annotation, including currently
hidden overlaps. These are manual illustration choices; no annotation is ranked
as biologically correct or automatically removed. Stale dialog actions are
rejected if the construct changes.

Visibility updates the canvas, shown-feature count and native SVG/PowerPoint
exports. All sequence, coordinates, qualifiers and source evidence stay in the
current record. Saved project JSON retains visibility choices and all features;
GenBank retains all annotations but does not persist illustration visibility.
PowerPoint glyphs and feature notes include the visible selection. Use a Show
control or the table's select-all checkbox to restore features.


## Location and uncertainty in feature review

From v0.7.23, **Review evidence** shows current coordinates as 1-based inclusive ordered segments, each segment's recorded strand, the recorded aggregate strand, whether all strands are known and consistent, and boundary uncertainty. The read-only API also retains 0-based half-open model segments for unambiguous transport. Joined/origin-crossing segments are not sorted or merged for this display. Unknown/mixed/inconsistent orientations stay explicit; no direction or fuzzy endpoint sign is inferred. These are current annotation values, including user edits, rather than independently validated biology.

An unset fuzzy flag means no uncertainty was recorded, not that the boundaries are verified. Presence of strand/boundary transport metadata, including empty, malformed or stale markers, is disclosed without claiming validity or re-decoding it. Import warnings and raw source evidence remain relevant. Native SnapGene directionality continues to follow the importer policy; raw native qualifiers remain available separately. The panel uses plain text for source labels, coordinates and notes; viewing it changes no DNA, feature, provenance or export geometry. Existing visibility controls still change only figure visibility, while project/GenBank retain annotations. This review display does not rerun pLannotate or change exact-reference eligibility.


## Withholding complete records from private references

From v0.7.24, `library export` accepts repeated `--exclude-sequence-sha256 HASH` options. Each hash identifies the uppercase complete DNA string stored for a record. All records with that exact checksum are excluded before alias, type/role consensus, source URL and license aggregation. This includes differently formatted files with identical DNA; unrelated records in a multi-record file remain eligible. Source records, raw files, observations and global library counts are unchanged. Without exclusions the previous export bytes and snapshot format are retained.

```bash
auraconstruct library export --db /private/library.sqlite3 \
  --exclude-sequence-sha256 COMPLETE_QUERY_DNA_SHA256 \
  -o /private/filtered-reference.gb > /private/filtered-reference-audit.json
```

Supply a real 64-character hexadecimal checksum, not the placeholder. Hashes are validated, normalized and deduplicated. Filtered exports recompute each stored record DNA checksum inside the read snapshot; an inconsistent checksum stops selection without rewriting evidence. This checks record identity for filtering, not every aspect of library integrity. The CLI audit JSON records the versioned selection policy, requested hashes, excluded record/observation counts, reference revision and metadata revision. A request matching zero records explicitly reports zero exclusions. GenBank features retain `library_sel_policy` and `library_excluded_sha` claims; flat-file qualifier wrapping can insert spaces, so retain the exact CLI JSON for the checksum list/counts. Filtering that leaves no eligible references fails clearly instead of using excluded references.

The Python `reference_export`, `reference_genbank` and `annotate_library` functions accept `exclude_sequence_sha256=[...]`. Structured matching retains exact selection metadata in the latest search summary and each new feature's reference metadata; project JSON and PowerPoint notes preserve it. An unfiltered subsequent search clears the latest selection summary while old features keep their own qualifiers and revision. The studio button retains its default unfiltered behavior; exclusions are an explicit CLI/Python evaluation option.

From v0.7.25, `library build-index` and Python `build_index` accept the same exclusion option before selecting index entries. For a private standalone pLannotate experiment:

```bash
auraconstruct library build-index --db /private/library.sqlite3 --profile parts \
  --exclude-sequence-sha256 COMPLETE_QUERY_DNA_SHA256 \
  -o /private/filtered-parts-v1 > /private/filtered-index-audit.json
auraconstruct library index-status /private/filtered-parts-v1 \
  --db /private/library.sqlite3 --check-current-library
```

Repeat the hash option to withhold multiple complete records. The immutable schema 5 manifest records `reference_selection` with its versioned policy, exact normalized hashes and excluded record/observation counts. Structured reference metadata and search-description JSON carry the same selection; verification binds these claims, feature qualifiers, compiled inputs and manifest fingerprint. Builds without exclusions retain the existing unfiltered format and legacy indexes keep their original verification contracts. Index directories are never overwritten or activated automatically.

Freshness uses the recorded exclusion mask when comparing the current library, including exact selection counts and retained metadata. Adding another excluded record can therefore make metadata stale even if retained reference DNA is unchanged. Integrity verifies the frozen snapshot; freshness compares it with the current selected source pool. Neither proves search coverage or that a predicted label is biologically correct. Use DNA-only queries, retain their original annotations separately for coordinate review, and record the selected index fingerprint and exclusion audit with predictions. The default studio database remains unchanged.

This is complete-record identity filtering, not a leakage-proof biological benchmark. Rotated, reverse-complemented, related or differently deposited DNA strings are not automatically grouped. Shared parts in retained records can still match; publication/lab relatedness and common database overlap remain separate concerns. A held-out exact match is reference identity evidence, not functional validation, and pLannotate predictions remain a distinct evidence class. Record exclusion choices and separate source/prediction denominators when evaluating coverage.

## Validating with a pinned private pLannotate index

From v0.7.26, the source-withheld runner accepts an explicit private directory and the exact index fingerprint reported by `library index-status`:

```bash
auraconstruct validate-annotation /private/source.gb -o /private/new-run \
  --private-index /private/filtered-parts-v1 \
  --index-fingerprint EXACT_INDEX_SHA256
```

Replace the placeholder with the real 64-character SHA-256. Both options are required together. Python `validate_annotation` and `plannotate` accept `index_directory` and `index_fingerprint`; ordinary calls retain the default engine databases. This option is not exposed through the studio or browser API and does not activate a global configuration.

The private route verifies the frozen index and requested fingerprint before searching, requires `blastn` and the same reported engine version used to build it, and passes that index's configuration to pLannotate. It does not depend on builtin database readiness or silently fall back to builtins. It verifies index integrity and the pin again after a successful search before accepting results. DNA or topology changes reject the output. Verification describes the bytes observed at those checks; do not edit an index while it is being used.

Each annotation run retains the verified index fingerprint, reference/metadata revisions, profile and recorded selection audit, including whether the complete query DNA hash appears in its exclusion mask. This boolean describes the requested identity mask; it does not prove related records, common parts, rotations or reverse complements were withheld. Unfiltered indexes are permitted and report false. No exclusion is applied automatically. New prediction features carry their own private-index metadata; imported features remain unchanged. Exact structured claims remain in project JSON and editable PowerPoint notes, including runs with no added features. GenBank free-text qualifiers can wrap long JSON/checksums; use project JSON for exact values.

From v0.7.32, add `--require-query-exclusion` when a private validation must use an index whose recorded exclusion mask includes the complete query DNA SHA-256. Python `validate_annotation` and `plannotate` accept `require_query_exclusion=True`. An absent or different query checksum stops before batch search and raw-process capture, with no fallback to builtins; a validation report records the failed request. The option requires an explicit private directory and fingerprint. Successful runs and retained process manifests record `query_exclusion_required: true`. Existing calls remain opt-in. Build a new index with `library build-index --exclude-sequence-sha256 QUERY_SHA256` and its own output directory; do not modify historical pins. This checks the verified snapshot's exact-sequence exclusion declaration, not independent benchmark sampling: rotations, reverse complements, related constructs and shared parts are not automatically excluded. Source annotations remain unverified evidence.

Integrity and library freshness remain separate. This runner uses the explicitly pinned snapshot and reports freshness as not checked; use `library index-status --check-current-library` separately when needed. A stale but intact snapshot can still be deliberately evaluated. Invalid/mismatched selections fail clearly; a search-time verification failure produces a failed validation report, with no successful figure export. Successful predictions are compared with withheld annotations using the existing denominators and uncertainty rules, without changing source storage or reference eligibility.

## Single-line label leaders

From v0.7.27, leader strokes use horizontal tier gaps and vertical channels around label boxes. They connect each label to the same sequence anchor as before, including the longest ordered segment used for joined features. The DNA backbone, glyph spans/orientations, tier assignment, display text and visibility are unchanged. Each leader remains a native editable path inside its feature's PowerPoint group; full labels, coordinates and source evidence remain in notes/project data.

Routing avoids the renderer's declared text rectangles, including dense tiers and labels near either end. It does not measure the installed font's actual ink, eliminate crossings between different leaders, or separate overlapping feature glyphs. Coincident anchors can share leader segments. Long display labels may still shorten with fragment qualifiers retained. No annotations are hidden or moved along the DNA to obtain clearer leaders.

## Uncertainty metadata in coordinate comparisons

From v0.7.28, both live validation and saved-result review exclude features carrying `ac_fuzzy_bounds` or `ac_unknown_strands` from coordinate-agreement counts, on either the source or prediction side. This includes empty, malformed and stale values, even when parsed integer bounds and strands appear exact. Each feature remains listed in the appropriate total with a reason stating that its boundary or strand metadata needs review; eligible denominators and candidates are reported separately. Explicit regulatory semantics do not override location uncertainty.

The comparison does not decode, repair or validate these claims, infer missing uncertainty, change coordinates, remove qualifiers or rewrite inputs. Presence is a conservative review signal, consistent with private-reference eligibility. Existing fuzzy flags and unknown/mixed strands retain their exclusions; records without these markers retain their prior comparison behavior. Saved reports are not rewritten automatically. Use `review-annotation` on retained source/result files for a new comparison without running pLannotate. Coordinate agreement remains a review aid rather than measured accuracy or functional validation.

## Identifying the comparator used by a report

From v0.7.29, standalone comparisons, live-validation reports, saved-result reviews and their CLI summaries record `comparison_provenance` with the AuraConstruct package version and policy `coordinate-agreement-with-retained-uncertainty-v1`. The policy identifies the current coordinate/strand/uncertainty rules; feature-type or regulatory selection and the overlap threshold remain separate recorded options. Adding these identifiers does not change comparison counts or selection behavior from v0.7.28.

Reviewer provenance identifies the code that produced the comparison. It does not replace saved prediction/engine/database provenance or verify those claims. Older reports without this field remain unversioned; no policy is inferred from an engine version or retroactively assigned. Reviewing retained files creates a new report with the current comparator identity and preserves original inputs/provenance. A failed validation records its selected comparator metadata alongside failed status; that metadata alone does not imply an engine or comparison succeeded.

## Retaining raw local engine evidence

From v0.7.30, `validate-annotation --retain-engine-output` preserves a private `engine-output/` directory with the actual DNA-only engine input, immediate regular output files, captured stdout/stderr and a checksummed `process.json`. It works with default and explicitly pinned private indexes. Python `validate_annotation` accepts `retain_engine_output=True`; the lower-level `plannotate` adapter accepts a new `audit_directory`. Existing audit directories are never overwritten. The studio and ordinary calls keep their current behavior.

Raw files are copied before parsing/merging, so rejected DNA/topology output remains available for diagnosis. Timeout and execution failures retain available partial evidence. The manifest records command arguments, engine version, database fingerprint, query checksum/topology, timeout, process status and file checksums. Environment variables are not captured; nested directories, links and other nonregular entries are omitted and listed. Logs retain the adapter's captured stream representation. Everything here can contain private DNA or source metadata and belongs outside public GitHub.

Process completion is distinct from accepted annotation. A zero exit code can accompany output rejected by later checks; the validation report's final status governs acceptance. Its `engine_audit` field links the process manifest and SHA-256 even on failure when capture completed. A preflight failure before execution may have no process manifest. Original root artifact checksums retain their contract; the nested manifest covers retained engine files. Inspect these records alongside the comparison/engine provenance, without treating raw scores as functional validation.

Native raw GenBank features explicitly carrying `annotator=pLannotate` are classified as predictions when imported into the private library, even before AuraConstruct's engine qualifiers are added. `source-semantics-v5` rechecks that declaration on legacy rows too; observations and raw bytes remain retained but cannot supply independent reference annotations. The declaration is an unverified origin claim, not authentication, and stripped or unrecognized provenance cannot be recovered by this rule. Existing index snapshots remain immutable and require separate integrity/freshness review.

From v0.7.33, `validate-annotation --retain-engine-table` additionally requests pLannotate's native CSV annotation table and implies `--retain-engine-output`. Python validation accepts `retain_engine_table=True`; the lower-level adapter requires an explicit private `audit_directory` too. The installed batch help must advertise the exact `--csv` option before search. Successful execution must produce exactly one regular `annotated*.csv` file; missing/ambiguous/nonregular tables fail acceptance while available process evidence is retained. Existing calls do not request CSV or probe this capability. Reports, process manifests and annotation-run provenance record `engine_table_requested: true`.

The table is retained byte-for-byte under `engine-output/files/` and hashed by the process manifest. It is the engine's annotation export, not a complete archive of all unfiltered search alignments, an independent reference or a functional-validation table. Columns and coordinate conventions belong to the installed engine; AuraConstruct does not normalize them into source-coordinate agreement, repair values or infer missing fields. Review it alongside raw GenBank, the saved construct and the final acceptance report. These files may contain private DNA, database labels and source metadata; keep them local.

pLannotate 2.0 can round percentages in GenBank and add fragment suffixes while its CSV retains native numeric precision and a separate fragment column. These are different native export representations. Database feature length and match percentages describe the matched database entry; source-coordinate agreement uses the original deposited feature and separate denominators.
