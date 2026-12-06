# Validation: gene-knowledge-lookup

## Level 2 (PLAN.md 9.2)

Criterion, from PLAN.md section 9.2, row 5:

> Live queries for about 20 genes; five checked against the services' own web pages by a
> second route; the recorded copy becomes the offline fixture.

Run on 2026-12-06 by the skill builder, on the WSL machine of this project, from commit
`97acdbb7` (branch `skill/gene-knowledge-lookup`); the MaveDB detail was re-read from the
same cache at `3db1f7a6` (`out-v3`, same 7475 facts). Raw answers and outputs are under
`/data/runs/gkl-level2-prerun/level2/`, outside the repository.

### Inputs

- `examples/level2_genes.txt`: 21 lines naming 20 distinct genes (FGFR2 asked twice, by symbol
  and by Ensembl identifier; SELENON asked by its previous symbol SEPN1). Three protein changes:
  `PTEN p.Arg130Gln`, `TP53 p.Arg175His` (substitutions), `LDLR p.R3C` (one-letter, must not
  be translated) and `GJB2 p.Leu90fs` (not a substitution).
- Patient terms: `--hpo-ids HP:0001363,HP:0001159` (craniosynostosis, syndactyly), synthetic.

### Commands

Run from the repository root. `L` is a folder outside the repository.

```bash
S=skills/gene-knowledge-lookup/gene_knowledge_lookup.py
L=/data/runs/gkl-level2-prerun/level2

# 1. Live run, every answer kept with its capture date
uv run python $S --input skills/gene-knowledge-lookup/examples/level2_genes.txt \
  --hpo-ids HP:0001363,HP:0001159 --cache-dir $L/cache --output $L/out

# 2. Second route for five genes
uv run python skills/gene-knowledge-lookup/tools/gkl_second_route.py \
  $L/out/gene_facts.json $L/second-route FGFR2 PTEN TP53 CFTR SELENON

# 3. Offline fixture: trim a cache into demo/recorded (then capture the Monarch
#    multicompare answers again with --cache-dir on the trimmed folder)
uv run python skills/gene-knowledge-lookup/tools/gkl_trim_recordings.py <cache> <trimmed>
```

Cost: the first live run took 8 min 50 s wall time, 229 MB peak memory, and wrote 301 MB
of raw answers (537 responses). A rerun from the cache took 1 min 21 s.

### Service releases

| Database | Release reported | Retrieved |
|---|---|---|
| HGNC | lastModified 2026-12-04T17:49:55.446Z | 2026-12-06 |
| IMPC | not stated by the Solr API (release page: DR25.0, 16 Nov 2026) | 2026-12-06 |
| Alliance | 9.2.0 | 2026-12-06 |
| Monarch | KG 2026-12-02 | 2026-12-06 |
| UniProt | 2026_04 (header X-UniProt-Release) | 2026-12-06 |
| GO | not stated by the GO API | 2026-12-06 |
| Reactome | 98 | 2026-12-06 |
| IntAct | not stated (PSICQUIC states its software version only) | 2026-12-06 |
| MaveDB | not stated (API version only) | 2026-12-06 |
| gnomAD | not stated by the API | 2026-12-06 |

### Results of the live run

All 20 genes resolved; the SEPN1 and Ensembl requests merged into SELENON and FGFR2. No
lookup returned `error`. 7475 facts; `gene_facts.json` 6.1 MB, valid against gene-facts/1.0.

F found, N not_found, Q not_queried.

| Gene | HGNC id | IMPC | Alliance | Monarch | UniProt | GO | Reactome | IntAct | MaveDB | gnomAD | Facts |
|---|---|---|---|---|---|---|---|---|---|---|---|
| BRCA1 | HGNC:1100 | N | F | F | F | F | F | F | Q | F | 217 |
| CFTR | HGNC:1884 | N | F | F | F | F | F | F | Q | F | 472 |
| COL1A1 | HGNC:2197 | N | F | F | F | F | F | N | Q | F | 335 |
| DMD | HGNC:2928 | F | F | F | F | F | F | F | Q | F | 477 |
| FBN1 | HGNC:3603 | F | F | F | F | F | F | F | Q | F | 253 |
| FGFR2 | HGNC:3689 | N | F | F | F | F | F | F | Q | F | 648 |
| GJB2 | HGNC:4284 | N | F | F | F | F | F | N | Q | F | 89 |
| HBB | HGNC:4827 | F | F | F | F | F | F | F | Q | F | 132 |
| KCNQ1 | HGNC:6294 | N | F | F | F | F | F | N | Q | F | 153 |
| LDLR | HGNC:6547 | F | F | F | F | F | F | N | Q | F | 221 |
| MECP2 | HGNC:6990 | N | F | F | F | F | F | F | Q | F | 277 |
| MSH2 | HGNC:7325 | N | F | F | F | F | F | N | Q | F | 111 |
| NOTCH3 | HGNC:7883 | F | F | F | F | F | F | N | Q | F | 873 |
| PAH | HGNC:8582 | F | F | F | F | F | F | N | Q | F | 89 |
| PTEN | HGNC:9588 | N | F | F | F | F | F | F | F | F | 1007 |
| RYR1 | HGNC:10483 | F | F | F | F | F | F | F | Q | F | 207 |
| SCN1A | HGNC:10585 | N | F | F | F | F | F | F | Q | F | 339 |
| SELENON | HGNC:15999 | F | F | F | F | F | N | N | Q | F | 78 |
| TP53 | HGNC:11998 | F | F | F | F | F | F | F | F | F | 862 |
| TTN | HGNC:12403 | N | F | F | F | F | F | F | Q | F | 635 |

- MaveDB: PTEN p.Arg130Gln scored in 1 of 2 score sets (urn:mavedb:00000054-a-1#5362,
  -2.04016411); TP53 p.Arg175His in 2 of 17 sets (three variants). `p.R3C` and `p.Leu90fs`
  gave `not_queried` with the reason, as intended.
- IMPC viability records for 8 genes (DMD, FBN1, LDLR, NOTCH3, PAH, RYR1, SELENON, TP53).

**A defect found and fixed by this run.** The first run (kept as `out-before-monarch-fix`)
reported Monarch `not_found` for COL1A1 and TTN: homology was asked with `subject=` the human
gene, but Monarch stores ZFIN and Xenbase pairs with the human gene as object. The lookup now
asks with `entity=` and reads either side (commit `97acdbb7`, known-answer tests on the
recorded COL1A1 and FGFR2 answers). The table above is the rerun.

### Second route (five genes)

Genes FGFR2, PTEN, TP53, CFTR and SELENON. `tools/gkl_second_route.py` asks each service
again through a different documented route and compares every fact of those genes:

| Database | Second route | Checks | Agree |
|---|---|---|---|
| UniProt | flat-file entry `rest.uniprot.org/uniprotkb/{acc}.txt`: statement found in the CC FUNCTION or FT DOMAIN text | 18 | 18 |
| Reactome | `ContentService/data/query/{stId}`: displayName equals the statement | 86 | 86 |
| Monarch | `GET /v3/api/semsim/compare/{hp}/{match_target}`: same best match and score | 66 | 66 |
| MaveDB | `/api/v1/score-sets/{urn}/scores` CSV: same score for the variant URN (and same hgvs_pro when matched by target numbering) | 4 | 4 |
| IntAct | IntAct web service `/intact/ws/interaction/findInteractions/{acc}`: every interaction listed | 4 accessions (455 interactions) | 4 |
| **All** | | **178** | **178** |

The first pass gave 174 of 178. The four disagreements were faults of the checker, not of
the skill, and were fixed before the TP53 and CFTR checks were run again
(`second_route_combined.tsv`):

- TP53 MaveDB (3): the CSV writes `hgvs_pro` in the score set's target numbering. In
  urn:mavedb:00000059-a-1, a fragment with UniProt offset 101, the row is `p.Arg74His`, which
  MaveDB maps to NP_000537.3:p.Arg175His. Scores agreed in all three rows.
- CFTR IntAct (1): the checker stopped after 20 pages; CFTR has 18046 interactions in the
  web service. With 60 pages, all 145 direct interactions are listed.
- The IntAct web service's OpenAPI names the page-size parameter `size`, but the service
  ignored it (pages of 20) and honoured `pageSize`.

IMPC was checked more weakly through the documented `gene` core field `assignment_status`.
CFTR and PTEN (IMPC `not_found`) are `Withdrawn`. FGFR2 (`not_found`) and SELENON and TP53
(`found`) are `Selected for production`. That is consistent with "not phenotyped", but it is
not a test of the records.

The same run found a recall limit, not a fault. 15 of the 17 TP53 MaveDB score sets list
p.Arg175His in their own numbering but have no mapped HGVS and no UniProt target. The skill
does not report their scores; since commit `3db1f7a6` it names them in the lookup detail
(`out-v3`).

**Result: level 2 passes.** All 20 genes were looked up live with no `error`, and all 178
second-route checks agree. One skill defect (Monarch homology direction) was found and fixed,
and a recall limit (MaveDB numbering) is now reported. It rests on live services on
2026-12-06.

### The offline fixture

`demo/recorded/` (97 files, 2.0 MB) is the recorded copy for FGFR2, PTEN and SELENON plus the
COL1A1 homology answer, captured 2026-12-06 in the same session as the level-2 run and
trimmed with `tools/gkl_trim_recordings.py` (each trimmed file says what was removed). The full
301 MB level-2 cache is too large to commit and stays outside the repository; the five
second-route genes are not all in the fixture.

Licences (0.1.1): a licence check of 2026-12-06 cleared every source in the fixture except
Xenbase, whose terms do not address redistribution. The 12 Monarch homology rows from Xenbase
are now synthetic rows in the same layout, and the 9 Monarch phenotype requests that named
those orthologues ask for the fake identifiers; each changed file says so in its `note`.
`demo/recorded/NOTICE.md` gives each service's licence, attribution, capture date and release.
The level-2 results above come from the live run and do not use the fixture, so they are
unchanged. Two known-answer tests that named real Xenbase genes now check the synthetic frog
rows; the real orientation of Monarch homology rows is still checked through the ZFIN rows.

### Run on merged code (gate 2)

Rerun on 2026-12-06 from merge commit `a27b2427` on `monogenic` (0.1.1 with the host-list
fix `bd83f8c7`), with a fresh cache, by `/data/runs/gkl-level2-a27b2427/run.sh` (same two
commands as above). Log: `/data/runs/gkl-level2-a27b2427/run.log`.

| Check | Result |
|---|---|
| Live lookup, 20 genes | exit 0; 7475 facts, 0 unresolved (same count as the builder's run) |
| Second route, five genes | 178 of 178 checks agree (IntAct 4, MaveDB 4, Monarch 66, Reactome 86, UniProt 18) |

**Result: level 2 passes on merged code.** It rests on live services on 2026-12-06.

### Not verified

- Licences: PANTHER's was read second-hand (a search excerpt; its terms page refused the
  fetcher). The UniProt copyright statement and the GO wording for creator identification
  were not recorded by the licence check; NOTICE.md points to their pages. The Monarch
  `semsim/multicompare` answers were not assessed separately. Alliance orthologue lists still
  name Xenbase genes, kept under the Alliance CC BY 4.0 statement.
- GO, Alliance and gnomAD facts have no second route here.
- IntAct `not_found` for MSH2, KCNQ1 and LDLR means no row of type MI:0407 (direct
  interaction); other interaction types are not asked for by design.
