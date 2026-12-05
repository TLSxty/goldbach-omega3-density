# Licensing

This repository is **split-licensed by material type**. GitHub's licence detection reads
`LICENSE` only, so it reports MIT; that is correct for the code and incomplete for the
prose. This file is the map.

| Path | Material | Licence |
|---|---|---|
| `scripts/` | Python scripts | **MIT** |
| `lean/` | Lean 4 sources and Lake configuration (`lakefile.toml`, `lean-toolchain`) | **MIT** |
| `final/` | the final documentation package: statement, proof, appendices | **CC BY 4.0** |
| `archive/` | superseded drafts, dead-end records, methodology notes | **CC BY 4.0** |
| `PAPER.md` | the paper draft | **CC BY 4.0** |
| `CHANGELOG.md` | the change log | **CC BY 4.0** |
| `README.md` | prose | **CC BY 4.0** |
| `NOTICE.md` | prose | **CC BY 4.0** |
| `FORMALIZATION.md` | prose | **CC BY 4.0** |
| `LICENSING.md` | this file | CC BY 4.0 |
| `data/` | recorded script output (numbers, no creative expression) | CC BY 4.0 |

Full texts: [`LICENSE`](LICENSE) (MIT) and [`LICENSE-CC-BY-4.0`](LICENSE-CC-BY-4.0)
(unmodified Creative Commons legal code).

## Attribution

In both cases attribution may be satisfied by the citation given in the "Citation and
licence" section of [`README.md`](README.md) and encoded in [`CITATION.cff`](CITATION.cff).
If you reuse the mathematical argument, please cite it as an **unrefereed paper draft** and
say so — the citation should stay retractable if the argument turns out to be wrong.

## Why the split

The two halves fail differently.

* **Code** wants to be maximally easy to pick up. A permissive licence means the Lean core
  can be dropped into another proof-assistant project, or into a paper's companion
  repository, without a compatibility negotiation.
* **Prose** wants attribution to travel with it. If the argument is reused, its provenance
  — and the fact that no qualified human has checked it — should go along. CC BY 4.0 keeps
  reuse free but makes the attribution obligation explicit.
