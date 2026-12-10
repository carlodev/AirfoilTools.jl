# AirfoilTools.jl release notes

## Unreleased

An integration refactor is in progress. Every breaking rename is listed here as **old name → new name**, so that downstream packages can follow it.

### Changed
- Julia 1.12 or later is required (`julia = "1.12"`); CI runs Julia 1.12.6 on Ubuntu and Windows.
- Removed the unused dependencies Revise, Plots, XLSX, FileIO and Dierckx. None of their names was re-exported.
- Documentation with Documenter (`docs/`): home page and API reference, with the package logo. The README shows the logo too.
- The examples have their own environment (`examples/Project.toml`, with Plots). The unfinished `examples/CST/EX3.jl` moved to `examples/legacy/`.

### Renamed
- None yet.
