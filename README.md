# BioTools

A collection of browser-based bioinformatics tools.

[Open BioTools](https://ottojung.github.io/biotools/)

## Tools

- [Hypermutation detector](tools/hypermutation/README.md): pairwise alignment and statistical analysis of FASTA sequences using Rust and WebAssembly.

## Repository structure

- `site/`: collection homepage.
- `tools/<name>/`: independent tool source, documentation and scripts.
- `dist/`: generated static website (not tracked).

Each tool provides executable `build.sh` and `test.sh` scripts. Its build produces a static site in its own `web/` directory. The root scripts discover tools automatically. Add a link to the homepage when introducing a tool. Use relative URLs so deployment works under a GitHub Pages repository prefix.

## Build and test

Install dependencies documented by the individual tools, then run:

```sh
./test.sh
./build.sh
python3 -m http.server 8000 --directory dist
```

GitHub Actions tests the tools and publishes the generated site to GitHub Pages.
