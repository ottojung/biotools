# BioTools

A browser-based tool for detecting hypermutation in nucleotide sequences.
The computational engine is written in Rust and compiled to WebAssembly; an
independent Web Worker keeps the interface responsive. The site can be hosted
on GitHub Pages without an application server. FASTA files are processed locally
and are not sent to a server.

## Hypermutation detection

Upload a FASTA file with at least two sequences. The first is the reference;
each remaining sequence is aligned independently against it and classified
using a statistical test of excess APOBEC-associated substitutions. Select a
significance threshold (default 0.05) and download the CSV:

```csv
seqid,is_hypermutated,pvalue
```

The reference has no result row. Rows follow the input order. The p-value is
unadjusted for multiple sequence comparisons. Both result fields are blank for
sequences whose test cannot be evaluated. A nonsignificant result does not
establish that a sequence is biologically intact.

This is a sequence-analysis research tool, not a clinical diagnostic or a
validated substitute for the [LANL HIV Hypermut tool](https://www.hiv.lanl.gov/content/sequence/HYPERMUT/hypermut.html).
Its results depend on choosing a suitable reference and on the alignment.

The engine uses SIMD-accelerated global affine-gap alignment via [block-aligner](https://github.com/Daniel-Liu-c0deb0t/block-aligner),
which is a fast heuristic, not a guarantee of optimal alignment. It applies
the standard LANL Hypermut context model to the aligned query and uses a
one-sided Fisher exact test for enrichment (see the
[method description](https://www.hiv.lanl.gov/content/sequence/HYPERMUT/background.html)
and [Hypermut 3](https://github.com/MolEvolEpid/hypermut3)). A p-value
strictly below the threshold is classified as significant. Unambiguous
nucleotides are required for evaluable sites. Input alignment gaps are
removed before pairwise realignment; RNA U is normalized to T, and ambiguous
IUPAC nucleotides are treated as unknown. FASTA identifiers are the first
whitespace-delimited field of each header. Individual records may contain
up to 100,000 nucleotides. Use homologous sequences in the same orientation.

The software has been tested on synthetic inputs; equivalence with LANL
across real datasets has not been established.

## Build locally

Install stable Rust, the WebAssembly target and wasm-pack.

```sh
rustup target add wasm32-unknown-unknown
cargo install wasm-pack --version 0.13.1 --locked
cargo test --locked
./build.sh
python3 -m http.server 8000 --directory web
```

Visit http://localhost:8000. Serve the generated site over HTTP rather than
opening it with a file URL so the browser can load WebAssembly and the worker.

## Deploy

In the repository's GitHub settings, set **Pages → Build and deployment →
Source** to **GitHub Actions**. The workflow runs native tests, builds
WebAssembly and publishes the static contents of the `web/` directory. The
website uses relative URLs and does not require any secrets or backend services.
