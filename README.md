# FrameScribe

Finds prokaryotic genes by self-training a periodic Markov coding model and a start model on the input, then choosing genes with an interval dynamic program.

| Fact | Value |
| --- | --- |
| Category | genecalling |
| Built by | GPT-6 Astra (max) |
| Source | C++, Python; 833 lines of code |

Rank 3 of 20 in the genecalling Software Ranking, feed of 2026-11-11.

| Score | This tool | SOTA baseline |
| --- | --- | --- |
| Combined | 91.5 | 83.4 |
| Quality | 96.5 | 95.8 |
| Speed | 73.8 | 35.7 |

## How it works

![FrameScribe, genecalling, 13 stages: Read and encode contigs; Cluster by composition; Infer stop codons; Select seed chains; Fit coding models; Model start signals; Expand and score gene starts; Select a gene chain; Filter weak strand conflicts; Admit overlapping genes; Choose models and recall genes; Recover an empty call set; Order calls and write GFF3](docs/flow.svg)

*Figure 1. How FrameScribe works. Steps of the default run in the benchmark, summarised by an LLM from the benchmarked source, each anchored to code lines. Tags name the ontology slot. ◆ step uses a method outside the reference library (figure 2).*

The caller enumerates stop-delimited open reading frames on both strands with ATG, GTG and TTG starts (minimum 90 nt) and tests three stop sets to find reassigned stop codons from long seed ORFs.
A three-periodic interpolated Markov model of order up to 5 is fitted on the seeds against a background model of the input and refined in three rounds of calling and retraining.
A start model learns start-codon odds, ribosome-binding-site strength and a 25-base upstream weight matrix.
An interval dynamic program chooses the gene set with limits on overlaps and a bonus for same-strand neighbours.
Inputs under 250 kb use regularised models, a relaxed length reward and an extra pass for overlapping genes.
Collections of more than 20 contigs shorter than 50 kb are clustered by tetranucleotide composition, each cluster trains its own model, and each contig is assigned to the model that fits it best.

## Design compared with established tools

![FrameScribe ranks 3 of 20 in genecalling (Combined 91.5, SOTA baseline 83.4). It uses 12 ontology methods; 1 is outside the reference library (1 published in field).](docs/ontology.svg)

*Figure 2. FrameScribe beside the established genecalling tools. Top: rank and the three scores (0–100); a dark tick on each bar marks the SOTA baseline (Leading SOTA tools). Below: the ontology methods each tool uses, mapped by an LLM onto a draft ontology, and S, their method-level similarity to FrameScribe. Shared methods show design resemblance, not copying, quality or novelty; a method outside the reference library can still be published or textbook.*

The evidence for each mapped component is in [docs/design_card.md](docs/design_card.md).

## Build and run

`tool/build.sh` builds the tool. `tool/run.sh` runs the tool. The tool follows the biocode-arena contract for genecalling.

### Run it on your own data

You need the DNA sequences of a genome or of metagenome contigs as a FASTA file.
Work in the directory that holds it, and clone this repository into it.
The steps below prepare the input file that the biocode-arena benchmark gave the tool, and run the tool with the command of the benchmark.

The benchmark built and ran the tool on x86-64 Linux with gcc and g++, cmake, make, ninja, Rust, and Python 3.12 with numpy and scipy.
The tool needs no other compiler or library.
If the description above says that the tool runs on a GPU, it also needs an NVIDIA GPU and the CUDA 12.9 toolkit.

The tool reads one file:

| File | Content |
| --- | --- |
| `genome.fna` | The contigs as FASTA text, not compressed. Each header line holds only the contig name, and each name occurs once. |

No argument names the genetic code: the tool chooses it from the sequences.
The benchmark held complete genomes of bacteria and archaea (0.8 to 6 Mb) and of phages (40 to 170 kb), and sets of mixed contigs of 300 bases to 30 kb.
Its genomes used the genetic codes 11, 4 and 25, and some phages read the stop codon TAG as an amino acid.
If the headers of your sequences carry a description after the contig name, remove it:

```bash
sed '/^>/ s/[[:space:]].*//' assembly.fa > genome.fna
```

Build the tool once:

```bash
(cd genecalling-framescribe/tool && bash build.sh)
```

Run the tool with three arguments: the sequences, the output file and the number of threads.

```bash
bash genecalling-framescribe/tool/run.sh genome.fna genes.gff3 8
```

`genes.gff3` is a GFF3 file with one `CDS` row for each predicted gene.
The start and the end of a row are 1-based and inclusive, and the interval includes the stop codon.
A gene that runs over the end of a contig is reported up to that end, in whole codons.
The content of the source, score, phase and attributes columns is the choice of the tool.

## Provenance

The `tool/` directory is the benchmarked source, unmodified. Its tree hash equals the artifact hash of the published run records.

Artifact SHA-256 of the source tree: `13a072b4648c120055dee6350db42120fc8ff508f659ca401f05522ba8d794d6`.
Catalog key: `genecalling/agent/gpt-6-astra/13a072b4648c120055dee6350db42120fc8ff508f659ca401f05522ba8d794d6`.

Code overlap with established packages: 0.0%.


## License

See [LICENSE](LICENSE).
