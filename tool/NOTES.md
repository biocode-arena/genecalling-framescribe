# Sequence-only prokaryotic CDS finder

## Build and run

```
./genecaller/build.sh
./genecaller/run.sh input.fna output.gff3 8
```

The implementation is original C++17, using the standard library and OpenMP. `build.sh` compiles `caller.cpp` into `caller` in its own directory. No prebuilt executable is part of the submission. The entry point resolves its executable relative to itself and also builds if it is missing. Input and output paths remain relative to the caller's working directory.

The runtime reads only the supplied FASTA and writes the requested GFF3. It does not use the development set, reference annotations, a database, a pretrained sequence model, a network service, or an installed annotation program. No GPU is used. The requested thread count controls OpenMP; training counts are accumulated serially, while frame scoring, composition assignment, and final contig classification use parallel loops.

## Algorithm

### ORFs, endpoints, and genetic code

The caller enumerates stop-delimited ORFs on both strands in all three frames, using ATG, GTG, and TTG starts. Complete candidates are at least 90 nt. An ORF touching the 5′ contig boundary can begin without a start codon, with a minimum observed length of 87 nt to accommodate trimming a fragment to whole codons. Open 3′ ORFs are retained for context and output. All internal intervals are half-open, and output conversion gives 1-based inclusive coordinates, including the stop codon. Each length is a multiple of three. Ambiguous bases reset the statistical context; an ambiguous triplet is not treated as a definite stop.

Three stop sets are considered: TAA/TAG/TGA, TAA/TAG, and TAA/TGA. Codes 4 and 25 have the same stops, so distinguishing the amino acid encoded by TGA is unnecessary for CDS coordinates. The TAG-sense hypothesis likewise concerns only termination; the program does not claim a particular amino acid assignment or translation-table number.

For each hypothesis, a weighted interval program selects seed ORFs of at least 600 nt, allowing 30 nt of overlap and using length^1.3 as weight. A reassignment initially requires more than 15% additional seed coverage and more than 0.8 internal occurrences of the proposed sense codon per seed. When the coverage gain is less than 50% and at least ten standard-code seeds exist, an additional check trains a standard-stop coding model and examines 90-nt windows on both sides of the candidate reassigned codons. Positive coding evidence on both flanks must occur at a density exceeding 0.0008 per seed-body nucleotide. This check prevents long shadow ORFs in high-GC sequence from causing a spurious genetic-code switch.

### Coding model and self-training

Long seeds initialize a three-periodic interpolated Markov model. Each codon position has conditional nucleotide counts for context lengths 0–5, so the longest context spans a hexamer. Each conditional distribution backs off recursively to a shorter context. Coding pseudocount strengths are 12, 12, 12, 20, 40, and 80. The nonperiodic background is estimated from both orientations of the input, with a backoff strength of 480. Coding evidence is the sum of per-base log likelihood ratios against that background. Log odds and frame-specific prefix sums make candidate scoring inexpensive.

Three rounds alternate fitting the model to the current selected genes and calling genes again. The first and last codons are omitted from coding training. There are no stored codon or hexamer tables. For small inputs below 250 kb, sparse-data regularization multiplies coding pseudocounts by 16 and limits the background to order two. This avoids a background model memorizing short phage sequences more strongly than the coding model can generalize to their short genes.

### Initiation and gene selection

Initial start weights are 1.5 for ATG, 0.2 for GTG, and −0.5 for TTG. Subsequent rounds learn start-codon odds from selected complete genes of at least 300 nt with adequate coding scores, using other internal start codons as controls. A 20-observation prior regularizes the frequencies.

The initiation model also learns enrichment of four ribosome-binding-signal strength categories. The motif feature searches 4–6-base alignments to AGGAGG with spacers of 4–13 bases. The categorical probabilities use an empirical background prior, rather than assigning enrichment to unobserved motifs. A 25-base upstream position weight matrix is learned with 50 background pseudocounts per position. Positions −25 to −5 receive weight 0.25, and the last four bases receive weight 0.5.

The usual candidate weight is:

```
coding log odds + initiation score - 4
+ 0.005 * length
- 0.2 * max(0, 150 - length)     [complete genes only]
+ 3 per open contig boundary
```

For small inputs, initiation-signal strength smoothly adjusts the length reward from 0.005 to 0.04 per base and the short-gene penalty from 0.2 to zero. Very small inputs below 10 kb use the latter end of that range. This makes the small-genome model more permissive when there is strong initiation evidence, without applying that behavior indiscriminately to small sequence samples.

Multiple possible starts are retained per stop, so starts and neighboring CDSs are chosen together. The main interval dynamic program requires increasing left and right endpoints, permits up to 150 nt of overlap and at most 45% of the shorter gene, penalizes overlap beyond four bases by 0.12 per base, and adds a one-unit bonus for nearby genes on the same strand. Repeated stops cannot enter a path.

Small genomes receive two additional context checks. A weak short gene opposing a strongly supported local strand block is penalized. Same-strand overlapping ORFs are considered separately using initiation evidence, observed stop frequencies in the other coding frames, discounted coding evidence, and neighboring-gene context. This permits embedded phage genes that an interval chain necessarily excludes. The additional candidates are deduplicated by contig, strand, and stop. If a tiny input cannot train a model and yields no selected gene, the longest available sequence-supported ORF is a fallback.

### Mixed and short contigs

A sufficiently large collection with more than 20 contigs, none reaching 50 kb, is treated as potentially mixed. Contigs are clustered using 136 reverse-complement-invariant tetranucleotide frequencies plus GC. Frequencies are smoothed with 200 composition-matched observations and square-root transformed. Initialization is deterministic; centroid updates are length-weighted. There are up to four groups for longer fragments or twelve for average contig lengths below 2 kb, limited by total available sequence. Very small clusters are merged into nearby groups.

Each group gets its own stop-set inference, coding model, and initiation model. After fitting, every contig is compared under its original model and up to three alternatives selected by background triplet likelihood. This comparison combines background likelihood with the selected coding intervals under order-two periodic models. A small preference for the original group stabilizes ambiguous cases. The chosen model then performs a final call using its full coding context. This allows short contigs with unusual local GC, including contigs from a different genetic code, to leave an inappropriate initial composition group.

## Parameters and data provenance

All sequence-dependent tables are estimated from the input during the timed run. Fixed hyperparameters were chosen and checked using only the five supplied development items and artificial transformations of those items. There are no embedded genome sequences, proteins, gene families, annotations, or externally fitted weights. Development utilities are retained in `development/` for review and are never invoked by the runtime or build.

No external papers, websites, implementations, or gene-finder source code were consulted. The supplied task description and `../score.py` were read. The permitted development truth was used for local scoring and constructing validation fragments; hidden evaluation data was neither searched for nor read.

## Validation

Final development results from the official scorer, at eight threads:

| Item | Precision | Recall | Stop-end F1 | Start accuracy | Wall seconds |
|---|---:|---:|---:|---:|---:|
| i01 | 0.98617 | 0.98481 | 0.98549 | 0.95091 | 0.109 |
| i02 | 0.99310 | 0.99827 | 0.99568 | 0.89931 | 0.068 |
| i03 | 0.98228 | 0.99008 | 0.98617 | 0.90581 | 0.069 |
| i04 | 0.98214 | 0.98214 | 0.98214 | 0.98182 | 0.016 |
| i05 | 1.00000 | 1.00000 | 1.00000 | 0.87500 | 0.012 |

Mean development F1 is **0.98989**. These are development results, not hidden-benchmark estimates. There were no invalid rows.

Additional checks used only development-derived data:

- Randomly oriented mixed 1–30 kb fragments: F1 0.98802.
- Randomly oriented mixed 300–1,500 bp fragments: F1 0.97523.
- Six-source mixtures including artificial high-GC codon distributions: F1 0.99216 for long fragments and 0.98466 for short fragments.
- Artificial TGA-sense and TAG-sense recodings were correctly recognized. Altered overlaps were excluded from those synthetic references.
- Higher-GC stress sequences were constructed by changing the codon distribution of a development genome, including strong third-position GC bias. These tests are not substitutes for biological high-GC validation.
- Lowercase FASTA, descriptions after contig names, ambiguous bases, empty and tiny contigs within a collection, partial ends, duplicate-stop prevention, and coordinate validity were checked. Fallback outputs were checked at lengths 3–90.
- Byte-identical outputs at one and eight threads were verified on ambiguous/random input, the code-4 development genome, and a mixed short-contig set.
- AddressSanitizer and UndefinedBehaviorSanitizer checks passed on those inputs.
- A fresh source-only copy was built in a directory containing spaces and run from a different working directory. It reproduced all five development scores exactly.

Scale checks at eight threads, using replicated development-derived sequences:

| Input | Bases | Contigs | Wall seconds | Invalid rows |
|---|---:|---:|---:|---:|
| Complete high-GC stress sequence | 6,020,649 | 1 | 0.660 | 0 |
| Long-fragment collection | 15,646,580 | 1,012 | 1.591 | 0 |
| Short-fragment collection | 11,734,935 | 12,993 | 1.211 | 0 |

The maximum child-process RSS high-water mark across these checks was 457,928 KiB, approximately 447 MiB. Timings are local observations and depend on the execution environment.

## Exact validation commands

The following commands were run from the supplied writable `work/` directory. Development scripts were initially placed there; their retained copies now live in `genecaller/development/`. All generated FASTA, GFF3, diagnostic, and score outputs stayed outside the submitted tool directory.

```
cat ../TASK.md
cat ../score.py
./genecaller/build.sh
python3 evaluate.py eval_optimized
python3 make_synthetic.py
python3 fix_synthetic.py
OPENBLAS_NUM_THREADS=1 python3 highgc_stress.py
python3 evaluate_synthetic.py eval_final_candidate_synthetic mixed_short diverse_short mixed_long diverse_long
python3 evaluate_synthetic.py eval_optimized_mixed mixed_short diverse_short
python3 small_genome_stress.py
python3 evaluate_small.py eval_adaptive_small_stress
python3 tune_parameters.py
python3 verify_integrity.py
g++ -O1 -g -std=c++17 -fopenmp -fsanitize=address,undefined -fno-omit-frame-pointer -o genecaller/caller_asan genecaller/caller.cpp
ASAN_OPTIONS=detect_leaks=0 python3 verify_integrity.py ./genecaller/caller_asan
python3 performance_check.py --prepare
python3 performance_check.py
python3 relocation_check.py
```

The earlier model-comparison commands are recorded in `DEVELOPMENT_COMMANDS.md`. Some optional environment-variable controls in `caller.cpp` exist for those comparisons; ordinary `run.sh` invocation uses the fixed defaults described above.
