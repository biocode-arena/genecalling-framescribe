# Design card: framescribe (genecalling)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| pyrodigal-gv | 0.000 | 0.000 |
| metagenemark2 | 0.500 | 0.500 |
| pyrodigal-meta | 0.683 | 0.700 |
| pyrodigal | 0.712 | 0.833 |
| fraggenescan | 0.262 | 0.233 |
| prodigal | 0.639 | 0.733 |
| phanotate | 0.425 | 0.433 |
| glimmer3 | 0.613 | 0.567 |
| balrog | 0.405 | 0.467 |

pyrodigal explains the largest share of this tool's components alone (0.833).

## Outside the library

RUS is 0.067: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 4 unmapped items as explained gives RUS 0.042; counting them as unexplained gives 0.333.

The reference tools score 0.000 to 0.500 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: pyrodigal-gv 0.000, metagenemark2 0.056, pyrodigal-meta 0.000, pyrodigal 0.000, fraggenescan 0.000, prodigal 0.000, phanotate 0.333, glimmer3 0.250, balrog 0.500. Each reference is scored against the other 8 references and this tool against all 9, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.067, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Components that no reference tool explains:

| Slot | Concept | Prior-art tier | Basis | Evidence |
|---|---|---|---|---|
| model_training | `model_training/self_training_on_input/cluster_then_retrain/unlisted` | published_in_field | Glimmer-MG groups metagenomic sequences by likely source organism and retrains its models within each cluster, as is done in iterative schemes for whole genomes. | caller.cpp:295-298; caller.cpp:304-309; caller.cpp:313-332; caller.cpp:332-332; caller.cpp:444-444 |

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| model_training | Initial training seeds are chosen by maximizing summed length raised to a power over long intervals, with a bounded positive overlap allowance. | no family/method fits: long_orf_training_set is nearest, but its literal description and length_only variant require non-overlapping ORFs; the executed seed selection explicitly permits overlap. It also is not a GC bootstrap, GC-derived heuristic model, composition-entropy screen or homology-selected seed set. |
| gene_selection | On small inputs, an additional pass ranks and appends same-strand alternative-frame genes using empirical alternative-frame stop rates, initiation and coding terms, required overlap coverage and duplicate-stop exclusion, without rerunning global selection. | no family/method fits: greedy_overlap_resolution rejects or resolves excessive overlap, whereas this procedure requires substantial overlap and adds genes after decoding. It neither estimates a significance rank against random sequences of the same length nor reruns a global path. Its stop-rate term uses observed alternative-frame codons, not the base-composition random model specified for stop_free_run_probability. The separately mapped neighbour method covers only the flanking-neighbour term. |
| gene_selection | If no selected genes remain, the code emits one longest available interval from standard-stop enumeration without learned-model scoring. | no family/method fits: a conditional unscored longest-interval fallback is neither scored greedy overlap resolution, significance ranking nor global chain optimisation. It is recorded as an unmatched selection rule, not as an output-format component. |
| genetic_code_and_errors | The default path chooses among three stop sets per composition group using long-seed coverage and internal reassigned-codon support, with a conditional flanking-coding coherence test. | no family/method fits: score_selected_table requires competing table-specific models and selection of the highest model score, but this inference selects the greatest supported seed coverage with a conditional test from a standard-seed model. It is not declared_translation_table because stops are inferred, and not block_wise_recoding_detection because no within-sequence recoding blocks are detected. The standard-stop empty-output fallback is not a separate table-inference method. |

Slots in which the mapping found no component: genetic_code_and_errors, auxiliary_evidence.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 204 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 2992184645c8.
- Reference library: genecalling_sota_v1 (pyrodigal-gv, metagenemark2, pyrodigal-meta, pyrodigal, fraggenescan, prodigal, phanotate, glimmer3, balrog).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
