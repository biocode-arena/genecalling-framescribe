# Development command record

These commands were run from `work/` against successive development revisions. `build.sh` was rerun after each C++ edit. Earlier output directories describe earlier algorithms, not the final source. The development script sources are retained in `development/`; all generated data and self-score outputs are outside this tool directory.

```
./genecaller/build.sh
python3 evaluate.py eval_baseline
python3 evaluate.py eval_null2
TAU_SCALE=4 python3 evaluate.py eval_null2_tau4
TAU_SCALE=16 python3 evaluate.py eval_null2_tau16
GENE_DUMP=phage_candidates.tsv ./genecaller/run.sh ../dev/mini/i04/genome.fna phage.gff3 8
GENE_DUMP=tiny_candidates.tsv ./genecaller/run.sh ../dev/mini/i05/genome.fna tiny.gff3 8
BG_SCALE=24 python3 evaluate.py eval_null5_bg24
SEED_BG=1 BG_SCALE=24 python3 evaluate.py eval_null5_seed24
SEED_BG=1 BG_SCALE=100 TAU_SCALE=4 python3 evaluate.py eval_null5_seed100_tau4
CODING_ORDER=2 NULL_ORDER=2 python3 evaluate.py eval_order2
NULL_ORDER=2 TAU_SCALE=16 GENE_PENALTY=-4 python3 evaluate.py eval_phage_minus4 i04 i05
NULL_ORDER=2 TAU_SCALE=16 LEN_WEIGHT=0.04 python3 evaluate.py eval_phage_len04 i04 i05
python3 make_synthetic.py
BG_SCALE=24 python3 evaluate_synthetic.py eval_synthetic_base
python3 fix_synthetic.py
BG_SCALE=24 python3 evaluate_synthetic.py eval_synthetic_fixed gc50 gc65 gc73 tga_reassigned tag_reassigned
BG_SCALE=24 python3 diagnose.py i01 i02 i03
BG_SCALE=24 python3 evaluate.py eval_joint
BG_SCALE=24 SHORT_PENALTY=0 GENE_PENALTY=2 python3 evaluate.py eval_joint_pen2
NULL_ORDER=2 TAU_SCALE=16 LEN_WEIGHT=0.04 SHORT_PENALTY=0 python3 evaluate.py eval_joint_phage i04 i05
python3 evaluate.py eval_groupdefaults
python3 evaluate_synthetic.py eval_grouped mixed_long mixed_short
python3 evaluate_synthetic.py eval_group_merged mixed_long mixed_short
python3 diagnose.py i04 i05 i01 i02 i03
python3 evaluate.py eval_startmodel
python3 evaluate_synthetic.py eval_startmodel_frag mixed_long mixed_short
python3 evaluate.py eval_rare
python3 evaluate_synthetic.py eval_rare_synth gc50 gc65 gc73 mixed_long mixed_short
python3 evaluate.py eval_rare_fallback
python3 evaluate.py eval_nested i04 i05
python3 evaluate_synthetic.py eval_nested_alt tag_reassigned
python3 evaluate.py eval_nested_refined i04 i05
python3 evaluate_synthetic.py eval_nested_refined_alt tag_reassigned
python3 evaluate.py eval_overlap_context i04 i05
OPENBLAS_NUM_THREADS=1 python3 highgc_stress.py
python3 evaluate_synthetic.py eval_highstress bias65 bias72 diverse_short diverse_long
python3 evaluate_synthetic.py eval_code_coherence diverse_short mixed_short
GENE_DUMP=short_candidates.tsv ./genecaller/run.sh synthetic/mixed_short/genome.fna short_debug.gff3 8 > short_debug.log 2>&1
python3 short_diagnose.py > short_diagnostics.txt
EDGE_BONUS=2 python3 evaluate_synthetic.py eval_edge2 mixed_short diverse_short
EDGE_BONUS=3 python3 evaluate_synthetic.py eval_edge3 mixed_short diverse_short
EDGE_BONUS=4 python3 evaluate_synthetic.py eval_edge4 mixed_short diverse_short
python3 evaluate.py eval_edge3_mini
python3 tune_parameters.py
LEN_WEIGHT=0.005 SHORT_PENALTY=0.2 python3 evaluate.py eval_tuned_rare i01 i02 i03
RARE_STARTS=0 LEN_WEIGHT=0.005 SHORT_PENALTY=0.2 python3 evaluate_synthetic.py eval_tuned_synth mixed_long mixed_short diverse_short bias65 bias72
MIX_REFINE=1 python3 evaluate_synthetic.py eval_mix_refinement mixed_short mixed_long diverse_short diverse_long
SHORT_PENALTY=0.1 python3 evaluate.py eval_phage_shortpen i04 i05
SHORT_PENALTY=0.2 python3 evaluate.py eval_phage_shortpen2 i04 i05
python3 small_genome_stress.py
python3 evaluate_small.py eval_small_00
SHORT_PENALTY=0.1 python3 evaluate_small.py eval_small_10
NESTED=0 python3 evaluate_small.py eval_small_nonest
LEN_WEIGHT=0.02 SHORT_PENALTY=0.1 python3 evaluate.py eval_small_balanced i04 i05
LEN_WEIGHT=0.02 SHORT_PENALTY=0.1 python3 evaluate_small.py eval_small_balanced_stress
LEN_WEIGHT=0.01 SHORT_PENALTY=0.1 python3 evaluate.py eval_small_conservative i04 i05
LEN_WEIGHT=0.01 SHORT_PENALTY=0.1 python3 evaluate_small.py eval_small_conservative_stress
LEN_WEIGHT=0.01 python3 evaluate.py eval_phage_len01 i04 i05
LEN_WEIGHT=0.02 python3 evaluate.py eval_phage_len02 i04 i05
LEN_WEIGHT=0.01 SHORT_PENALTY=0.2 NESTED=0 python3 evaluate_small.py eval_small_conservative_nooverlap
INIT_DUMP=1 ./genecaller/run.sh ../dev/mini/i04/genome.fna init_test.gff3 8
INIT_DUMP=1 ./genecaller/run.sh ../dev/mini/i05/genome.fna init_test.gff3 8
INIT_DUMP=1 ./genecaller/run.sh small_stress/i01_100000/genome.fna init_test.gff3 8
INIT_DUMP=1 ./genecaller/run.sh small_stress/i02_100000/genome.fna init_test.gff3 8
INIT_DUMP=1 ./genecaller/run.sh small_stress/i03_100000/genome.fna init_test.gff3 8
INIT_DUMP=1 python3 evaluate.py eval_rbs_bayes
python3 evaluate_small.py eval_rbs_bayes_small
python3 evaluate.py eval_adaptive_small
python3 evaluate_small.py eval_adaptive_small_stress
python3 evaluate.py eval_bayes_overlap_final i04 i05
python3 evaluate_synthetic.py eval_adaptive_alts tag_reassigned tga_reassigned
python3 evaluate.py eval_final_candidate
python3 evaluate_synthetic.py eval_final_candidate_synthetic mixed_short diverse_short mixed_long diverse_long
python3 evaluate.py eval_optimized
python3 evaluate_synthetic.py eval_optimized_mixed mixed_short diverse_short
python3 verify_integrity.py
g++ -O1 -g -std=c++17 -fopenmp -fsanitize=address,undefined -fno-omit-frame-pointer -o genecaller/caller_asan genecaller/caller.cpp
ASAN_OPTIONS=detect_leaks=0 python3 verify_integrity.py ./genecaller/caller_asan
python3 performance_check.py --prepare
python3 performance_check.py
python3 relocation_check.py
```

Additional short Python inspection snippets counted input sizes, codon frequencies, misses and false positives, and checked fallback outputs. They used only the supplied development data or generated stress inputs. File creation and source edits used shell here-documents and local Python text edits. No package installation, external download, or external gene-finder invocation was performed.
