# RNA-Undesign
Algorithms for Identifying the Undesignability of RNA secondary structures

## Introduction

This project explores the (un)designability of RNA secondary structures, under the context of RNA design, building upon the research presented in the papers by T. Zhou et al. [1][2][3].

## References

[1] Zhou, T., Tang, W.Y., Mathews, D.H. and Huang, L. 
"Undesignable RNA Structure Identification via Rival Structure Generation and Structure Decomposition." 
(RECOMB 2024, [arXiv preprint](https://arxiv.org/abs/2311.08339)) \
[2] Zhou, T., Tang, W.Y., Apoorv, M., Mathews, D.H. and Huang, L. 
"Scalable and Interpretable Identification of Minimal Undesignable
RNA Structure Motifs with Rotational Invariance" (RECOMB 2025, [arXiv preprint](https://arxiv.org/abs/2402.17206)) \
[3] Zhou, T., Mathews, D.H. and Huang, L. 
"Probabilistic RNA Designability via Interpretable Ensemble Approximation and Dynamic Decomposition" (ISMB 2026, [arXiv preprint](https://arxiv.org/abs/2602.13610))

## Datasets
[Eterna100](data/eterna100.csv) \
[ArchiveII](data/archiveii.raw.txt) \
Motifs of length up to 14 (excluding motifs with external loops for comparison with [CountingDesign](https://gitlab.com/htyao/countingdesign)):
- [Designable motifs of length up to 14](data/motifs_maxlen14_no_external/short14_designable_dg0.txt)
- [Undesignable motifs of length up to 14](data/motifs_maxlen14_no_external/short14_undesignable_dg0.txt)

Motifs of length up to 14 with external loops (not covered by CountingDesign):
- [Designable motifs with external loops (17034)](data/motifs_maxlen14_with_external/short14_external_designable_dg0.txt)
- [Undesignable motifs with external loops (53300)](data/motifs_maxlen14_with_external/short14_external_undesignable_dg0.txt)

## Results
Detailed results for undesignable motifs of length up to 14 (without external loops): 
- [All motifs (4561)](data/motifs_maxlen14_no_external/results.all.csv)
- [Unique motifs (1805) by rotational invariance](data/motifs_maxlen14_no_external/results.uniq.csv)

Minimal undesignable motifs of length up to 14 with external loops: 53300 in total, all unique (motifs with external loops have no rotational variants).
- [Undesignable motifs with external loops (53300)](data/motifs_maxlen14_with_external/short14_external_undesignable_dg0.txt)

| Motifs of length ≤ 14 | #minimal undesignable (total) | #minimal undesignable (unique) | #designable |
|---|---:|---:|---:|
| without external loops | 4561 | 1805 | 6325 |
| with external loops | 53300 | 53300 | 17034 |

## Dependencies
- GCC 7 or above (with C++17 and OpenMP support)

## Build
### Linux
```
# Test with CentOS
$ make main
$ make main_nosh  # turn off special hairpins
$ make lineardecompose  # Probabilistic RNA Designability Quantification
```
### Mac
```
# Test with Apple Silicon
$ make main_mac
$ make main_nosh_mac  # turn off special hairpins
```
## Rival Motifs
<p align="center">
<img src="figs/rivals.png" width="700">
</p>

----
## Rotation Invariance

<p align="center">
<img src="figs/invariance.png" width="700">
</p>

## Environment Variables
```
$ export OMP_NUM_THREADS=8  # parallel computing enabled by OpenMP
$ export PATH_UNDESIGNABLE_LIB=path/to/lib_undesignable.txt
$ export PATH_DESIGNABLE_LIB=path/to/motifs/libs/lib_designable.txt
```
Libraries for designable and undesignable motifs are available at: https://drive.google.com/drive/u/0/folders/1lMBWVEvUAVI0YHV1BvqipHXuGQ11EphO

## Probabilistic Designability: LinearDecompose
To replicate the experiment results in the paper: \
**1. ArchiveII**
```bash
cat data/archiveii1144.txt | ./bin/lineardecompose minp | grep -E "Minimum" | tee results_archiveii1144.txt  # prob. bounds will be saved to results_archiveii1144.txt
```
**2. Eterna100**
```bash
cat data/eterna100.txt | ./bin/lineardecompose minp | grep -E "Minimum" | tee results_eterna100.txt  # prob. bounds will be saved to results_eterna100.txt
```

## Motif-level Designability

### FastMotif
```
$ echo ".((......((......))......((......((......))......((......))......))......))....." | ./bin/main --alg fastmotif
```

### Rival Motifs Search
```
$ echo "(.(*)...(..(*)))" | ./bin/main --alg motif # motif as a dot-bracket string where (*) is a boundary pair
```

## Structure-level Designability

### Undesignability Alg1
```
$ ./bin/main --alg 1
......(.........((((.....)))).........)......................
................((((.....))))................................
```

### Undesignability Alg2
```
$ ./bin/main --alg 2
AAAAUGAGCCCCACGAAAGGAGAGUGCUCACAAA
....((((((((.(....)).).).)))))....
....(((((((..(....)..).).)))))....
```

### Undesignability Alg2 (constrained)
```
$ ./bin/main --alg 2c
UUAAGGGAAAAUCUUAGCCGAGAAAUCGGAUCCAAAGCGGCAUAAAAAAGAAAGCGCCGAAAUUCGCAGAAAUGCGAGAAAGGCAAGCAAAGAAUUCGGCAGAAAAAAUGCCGACCGGGCAAUGAAAAUUCGCCCGUGGAGCCAAGCGGG
((((((.....)))))(((((....)))).)((...(((((............(((((....((((((....))))))...)))..)).......((((((.......))))))(((((((((....))).))))).)..)))..)))))
((((((.....))))).((((....))))..((...(((((............(((((....((((((....))))))...)))..)).......((((((.......))))))(((((((((....))).))))).)..)))..)))))
```

### Undesignability Alg3
```
$ ./bin/main --alg 3
ACUAAAUGGUGAGCAGACCCAGUGGAAACACACGCAGCCGAAAGGUACCCAUCCGAGAGGAAGUCAGGCGAAAGCUAACGGAAAGAACGUAGACAGGGAGCGAGGGACAAAGACUGCAAGGGAAAGUACACAAGACAAAGUAAAAAAAGGUGAGGCAGGGGAAACCCCGGGAAACCGGUCGAAAGACGCCAGCAAACCGCAGAAACAGCCACCCAGCGAGACAGACAAAAGCGGAUACGUAGUCGACGGAAACGUAGUCAGGGGAAACCCACGCAAUCGAAAGAUAGGGAGUCGGUGAAAACCAGAGAAAUCUACUCAAAAGAGGACAGGCAGCGGAACCCCUACACCGAAAAAA
.......((((.((((.(((.(((....))).(((.(((....))).(((.(((....))).(((.(((....))).(((.......))).))).))).))).))).(...).)))).((((...((.(((...((...))........))).(((.(((....)))(((....)))(((....)))))).))...((((.(...).(((.(((.(((.(((.(((....(((....))).))).(((....))).))).(((....))).))).(((....))).))).((((((....)))(((....))).(((....)))))).))).))))...)))).)))).......
```

## Utilities
### Energy Evaluation
```
$ ./bin/main --alg eval
CACACGCACUACAAAAUGUCCAAAGGAAAAGGCACCACCAGCAAAGCACCAAAGGUAAGGGGAAAAG
.....((.((.((...)).((...))...)))).((.((.((...)).((...))...)))).....
(output) total energy: -2.30
```
### Differential positions
```
$ ./bin/main --alg dp
..((((((((.......(.((((((....)))))).(((((((....))))))).).......))))))))..
..((((((((.........((((((....)))))).(((((((....))))))).........))))))))..
```
### Energy difference
```
$ ./bin/main --alg ed
GGGAGACCCAAAAAAAAGGGCAACUGCAAAAAGGAGACAGCACCCCGAAAAAAGACUGGAAAAAGGGCGAAAAGCUCGAAAAACACGACCAACGGAAAACAGGACGAAAGAGAACAAGCAAGCCAAAGGGAAACAGACUAAAAACGCGAAAGCGACUGCAAAGGGGGAGAAAAAGCGACCCUGAACGAAAAAGGGGCGAAAAAUUGGAACAAAAAAAGGAGGGGGGAAAGGAAAGUCAAAGACACUCGAAACGAGUGAGCGGGCAAAAAAAAAAACGGGGGAUGAAUAACGGACGGAAACGCGGCGGAAAGCGAAAAAAAGAAAAACGUCGUACGGACUACUGGGGUGCAAAAAAAAGGAGGGGCGCAAAAAGGAAAAAACAGGGUCCACUA
((..(((((........(.((..((.(.....(....).((((((((.........((......((((.....))))......))...((..((.......(..(......)..)..((..((.....(....).((((.....(((.....(..((.(...).))..).....))).((((...(.......(..(.((...)).)..).......)...))))........)))).....((((((...)))))).))..))...........))..)).........(..((....)((((((.....(........).....))))))..)..)...))))))))........).))..)).).....(.......).)))))..)).
((..(((((........(.((..((.(.....(....).((((((((.........((......((((.....))))......))...((..((.......(..(......)..)..((..((............((((.....(((.....(..((.(...).))..).....))).((((...(.......(..(.((...)).)..).......)...))))........)))).....((((((...)))))).))..))...........))..)).........(..((.....((((((.....(........).....)))))).))..)...))))))))........).))..)).).....(.......).)))))..)).
ref1 energy: -68.20
ref2 energy: -72.70
GGGAGACCCAAAAAAAAGGGCAACUGCAAAAAGGAGACAGCACCCCGAAAAAAGACUGGAAAAAGGGCGAAAAGCUCGAAAAACACGACCAACGGAAAACAGGACGAAAGAGAACAAGCAAGCCAAAGGGAAACAGACUAAAAACGCGAAAGCGACUGCAAAGGGGGAGAAAAAGCGACCCUGAACGAAAAAGGGGCGAAAAAUUGGAACAAAAAAAGGAGGGGGGAAAGGAAAGUCAAAGACACUCGAAACGAGUGAGCGGGCAAAAAAAAAAACGGGGGAUGAAUAACGGACGGAAACGCGGCGGAAAGCGAAAAAAAGAAAAACGUCGUACGGACUACUGGGGUGCAAAAAAAAGGAGGGGCGCAAAAAGGAAAAAACAGGGUCCACUA
ref1 energy = 7.20, ref2 energy = 2.70
pass test: true
e1 - e2: 4.50
delta  : 4.50
```
or
```
$ ./bin/main --alg ed < data/seq_refs.txt # batched input
```
