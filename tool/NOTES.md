# ContourBin 0.1.0

## Algorithm

ContourBin is an original CPU binner combining DNA composition, coverage, compact protein-family profiles, and exact sequence-end overlaps. No competing binner or bioinformatics executable/library is called, linked, or included.

`features.cpp` counts the 136 reverse-complement-canonical tetranucleotides in each complete contig and in its two halves. The Python model applies a small count prior and a square-root transform. Differences between halves estimate within-sequence composition covariance with a length-dependent uncertainty floor. A shrinkage covariance transform and an eigendecomposition retain up to 48 informative composition coordinates. Training uses at most 20,000 input contigs and a fixed random seed; projection of the remaining contigs runs in blocks to bound working memory. Calibration uses no genome labels, organism names, or stored development answers.

Per-sample mean depths are transformed as log(depth + 0.2). Mean-depth uncertainty uses contig length and the supplied depth variance, with capped overdispersion and a variance floor. The custom distance treats a common shift across samples separately from sample-specific deviations. Thus differential coverage remains strong evidence, while moderate overall coverage variation is tolerated. After initial fitting, sufficiently numerous long contigs calibrate the common log-depth dispersion using a robust residual estimate, bounded between 0.04 and 0.12. With one sample the same calculation uses absolute abundance and composition; zero depth is a valid observation.

`markers.hpp` scans six translated reading frames using an original word-seeded local profile dynamic program. TGA is permitted as tryptophan during this search to accommodate alternative genetic codes. The included 38 Pfam ribosomal-protein profiles supply numerical model data only. Their match and transition values were converted to compact integer log scores. Marker calls establish independent cluster anchors and help assess merging or splitting; they do not assign taxa. The scanner is intentionally conservative and is not a replacement for a general gene caller or a full profile-HMM search package.

A frequently observed marker family with relatively long supporting contigs supplies initial anchors. Custom length-weighted centroid refinement assigns contigs using the composition/coverage distance. Distant contigs can establish additional centers, with safeguards against creating a separate bin from an atypical genomic island at the expected coverage. A short proposed anchor needs support from other outliers or multiple marker families before it may attract the rest of the assembly. Duplicate marker assignments can trigger alternate initializations. Weak marker-bearing assignments are repaired with a bounded feature-cost penalty before using duplicate copies to propose splits. Splits require sufficient sequence, marker diversity, duplication reduction, and feature separation. Nearby clusters with complementary marker sets can merge. Distances are evaluated by original C++ code; generic SciPy spatial indexes propose candidates when there are more than 256 centers. They do not perform clustering.

Exact, reverse-complement-aware end overlaps of 51–400 bases form an additional graph. Repetitive terminal words are capped, and each contig pair contributes only its longest overlap. Final assignment can use consistent neighbors to recover short or repeated sequences, subject to coverage-shape and copy-ratio checks. Provisional tiny clusters and extreme feature outliers can remain unbinned. Contigs of at least 1.5 kb participate in centroid fitting; final assignment normally starts at 1 kb. Contigs below 2 kb need a stronger fit and a margin over their next candidate; consistent overlap evidence can rescue them. A nonempty assembly with no accepted contig receives a longest-contig singleton as an integrity fallback. No GPU is used.

## Workflow

Inputs are the FASTA assembly, MetaBAT-style depth TSV, BAM manifest path (or `-`), output TSV path, and CPU thread limit. The BAM argument is accepted but BAM alignments are not read. End-overlap evidence comes directly from the assembly.

1. `build.sh` compiles `features.cpp` (including `markers.hpp`) and `core.cpp`, producing `features` and `core.so` inside the copied tool directory. Compilation uses C++17, OpenMP, and host-native optimization. No network or package installation is needed.
2. `run.sh` sets thread limits and invokes `binner.py`. Native feature extraction and distance evaluation use up to the requested thread count; the small NumPy linear algebra operations use one BLAS thread.
3. `binner.py` creates temporary feature, name, marker, and overlap files beside the requested output, reads depth columns by contig identifier, and invokes the feature calibration and clustering in `model.py`.
4. `core.cpp` evaluates the original distances and grows additional centers. `profiles.txt` contains the frozen profile coefficients; `profile_sources.json` records source accessions, URLs, and hashes. The optional `pack_profiles.py` provenance utility can regenerate the coefficients from matching original HMM text files; it is not needed during build or execution.
5. The output is a headerless UTF-8 TSV with one `contig<TAB>bin_N` row per assigned contig. Temporary extraction files are removed at completion.

Normal invocation:

```sh
binner/build.sh
binner/run.sh ../dev/mini/contigs.fna ../dev/mini/depth.tsv ../dev/mini/bams out.tsv 8
```

## References

- Pfam numerical protein-family data, obtained from the public InterPro API on 2026-12-12. Individual sources and SHA-256 hashes are in `profile_sources.json`. Pfam data are CC0: https://pfam-docs.readthedocs.io/en/latest/pfam.html . API documentation: https://pfam-docs.readthedocs.io/en/latest/api.html . The build and run are offline and use the supplied frozen coefficient file.
- *The Pfam protein families database: embracing AI/ML*, Nucleic Acids Research, 2025: https://doi.org/10.1093/nar/gkae997 . This is the source database reference, not a source of implementation code.
- Greenberg and Shomorony, *The Metagenomic Binning Problem: Clustering Markov Sequences*, 2019: https://arxiv.org/abs/1912.05741 . Background reading on composition and contig-length limitations; the present implementation uses its own calibrated square-root-composition distance.
- SAM/BAM format specification, consulted while evaluating optional read-link extraction: https://samtools.github.io/hts-specs/SAMv1.pdf . The final tool currently does not parse BAMs.

## Development results

All biological validation used only the supplied `../dev/mini` data or explicitly derived transformations of those sequences and depth values. No hidden evaluation data were accessed. Comparisons against the reference binners and performance on hidden sets were not measured: those programs are unavailable and the benchmark performs its own comparisons.

The supplied scorer initially raised `ModuleNotFoundError: nbb.contiguity`. For development only, `dev_score.py` outside the submission supplied the documented N50 and capped-contiguity formulas as that missing module, then called the unchanged `score_run` from `../score.py`. This shim is not used by the binner. All reported scores were produced with this compatibility shim.

Measured progression at 8 allowed CPU threads (individual observations, not timing confidence intervals):

| Version / check | HQ bins | Emitted bins | HQ contiguity/genome | Pooled missing | Pooled overshoot | Wall time | Peak RSS |
|---|---:|---:|---:|---:|---:|---:|---:|
| Initial composition/coverage baseline, mini | 6/6 | 18 | 0.913911 | 0.8433% | 0.0246% | 0.66 s | 30,788 KiB |
| Marker/overlap version, mini (`contour.v2.tsv`) | 6/6 | 6 | 0.916056 | 0% | 0% | 1.74 s | 73,032 KiB |
| Lazy-import version, mini (`lazy.mini.tsv`) | 6/6 | 6 | 0.916056 | 0% | 0% | 1.02 s | 49,572 KiB |
| Final implementation, mini (`measured.mini.tsv`) | 6/6 | 6 | 0.916056 | 0% | 0% | 0.89 s | 37,324 KiB |

The final mini output assigns all 187 contigs (9,709,845 bases) correctly: no chimeric bins and base-weighted ARI 1.0. Runtime includes feature extraction, marker search, clustering, and Python startup; the preceding build is excluded as specified by the task. Filesystem caches were not explicitly flushed. The initial baseline was slightly faster but emitted 12 unnecessary satellite bins and missed sequence. The final implementation trades that small runtime difference for complete recovery on this development input.

Four derived single-sample tables retain the original assembly and truth and select one mean/variance pair, replacing totalAvgDepth by that sample's mean. All final runs produced six HQ bins, zero chimeric bins, zero pooled overshoot, ARI 1.0 among assigned contigs, and HQ contiguity 0.916056:

| Selected sample | Assigned contigs | Pooled missing | Wall time | Peak RSS |
|---|---:|---:|---:|---:|
| 1 | 186 | 0.0128% | 0.84 s | 36,596 KiB |
| 2 | 186 | 0.0180% | 0.83 s | 34,336 KiB |
| 3 | 185 | 0.0295% | 0.75 s | 32,716 KiB |
| 4 | 187 | 0% | 0.83 s | 34,504 KiB |

The missing sequence is in uncertain contigs below 2 kb. Their omission does not reduce this scorer's contiguity numerator, which starts at 2 kb, but their bases remain in the completeness denominator. An earlier version assigned every contig and misassigned one short contig in samples 2 and 3. These four checks are related mini-derived observations, not the hidden benchmark coverage-ablation cases.

A fragmentation check divided each supplied contig into approximately 2, 5, or 10 kb pieces, using `floor(length / target)` nearly equal parts and retaining shorter originals. It added no artificial overlap at cuts and inherited each parent's depth values. This is a controlled transformation, not a new sequencing simulation. Final results:

| Target fragment length | Coverage | HQ bins | Chimeric bins | Pooled missing | Pooled overshoot |
|---|---|---:|---:|---:|---:|
| 2 kb (4,785 contigs) | Four samples | 6/6 | 0 | 0.1897% | 0.0213% |
| 2 kb | Sample 1 | 6/6 | 0 | 0.4424% | 0.3410% |
| 2 kb | All depths zero | 4/6 | 2 | 7.6276% | 7.5116% |
| 5 kb (1,905 contigs) | Four samples | 6/6 | 0 | 0% | 0% |
| 5 kb | Sample 1 | 6/6 | 0 | 0.0662% | 0.0534% |
| 5 kb | All depths zero | 6/6 | 0 | 2.1615% | 2.0835% |
| 10 kb (963 contigs) | Four samples | 6/6 | 0 | 0% | 0% |
| 10 kb | Sample 1 | 6/6 | 0 | 0.0128% | 0% |
| 10 kb | All depths zero | 6/6 | 0 | 0.5834% | 0.5208% |

All rows emit six bins. Short composition-only fragments from the same-species pair remain difficult. These checks exposed over-splitting from isolated outlier seeds and weak marker assignments; requiring outlier support and bounded marker repair corrected those defects. Separate end-to-end wall times were not recorded for the fragmentation grid; it was used for quality checks.

Runtime stress inputs repeated the 5 kb fragments, changing only identifiers and multiplying the four depth columns by deterministic per-repetition factors (NumPy seed 734, exp(uniform(-1.7,1.7))). The 30-repeat input contained 57,150 contigs and 291,295,350 bases. An early run took 7.59 s and 439,560 KiB peak RSS; the lazy-import/direct-distance variant took 6.80 s and 419,456 KiB. The 166-repeat input contained 316,230 contigs, 1,611,834,270 bases, and 996 replica truth groups. Before block projection it took 36.78 s and 1,323,060 KiB; a later clean-build run took 44.19 s and 767,016 KiB, recovering all 996 HQ replica bins with zero chimeric bins, 0.3322% pooled missing, and 0.1575% pooled overshoot. Multiple changes intervened, so that comparison does not isolate the effect of a single optimization. A subsequent native-optimized run produced byte-identical assignments in 39.52 s with 771,044 KiB RSS; that observation overlapped some development verification work. The final isolated timed run (`measured.scale166.tsv`) took 39.28 s and 771,856 KiB RSS and again produced byte-identical assignments. These inputs measure repeated-sequence scaling, not independent taxonomic accuracy or actual thousand-genome performance.

A clean source-only copy built and ran in a directory containing spaces. One-thread and eight-thread mini outputs agreed byte for byte. Reversing depth-table row order preserved the output. Small derived inputs checked singleton fallback, short contigs, lowercase DNA, ambiguous bases, CRLF FASTA, descriptive headers, zero depth, and a manifest containing `-`. An address/undefined-behavior-sanitized feature extractor completed mini without a sanitizer report and reproduced the feature and overlap files. Native warning checks identified and corrected a misleadingly formatted pair of independent `if` statements.

### Development commands

The following are exact commands run from the writable workspace. Development scripts, derived inputs, outputs, scorer shims, sanitizer binaries, and historical checkpoints stay outside `binner/`.

```sh
binner/build.sh
/usr/bin/time -v binner/run.sh ../dev/mini/contigs.fna ../dev/mini/depth.tsv ../dev/mini/bams baseline.tsv 8
python dev_score.py baseline.tsv
/usr/bin/time -v binner/run.sh ../dev/mini/contigs.fna ../dev/mini/depth.tsv ../dev/mini/bams contour.v2.tsv 8
for s in 1 2 3 4; do binner/run.sh ../dev/mini/contigs.fna mini.s${s}.depth.tsv - contour.v2.s${s}.tsv 8; done
python dev_score.py contour.v2.tsv contour.v2.s1.tsv contour.v2.s2.tsv contour.v2.s3.tsv contour.v2.s4.tsv
python make_fragmented.py
python make_scale.py
python make_scale.py 166
/usr/bin/time -v binner/run.sh scale30/contigs.fna scale30/depth.tsv scale30/bams scale30.v3.tsv 8
/usr/bin/time -v binner/run.sh scale30/contigs.fna scale30/depth.tsv - lazy.scale30.tsv 8
/usr/bin/time -v -o measured.mini.time.txt binner/run.sh ../dev/mini/contigs.fna ../dev/mini/depth.tsv ../dev/mini/bams measured.mini.tsv 8
for s in 1 2 3 4; do /usr/bin/time -v -o measured.s${s}.time.txt binner/run.sh ../dev/mini/contigs.fna mini.s${s}.depth.tsv - measured.s${s}.tsv 8; done
for size in 2000 5000 10000; do for condition in depth single zero; do binner/run.sh fragment${size}/contigs.fna fragment${size}/${condition}.tsv - measured.fragment${size}.${condition}.tsv 8; done; done
python dev_score.py measured.mini.tsv measured.s1.tsv measured.s2.tsv measured.s3.tsv measured.s4.tsv
/usr/bin/time -v binner/run.sh scale166/contigs.fna scale166/depth.tsv - optimized.scale166.tsv 8
/usr/bin/time -v -o measured.scale166.time.txt binner/run.sh scale166/contigs.fna scale166/depth.tsv - measured.scale166.tsv 8
python binner/pack_profiles.py profile_research profile_repacked
cmp binner/profiles.txt profile_repacked/profiles.txt
g++ -O1 -g -std=c++17 -fopenmp -fsanitize=address,undefined -fno-omit-frame-pointer binner/features.cpp -o feature_sanitize
ASAN_OPTIONS=detect_leaks=1 ./feature_sanitize ../dev/mini/contigs.fna sanitize.names sanitize.features 8 sanitize.edges binner/profiles.txt sanitize.markers
cmp optimized.features sanitize.features
cmp optimized.edges sanitize.edges
g++ -std=c++17 -fopenmp -Wall -Wextra -Wpedantic -fsyntax-only binner/features.cpp binner/core.cpp
"submission check/build.sh"
"submission check/run.sh" ../dev/mini/contigs.fna ../dev/mini/depth.tsv ../dev/mini/bams checked.mini.tsv 8
"submission check/run.sh" ../dev/mini/contigs.fna ../dev/mini/depth.tsv - checked.one_thread.tsv 1
cmp measured.mini.tsv checked.mini.tsv
cmp checked.mini.tsv checked.one_thread.tsv
cmp final.scale166.tsv measured.scale166.tsv
```

Scoring the fragmentation grid used the following code after importing the local compatibility shim:

```python
from dev_score import score_run
from pathlib import Path
import json
for size in [2000,5000,10000]:
    d=Path(f'fragment{size}')
    for condition in ['depth','single','zero']:
        p=Path(f'measured.fragment{size}.{condition}.tsv')
        r=score_run(d,p,d,None)
        Path(str(p)+'.score.json').write_text(json.dumps(r,indent=2))
```

The compatibility shim injects a module named `nbb.contiguity` into `sys.modules`, defining N50 by descending cumulative length and capped contiguity by `sum(L * min(L, 50000) for L in lengths if L >= 2000) / (50000 * denominator)`, returning zero for an empty denominator. It then loads `score_run = runpy.run_path('../score.py')['score_run']`. No scorer file was modified. Five-mer composition was also explored and not retained: it increased extraction/model size and did not consistently improve these development checks. No result is claimed for unmeasured datasets, GPUs, or reference-tool comparisons.

## Limits

This is a CPU DNA implementation. Closely related organisms with indistinguishable abundance and composition can merge or exchange contigs. Very short or zero-depth contigs have weaker evidence. A single BAM column cannot provide differential coverage. Unusual genomic islands, plasmids, repeats, and chimeric assembly contigs can be assigned imperfectly or left out.

Marker profiles are not universally single-copy and are less reliable for eukaryotic paralogs, pseudogenes, very divergent taxa, fragmented genes, and unusual translation systems. Profile-based anchors and split checks can undercount or overcount organisms. Generic uncertainty floors and finite nearest-center candidate lists are approximations. Terminal overlap is supporting evidence, not a complete assembly graph or haplotype reconstruction. BAM mate links are unused.

The mini set is small and cannot establish performance across hundreds or thousands of unrelated genomes, complex backgrounds, or eukaryotic assemblies. Large hidden-set quality, actual peak memory at 4.1 Gb, and reference-tool superiority have not been measured. The output is a partition of supplied contigs; it does not perform assembly, polishing, or taxonomic identification. Input FASTA and depth tables must be uncompressed, with unique contig identifiers and valid alternating mean/variance depth columns. The thread argument must be a positive integer.
