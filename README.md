# MGIPAFinder

Quantifies intronic polyadenylation from indexed BAMs. Adds a C++17 IPUI reader based on the IPAFinder workflow.

The accelerated entry point covers population-level quantification with an existing annotation. Use the upstream procedure for de novo discovery.

This repository builds on [ZhaozzReal/IPAFinder](https://github.com/ZhaozzReal/IPAFinder). See the [baseline documentation](https://github.com/MikeGong1/MGIPAFinder/blob/a2574e5c1f94f6b71857ff4b4ec891e6a3731238/README.md) and the [MG source revision](https://github.com/MikeGong1/MGIPAFinder/tree/90e7b2b107e312d77af8516203b195c4029ed669) for the two code snapshots.

## What changed

- [mg/bam.hpp](mg/bam.hpp) — Groups target intervals by chromosome, reuses decoded coordinates and CIGAR operations, and avoids materializing genome-wide coverage files.
- [mg/events.hpp](mg/events.hpp) — Computes IPUI for the requested annotations. Usage values are packed only after rounding to three decimals. A separate value marks missing observations.
- [mg/main.cpp](mg/main.cpp) — Bounds the number of pending results by the thread count and writes samples in input order. The optional combined mode shares one BAM traversal with the other endpoint calculation.

## Performance and memory

The original IPAFinder_Population.py ran with one worker. The optimized executable used one thread, HTSlib 1.25 and a tuned libdeflate build. Two runs per program in opposite order on one Xeon Gold 6330 logical CPU used the same 48 indexed BAMs from two regional windows. The measurement includes startup and writing the author-format table. Peak RSS is per process, not the sum across Python workers. Put comma-separated paths on the first line of paths.txt and use a new output directory.

These measurements come from development builds. Unless specified otherwise, elapsed time and peak RSS are medians across runs. A fresh build can differ with the compiler, linked libraries and input. Times are wall-clock seconds. Speedup is baseline time divided by MG time. Peak RSS is in MiB. Negative RSS changes indicate savings.

| Workload | Baseline (s) | MG (s) | Speedup | Baseline RSS | MG RSS | RSS change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| IPUI table | 224.969277 | 1.77355 | 126.85× | 37.58 | 2.82 | -92.5% |

## Result agreement and limits

Both runs matched the entire 11-row output byte for byte, including the header, event order and all sample values. No reordering or path normalization was needed. This comparison covers the individual IPUI command only. The shared engine also supports combined processing, which has no single-command upstream baseline.

## Quick start

Run these commands in an environment with the [upstream prerequisites](https://github.com/MikeGong1/MGIPAFinder/blob/a2574e5c1f94f6b71857ff4b4ec891e6a3731238/README.md). Replace example paths with your own.

```bash
git clone --branch mg-optimized https://github.com/MikeGong1/MGIPAFinder.git
cd MGIPAFinder
make -C mg HTS_PREFIX=/path/to/htslib
mg/rna-ends IPUI --bam-list paths.txt --ipa genes.txt --threads 1 --out results
```

[Build and usage notes](MG.md) · [Source changes](https://github.com/MikeGong1/MGIPAFinder/compare/a2574e5c1f94f6b71857ff4b4ec891e6a3731238...90e7b2b107e312d77af8516203b195c4029ed669)

## License

The upstream snapshot contains no top-level license file. Consult the original authors for reuse terms covering their files. MITNC applies only to separately licensable original MG contributions, including the new documentation and benchmark commentary. Upstream materials, third-party components, and rights already granted remain governed by their existing terms. See [MIT + NO CLAUDE (MITNC-1.0)](LICENSE-MG.txt) for the exclusion and its scope.

## Citation

Please cite the original method and identify the software revision used in your analysis. For this MG source snapshot, cite [MikeGong1, MGIPAFinder (2026), 90e7b2b107e3](https://github.com/MikeGong1/MGIPAFinder/tree/90e7b2b107e312d77af8516203b195c4029ed669). [CITATION.cff](CITATION.cff) contains the software citation.

- [Zhao et al. Cancer-associated dynamics and potential regulators of intronic polyadenylation revealed by IPAFinder using standard RNA-seq data. Genome Research, 2021](https://doi.org/10.1101/gr.271627.120)
- [Zhao et al. Comprehensive characterization of somatic variants associated with intronic polyadenylation in human cancers. Nucleic Acids Research, 2021](https://doi.org/10.1093/nar/gkab772)
