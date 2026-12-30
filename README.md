# MG-IPAFinder

Single-core comparison with IPAFinder a2574e5 on 48 regional BAM files.

| Workload | Speedup | Peak RSS vs. baseline |
| --- | ---: | ---: |
| IPUI table | 126.85× | 92.5% lower |

The header and all 11 event rows matched byte for byte.

## Quick start

Download the Linux x86-64 archive and its SHA-256 file from [v1.0.0](https://github.com/MikeGong1/MG-IPAFinder/releases/tag/v1.0.0). Run these commands in the download directory, replacing the example inputs with your own.

```bash
sha256sum -c MG-IPAFinder-v1.0.0-linux-x86_64.tar.gz.sha256
tar -xzf MG-IPAFinder-v1.0.0-linux-x86_64.tar.gz
export PATH="$PWD/MG-IPAFinder-v1.0.0-linux-x86_64/bin:$PATH"
rna-ends IPUI --bam-list paths.txt --ipa genes.txt --threads 1 --out results
```

For population-level quantification, put comma-separated paths to indexed BAMs on the first line of paths.txt. Supply the IPA annotation and a new output directory. [Upstream documentation](https://github.com/ZhaozzReal/IPAFinder).

## Citation and license

Cite [MikeGong1, MG-IPAFinder v1.0.0](https://github.com/MikeGong1/MG-IPAFinder/releases/tag/v1.0.0) and the original research listed in [CITATION.cff](CITATION.cff).

[MIT + NO CLAUDE (MITNC-1.0)](LICENSE-MG.txt) covers separately licensable original MG contributions. Upstream and third-party licenses remain in effect.
