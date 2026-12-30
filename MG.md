# MG-IPAFinder

Add a streaming C++ implementation of IPUI quantification

Build with `make -C mg HTS_PREFIX=/path/to/htslib` using C++17, HTSlib and zlib. Run `mg/rna-ends IPUI --bam-list paths.txt --ipa annotation.txt --out output`. Put comma-separated BAM paths on the first line. The same engine can read both annotations in one traversal.

Base revision `a2574e5c1f94f6b71857ff4b4ec891e6a3731238`
