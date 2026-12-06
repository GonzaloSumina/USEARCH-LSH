# USearch - LSH Integration

This project integrates Locality-Sensitive Hashing (LSH)
into the C++ benchmark of USearch.

## Implementation

- cpp/lsh_index.h: LSH index declaration.
- cpp/lsh_index.cpp: LSH implementation.
- cpp/bench.cpp: benchmark integration.
- cpp/CMakeLists.txt: build configuration.

## Algorithms

- HNSW
- LSH

## LSH parameters

- Number of tables
- Hashes per table
- Bucket width
- Multi-probe
- Random seed

## Experimental results

The results directory contains Fashion-MNIST experiments.
The comparison files contain SIFT1M experiments.
