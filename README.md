# Smith–Waterman Serial vs Parallel Benchmark

## Overview
Compares **serial** and **parallel (multiprocessing)** implementations of the real **Smith–Waterman** local alignment algorithm for DNA reads.

Metrics reported:
- Execution time (s)
- Throughput (MB/s)
- Speedup
- Efficiency
- Accuracy (fraction of reads aligned above a score threshold)

## Usage
```bash
1. python3 scripts/generate_reference_and_reads.py     # create data
2. python3 scripts/run_sw_experiment.py --workers 1 2 4 8 16
3. py -m http.server
