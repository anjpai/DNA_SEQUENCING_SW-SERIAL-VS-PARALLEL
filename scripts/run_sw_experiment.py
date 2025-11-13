#!/usr/bin/env python3
"""
Run Smith–Waterman serial vs parallel alignment benchmark.
Outputs results_sw.csv with time, throughput, speedup, efficiency, accuracy.
"""
import time, csv, argparse
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed
from smith_waterman import smith_waterman

BASE = Path(__file__).resolve().parents[1]
DATA = BASE / "data"
REF = DATA / "reference.fasta"
READS = DATA / "reads.fastq"
OUT = BASE / "results_sw.csv"

def load_ref(path):
    seqs = []
    with open(path) as f:
        for line in f:
            if not line.startswith(">"):
                seqs.append(line.strip())
    return "".join(seqs)

def load_reads(path):
    reads = []
    with open(path) as f:
        while True:
            h = f.readline()
            if not h: break
            seq = f.readline().strip()
            f.readline(); f.readline()  # skip plus + qual
            reads.append(seq)
    return reads

def align_worker(args):
    read, ref, match, mismatch, gap = args
    score, _, _ = smith_waterman(read, ref, match, mismatch, gap)
    return score, len(read)

def run_serial(reads, ref, match, mismatch, gap):
    start = time.perf_counter()
    scores, bases = [], 0
    for r in reads:
        sc, _, _ = smith_waterman(r, ref, match, mismatch, gap)
        scores.append(sc)
        bases += len(r)
    return time.perf_counter() - start, scores, bases

def run_parallel(reads, ref, match, mismatch, gap, workers):
    start = time.perf_counter()
    scores, bases = [], 0
    with ProcessPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(align_worker, (r, ref, match, mismatch, gap)) for r in reads]
        for f in as_completed(futs):
            s, b = f.result()
            scores.append(s)
            bases += b
    return time.perf_counter() - start, scores, bases

def accuracy(scores, lengths, match_score=2, frac=0.5):
    aligned = sum(sc >= frac*ln*match_score for sc, ln in zip(scores, lengths))
    return aligned/len(scores) if scores else 0

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, nargs="*", default=[1,2,4,8])
    ap.add_argument("--match", type=int, default=2)
    ap.add_argument("--mismatch", type=int, default=-1)
    ap.add_argument("--gap", type=int, default=-2)
    ap.add_argument("--thresh", type=float, default=0.5)
    args = ap.parse_args()

    ref = load_ref(REF)
    reads = load_reads(READS)
    lens = [len(r) for r in reads]
    total_MB = sum(lens)/(1024*1024)

    results = []
    print("Running serial baseline...")
    t_ser, s_ser, b_ser = run_serial(reads, ref, args.match, args.mismatch, args.gap)
    thr_MBps = b_ser/(1024*1024)/t_ser
    rps = len(reads)/t_ser
    acc = accuracy(s_ser, lens, args.match, args.thresh)
    print(f"Serial: {t_ser:.2f}s  {thr_MBps:.2f} MB/s  acc={acc:.3f}")
    results.append(dict(threads=1,time_s=t_ser,throughput_MBps=thr_MBps,
                        reads_per_s=rps,speedup=1,efficiency=1,accuracy=acc,total_MB=total_MB))

    for w in [w for w in args.workers if w>1]:
        print(f"Running parallel with {w} workers...")
        t, s, b = run_parallel(reads, ref, args.match, args.mismatch, args.gap, w)
        thr = b/(1024*1024)/t
        rps = len(reads)/t
        spd = t_ser/t
        eff = spd/w
        acc = accuracy(s, lens, args.match, args.thresh)
        print(f"  time={t:.2f}s  speedup={spd:.2f}  eff={eff:.2f}  acc={acc:.3f}")
        results.append(dict(threads=w,time_s=t,throughput_MBps=thr,reads_per_s=rps,
                            speedup=spd,efficiency=eff,accuracy=acc,total_MB=total_MB))

    with open(OUT,"w",newline="") as f:
        writer = csv.DictWriter(f,fieldnames=list(results[0].keys()))
        writer.writeheader(); writer.writerows(results)
    print("Results written to", OUT)
