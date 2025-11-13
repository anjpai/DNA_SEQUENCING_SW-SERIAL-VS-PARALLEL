#!/usr/bin/env python3
"""
Generate synthetic reference + reads for Smith–Waterman experiment.
"""
import random
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
DATA = BASE / "data"
DATA.mkdir(exist_ok=True)

REF = DATA / "reference.fasta"
READS = DATA / "reads.fastq"

def random_ref(length=20000):
    return ''.join(random.choices("ACGT", k=length))

def introduce_errors(seq, sub_rate=0.01, ins_rate=0.001, del_rate=0.001):
    out, i = [], 0
    while i < len(seq):
        r = random.random()
        if r < del_rate:
            i += 1
        elif r < del_rate + ins_rate:
            out.append(random.choice("ACGT"))
        elif r < del_rate + ins_rate + sub_rate:
            out.append(random.choice([b for b in "ACGT" if b != seq[i]]))
            i += 1
        else:
            out.append(seq[i])
            i += 1
    return ''.join(out)

def main(num_reads=500, ref_len=8000, read_len=100):
    ref = random_ref(ref_len)
    REF.write_text(">ref\n" + "\n".join(ref[i:i+80] for i in range(0, len(ref), 80)))
    with open(READS, "w") as fq:
        for i in range(num_reads):
            start = random.randint(0, len(ref)-read_len-1)
            seq = introduce_errors(ref[start:start+read_len])
            qual = ''.join(chr(33+30) for _ in seq)
            fq.write(f"@read{i}\n{seq}\n+\n{qual}\n")
    print(f"Created {REF} and {READS}")

if __name__ == "__main__":
    main()
