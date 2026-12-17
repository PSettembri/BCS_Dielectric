"""Max relative difference of the q != 0 blocks of two eps00_q.dat files (block 1 is q = 0).
usage: cmp_blocks.py a/eps00_q.dat b/eps00_q.dat"""
import sys
import numpy as np


def blocks(f):
    B, cur = [], None
    for line in open(f):
        if line.lstrip().startswith("#"):
            if cur:
                B.append(np.array(cur))
            cur = []
        elif line.strip():
            cur.append([float(x) for x in line.split()])
    B.append(np.array(cur))
    return B


A, B = blocks(sys.argv[1]), blocks(sys.argv[2])
print(max(np.abs(a - b).max() / np.abs(b).max() for a, b in zip(A[1:], B[1:])))
