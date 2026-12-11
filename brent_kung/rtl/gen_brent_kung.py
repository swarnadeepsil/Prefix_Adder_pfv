#!/usr/bin/env python3
"""Brent-Kung: up-sweep (reduction tree) + down-sweep (distribution), 2*log2(n)-1 levels,
2n - log2(n) - 2 operators in total, fan-out <= 2.

 up-sweep   level l = 1..m       : i = k*2^l - 1            <-  i  •  (i - 2^(l-1))
 down-sweep step  d = 2^(m-2)..1 : i = 3d-1, 5d-1, ... < n <-  i  •  (i - d)
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "common"))
from prefix_lib import cli, ceil_log2


def schedule(n):
    m = ceil_log2(n)
    sched = []
    for l in range(1, m + 1):                                   # up-sweep
        lvl = [(i, i - (1 << (l - 1))) for i in range((1 << l) - 1, n, 1 << l)]
        if lvl: sched.append(lvl)
    d = 1 << max(m - 2, 0)
    while d >= 1:                                               # down-sweep
        lvl = [(i, i - d) for i in range(3 * d - 1, n, 2 * d)]
        if lvl: sched.append(lvl)
        d >>= 1
    return sched


if __name__ == "__main__":
    cli("brent_kung", schedule)
