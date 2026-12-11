#!/usr/bin/env python3
"""
Cost model of the paper (ITE cost = product of operand BDD sizes) applied to ANY schedule.

 BDD sizes (paper, Eq. 24, 27):   |G[m:n]| = 3(m-n)+4        |P[m:n]| = 3(m-n)+5
 prefix operator, upper operand width u (= i-k+1), lower operand width w (= k-j):
        C_G(u,w) = |G_up|·|P_up|·|G_low| = (3u+1)(3u+2)(3w+1)
        C_P(u,w) = |P_up|·|P_low|        = (3u+2)(3w+2)
 (identical to the paper's C_G(i-k,k-j), C_P(i-k,k-j) with  i-k = u-1.)
 stage 1 (half adders) = 36 n ,  stage 3 (sum XORs) = 75/2 n^2 + 75/2 n - 75.

Convention switch `final_P`: the paper adds C_P for every operator of Ladner-Fischer and
Kogge-Stone (Eq. 37/41) but drops it for the serial adder.  final_P=True reproduces Eq. 37/41.
final_P=False drops C_P when the result is G[i:0] (P is then unused - this is what our RTL does).
"""
import math


def CG(u, w): return (3 * u + 1) * (3 * u + 2) * (3 * w + 1)
def CP(u, w): return (3 * u + 2) * (3 * w + 2)


def stage1(n): return 36 * n
def stage3(n): return 75 * (n * n + n - 2) // 2 if (n * n + n) % 2 == 0 else 75 * (n * n + n - 2) / 2


def pc_complexity(ops, final_P=True):
    t = 0
    for o in ops:
        t += CG(o["uw"], o["lw"])
        if final_P or not o["final"]:
            t += CP(o["uw"], o["lw"])
    return t


def total(ops, n, final_P=True):
    return stage1(n) + pc_complexity(ops, final_P) + stage3(n)


# ---------------- closed forms (n = 2^m) ----------------
def pc_kogge_stone_paper(n):       # paper Eq. 41
    return 81 / 70 * n**4 + 111 / 14 * n**3 + 22 * n**2 + 6 * n * math.log2(n) - 321 / 7 * n + 517 / 35

def pc_ladner_fischer_paper(n):    # paper Eq. 37
    return 9 / 14 * n**4 + 23 / 4 * n**3 + 93 / 4 * n**2 + 15 / 2 * n * math.log2(n) - 415 / 14 * n

def pc_brent_kung(n):              # derived in brent_kung/BRENT_KUNG_COMPLEXITY.md
    m = math.log2(n)
    return 27 / 4 * n**3 + 9 * n**2 * m + 21 / 4 * n**2 + 15 * n * m - 18 * n - 6 * m + 6

def total_brent_kung(n):           # + stage 1 + stage 3
    m = math.log2(n)
    return 27 / 4 * n**3 + 9 * n**2 * m + 171 / 4 * n**2 + 15 * n * m + 111 / 2 * n - 6 * m - 69
