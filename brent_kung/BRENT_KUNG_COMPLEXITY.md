# Brent-Kung adder: BDD-verification complexity (paper's cost model)

Cost model (Mahzoon & Drechsler): ITE cost = product of operand BDD sizes,
|G[m:n]| = 3(m-n)+4, |P[m:n]| = 3(m-n)+5. A prefix operator with upper operand width u and
lower operand width w costs

    C(u,w) = CG + CP = (3u+1)(3u+2)(3w+1) + (3u+2)(3w+2)          (paper's C(i-k,k-j), u = i-k+1, w = k-j)

Stages 1 and 3 (same for all prefix adders): 36n and 75/2 n^2 + 75/2 n - 75.
Let n = 2^m. CP is counted for every operator (the convention of the paper's Eq. 37/41).

## Structure
Up-sweep, level l = 1..m: nodes i = k*2^l - 1 (k = 1..n/2^l) combine with i - 2^(l-1).
Both operands have width s = 2^(l-1)  ->  n/2^l nodes of cost C(s,s).
Down-sweep, step d = 2^(m-2),...,1: nodes i = 3d-1+2dq < n combine with i-d.
Upper operand = block of width d (lowbit(i+1) = d); lower operand = full prefix [i-d:0], width 2d(q+1).
With r = q+1 = 1..R, R = n/(2d) - 1.   Operator count: (n-1) + (n-m-1) = 2n - m - 2.

## Up-sweep
C(s,s) = (3s+1)^2(3s+2) + (3s+2)^2 = 27s^3 + 45s^2 + 27s + 6.
With s = 2^t (t = 0..m-1), count n/2^(t+1):

    U = (n/2) * sum_t [27*4^t + 45*2^t + 27 + 6*2^-t]
      = (n/2) [9(n^2-1) + 45(n-1) + 27m + 12 - 12/n]
      = 9/2 n^3 + 45/2 n^2 + 27/2 n m - 21 n - 6

## Down-sweep
For fixed d: C(d,2dr) = (3d+2)[(3d+1)(6dr+1) + 6dr + 2] = (3d+2)[6dr(3d+2) + 3d+3].
Sum r = 1..R, sum r = R(R+1)/2, R+1 = n/2d:

    D_d = (3d+2)(n-2d)[(9d+6)n + 6d + 6] / (4d)
        = (1/4)(3d+2)(n-2d)[(9d+6)n/d + 6 + 6/d]

Expand in powers of d, sum over d = 2^t, t = 0..m-2 (geometric sums; the d^0 terms give the m factor):

    D = 9/4 n^3 + 9 n^2 m - 69/4 n^2 + 3/2 n m + 3n - 6m + 12

## Result
    PC_BK(n)   = U + D = 27/4 n^3 + 9 n^2 log2 n + 21/4 n^2 + 15 n log2 n - 18 n - 6 log2 n + 6
    Total_BK(n)= 36n + PC + (75/2 n^2 + 75/2 n - 75)
               = 27/4 n^3 + 9 n^2 log2 n + 171/4 n^2 + 15 n log2 n + 111/2 n - 6 log2 n - 69
    => O(n^3)   (cubic; Kogge-Stone and Ladner-Fischer are O(n^4) in the same model)

Checked: equals brute-force enumeration over the generated RTL schedule for n = 4, 8, ..., 1024
(python/theory_brent_kung.py). e.g. n=16: PC = 38862, total = 49563.
