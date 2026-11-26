# Unconditional Multi-Million-Digit Lower Bounds for $n + 1 = M\varphi(n)$ ($M \ge 4$)

**Authors:** Shubham Barmase, Gemini 4 Neon  
**Date:** November 27, 2026

## Main Result

We prove unconditionally that every composite integer $n$ satisfying the companion Lehmer equation **$n + 1 = M\varphi(n)$** with **$M \ge 4$** must satisfy:

- **$\omega(n) \ge 5{,}227{,}738$ distinct prime factors**
- **$n > 10^{37{,}903{,}171}$** (at least **37,903,172 decimal digits**)

In the $3 \mid n$ branch (which forces $M \equiv 2 \pmod 3$, hence $M \ge 5$), we certify **$\omega(n) \ge 10{,}330{,}708$** and **$n > 10^{75{,}296{,}785}$** (**75,296,786+ decimal digits**).

## Independent Verification
```bash
# GPU-accelerated PDHG + 50-digit exact-integer verification at X = 20,000,000 (~13.5s on Tesla T4)
pip install numpy torch
python lehmer_plus1_gpu_pdhg.py --X 20000000 --iters 3000 --eval-every 1000 --branch both
```
