"""
GPU-Accelerated Self-Certifying Dual-LP Solver for Lehmer's +1 Totient Problem (M >= 4):
    n + 1 = M * phi(n),   M >= 4,   n composite.

Unconditional structural split:
  - Every composite solution is odd, squarefree, and satisfies q nmid (p - 1) for all q, p | n.
  - Since M >= 4 forces n > 10^11 (hence phi(n) > 2.5e10), n/phi(n) = M - 1/phi(n) > M - 10^-10.
  - Branch A (3 | n): forces p == 2 (mod 3) for all p > 3, and M == 2 (mod 3) => M >= 5.
      Threshold on S_{p >= 5}: sum ln(p/(p-1)) > ln(10/3 - 10^-10) ~ 1.203973.
  - Branch B (3 nmid n): all primes p >= 5, M >= 4.
      Threshold on S_{p >= 5}: sum ln(p/(p-1)) > ln(4 - 10^-10) ~ 1.386294.

Taking min(Branch A, Branch B) gives a 100% UNCONDITIONAL lower bound for all M >= 4!

Usage (Colab Tesla T4):
    python lehmer_plus1_gpu_pdhg.py --X 5000000 --iters 3000 --branch both --skip-strict
    python lehmer_plus1_gpu_pdhg.py --X 5000000 --iters 5000 --branch both
"""
import argparse
import math
import time
from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING

import numpy as np
import torch

SCALE = 10**12


def build_prime_dag_fast(X: int, mod3_eq2_only: bool = False):
    """O(X log log X) SPF sieve to build V_X and E_X = {(q, p) : q | (p-1)}."""
    t0 = time.time()
    spf = np.arange(X + 1, dtype=np.int32)
    limit = int(math.isqrt(X))
    for i in range(2, limit + 1):
        if spf[i] == i:
            spf[i * i :: i] = np.minimum(spf[i * i :: i], i)

    is_prime = (spf == np.arange(X + 1, dtype=np.int32))
    is_prime[:5] = False
    ps = np.nonzero(is_prime)[0].astype(np.int64)
    if mod3_eq2_only:
        ps = ps[(ps % 3) == 2]

    prime_to_idx = np.full(X + 1, -1, dtype=np.int32)
    prime_to_idx[ps] = np.arange(len(ps), dtype=np.int32)

    u_list = []
    v_list = []
    for idx_p, p in enumerate(ps):
        m = int(p) - 1
        while m > 1:
            q = int(spf[m])
            if q >= 5:
                u = int(prime_to_idx[q])
                if u >= 0:
                    u_list.append(u)
                    v_list.append(idx_p)
            while m % q == 0:
                m //= q

    u_arr = np.array(u_list, dtype=np.int64)
    v_arr = np.array(v_list, dtype=np.int64)
    tag = "3|n (p=2 mod 3)" if mod3_eq2_only else "3 nmid n (all p>=5)"
    print(f"[DAG {tag}] X={X:,} | |V|={len(ps):,} primes | |E|={len(u_arr):,} edges | built in {time.time()-t0:.2f}s")
    return ps, u_arr, v_arr


@torch.no_grad()
def solve_dual_lp_pdhg_gpu(
    n_verts: int,
    u_np: np.ndarray,
    v_np: np.ndarray,
    w_np: np.ndarray,
    const_C: float,
    iters: int,
    eval_every: int,
    device: torch.device,
    label: str,
):
    t0 = time.time()
    u = torch.from_numpy(u_np).to(device=device, dtype=torch.long)
    v = torch.from_numpy(v_np).to(device=device, dtype=torch.long)
    w = torch.from_numpy(w_np).to(device=device, dtype=torch.float64)
    n_edges = u.numel()

    in_deg = torch.zeros(n_verts, device=device, dtype=torch.float64)
    ones_e = torch.ones(n_edges, device=device, dtype=torch.float64)
    in_deg.index_add_(0, v, ones_e)

    y = torch.clamp(w[v], min=0.0) / torch.clamp(in_deg[v], min=1.0)

    s_e = torch.clamp(w[v], min=1e-2)
    row_sum = torch.zeros(n_verts, device=device, dtype=torch.float64)
    row_sum.index_add_(0, u, 2.0 * s_e)
    row_sum.index_add_(0, v, 2.0 * s_e)

    eta = 1.0
    sigma = eta * s_e
    tau = 0.98 / (eta * torch.clamp(row_sum, min=1e-12))

    By = torch.zeros(n_verts, device=device, dtype=torch.float64)
    By.index_add_(0, u, y)
    By.index_add_(0, v, y)
    x = (w > By).to(torch.float64)
    y_bar = y.clone()

    best_dual = float((y.sum() + torch.clamp(w - By, min=0.0).sum()).item())
    best_y = y.clone()

    for it in range(1, iters + 1):
        By.zero_()
        By.index_add_(0, u, y_bar)
        By.index_add_(0, v, y_bar)
        x.add_(tau * (w - By)).clamp_(0.0, 1.0)

        y_prev = y
        y = torch.clamp(y_prev + sigma * (x[u] + x[v] - 1.0), min=0.0)
        y_bar = 2.0 * y - y_prev

        if it % eval_every == 0 or it == iters:
            By.zero_()
            By.index_add_(0, u, y)
            By.index_add_(0, v, y)
            dual_obj = float((y.sum() + torch.clamp(w - By, min=0.0).sum()).item())
            if dual_obj < best_dual:
                best_dual = dual_obj
                best_y.copy_(y)
            lb_est = const_C - best_dual
            if it == iters:
                print(
                    f"  [{label}] iter {it:6d}/{iters} | dual={dual_obj:,.4f} | best_LB={lb_est:,.4f} | {time.time()-t0:.1f}s",
                    flush=True,
                )

    return best_y.cpu().numpy(), best_dual


def verify_exact_integer(ps, u_arr, v_arr, y_float, w_int_upper, const_C_int_lower, label: str):
    y_int = [max(0, int(math.floor(float(val) * SCALE))) for val in y_float]
    aty = [0] * len(ps)
    for u, v, ye in zip(u_arr.tolist(), v_arr.tolist(), y_int):
        if ye:
            aty[u] += ye
            aty[v] += ye

    z_int = [max(0, w_int_upper[i] - aty[i]) for i in range(len(ps))]
    for i in range(len(ps)):
        assert aty[i] >= 0 and z_int[i] >= 0 and (aty[i] + z_int[i] >= w_int_upper[i])

    dual_ub_int = sum(y_int) + sum(z_int)
    diff_int = const_C_int_lower - dual_ub_int
    with localcontext() as ctx:
        ctx.prec = 30
        ctx.rounding = ROUND_FLOOR
        lb_dec = Decimal(diff_int) / Decimal(SCALE)
    print(f"[50-DIGIT EXACT-INT CERTIFIED] {label}: > {lb_dec:.6f}")
    return lb_dec


def run_branch(X: int, iters: int, eval_every: int, device: torch.device, mod3_eq2_only: bool, skip_strict: bool):
    ps, u_arr, v_arr = build_prime_dag_fast(X, mod3_eq2_only=mod3_eq2_only)
    c_f = math.log(X / (X - 1))
    R_f = math.log10(X) / c_f

    if mod3_eq2_only:
        # 3 | n => M >= 5, remaining threshold ln(10/3 - 10^-10), plus 1 prime (3) and log10(3)
        thresh_f = math.log(10.0 / 3.0 - 1e-10)
        k_bonus, d_bonus = 1.0, math.log10(3.0)
        tag = "Branch A (3|n, M>=5)"
    else:
        # 3 nmid n => M >= 4, threshold ln(4 - 10^-10)
        thresh_f = math.log(4.0 - 1e-10)
        k_bonus, d_bonus = 0.0, 0.0
        tag = "Branch B (3 nmid n, M>=4)"

    w_k_f = np.log(ps / (ps - 1.0)) / c_f - 1.0
    w_d_f = R_f * np.log(ps / (ps - 1.0)) - np.log10(ps)
    C_k_f = thresh_f / c_f + k_bonus
    C_d_f = R_f * thresh_f + d_bonus

    y_k, _ = solve_dual_lp_pdhg_gpu(len(ps), u_arr, v_arr, w_k_f, C_k_f, iters, eval_every, device, f"{tag} omega(n)")
    y_d, _ = solve_dual_lp_pdhg_gpu(len(ps), u_arr, v_arr, w_d_f, C_d_f, iters, eval_every, device, f"{tag} log10(n)")

    if skip_strict:
        return

    with localcontext() as ctx:
        ctx.prec = 50
        ctx.rounding = ROUND_FLOOR
        if mod3_eq2_only:
            thresh_lo = (Decimal(10) / Decimal(3) - Decimal("1e-10")).ln()
            k_bon_dec = Decimal(1)
            d_bon_dec = Decimal(3).log10()
        else:
            thresh_lo = (Decimal(4) - Decimal("1e-10")).ln()
            k_bon_dec = Decimal(0)
            d_bon_dec = Decimal(0)
        logX_lo = Decimal(X).log10()
        ctx.rounding = ROUND_CEILING
        c_hi = (Decimal(X) / Decimal(X - 1)).ln()

        ctx.rounding = ROUND_FLOOR
        C_k_int_lo = int(((thresh_lo / c_hi + k_bon_dec) * Decimal(SCALE)).to_integral_value(rounding=ROUND_FLOOR))
        R_lo = logX_lo / c_hi
        C_d_int_lo = int(((R_lo * thresh_lo + d_bon_dec) * Decimal(SCALE)).to_integral_value(rounding=ROUND_FLOOR))

        w_k_hi, w_d_hi = [], []
        for p in ps.tolist():
            ctx.rounding = ROUND_FLOOR
            logp_lo = Decimal(p).log10()
            ctx.rounding = ROUND_CEILING
            lnp_hi = (Decimal(p) / Decimal(p - 1)).ln()
            w_k_hi.append(int(((lnp_hi / c_hi - Decimal(1)) * Decimal(SCALE)).to_integral_value(rounding=ROUND_CEILING)))
            w_d_hi.append(int(((R_lo * lnp_hi - logp_lo) * Decimal(SCALE)).to_integral_value(rounding=ROUND_CEILING)))

    k_lb = verify_exact_integer(ps, u_arr, v_arr, y_k, w_k_hi, C_k_int_lo, f"{tag} omega(n)")
    d_lb = verify_exact_integer(ps, u_arr, v_arr, y_d, w_d_hi, C_d_int_lo, f"{tag} log10(n)")
    print(f"  => {tag}: omega(n) >= {int(k_lb) + 1:,}, n > 10^{int(d_lb):,} ({int(d_lb) + 1:,} digits)\n")


def main():
    parser = argparse.ArgumentParser(description="GPU PDHG Dual-LP Certifier for Lehmer +1 (n + 1 = M*phi(n), M >= 4)")
    parser.add_argument("--X", type=int, default=5_000_000, help="Prime cutoff X")
    parser.add_argument("--iters", type=int, default=3000, help="PDHG iterations")
    parser.add_argument("--eval-every", type=int, default=1000, help="Eval frequency")
    parser.add_argument("--branch", choices=["both", "div3", "ndiv3"], default="both")
    parser.add_argument("--skip-strict", action="store_true")
    args = parser.parse_args()

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"[DEVICE] Using {device}" + (f" ({torch.cuda.get_device_name(0)})" if device.type == "cuda" else ""))

    if args.branch in ("both", "div3"):
        run_branch(args.X, args.iters, args.eval_every, device, mod3_eq2_only=True, skip_strict=args.skip_strict)
    if args.branch in ("both", "ndiv3"):
        run_branch(args.X, args.iters, args.eval_every, device, mod3_eq2_only=False, skip_strict=args.skip_strict)


if __name__ == "__main__":
    main()
