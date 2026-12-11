#!/usr/bin/env python3
"""Plots runtime and peak/max node counts vs n from results.csv.
  plot_results.py --arch brent_kung --csv results.csv --outdir plots/
  plot_results.py --compare ks.csv bk.csv lf.csv --outdir plots_compare/
Each per-arch plot also shows the empirical exponent (log-log fit) and the paper's cost model
(exact enumeration for the generated schedule), scaled by a least-squares factor."""
import argparse, csv, os, sys, importlib.util
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import complexity as cx
from prefix_lib import simulate

NAMES = {"kogge_stone": "Kogge-Stone", "brent_kung": "Brent-Kung", "ladner_fischer": "Ladner-Fischer"}


def load_csv(p):
    rows = list(csv.DictReader(open(p)))
    rows.sort(key=lambda r: int(r["n"]))
    return {k: np.array([float(r[k]) for r in rows]) for k in rows[0] if k != "arch"}


def theory(arch, ns):
    p = os.path.join(ROOT, arch, "rtl", f"gen_{arch}.py")
    sp = importlib.util.spec_from_file_location("g", p); g = importlib.util.module_from_spec(sp); sp.loader.exec_module(g)
    return np.array([cx.total(simulate(int(n), g.schedule(int(n))), int(n), True) for n in ns], dtype=float)


def slope(x, y):
    mask = y > 0
    return np.polyfit(np.log2(x[mask]), np.log2(y[mask]), 1)[0] if mask.sum() > 1 else float("nan")


# def one(ax, x, y, label, th=None, color="C0"):
#     ax.loglog(x, y, "o-", color=color, label=f"measured (exponent ≈ {slope(x, y):.2f})")
#     if th is not None:
#         c = float(np.dot(th, y) / np.dot(th, th))
#         ax.loglog(x, c * th, "--", color="gray", label=f"cost model (exponent ≈ {slope(x, th):.2f}), scaled")
#     ax.set_xlabel("n (bits per operand)"); ax.set_ylabel(label); ax.grid(True, which="both", alpha=.3); ax.legend()
def one(ax, x, y, label, th=None, color="C0", nmin=128):
    ax.loglog(x, y, "o-", color=color, label=f"measured (exponent ≈ {slope(x, y):.2f})")
    if th is not None:
        sel = x >= nmin                                   # ignore the overhead-dominated small sizes
        c = float(np.max(y[sel] / th[sel]))               # smallest constant that bounds the measurements
        ax.loglog(x, c * th, "--", color="gray",
                  label=f"cost model, scaled as upper bound (exponent ≈ {slope(x, th):.2f})")
    ax.set_xlabel("n (bits per operand)"); ax.set_ylabel(label); ax.grid(True, which="both", alpha=.3); ax.legend()

def per_arch(arch, csvp, outdir):
    d = load_csv(csvp); n = d["n"]; th = theory(arch, n); nm = NAMES[arch]
    os.makedirs(outdir, exist_ok=True)
    fig, ax = plt.subplots(figsize=(6, 4.2)); one(ax, n, d["t_verify"], "verification time [s]", th)
    ax.set_title(f"{nm}: BDD verification run-time"); fig.tight_layout(); fig.savefig(f"{outdir}/{arch}_runtime.png", dpi=150); plt.close(fig)
    fig, ax = plt.subplots(figsize=(6, 4.2))
    one(ax, n, d["peak_live_dut"], "peak live BDD nodes (CUDD)", None, "C1")
    ax.loglog(n, d["max_bdd_dut"], "s-", color="C2", label=f"largest single BDD (exponent ≈ {slope(n, d['max_bdd_dut']):.2f})")
    ax.legend(); ax.set_title(f"{nm}: BDD node counts"); fig.tight_layout(); fig.savefig(f"{outdir}/{arch}_nodes.png", dpi=150); plt.close(fig)
    print(f"[{arch}] runtime exponent {slope(n, d['t_verify']):.2f}, peak-node exponent {slope(n, d['peak_live_dut']):.2f}; plots -> {outdir}")


def compare(csvs, outdir):
    os.makedirs(outdir, exist_ok=True)
    data = {os.path.basename(os.path.dirname(os.path.abspath(p))): load_csv(p) for p in csvs}
    for key, lab, fn in [("t_verify", "verification time [s]", "runtime"), ("peak_live_dut", "peak live BDD nodes", "peak_nodes"),
                         ("max_bdd_dut", "largest single BDD (nodes)", "max_bdd")]:
        fig, ax = plt.subplots(figsize=(6.4, 4.4))
        for i, (a, d) in enumerate(data.items()):
            ax.loglog(d["n"], d[key], "o-", color=f"C{i}", label=f"{NAMES[a]} (≈ n^{slope(d['n'], d[key]):.2f})")
        ax.set_xlabel("n (bits per operand)"); ax.set_ylabel(lab); ax.grid(True, which="both", alpha=.3); ax.legend()
        fig.tight_layout(); fig.savefig(f"{outdir}/compare_{fn}.png", dpi=150); plt.close(fig)
    print("comparison plots ->", outdir)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--arch"); ap.add_argument("--csv"); ap.add_argument("--outdir", required=True)
    ap.add_argument("--compare", nargs="+")
    a = ap.parse_args()
    compare(a.compare, a.outdir) if a.compare else per_arch(a.arch, a.csv, a.outdir)
