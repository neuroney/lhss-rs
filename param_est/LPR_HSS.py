#!/usr/bin/env sage -python
#
# Paper-faithful search for LHSS presets:
# - correctness side from BKS19 Appendix D.3
# - security side from lattice-estimator
# - final output is a CRT chain usable in LHSS-style implementations
import os
import sys

ESTIMATOR_ROOT = os.path.expanduser("../lattice-estimator")
if ESTIMATOR_ROOT not in sys.path:
    sys.path.insert(0, ESTIMATOR_ROOT)

from sage.all import Integer, RR, ceil, log, is_prime, oo
from estimator import *
import argparse
from datetime import datetime

# -----------------------------
# BKS19-style constants
# -----------------------------
KAPPA = 40
SIGMA_WIDTH = 8          # paper sigma
HSK_TOTAL = 64           # total hamming weight
SEC_TARGET = 80.0

SUPPORTED_BMAX_BITS = [1, 16, 32, 64, 128, 256]

# Table-5-inspired starting points, only as search seeds
PAPER_START_N = {
    1:   1 << 12,
    16:  1 << 12,
    32:  1 << 13,
    64:  1 << 13,
    128: 1 << 14,
    256: 1 << 14,
}


def paper_target_logP(N: int, bmax_bits: int) -> int:
    Bmax = Integer(1) << bmax_bits
    p = (Integer(1) << (KAPPA + 2)) * Integer(N) * Bmax * Integer(HSK_TOTAL)
    return int(p.nbits())


def paper_target_logQ(N: int, bmax_bits: int) -> int:
    """
    BKS19 Appendix D.3 / Eq.(4)-style sufficient bound:
      q >= 2^(2*kappa+5) * N^3 * Bmax^2 * Berr * hsk * (2*hsk+1)
    where Berr = 8*sigma and sigma = 8.
    """
    Bmax = Integer(1) << bmax_bits
    Berr = Integer(8 * SIGMA_WIDTH)
    qmin = (
        (Integer(1) << (2 * KAPPA + 5))
        * Integer(N) ** 3
        * Bmax ** 2
        * Berr
        * Integer(HSK_TOTAL)
        * Integer(2 * HSK_TOTAL + 1)
    )
    return int(qmin.nbits())


def _rop_to_bits(rop):
    try:
        return float(log(RR(rop), 2))
    except Exception:
        s = str(rop).replace("≈", "").strip()
        if s.startswith("2^"):
            return float(s[2:])
        if "2^" in s:
            return float(s.split("2^", 1)[1].split(",")[0].strip())
        raise ValueError(f"Cannot parse rop={rop!r}")


def estimator_min_bits(params, full=False, verbose=False):
    res = LWE.estimate(params) if full else LWE.estimate.rough(params)

    vals = []
    if hasattr(res, "items"):
        for name, attack in res.items():
            rop = None
            if hasattr(attack, "get"):
                rop = attack.get("rop", None)
            if rop is None and hasattr(attack, "rop"):
                rop = attack.rop
            if rop is None:
                continue
            vals.append(_rop_to_bits(rop))
            if verbose:
                print(f"{name:20} :: {attack}")

    if not vals:
        raise RuntimeError("Could not extract rop values from estimator output.")
    return min(vals), res


def split_bits(total_bits: int, max_chunk_bits: int = 60):
    if total_bits <= max_chunk_bits:
        return [total_bits]
    k = int(ceil(Integer(total_bits) / Integer(max_chunk_bits)))
    base = total_bits // k
    rem = total_bits % k
    return [base + (1 if i < rem else 0) for i in range(k)]


def find_ntt_prime(bits: int, twoN: int, used: set):
    """
    Find a prime q such that:
      - q has exactly 'bits' bits
      - q ≡ 1 (mod 2N)
      - q not used yet
    """
    lo = Integer(1) << (bits - 1)
    hi = (Integer(1) << bits) - 1

    x = hi - ((hi - 1) % twoN)  # ensure x ≡ 1 mod 2N
    while x >= lo:
        if x not in used and is_prime(x):
            return int(x)
        x -= twoN

    raise RuntimeError(f"No NTT prime found for bits={bits}, 2N={twoN}")


def prod_int(xs):
    acc = Integer(1)
    for x in xs:
        acc *= Integer(x)
    return acc


def prod_nbits(xs):
    return int(prod_int(xs).nbits())


def build_crt_chain(N: int, target_logP: int, target_logQ: int, max_chunk_bits: int = 60):
    """
    Build:
      plain_mods ⊆ ctxt_mods
      each prime q_i ≡ 1 (mod 2N)
      product bit lengths hit targets
    """
    twoN = 2 * N
    used = set()

    plain_bits = split_bits(target_logP, max_chunk_bits=max_chunk_bits)
    plain_mods = []
    for b in plain_bits:
        q = find_ntt_prime(b, twoN, used)
        plain_mods.append(q)
        used.add(q)

    current_logP = prod_nbits(plain_mods)
    remaining_q_bits = max(0, target_logQ - current_logP)
    extra_bits = split_bits(remaining_q_bits, max_chunk_bits=max_chunk_bits) if remaining_q_bits > 0 else []

    ctxt_mods = list(plain_mods)
    for b in extra_bits:
        q = find_ntt_prime(b, twoN, used)
        ctxt_mods.append(q)
        used.add(q)

    while prod_nbits(ctxt_mods) < target_logQ:
        q = find_ntt_prime(35, twoN, used)
        ctxt_mods.append(q)
        used.add(q)

    return plain_mods, ctxt_mods


def rust_vec(xs):
    return "vec![" + ", ".join(f"{x:_}" for x in xs) + "]"


def mod_bits(xs):
    return [int(Integer(x).nbits()) for x in xs]


def ntt_residues(xs, N):
    twoN = 2 * N
    return [int(Integer(x) % twoN) for x in xs]


def all_ntt_ok(xs, N):
    twoN = 2 * N
    return all((Integer(x) % twoN) == 1 for x in xs)


def search_one(bmax_bits: int, sec_target: float, m_mode="n", confirm_full=False, verbose=False):
    N = PAPER_START_N[bmax_bits]

    while True:
        target_logP = paper_target_logP(N, bmax_bits)
        target_logQ = paper_target_logQ(N, bmax_bits)

        params = LWE.Parameters(
            n=N,
            q=Integer(1) << target_logQ,
            Xs=ND.SparseTernary(HSK_TOTAL // 2, HSK_TOTAL // 2, n=N),
            Xe=ND.DiscreteGaussian(ND.stddevf(SIGMA_WIDTH)),
            m=(N if m_mode == "n" else oo),
            tag=f"LHSS_Bmax_2^{bmax_bits}"
        )

        sec_bits, _ = estimator_min_bits(params, full=False, verbose=verbose)

        if sec_bits >= sec_target:
            if confirm_full:
                sec_bits_full, _ = estimator_min_bits(params, full=True, verbose=verbose)
                if sec_bits_full < sec_target:
                    N *= 2
                    continue
                sec_used = sec_bits_full
            else:
                sec_used = sec_bits

            plain_mods, ctxt_mods = build_crt_chain(N, target_logP, target_logQ)

            P = prod_int(plain_mods)
            Q = prod_int(ctxt_mods)

            return {
                "bmax_bits": bmax_bits,
                "N": N,
                "twoN": 2 * N,
                "target_logP": target_logP,
                "target_logQ": target_logQ,
                "actual_logP": int(P.nbits()),
                "actual_logQ": int(Q.nbits()),
                "sec_bits": sec_used,
                "P": P,
                "Q": Q,
                "plain_mods": plain_mods,
                "ctxt_mods": ctxt_mods,
                "plain_mod_bits": mod_bits(plain_mods),
                "ctxt_mod_bits": mod_bits(ctxt_mods),
                "plain_mod_residues": ntt_residues(plain_mods, N),
                "ctxt_mod_residues": ntt_residues(ctxt_mods, N),
                "plain_ntt_ok": all_ntt_ok(plain_mods, N),
                "ctxt_ntt_ok": all_ntt_ok(ctxt_mods, N),
            }

        N *= 2


def print_result(r):
    print(f"Bmax = 2^{r['bmax_bits']}")
    print(f"N = {r['N']}")
    print(f"security ~= 2^{r['sec_bits']:.2f}")
    print(f"target logP = {r['target_logP']}, actual logP = {r['actual_logP']}")
    print(f"target logQ = {r['target_logQ']}, actual logQ = {r['actual_logQ']}")
    print()
    print("plain_mods =")
    print(r["plain_mods"])
    print("plain_mod_bits =")
    print(r["plain_mod_bits"])
    print()
    print("ctxt_mods =")
    print(r["ctxt_mods"])
    print("ctxt_mod_bits =")
    print(r["ctxt_mod_bits"])
    print()
    print("Rust:")
    print("Self::new(")
    print(f"    {rust_vec(r['plain_mods'])},")
    print(f"    {rust_vec(r['ctxt_mods'])},")
    print(f"    1 << {r['N'].bit_length() - 1},")
    print(")")
    print()


def format_table(rows, headers):
    str_rows = [[str(x) for x in row] for row in rows]
    widths = [len(h) for h in headers]
    for row in str_rows:
        for i, cell in enumerate(row):
            widths[i] = max(widths[i], len(cell))

    def fmt_row(row):
        return " | ".join(cell.ljust(widths[i]) for i, cell in enumerate(row))

    sep = "-+-".join("-" * w for w in widths)
    out = [fmt_row(headers), sep]
    for row in str_rows:
        out.append(fmt_row(row))
    return "\n".join(out)


def write_txt_report(results, out_path, m_mode, confirm_full, sec_target):
    now = datetime.now().strftime("%Y-%m-%d %H:%M:%S")

    headers = [
        "Bmax",
        "N",
        "SecBits",
        "TargetLogP",
        "ActualLogP",
        "TargetLogQ",
        "ActualLogQ",
        "#Pmods",
        "#Qmods",
        "2N",
        "PlainNTT",
        "CtxtNTT",
    ]

    rows = []
    for r in results:
        rows.append([
            f"2^{r['bmax_bits']}",
            r["N"],
            f"{r['sec_bits']:.2f}",
            r["target_logP"],
            r["actual_logP"],
            r["target_logQ"],
            r["actual_logQ"],
            len(r["plain_mods"]),
            len(r["ctxt_mods"]),
            r["twoN"],
            r["plain_ntt_ok"],
            r["ctxt_ntt_ok"],
        ])

    with open(out_path, "w", encoding="utf-8") as f:
        f.write("LHSS parameter search report\n")
        f.write(f"Generated at: {now}\n")
        f.write(f"Security target: {sec_target} bits\n")
        f.write(f"Estimator mode: m={m_mode}, full_confirm={confirm_full}\n")
        f.write(f"KAPPA={KAPPA}, SIGMA_WIDTH={SIGMA_WIDTH}, HSK_TOTAL={HSK_TOTAL}\n")
        f.write("\n")
        f.write("Summary table\n")
        f.write(format_table(rows, headers))
        f.write("\n\n")

        for r in results:
            f.write("=" * 100 + "\n")
            f.write(f"Bmax = 2^{r['bmax_bits']}\n")
            f.write(f"N = {r['N']}\n")
            f.write(f"2N = {r['twoN']}\n")
            f.write(f"Security ~= 2^{r['sec_bits']:.2f}\n")
            f.write(f"Target logP = {r['target_logP']}\n")
            f.write(f"Actual logP = {r['actual_logP']}\n")
            f.write(f"Target logQ = {r['target_logQ']}\n")
            f.write(f"Actual logQ = {r['actual_logQ']}\n")
            f.write(f"Plain NTT OK = {r['plain_ntt_ok']}\n")
            f.write(f"Ctxt NTT OK = {r['ctxt_ntt_ok']}\n")
            f.write("\n")

            f.write("P =\n")
            f.write(str(r["P"]) + "\n\n")

            f.write("Q =\n")
            f.write(str(r["Q"]) + "\n\n")

            f.write("plain_mods =\n")
            f.write(str(r["plain_mods"]) + "\n")
            f.write("plain_mod_bits =\n")
            f.write(str(r["plain_mod_bits"]) + "\n")
            f.write("plain_mod mod 2N =\n")
            f.write(str(r["plain_mod_residues"]) + "\n\n")

            f.write("ctxt_mods =\n")
            f.write(str(r["ctxt_mods"]) + "\n")
            f.write("ctxt_mod_bits =\n")
            f.write(str(r["ctxt_mod_bits"]) + "\n")
            f.write("ctxt_mod mod 2N =\n")
            f.write(str(r["ctxt_mod_residues"]) + "\n\n")

            f.write("Rust =\n")
            f.write("Self::new(\n")
            f.write(f"    {rust_vec(r['plain_mods'])},\n")
            f.write(f"    {rust_vec(r['ctxt_mods'])},\n")
            f.write(f"    1 << {r['N'].bit_length() - 1},\n")
            f.write(")\n\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("bmax_bits", nargs="?", type=int, choices=SUPPORTED_BMAX_BITS,
                    help="single bmax bit bound")
    ap.add_argument("--all", action="store_true",
                    help="run all supported bmax values: 1,16,32,64,128,256")
    ap.add_argument("--m", choices=["n", "oo"], default="n",
                    help="estimator sample count model")
    ap.add_argument("--full", type=int, choices=[0, 1], default=0,
                    help="whether to confirm final candidate with full estimator")
    ap.add_argument("--verbose", action="store_true",
                    help="print estimator attack lines")
    ap.add_argument("--txt", type=str, default=None,
                    help="write report to txt file")
    ap.add_argument("--sec-target", type=float, default=SEC_TARGET,
                    help="target lattice-estimator security level in bits")
    args = ap.parse_args()

    if not args.all and args.bmax_bits is None:
        raise SystemExit("Provide one bmax_bits or use --all")

    targets = SUPPORTED_BMAX_BITS if args.all else [args.bmax_bits]

    results = []
    for b in targets:
        r = search_one(
            bmax_bits=b,
            sec_target=args.sec_target,
            m_mode=args.m,
            confirm_full=bool(args.full),
            verbose=args.verbose,
        )
        results.append(r)
        print_result(r)

    if args.txt:
        write_txt_report(results, args.txt, args.m, bool(args.full), args.sec_target)
        print(f"Report written to: {args.txt}")


if __name__ == "__main__":
    main()
