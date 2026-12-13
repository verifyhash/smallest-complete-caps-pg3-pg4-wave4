#!/usr/bin/env python3
"""Independent zero-dependency verifier for complete caps in PG(4, q) and PG(3, q).

Verifies for every witness in caps/index.json:
  1. File SHA-256 digest, point count n, and canonical projective coordinates.
  2. Full projective span: rank_{F_q}(H) = N + 1.
  3. Exact cap property (no 3 collinear points; linear code distance d >= 4).
  4. Exact completeness (every external point of PG(N, q) lies on >= 1 secant line;
     covering radius r = 2) and exact secant-multiplicity / covering-density metrics.
  5. Exact minimum distance d = 4 via an explicit weight-4 codeword in ker(H).
  6. Fail-closed mutation controls (deleting the last point breaks completeness;
     substituting a collinear point breaks the cap property).
"""
from __future__ import annotations

import hashlib
import json
import sys
import time
from array import array
from pathlib import Path


def build_field_tables(q: int) -> tuple[list[int], list[list[int]]]:
    inv = [0] * q
    for a in range(1, q):
        inv[a] = pow(a, q - 2, q)
    # mul_inv[a][x] = (x * inv[a]) % q for a > 0
    mul_inv = [[0] * q for _ in range(q)]
    for a in range(1, q):
        iv = inv[a]
        mul_inv[a] = [(x * iv) % q for x in range(q)]
    return inv, mul_inv


def parse_cap_file(path: Path, dim: int, q: int) -> list[tuple[int, ...]]:
    vdim = dim + 1
    pts: list[tuple[int, ...]] = []
    for lineno, raw in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        s = raw.strip()
        if not s or s.startswith("#"):
            continue
        vals = [int(x) for x in s.split()]
        if len(vals) != vdim:
            raise ValueError(f"{path.name}:{lineno}: expected {vdim} coordinates, got {len(vals)}")
        if any(x < 0 or x >= q for x in vals):
            raise ValueError(f"{path.name}:{lineno}: coordinate out of range [0, {q - 1}]")
        nz = [x for x in vals if x != 0]
        if not nz:
            raise ValueError(f"{path.name}:{lineno}: zero vector is not a projective point")
        if nz[0] != 1:
            raise ValueError(f"{path.name}:{lineno}: projective point is not normalized (first nonzero != 1)")
        pts.append(tuple(vals))
    return pts


def gf_rank(pts: list[tuple[int, ...]], dim: int, q: int, inv: list[int]) -> int:
    vdim = dim + 1
    rows = [[p[r] for p in pts] for r in range(vdim)]
    ncols = len(pts)
    rank = 0
    for c in range(ncols):
        piv = -1
        for r in range(rank, vdim):
            if rows[r][c] != 0:
                piv = r
                break
        if piv == -1:
            continue
        rows[rank], rows[piv] = rows[piv], rows[rank]
        iv = inv[rows[rank][c]]
        piv_row = rows[rank]
        for j in range(c, ncols):
            piv_row[j] = (piv_row[j] * iv) % q
        for r in range(vdim):
            if r != rank and rows[r][c] != 0:
                f = rows[r][c]
                rr = rows[r]
                for j in range(c, ncols):
                    rr[j] = (rr[j] - f * piv_row[j]) % q
        rank += 1
        if rank == vdim:
            break
    return rank


def check_complete_cap(
    pts: list[tuple[int, ...]],
    dim: int,
    q: int,
    inv: list[int],
    mul_inv: list[list[int]],
    need_witness: bool = True,
) -> dict:
    q2 = q * q
    q3 = q2 * q
    n = len(pts)
    lam_range = range(1, q)

    if dim == 4:
        q4 = q3 * q
        p_total = q4 + q3 + q2 + q + 1
        off1 = q4
        off2 = q4 + q3
        off3 = q4 + q3 + q2
        off4 = p_total - 1
        in_cap = bytearray(p_total)
        for v0, v1, v2, v3, v4 in pts:
            if v0:
                r = mul_inv[v0]
                pid = ((r[v1] * q + r[v2]) * q + r[v3]) * q + r[v4]
            elif v1:
                r = mul_inv[v1]
                pid = off1 + (r[v2] * q + r[v3]) * q + r[v4]
            elif v2:
                r = mul_inv[v2]
                pid = off2 + r[v3] * q + r[v4]
            elif v3:
                r = mul_inv[v3]
                pid = off3 + r[v4]
            else:
                pid = off4
            if in_cap[pid]:
                return {"ok": False, "reason": f"duplicate projective point {(v0, v1, v2, v3, v4)}"}
            in_cap[pid] = 1

        cov = array("H", [0]) * p_total
        first_pair: dict[int, tuple[int, int, int]] = {}
        weight4_witness = None
        for i in range(n):
            u0, u1, u2, u3, u4 = pts[i]
            for j in range(i + 1, n):
                v0, v1, v2, v3, v4 = pts[j]
                w0, w1, w2, w3, w4 = u0, u1, u2, u3, u4
                for lam in lam_range:
                    w0 += v0
                    if w0 >= q:
                        w0 -= q
                    w1 += v1
                    if w1 >= q:
                        w1 -= q
                    w2 += v2
                    if w2 >= q:
                        w2 -= q
                    w3 += v3
                    if w3 >= q:
                        w3 -= q
                    w4 += v4
                    if w4 >= q:
                        w4 -= q
                    if w0:
                        r = mul_inv[w0]
                        wid = ((r[w1] * q + r[w2]) * q + r[w3]) * q + r[w4]
                    elif w1:
                        r = mul_inv[w1]
                        wid = off1 + (r[w2] * q + r[w3]) * q + r[w4]
                    elif w2:
                        r = mul_inv[w2]
                        wid = off2 + r[w3] * q + r[w4]
                    elif w3:
                        r = mul_inv[w3]
                        wid = off3 + r[w4]
                    else:
                        wid = off4
                    if in_cap[wid]:
                        return {"ok": False, "reason": f"collinear triple found on secant ({i}, {j})"}
                    c_old = cov[wid]
                    cov[wid] = c_old + 1
                    if need_witness and weight4_witness is None:
                        if c_old == 0:
                            first_pair[wid] = (i, j, lam)
                        else:
                            a, b, lam1 = first_pair[wid]
                            if a != i and a != j and b != i and b != j:
                                weight4_witness = (wid, (a, b, lam1), (i, j, lam))
                                first_pair.clear()
    elif dim == 3:
        p_total = q3 + q2 + q + 1
        off1 = q3
        off2 = q3 + q2
        off3 = p_total - 1
        in_cap = bytearray(p_total)
        for v0, v1, v2, v3 in pts:
            if v0:
                r = mul_inv[v0]
                pid = (r[v1] * q + r[v2]) * q + r[v3]
            elif v1:
                r = mul_inv[v1]
                pid = off1 + r[v2] * q + r[v3]
            elif v2:
                r = mul_inv[v2]
                pid = off2 + r[v3]
            else:
                pid = off3
            if in_cap[pid]:
                return {"ok": False, "reason": f"duplicate projective point {(v0, v1, v2, v3)}"}
            in_cap[pid] = 1

        cov = array("H", [0]) * p_total
        first_pair = {}
        weight4_witness = None
        for i in range(n):
            u0, u1, u2, u3 = pts[i]
            for j in range(i + 1, n):
                v0, v1, v2, v3 = pts[j]
                w0, w1, w2, w3 = u0, u1, u2, u3
                for lam in lam_range:
                    w0 += v0
                    if w0 >= q:
                        w0 -= q
                    w1 += v1
                    if w1 >= q:
                        w1 -= q
                    w2 += v2
                    if w2 >= q:
                        w2 -= q
                    w3 += v3
                    if w3 >= q:
                        w3 -= q
                    if w0:
                        r = mul_inv[w0]
                        wid = (r[w1] * q + r[w2]) * q + r[w3]
                    elif w1:
                        r = mul_inv[w1]
                        wid = off1 + r[w2] * q + r[w3]
                    elif w2:
                        r = mul_inv[w2]
                        wid = off2 + r[w3]
                    else:
                        wid = off3
                    if in_cap[wid]:
                        return {"ok": False, "reason": f"collinear triple found on secant ({i}, {j})"}
                    c_old = cov[wid]
                    cov[wid] = c_old + 1
                    if need_witness and weight4_witness is None:
                        if c_old == 0:
                            first_pair[wid] = (i, j, lam)
                        else:
                            a, b, lam1 = first_pair[wid]
                            if a != i and a != j and b != i and b != j:
                                weight4_witness = (wid, (a, b, lam1), (i, j, lam))
                                first_pair.clear()
    else:
        raise ValueError(f"Unsupported projective dimension N={dim}")

    uncovered = 0
    min_mult = 10**9
    max_mult = 0
    sum_mult = 0
    for x in range(p_total):
        if not in_cap[x]:
            c = cov[x]
            if c == 0:
                uncovered += 1
            if c < min_mult:
                min_mult = c
            if c > max_mult:
                max_mult = c
            sum_mult += c

    if uncovered > 0:
        return {"ok": False, "reason": f"incomplete cap: {uncovered} uncovered external points"}

    w4_indices = None
    if need_witness:
        if weight4_witness is None:
            return {"ok": False, "reason": "could not extract weight-4 codeword witness"}
        _, (a, b, lam1), (i, j, lam2) = weight4_witness
        vec1 = [(pts[a][t] + lam1 * pts[b][t]) % q for t in range(dim + 1)]
        vec2 = [(pts[i][t] + lam2 * pts[j][t]) % q for t in range(dim + 1)]
        lead = next(t for t in range(dim + 1) if vec1[t] != 0)
        alpha = (vec1[lead] * inv[vec2[lead]]) % q
        for t in range(dim + 1):
            chk = (pts[a][t] + lam1 * pts[b][t] - alpha * pts[i][t] - alpha * lam2 * pts[j][t]) % q
            if chk != 0:
                return {"ok": False, "reason": "weight-4 codeword verification failed"}
        w4_indices = [a, b, i, j]

    ext_pts = p_total - n
    cov_density = (1 + n * (q - 1) + (n * (n - 1) // 2) * (q - 1) * (q - 1)) / (q ** (dim + 1))
    return {
        "ok": True,
        "p_total": p_total,
        "ext_pts": ext_pts,
        "min_secant_mult": min_mult,
        "max_secant_mult": max_mult,
        "mean_secant_mult": round(sum_mult / ext_pts, 6),
        "covering_density": round(cov_density, 6),
        "weight4_indices": w4_indices,
    }


def main() -> int:
    root = Path(__file__).resolve().parent
    idx_path = root / "caps" / "index.json"
    if not idx_path.exists():
        print(f"ERROR: missing {idx_path}", file=sys.stderr)
        return 1
    index = json.loads(idx_path.read_text(encoding="utf-8"))
    records = index["records"]
    t_start = time.perf_counter()

    print(f"Verifying {len(records)} complete caps from {idx_path.name}...")
    for rec in records:
        dim = rec["N"]
        q = rec["q"]
        n_exp = rec["size"]
        cap_file = root / rec["file"]
        t0 = time.perf_counter()

        sha = hashlib.sha256(cap_file.read_bytes()).hexdigest()
        if sha != rec["sha256"]:
            print(f"FAIL {rec['id']}: SHA-256 mismatch ({sha} != {rec['sha256']})", file=sys.stderr)
            return 1

        pts = parse_cap_file(cap_file, dim, q)
        if len(pts) != n_exp:
            print(f"FAIL {rec['id']}: size mismatch ({len(pts)} != {n_exp})", file=sys.stderr)
            return 1

        inv, mul_inv = build_field_tables(q)
        rk = gf_rank(pts, dim, q, inv)
        if rk != dim + 1:
            print(f"FAIL {rec['id']}: rank(H)={rk} != {dim + 1}", file=sys.stderr)
            return 1

        res = check_complete_cap(pts, dim, q, inv, mul_inv, need_witness=True)
        if not res["ok"]:
            print(f"FAIL {rec['id']}: {res['reason']}", file=sys.stderr)
            return 1

        assert res["p_total"] == rec["space_points"], f"{rec['id']} space_points mismatch"
        assert res["min_secant_mult"] == rec["min_secant_mult"], f"{rec['id']} min_secant_mult mismatch"
        assert res["max_secant_mult"] == rec["max_secant_mult"], f"{rec['id']} max_secant_mult mismatch"
        assert abs(res["covering_density"] - rec["covering_density"]) < 1e-6, f"{rec['id']} covering_density mismatch"

        # Fail-closed Mutation Control A: remove last point -> must fail completeness
        mut_del = check_complete_cap(pts[:-1], dim, q, inv, mul_inv, need_witness=False)
        if mut_del["ok"]:
            print(f"FAIL {rec['id']}: mutation control A (delete last point) unexpectedly passed!", file=sys.stderr)
            return 1

        # Fail-closed Mutation Control B: replace last point with collinear point u0 + u1 -> must fail cap property
        col_raw = [(pts[0][t] + pts[1][t]) % q for t in range(dim + 1)]
        lead = next(t for t in range(dim + 1) if col_raw[t] != 0)
        iv = inv[col_raw[lead]]
        col_pt = tuple((x * iv) % q for x in col_raw)
        mut_col = check_complete_cap(pts[:-1] + [col_pt], dim, q, inv, mul_inv, need_witness=False)
        if mut_col["ok"]:
            print(f"FAIL {rec['id']}: mutation control B (collinear substitution) unexpectedly passed!", file=sys.stderr)
            return 1

        dt = time.perf_counter() - t0
        print(
            f"  [PASS] {rec['id']}: PG({dim},{q}) complete {n_exp}-cap "
            f"(prior {rec['prior_record']}, delta={rec['delta']:+d}) | "
            f"code=[{n_exp},{n_exp - dim - 1},4]_{q} r=2 | "
            f"mu={res['covering_density']:.6f} | secant_mult=[{res['min_secant_mult']}..{res['max_secant_mult']}] | "
            f"mutA=FAIL mutB=FAIL ({dt:.2f}s)"
        )

    print(f"ALL {len(records)} COMPLETE CAPS VERIFIED EXACTLY ({time.perf_counter() - t_start:.2f}s).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
