"""Score an extracted MGF against a truth MGF. Standalone: needs only numpy.

    python score_heldout.py truth.mgf extracted.mgf [--tol 0.3] [-v]

Peaks: one-to-one matching, tallest true peak first, within --tol m/z.
Header: only fields present in truth (= printed on the figure) are scored;
numbers compared to 3 decimals, text case-insensitively.
"""

from __future__ import annotations

import argparse
from collections import defaultdict

import numpy as np


def read_mgf(path):
    out, cur = {}, None
    for line in open(path):
        line = line.strip()
        if line == "BEGIN IONS":
            cur = {"meta": {}, "mz": [], "in": []}
        elif line == "END IONS":
            t = cur["meta"].pop("TITLE", None)
            if t is not None:
                out[t] = (cur["meta"], np.array(cur["mz"], float), np.array(cur["in"], float))
            cur = None
        elif cur is not None and line:
            if "=" in line and not line[0].isdigit():
                k, v = line.split("=", 1)
                cur["meta"][k.strip().upper()] = v.strip()
            else:
                parts = line.replace(",", " ").split()
                if len(parts) >= 2:
                    cur["mz"].append(float(parts[0]))
                    cur["in"].append(float(parts[1]))
    return out


def match(tmz, tin, gmz, tol):
    used, pairs = set(), []
    if len(gmz) == 0:
        return pairs
    for i in np.argsort(-tin):
        d = np.abs(gmz - tmz[i])
        for j in np.argsort(d):
            if d[j] > tol:
                break
            if j not in used:
                used.add(j)
                pairs.append((i, j))
                break
    return pairs


def norm(v):
    try:
        return round(float(str(v).split()[0]), 3)
    except ValueError:
        return str(v).strip().lower()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("truth")
    ap.add_argument("got")
    ap.add_argument("--tol", type=float, default=0.3)
    ap.add_argument("-v", action="store_true")
    a = ap.parse_args()
    T, G = read_mgf(a.truth), read_mgf(a.got)
    missing = sorted(set(T) - set(G))
    extra_ids = sorted(set(G) - set(T))
    R, P, C, IE, CAP = [], [], [], [], []
    field = defaultdict(lambda: [0, 0])
    exact_ok = exact_n = 0
    for sid, (tm, tmz, tin) in T.items():
        gm, gmz, gin = G.get(sid, ({}, np.array([]), np.array([])))
        pairs = match(tmz, tin, gmz, a.tol)
        R.append(len(pairs) / len(tmz))
        P.append(len(pairs) / len(gmz) if len(gmz) else 0.0)
        CAP.append(sum(tin[i] for i, _ in pairs) / tin.sum())
        num = sum(tin[i] * gin[j] for i, j in pairs)
        den = np.linalg.norm(tin) * np.linalg.norm(gin) if len(gin) else 0
        C.append(num / den if den else 0.0)
        IE += [abs(tin[i] - gin[j]) for i, j in pairs]
        exact_n += len(pairs)
        exact_ok += sum(1 for i, j in pairs if abs(tmz[i] - gmz[j]) <= 0.01)
        for k, v in tm.items():
            field[k][1] += 1
            ok = k in gm and norm(gm[k]) == norm(v)
            field[k][0] += ok
            if a.v and not ok:
                print(f"  header {sid} {k}: truth {v!r} got {gm.get(k)!r}")
        if a.v:
            print(f"{sid}: true {len(tmz)} got {len(gmz)} recall {R[-1]:.2f} cos {C[-1]:.2f}")
    hdr_ok = sum(v[0] for v in field.values())
    hdr_n = sum(v[1] for v in field.values())
    print(f"spectra {len(T)}  missing {len(missing)} {missing[:8]}  unexpected ids {len(extra_ids)} {extra_ids[:8]}")
    print(f"peak recall    {np.mean(R):.1%}   (within {a.tol} m/z)")
    print(f"peak precision {np.mean(P):.1%}")
    print(f"spectrum cosine {np.mean(C):.3f}")
    print(f"abundance captured {np.mean(CAP):.1%}   mean |intensity error| {np.mean(IE) if IE else float('nan'):.3f}")
    print(f"matched peaks within 0.01 m/z {exact_ok / max(1, exact_n):.1%}")
    print(f"header fields {hdr_ok}/{hdr_n} = {hdr_ok / max(1, hdr_n):.1%}  " +
          "  ".join(f"{k} {v[0]}/{v[1]}" for k, v in sorted(field.items())))


if __name__ == "__main__":
    main()
