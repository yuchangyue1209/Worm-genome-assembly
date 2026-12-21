#!/usr/bin/env python3
"""Shared helpers for the selection analyses (scripts 61 and 62).

Hypergeometric tail and Benjamini-Hochberg in the standard library, so that
the selection scripts run wherever Python does.
"""
import csv, math, os

def read_tsv(path, key=None):
    with open(path) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    return {r[key]: r for r in rows} if key else rows

def num(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None

def lchoose(n, k):
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)

def hyper_sf(k, N, K, n):
    """P(X >= k) when drawing n of N with K successes."""
    if not k:
        return 1.0
    return min(1.0, sum(math.exp(lchoose(K, i) + lchoose(N - K, n - i) - lchoose(N, n))
                        for i in range(k, min(K, n) + 1)))

def bh(ps):
    """Benjamini-Hochberg adjusted p-values, in the input order."""
    idx = sorted(range(len(ps)), key=lambda i: ps[i])
    m, out, prev = len(ps), [1.0] * len(ps), 1.0
    for rank, i in enumerate(reversed(idx), 1):
        prev = min(prev, ps[i] * m / (m - rank + 1))
        out[i] = min(1.0, prev)
    return out

def read_go(path, keep):
    """query -> set of GO terms, from an eggNOG-mapper annotations file."""
    go, hdr = {}, None
    with open(path) as fh:
        for line in fh:
            if line.startswith("#query"):
                hdr = line.lstrip("#").rstrip("\n").split("\t")
                continue
            if line.startswith("#") or not line.strip() or hdr is None:
                continue
            f = dict(zip(hdr, line.rstrip("\n").split("\t")))
            if keep is None or f["query"] in keep:
                g = f.get("GOs", "-")
                go[f["query"]] = set(g.split(",")) if g and g != "-" else set()
    return go

def read_ann(path, keep, fields=("Preferred_name", "Description")):
    out, hdr = {}, None
    with open(path) as fh:
        for line in fh:
            if line.startswith("#query"):
                hdr = line.lstrip("#").rstrip("\n").split("\t")
                continue
            if line.startswith("#") or not line.strip() or hdr is None:
                continue
            f = dict(zip(hdr, line.rstrip("\n").split("\t")))
            if keep is None or f["query"] in keep:
                out[f["query"]] = {k: f.get(k, "-") for k in fields}
    return out
