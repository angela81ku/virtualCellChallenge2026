#!/usr/bin/env python3
"""Can trans-eQTLs help with these targets?

Motivation: the tools rejected so far (CellOracle, seq2func, scATAC) all start from "properties of
the gene itself"; trans-eQTL is the first external dataset that really measures **trans
effects**. Worth checking properly.

Two layers to check:

1. Are there significant trans-eQTLs near our targets? (measured 2026-09-17: 20 of the 28
   uncovered targets have one -- I had predicted none at all, and was **wrong**)
2. Can that trans-band be attributed to our gene? How many other protein-coding genes are in the
   same window? (measured: the attribution prior is only 1-6%, and guessing the wrong mediator
   produces "confidently wrong directions", which is worse than predicting "no effect")

Re-run this directly when D/E/F swap in a new set of targets on 2026-10-22.

    uv run python scripts/07_trans_eqtl_check.py --download

⚠️ Needs network access. eQTLGen's significant trans-eQTLs are about 1.8 MB, and
coordinates come from the Ensembl GRCh37 REST API.
"""

from __future__ import annotations

import argparse
import collections
import gzip
import json
import urllib.request
from pathlib import Path

EQTLGEN_URL = (
    "https://download.gcc.rug.nl/downloads/eqtlgen/trans-eqtl/"
    "2018-09-04-trans-eQTLsFDR0.05-CohortInfoRemoved-BonferroniAdded.txt.gz"
)
#: eQTLGen uses Ensembl v71 = GRCh37, so coordinates must come from GRCh37 too, not the main site.
ENSEMBL = "https://grch37.rest.ensembl.org"


def ensembl_coords(symbols: list[str]) -> dict[str, tuple[str, int, int]]:
    """GRCh37 (chromosome, start, end). Symbols that cannot be found are simply skipped."""
    out: dict[str, tuple[str, int, int]] = {}
    for i in range(0, len(symbols), 150):
        chunk = symbols[i : i + 150]
        request = urllib.request.Request(
            f"{ENSEMBL}/lookup/symbol/homo_sapiens",
            data=json.dumps({"symbols": chunk}).encode(),
            headers={"Content-Type": "application/json", "Accept": "application/json"},
        )
        with urllib.request.urlopen(request, timeout=120) as response:
            found = json.load(response)
        for symbol, record in found.items():
            out[symbol] = (
                str(record["seq_region_name"]),
                int(record["start"]),
                int(record["end"]),
            )
    return out


def genes_near(chrom: str, pos: int, window: int) -> int:
    """How many protein-coding genes lie within +/-window of a position -- the denominator of
    attribution ambiguity.
    """
    url = (
        f"{ENSEMBL}/overlap/region/human/{chrom}:{max(1, pos - window)}-{pos + window}"
        "?feature=gene;biotype=protein_coding;content-type=application/json"
    )
    with urllib.request.urlopen(url, timeout=120) as response:
        return len(json.load(response))


def load_trans(path: Path) -> tuple[dict[str, tuple[str, int]], collections.Counter]:
    snps: dict[str, tuple[str, int]] = {}
    band: collections.Counter = collections.Counter()
    with gzip.open(path, "rt") as handle:
        next(handle)
        for line in handle:
            field = line.split("\t")
            snps[field[1]] = (field[2], int(field[3]))
            band[field[1]] += 1
    return snps, band


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--perts", type=Path, default=Path("data/reference/pert_counts.csv"))
    ap.add_argument("--trans", type=Path, default=Path("trans-eqtl-fdr05.txt.gz"))
    ap.add_argument(
        "--download", action="store_true", help="fetch eQTLGen first if the file is missing"
    )
    ap.add_argument(
        "--window", type=int, default=1_000_000, help="how close to a target still counts as 'near'"
    )
    ap.add_argument(
        "--top", type=int, default=8, help="how many top bands to check attribution ambiguity for"
    )
    args = ap.parse_args()

    if args.download and not args.trans.exists():
        print(f"downloading eQTLGen -> {args.trans}")
        urllib.request.urlretrieve(EQTLGEN_URL, args.trans)
    if not args.trans.exists():
        raise SystemExit(f"{args.trans} not found -- add --download")

    targets = [line.strip() for line in args.perts.read_text().splitlines()[1:] if line.strip()]
    snps, band = load_trans(args.trans)
    print(f"significant trans-eQTLs: {len(snps):,} SNPs -> {sum(band.values()):,} associations")
    print("⚠️ eQTLGen only tested 10,317 trait-associated SNPs, not the whole genome --")
    print(
        "   which targets are covered depends on 'that position happens to be a "
        "GWAS hit', not on whether a regulon exists\n"
    )

    coords = ensembl_coords(targets)
    print(f"GRCh37 coordinates: {len(coords)}/{len(targets)}\n")

    best: dict[str, tuple[str, int]] = {}
    for symbol, (chrom, start, end) in coords.items():
        near = [
            (rs, band[rs])
            for rs, (snp_chrom, snp_pos) in snps.items()
            if snp_chrom == chrom and start - args.window <= snp_pos <= end + args.window
        ]
        if near:
            best[symbol] = max(near, key=lambda x: x[1])

    print(
        f"{len(best)}/{len(coords)} targets have a significant trans-eQTL "
        f"within +/-{args.window // 1000}kb\n"
    )
    print(
        f"{'target':12s}{'SNP':13s}{'trans band':>11s}"
        f"{'genes in window':>17s}{'attribution prior':>19s}"
    )
    ranked = sorted(best.items(), key=lambda x: -x[1][1])[: args.top]
    for symbol, (rs, n_band) in ranked:
        chrom, pos = snps[rs]
        n_genes = genes_near(chrom, pos, args.window)
        print(f"{symbol:12s}{rs:13s}{n_band:>11d}{n_genes:>10d}{1 / n_genes:>10.1%}")
        print(f"{symbol:12s}{rs:13s}{n_band:>11d}{n_genes:>17d}{1 / n_genes:>19.1%}")
    print(
        "\nreading: a low attribution prior means that trans-band most likely "
        "belongs to a neighbour, not to our target."
    )
    print(
        "      Guessing the wrong mediator produces 'confidently wrong directions' "
        "-- pds charges double for a wrong direction,"
    )
    print(
        "      and fid counts the error rate directly. That is worse than predicting 'no effect'."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
