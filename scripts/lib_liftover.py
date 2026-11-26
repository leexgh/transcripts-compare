#!/usr/bin/env python3
"""Minimal UCSC chain-file liftover, enough to place GRCh37 features on GRCh38.

pyliftover is not installed and the chain format is small and well specified, so this
implements just the lookup the pipeline needs rather than adding a dependency.

A chain header is:
    chain score tName tSize tStrand tStart tEnd qName qSize qStrand qStart qEnd id
followed by block lines "size dt dq", where size bases align, then the target advances by
dt and the query by dq. Target is GRCh37 here, query is GRCh38.

Coordinates in and out are 1-based inclusive, matching the rest of the pipeline; the chain
file itself is 0-based half-open and is converted on load.

A position inside a chain gap has no GRCh38 equivalent and returns None. Callers must treat
None as "could not be lifted" and say so, rather than dropping the feature silently -- a
transcript whose exon boundary does not lift is exactly the case worth showing a user.
"""
from __future__ import annotations

import gzip
import os
from bisect import bisect_right
from collections import defaultdict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CHAIN = os.path.join(ROOT, "files", "input", "hg19ToHg38.over.chain.gz")


class Chain:
    __slots__ = ("t_start", "t_end", "q_name", "q_size", "q_strand", "blocks",
                 "block_starts", "score")

    def __init__(self, t_start, t_end, q_name, q_size, q_strand, score):
        self.t_start, self.t_end = t_start, t_end
        self.q_name, self.q_size, self.q_strand = q_name, q_size, q_strand
        self.score = score
        self.blocks = []          # (t_block_start, q_block_start, size), 0-based
        self.block_starts = []

    def finalise(self):
        self.block_starts = [b[0] for b in self.blocks]

    def map(self, position0):
        """0-based target position -> 0-based query position, or None inside a gap."""
        i = bisect_right(self.block_starts, position0) - 1
        if i < 0:
            return None
        t_start, q_start, size = self.blocks[i]
        if position0 >= t_start + size:
            return None
        offset = position0 - t_start
        if self.q_strand == "+":
            return q_start + offset
        # Negative-strand chains store query coordinates on the reverse strand.
        return self.q_size - 1 - (q_start + offset)


class LiftOver:
    def __init__(self, path=CHAIN):
        self.by_chrom = defaultdict(list)
        self._starts = {}
        self._loaded = False
        self.path = path

    def load(self):
        if self._loaded:
            return self
        if not os.path.exists(self.path):
            raise FileNotFoundError(f"missing chain file {self.path}")
        opener = gzip.open if self.path.endswith(".gz") else open
        chain = None
        t_pos = q_pos = 0
        t_name = ""
        with opener(self.path, "rt", encoding="utf-8") as fh:
            for line in fh:
                line = line.strip()
                if not line:
                    continue
                if line.startswith("chain"):
                    f = line.split()
                    t_name = f[2]
                    chain = Chain(int(f[5]), int(f[6]), f[7], int(f[8]), f[9], int(f[1]))
                    t_pos, q_pos = int(f[5]), int(f[10])
                    self.by_chrom[t_name].append(chain)
                    continue
                if chain is None:
                    continue
                f = line.split()
                size = int(f[0])
                chain.blocks.append((t_pos, q_pos, size))
                if len(f) == 1:
                    chain.finalise()
                    chain = None
                else:
                    t_pos += size + int(f[1])
                    q_pos += size + int(f[2])
        for chains in self.by_chrom.values():
            # Highest-scoring chain first, so the primary alignment wins ties.
            chains.sort(key=lambda c: -c.score)
        self._loaded = True
        return self

    @staticmethod
    def _norm(chrom):
        return chrom if chrom.startswith("chr") else f"chr{chrom}"

    def convert(self, chrom, position):
        """1-based GRCh37 -> (chrom, 1-based GRCh38) or None."""
        self.load()
        key = self._norm(chrom)
        position0 = position - 1
        for chain in self.by_chrom.get(key, ()):
            if not (chain.t_start <= position0 < chain.t_end):
                continue
            mapped = chain.map(position0)
            if mapped is not None:
                name = chain.q_name
                return (name[3:] if name.startswith("chr") else name, mapped + 1)
        return None

    def convert_interval(self, chrom, start, end):
        """Lift both ends. -> (chrom, start, end) or None if either end fails."""
        a = self.convert(chrom, start)
        b = self.convert(chrom, end)
        if a is None or b is None or a[0] != b[0]:
            return None
        lo, hi = sorted((a[1], b[1]))
        return (a[0], lo, hi)
