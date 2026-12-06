"""
Motif finding: locate a short, shared pattern (a *motif*) in a set of sequences.

Given N sequences and a motif width w, an algorithm picks one start position per
sequence.  The chosen windows are stacked into a count matrix (columns = motif
positions) and scored by ``consensus score`` = the sum over columns of the count
of the most common character, i.e. how many window characters agree with the
consensus.  Higher is better.

Algorithms (all in ``MotifFinder``), from exact to heuristic:

exhaustive_search   tries every combination of positions (Theta(L^N));
                    guaranteed optimal, only practical for tiny inputs
branch_and_bound    same optimum as exhaustive_search, but skips every partial
                    choice that cannot beat the best score found so far
greedy_consensus    CONSENSUS (Stormo & Hartzell 1989; Hertz & Stormo 1999): best
                    pair of windows from the first two sequences, then add one
                    sequence at a time keeping earlier choices fixed
stochastic          hill climbing: build a position weight matrix (PWM) from the
                    current windows, move every sequence to its most probable
                    window, repeat until the score stops improving
gibbs               Gibbs sampling (Lawrence et al. 1993): repeatedly leave one
                    sequence out, build a PWM from the rest and resample the
                    left-out window with probability proportional to its PWM
                    likelihood

The exact algorithms follow Jones & Pevzner (2004): the chapter "Exhaustive Search"
(motif finding, branch and bound) and, for Gibbs sampling, "Randomized Algorithms".

References
----------
Hertz, G. Z. & Stormo, G. D. (1999). Identifying DNA and protein patterns with
    statistically significant alignments of multiple sequences. Bioinformatics
    15:563-577.
Jones, N. C. & Pevzner, P. A. (2004). An Introduction to Bioinformatics
    Algorithms. MIT Press.
Lawrence, C. E. et al. (1993). Detecting subtle sequence signals: a Gibbs
    sampling strategy for multiple alignment. Science 262:208-214.
Stormo, G. D. & Hartzell, G. W. (1989). Identifying protein-binding sites from
    unaligned DNA fragments. PNAS 86:1183-1187.
"""
from dataclasses import dataclass
from typing import List

import numpy as np

from repliclade.util.evolve import as_rng


class Motif:
    """
    The windows chosen from each sequence, summarised as counts and a position
    weight matrix (PWM).

    pseudocount is added to every count before normalising, so characters that
    never occur in a column still get a small, non-zero probability.
    """

    def __init__(self, instances, alphabet=None, pseudocount=0.0):
        if not instances:
            raise ValueError("a motif needs at least one instance")
        width = len(instances[0])
        if any(len(i) != width for i in instances):
            raise ValueError("all motif instances must have the same width")
        if pseudocount < 0:
            raise ValueError("pseudocount must be non-negative")
        self.instances = list(instances)
        self.width = width
        self.alphabet = list(alphabet) if alphabet else sorted(set("".join(instances)))
        self._index = {c: i for i, c in enumerate(self.alphabet)}
        self.counts = np.zeros((len(self.alphabet), width))
        for inst in instances:
            for col, char in enumerate(inst):
                self.counts[self._index[char], col] += 1
        self.pseudocount = pseudocount
        n = len(instances)
        self.pwm = (self.counts + pseudocount) / (n + pseudocount * len(self.alphabet))

    def __len__(self):
        return self.width

    def consensus(self):
        """Most common character of each column (first in alphabet order on ties)."""
        return "".join(self.alphabet[i] for i in self.counts.argmax(axis=0))

    def masked_consensus(self, mask="-"):
        """Consensus with ``mask`` wherever the top character is not a strict majority."""
        top = self.counts.max(axis=0)
        return "".join(
            self.alphabet[i] if top[col] > len(self.instances) / 2 else mask
            for col, i in enumerate(self.counts.argmax(axis=0))
        )

    def score(self):
        """Consensus score: number of window characters equal to their column's consensus."""
        return int(self.counts.max(axis=0).sum())

    def probability(self, window):
        """Probability of ``window`` under the PWM (0 for characters outside the alphabet)."""
        if len(window) != self.width:
            raise ValueError("window has the wrong width")
        p = 1.0
        for col, char in enumerate(window):
            row = self._index.get(char)
            if row is None:
                return 0.0
            p *= self.pwm[row, col]
        return p

    def window_probabilities(self, seq):
        """PWM probability of every window of ``seq`` (length len(seq) - width + 1)."""
        n = len(seq) - self.width + 1
        if n < 1:
            raise ValueError("sequence is shorter than the motif")
        unknown = len(self.alphabet)  # extra all-zero row for characters outside the alphabet
        pwm = np.vstack([self.pwm, np.zeros(self.width)])
        codes = np.array([self._index.get(c, unknown) for c in seq])
        windows = np.lib.stride_tricks.sliding_window_view(codes, self.width)
        return pwm[windows, np.arange(self.width)[None, :]].prod(axis=1)

    def most_probable_position(self, seq):
        """Start of the window of ``seq`` that the PWM likes best (first on ties)."""
        return int(self.window_probabilities(seq).argmax())


@dataclass
class MotifResult:
    positions: List[int]  # start of the motif in each sequence
    score: int  # consensus score of the chosen windows
    motif: Motif


class MotifFinder:
    def __init__(self, seqs, width, rng=None):
        if not seqs:
            raise ValueError("no sequences given")
        if width < 1:
            raise ValueError("motif width must be at least 1")
        if any(len(s) < width for s in seqs):
            raise ValueError("every sequence must be at least as long as the motif")
        self.seqs = list(seqs)
        self.width = width
        self.rng = as_rng(rng)
        self.alphabet = sorted(set("".join(seqs)))
        index = {c: i for i, c in enumerate(self.alphabet)}
        self._cols = np.arange(width)
        # _windows[i] is an (n_positions x width) array of character codes: row p
        # is the window of sequence i that starts at p.
        self._windows = [
            np.lib.stride_tricks.sliding_window_view(
                np.array([index[c] for c in s]), width
            )
            for s in self.seqs
        ]
        self._one_hot_cache = {}

    def n_positions(self, i):
        """Number of possible window starts in sequence ``i``."""
        return self._windows[i].shape[0]

    def _one_hot(self, i):
        """(n_positions x alphabet x width) indicator matrices of sequence ``i``'s windows."""
        if i not in self._one_hot_cache:
            w = self._windows[i]
            out = np.zeros((w.shape[0], len(self.alphabet), self.width))
            rows = np.arange(w.shape[0])[:, None]
            out[rows, w, self._cols[None, :]] = 1.0
            self._one_hot_cache[i] = out
        return self._one_hot_cache[i]

    def _counts(self, positions, skip=None):
        """(alphabet x width) character counts of the windows at ``positions``."""
        counts = np.zeros((len(self.alphabet), self.width))
        for i, p in enumerate(positions):
            if i != skip:
                counts[self._windows[i][p], self._cols] += 1
        return counts

    def _pwm(self, counts, n, pseudocount):
        return (counts + pseudocount) / (n + pseudocount * len(self.alphabet))

    def _window_weights(self, i, pwm):
        """PWM probability of every window of sequence ``i``."""
        return pwm[self._windows[i], self._cols[None, :]].prod(axis=1)

    # ------------------------------------------------------------ scoring

    def motif(self, positions, pseudocount=0.0):
        """The Motif formed by the windows at ``positions`` (one per sequence)."""
        windows = [self.seqs[i][p : p + self.width] for i, p in enumerate(positions)]
        return Motif(windows, alphabet=self.alphabet, pseudocount=pseudocount)

    def score(self, positions):
        """Consensus score of the windows at ``positions`` (may cover a prefix of the sequences)."""
        return int(self._counts(positions).max(axis=0).sum())

    def _result(self, positions):
        positions = [int(p) for p in positions]
        return MotifResult(positions, self.score(positions), self.motif(positions))

    # ------------------------------------------------------- exact search

    def _depth_first(self, prune):
        n = len(self.seqs)
        best = {"score": -1, "positions": None}

        def visit(i, counts, chosen):
            if i == n:
                score = int(counts.max(axis=0).sum())
                if score > best["score"]:
                    best["score"], best["positions"] = score, list(chosen)
                return
            if prune and int(counts.max(axis=0).sum()) + (n - i) * self.width <= best["score"]:
                return  # even a perfect match for every remaining sequence cannot win
            one_hot = self._one_hot(i)
            for p in range(self.n_positions(i)):
                chosen.append(p)
                visit(i + 1, counts + one_hot[p], chosen)
                chosen.pop()

        visit(0, np.zeros((len(self.alphabet), self.width)), [])
        return self._result(best["positions"])

    def exhaustive_search(self):
        """Optimal positions by trying every combination; cost grows as L**N."""
        return self._depth_first(prune=False)

    def branch_and_bound(self):
        """The same optimum as ``exhaustive_search`` (Jones & Pevzner 2004, \"Exhaustive Search\")."""
        return self._depth_first(prune=True)

    # ------------------------------------------------------------- greedy

    def greedy_consensus(self, beam_width=100):
        """
        CONSENSUS-style construction (Hertz & Stormo 1999).  Starts from the best
        pairs of windows of the first two sequences and adds one sequence at a time,
        keeping the ``beam_width`` best partial solutions at every step (a single
        one, ``beam_width=1``, is plain greedy search and is easily misled by chance
        matches).
        """
        n = len(self.seqs)
        if n == 1:
            return self._result([0])
        first, second = self._one_hot(0), self._one_hot(1)
        pair_scores = np.empty((first.shape[0], second.shape[0]))
        for i in range(first.shape[0]):
            pair_scores[i] = (first[i][None] + second).max(axis=1).sum(axis=1)
        order = np.argsort(-pair_scores.ravel(), kind="stable")[:beam_width]
        beam = [
            (list(np.unravel_index(k, pair_scores.shape)), pair_scores.ravel()[k])
            for k in order
        ]
        for k in range(2, n):
            one_hot = self._one_hot(k)
            candidates = []
            for positions, _ in beam:
                counts = self._counts(positions)
                scores = (counts[None] + one_hot).max(axis=1).sum(axis=1)
                keep = np.argsort(-scores, kind="stable")[:beam_width]
                candidates.extend((positions + [int(p)], scores[p]) for p in keep)
            candidates.sort(key=lambda c: -c[1])  # stable: earlier candidates win ties
            beam = candidates[:beam_width]
        return self._result(beam[0][0])

    # -------------------------------------------------------- stochastic

    def _random_positions(self):
        return [int(self.rng.integers(self.n_positions(i))) for i in range(len(self.seqs))]

    def stochastic(self, n_starts=50, pseudocount=0.5):
        """PWM-guided hill climbing from ``n_starts`` random starting positions."""
        n = len(self.seqs)
        best = None
        for _ in range(n_starts):
            positions = self._random_positions()
            score = self.score(positions)
            while True:
                pwm = self._pwm(self._counts(positions), n, pseudocount)
                moved = [int(self._window_weights(i, pwm).argmax()) for i in range(n)]
                moved_score = self.score(moved)
                if moved_score <= score:
                    break
                positions, score = moved, moved_score
            if best is None or score > best[1]:
                best = (list(positions), score)
        return self._result(best[0])

    def gibbs(self, iterations=500, n_starts=10, pseudocount=0.5):
        """Gibbs sampler (Lawrence et al. 1993); keeps the best positions ever visited."""
        n = len(self.seqs)
        if n < 2:
            return self._result([0])
        best = None
        for _ in range(n_starts):
            positions = self._random_positions()
            counts = self._counts(positions)
            score = int(counts.max(axis=0).sum())
            if best is None or score > best[1]:
                best = (list(positions), score)
            for _ in range(iterations):
                left_out = int(self.rng.integers(n))
                old = self._windows[left_out][positions[left_out]]
                counts[old, self._cols] -= 1
                pwm = self._pwm(counts, n - 1, pseudocount)
                weights = self._window_weights(left_out, pwm)
                positions[left_out] = int(
                    self.rng.choice(weights.size, p=weights / weights.sum())
                )
                counts[self._windows[left_out][positions[left_out]], self._cols] += 1
                score = int(counts.max(axis=0).sum())
                if score > best[1]:
                    best = (list(positions), score)
        return self._result(best[0])
