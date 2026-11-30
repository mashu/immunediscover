#!/usr/bin/env python3
"""Synthetic read pairs and what merging them must give.

Writes R1.fastq, R2.fastq (the pairs) and merged.fastq (the expected
result) next to this file. Nothing here comes from a sample: fragments are
random sequences from a fixed seed.

The expected result is computed here, apart from the Rust program, from the
description of `usearch -fastq_mergepairs` and the formulas of Edgar and
Flyvbjerg (2015), Bioinformatics 31:3476. The test `tests/merge_pairs.rs`
compares the program with it base by base and quality by quality.

Run again only to change the test data:  python3 reference.py
"""
import math
import os
import random

PAIRS = 150
READ = 150
TAIL_QUALITY, MIN_TAIL, MIN_LENGTH = 2, 5, 64
MIN_OVERLAP, MAX_DIFFERENCES, MIN_IDENTITY = 16, 5, 0.9
MAX_QUALITY = 42
WORD, MAX_REPEATS, MAX_DROP, MIN_STRETCH = 5, 8, 8, 16

COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def turned(sequence):
    return sequence.translate(COMPLEMENT)[::-1]


# --- the pairs -------------------------------------------------------------

def sequenced(rng, fragment, adapter):
    """One read of READ bases from the start of `fragment`, with qualities
    that fall towards the end, errors as the qualities say, and sometimes a
    tail of unread bases."""
    template = (fragment + adapter)[:READ]
    tail = rng.choice([0, 0, 0, 3, 8, 25])
    bases, qualities = [], []
    for i, base in enumerate(template):
        q = max(3, min(40, round(rng.gauss(38 - 24 * (i / READ) ** 4, 2.5))))
        if i >= READ - tail:
            q, base = 2, "N"
        elif rng.random() < 10 ** (-q / 10):
            base = rng.choice([b for b in "ACGT" if b != base])
        bases.append(base)
        qualities.append(chr(33 + q))
    return "".join(bases), "".join(qualities)


def pairs():
    rng = random.Random(20261130)
    for i in range(PAIRS):
        length = rng.choice([90, 120, 150, 180, 220, 250, 270, 284, 292, 320])
        fragment = "".join(rng.choice("ACGT") for _ in range(length))
        forward = sequenced(rng, fragment, "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA" * 3)
        reverse = sequenced(rng, turned(fragment), "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT" * 3)
        yield f"pair{i + 1}:fragment{length}", forward, reverse


# --- merging ---------------------------------------------------------------

def merged_quality(q1, q2, agree):
    high, low = max(q1, q2), min(q1, q2)
    p1, p2 = 10 ** (-high / 10), 10 ** (-low / 10)
    if agree:
        p = (p1 * p2 / 3) / ((1 - p1) * (1 - p2) + p1 * p2 / 3)
    else:
        kept_wrong = p1 * (1 - p2) + 2 * p1 * p2 / 3
        p = kept_wrong / (kept_wrong + (1 - p1) * p2)
    return max(0, min(MAX_QUALITY, int(-10 * math.log10(p) + 0.5)))


def without_tail(qualities):
    tail = len(qualities) - len(qualities.rstrip("".join(chr(33 + q) for q in range(TAIL_QUALITY + 1))))
    return len(qualities) - tail if tail >= MIN_TAIL else len(qualities)


def score(a, b):
    if a not in "ACGT" or b not in "ACGT":
        return 0
    return 1 if a == b else -2


def word_at(sequence, i):
    return "".join(c if c in "ACGT" else "A" for c in sequence[i:i + WORD])


def best_stretch(forward, reverse):
    """(score, start in forward, start in reverse) of the best stretch
    without gaps, or None."""
    if len(reverse) < 2 * WORD or len(forward) < WORD:
        return None
    places = {}
    for i in range(len(forward) - WORD + 1):
        found = places.setdefault(word_at(forward, i), [])
        if len(found) < MAX_REPEATS:
            found.append(i)
    best = None
    j = 0
    while j <= len(reverse) - WORD:
        accepted = False
        for i in places.get(word_at(reverse, j), []):
            total = sum(score(forward[i + k], reverse[j + k]) for k in range(WORD))
            top, last = total, WORD - 1
            k = WORD
            while i + k < len(forward) and j + k < len(reverse):
                total += score(forward[i + k], reverse[j + k])
                if total > top:
                    top, last = total, k
                elif top - total > MAX_DROP:
                    break
                k += 1
            total, first = top, 0
            k = 1
            while k <= i and k <= j:
                total += score(forward[i - k], reverse[j - k])
                if total > top:
                    top, first = total, k
                elif top - total > MAX_DROP:
                    break
                k += 1
            length = first + last + 1
            if length >= MIN_STRETCH and top >= 0.75 * MIN_STRETCH:
                if best is None or top > best[0]:
                    best = (top, i - first, j - first)
                j = j - first + length
                accepted = True
                break
        if not accepted:
            j += 1
    return best


def merge(forward, reverse):
    """The merged read as (bases, qualities), or the reason there is none."""
    (s1, q1), (s2, q2) = forward, reverse
    n1 = without_tail(q1)
    if n1 < MIN_LENGTH:
        return "forward read too short"
    n2 = without_tail(q2)
    if n2 < MIN_LENGTH:
        return "reverse read too short"
    s1, q1 = s1[:n1], q1[:n1]
    s2, q2 = turned(s2[:n2]), q2[:n2][::-1]
    stretch = best_stretch(s1, s2)
    if stretch is None:
        return "no overlap found"
    _, i, j = stretch
    shared = min(i, j)
    i, j = i - shared, j - shared
    length = min(n1 - i, n2 - j)
    if length < MIN_OVERLAP:
        return "overlap too short"
    bases, qualities, differences = list(s1[:i]), list(q1[:i]), 0
    for k in range(length):
        a, b = s1[i + k], s2[j + k]
        qa, qb = ord(q1[i + k]) - 33, ord(q2[j + k]) - 33
        if a == b:
            bases.append(a)
        else:
            differences += 1
            bases.append(a if qa >= qb else b)
        qualities.append(chr(33 + merged_quality(qa, qb, a == b)))
    bases += s2[j + length:]
    qualities += q2[j + length:]
    if differences > MAX_DIFFERENCES or 100.0 * ((length - differences) / length) < 100.0 * MIN_IDENTITY:
        return "reads differ too much"
    return "".join(bases), "".join(qualities)


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    outcomes = {}
    with open(os.path.join(here, "R1.fastq"), "w") as r1, \
            open(os.path.join(here, "R2.fastq"), "w") as r2, \
            open(os.path.join(here, "merged.fastq"), "w") as out:
        for name, forward, reverse in pairs():
            r1.write(f"@{name} 1:N:0:1\n{forward[0]}\n+\n{forward[1]}\n")
            r2.write(f"@{name} 2:N:0:1\n{reverse[0]}\n+\n{reverse[1]}\n")
            result = merge(forward, reverse)
            if isinstance(result, str):
                outcomes[result] = outcomes.get(result, 0) + 1
            else:
                outcomes["merged"] = outcomes.get("merged", 0) + 1
                out.write(f"@{name}\n{result[0]}\n+\n{result[1]}\n")
    for outcome, count in sorted(outcomes.items(), key=lambda item: -item[1]):
        print(f"{count:5d}  {outcome}")


if __name__ == "__main__":
    main()
