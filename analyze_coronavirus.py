#!/usr/bin/env python3
"""Analyze sample genome sequences against a coronavirus reference genome.

This script:
1. Cleans raw sequence files (keeps A/C/G/T/N only).
2. Finds the most likely alignment offset against the reference.
3. Reports coverage, mutations, unknown bases, and confidence.
4. Gracefully flags files that do not confidently align to the reference.
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable


VALID_BASES = set("acgtn")
COMPLEMENT = str.maketrans("acgtn", "tgcan")
DEFAULT_REFERENCE = Path("/Users/sumayaaktar/Desktop/pictures/coronavirus_genome.txt")
DEFAULT_SAMPLES = [
    Path("/Users/sumayaaktar/Desktop/pictures/sequence1.txt"),
    Path("/Users/sumayaaktar/Desktop/pictures/sequence2.txt"),
    Path("/Users/sumayaaktar/Desktop/pictures/sequence3.txt"),
    Path("/Users/sumayaaktar/Desktop/pictures/sequence4.txt"),
]


@dataclass
class SeedMatch:
    k: int
    votes: int
    sampled_seeds: int
    offset: int


@dataclass
class Mutation:
    sample_index: int
    reference_index: int
    reference_base: str
    sample_base: str


@dataclass
class AlignmentResult:
    orientation: str
    seed_match: SeedMatch | None
    confidence: float
    overlap_start: int
    overlap_end: int
    overlap_length: int
    missing_reference_prefix: int
    missing_reference_suffix: int
    extra_sample_prefix: int
    extra_sample_suffix: int
    matches: int
    mismatches: int
    unknown_bases: int
    mutations: list[Mutation]

    @property
    def aligned(self) -> bool:
        return self.seed_match is not None


def clean_sequence(text: str) -> str:
    return "".join(ch for ch in text.lower() if ch in VALID_BASES)


def read_sequence(path: Path) -> str:
    return clean_sequence(path.read_text())


def reverse_complement(sequence: str) -> str:
    return sequence.translate(COMPLEMENT)[::-1]


def build_kmer_index(reference: str, k: int, max_hits: int = 50) -> dict[str, list[int]]:
    index: dict[str, list[int]] = defaultdict(list)
    for pos in range(len(reference) - k + 1):
        kmer = reference[pos : pos + k]
        bucket = index[kmer]
        if len(bucket) < max_hits:
            bucket.append(pos)
    return index


def find_best_seed_match(reference: str, sample: str) -> SeedMatch | None:
    for k in (21, 17, 13, 11):
        index = build_kmer_index(reference, k)
        step = max(1, len(sample) // 250)
        votes: Counter[int] = Counter()
        sampled = 0

        for sample_pos in range(0, len(sample) - k + 1, step):
            kmer = sample[sample_pos : sample_pos + k]
            if "n" in kmer:
                continue
            sampled += 1
            for ref_pos in index.get(kmer, []):
                votes[ref_pos - sample_pos] += 1

        if not votes:
            continue

        best_offset, best_votes = votes.most_common(1)[0]
        return SeedMatch(k=k, votes=best_votes, sampled_seeds=sampled, offset=best_offset)

    return None


def compare_at_offset(reference: str, sample: str, offset: int, orientation: str) -> AlignmentResult:
    ref_start = max(0, offset)
    sample_start = max(0, -offset)
    overlap_length = min(len(reference) - ref_start, len(sample) - sample_start)

    if overlap_length <= 0:
        return AlignmentResult(
            orientation=orientation,
            seed_match=None,
            confidence=0.0,
            overlap_start=0,
            overlap_end=0,
            overlap_length=0,
            missing_reference_prefix=max(0, offset),
            missing_reference_suffix=max(0, len(reference) - max(offset, 0)),
            extra_sample_prefix=max(0, -offset),
            extra_sample_suffix=max(0, len(sample) - max(-offset, 0)),
            matches=0,
            mismatches=0,
            unknown_bases=0,
            mutations=[],
        )

    matches = 0
    mismatches = 0
    unknown_bases = 0
    mutations: list[Mutation] = []

    for i in range(overlap_length):
        ref_pos = ref_start + i
        sample_pos = sample_start + i
        ref_base = reference[ref_pos]
        sample_base = sample[sample_pos]

        if sample_base == "n":
            unknown_bases += 1
            continue

        if sample_base == ref_base:
            matches += 1
            continue

        mismatches += 1
        if len(mutations) < 25:
            mutations.append(
                Mutation(
                    sample_index=sample_pos + 1,
                    reference_index=ref_pos + 1,
                    reference_base=ref_base,
                    sample_base=sample_base,
                )
            )

    missing_reference_prefix = max(0, ref_start)
    missing_reference_suffix = max(0, len(reference) - (ref_start + overlap_length))
    extra_sample_prefix = max(0, sample_start)
    extra_sample_suffix = max(0, len(sample) - (sample_start + overlap_length))

    return AlignmentResult(
        orientation=orientation,
        seed_match=SeedMatch(k=0, votes=0, sampled_seeds=0, offset=offset),
        confidence=0.0,
        overlap_start=ref_start + 1,
        overlap_end=ref_start + overlap_length,
        overlap_length=overlap_length,
        missing_reference_prefix=missing_reference_prefix,
        missing_reference_suffix=missing_reference_suffix,
        extra_sample_prefix=extra_sample_prefix,
        extra_sample_suffix=extra_sample_suffix,
        matches=matches,
        mismatches=mismatches,
        unknown_bases=unknown_bases,
        mutations=mutations,
    )


def analyze_sample(reference: str, sample: str) -> AlignmentResult:
    candidates: list[AlignmentResult] = []

    for orientation, oriented_sample in (
        ("forward", sample),
        ("reverse_complement", reverse_complement(sample)),
    ):
        seed_match = find_best_seed_match(reference, oriented_sample)
        if seed_match is None:
            candidates.append(
                AlignmentResult(
                    orientation=orientation,
                    seed_match=None,
                    confidence=0.0,
                    overlap_start=0,
                    overlap_end=0,
                    overlap_length=0,
                    missing_reference_prefix=0,
                    missing_reference_suffix=0,
                    extra_sample_prefix=0,
                    extra_sample_suffix=0,
                    matches=0,
                    mismatches=0,
                    unknown_bases=0,
                    mutations=[],
                )
            )
            continue

        result = compare_at_offset(reference, oriented_sample, seed_match.offset, orientation)
        result.seed_match = seed_match
        result.confidence = seed_match.votes / max(1, seed_match.sampled_seeds)
        candidates.append(result)

    return max(candidates, key=lambda item: (item.confidence, item.matches - item.mismatches))


def format_mutations(mutations: Iterable[Mutation]) -> str:
    entries = [
        f"ref:{m.reference_index} {m.reference_base}->{m.sample_base} (sample pos {m.sample_index})"
        for m in mutations
    ]
    return ", ".join(entries) if entries else "none"


def print_report(reference_name: str, reference: str, sample_path: Path, result: AlignmentResult) -> None:
    print(f"\n=== {sample_path.name} ===")
    print(f"Reference: {reference_name}")
    print(f"Reference length: {len(reference)}")

    sample = read_sequence(sample_path)
    print(f"Sample length: {len(sample)}")
    print(f"Orientation: {result.orientation}")

    if not result.aligned or result.seed_match is None:
        print("Status: no reliable alignment found")
        return

    print(f"Alignment status: {'aligned' if result.confidence >= 0.60 else 'low-confidence match'}")
    print(
        "Seed support: "
        f"{result.seed_match.votes}/{result.seed_match.sampled_seeds} "
        f"using k={result.seed_match.k} (confidence={result.confidence:.2%})"
    )
    print(f"Estimated offset against reference: {result.seed_match.offset:+d}")
    print(f"Reference overlap: {result.overlap_start}-{result.overlap_end} ({result.overlap_length} bases)")
    print(f"Matches: {result.matches}")
    print(f"Mismatches: {result.mismatches}")
    print(f"Unknown bases (N): {result.unknown_bases}")
    print(f"Missing reference prefix: {result.missing_reference_prefix}")
    print(f"Missing reference suffix: {result.missing_reference_suffix}")
    print(f"Extra sample prefix: {result.extra_sample_prefix}")
    print(f"Extra sample suffix: {result.extra_sample_suffix}")
    print(f"First mutations: {format_mutations(result.mutations)}")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "reference",
        nargs="?",
        type=Path,
        default=DEFAULT_REFERENCE,
        help=f"Path to the reference genome file (default: {DEFAULT_REFERENCE})",
    )
    parser.add_argument(
        "samples",
        nargs="*",
        type=Path,
        default=DEFAULT_SAMPLES,
        help="One or more sample sequence files",
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    reference = read_sequence(args.reference)

    if not reference:
        raise SystemExit("Reference file did not contain any A/C/G/T/N bases.")

    print("Coronavirus Genome Analysis")
    print("===========================")
    print(f"Reference file: {args.reference}")

    for sample_path in args.samples:
        sample = read_sequence(sample_path)
        if not sample:
            print(f"\n=== {sample_path.name} ===")
            print("Status: file did not contain any A/C/G/T/N bases")
            continue

        result = analyze_sample(reference, sample)
        print_report(args.reference.name, reference, sample_path, result)

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
