"""Regression tests for conservative recovery of construct alignments across long deletions."""

from __future__ import annotations

import pytest

from rnp.errors import InputError
from rnp.receptors.mapping import align, enhance_alignment

_ALPHABET = "ACDEFGHIKLMNPQRSTVWY"


def _sequence(seed: int, length: int) -> str:
    """Return a deterministic peptide-like string with no dependency on random module state."""
    state = seed
    letters = []
    for _ in range(length):
        state = (1_103_515_245 * state + 12_345) & 0x7FFFFFFF
        letters.append(_ALPHABET[(state >> 16) % len(_ALPHABET)])
    return "".join(letters)


def _same_length_two_segment_fixture() -> tuple[str, str]:
    """Build synthetic 660/168 aa sequences with the same segment geometry as the regression."""
    prefix = _sequence(11, 111)
    tail = _sequence(13, 57)
    tail = tail[:10] + "A" + tail[11:]
    matched_tail = tail[:10] + "E" + tail[11:]
    entity = prefix + tail
    reference = prefix + _sequence(12, 282) + matched_tail + _sequence(14, 210)
    return entity, reference


def _assert_monotonic(pairing: list[int | None], reference: str) -> None:
    previous = 0
    for position in pairing:
        if position is None:
            continue
        assert 1 <= position <= len(reference)
        assert position > previous
        previous = position


def _synthetic() -> tuple[str, str, str]:
    return _sequence(1, 48), _sequence(2, 32), _sequence(3, 120)


def test_same_length_synthetic_second_segment_is_recovered_from_a_long_deletion() -> None:
    entity, reference = _same_length_two_segment_fixture()
    assert (len(reference), len(entity)) == (660, 168)
    baseline = align(entity, reference)
    assert baseline[111:] == [None] * 57

    pairing, status = enhance_alignment(entity, reference, baseline)

    assert status == "recovered"
    assert pairing[:111] == baseline[:111]
    assert pairing[111:] == list(range(394, 451))
    assert pairing[121] == 404
    assert entity[121] == "A" and reference[403] == "E"
    _assert_monotonic(pairing, reference)


def test_a_unique_anchored_tail_is_recovered_without_changing_the_baseline() -> None:
    prefix, tail, gap = _synthetic()
    changed = tail[:10] + ("A" if tail[10] != "A" else "G") + tail[11:]
    entity = prefix + tail
    reference = prefix + gap + changed
    baseline = align(entity, reference)
    assert baseline[:48] == list(range(1, 49))
    assert baseline[48:] == [None] * 32

    pairing, status = enhance_alignment(entity, reference, baseline)

    assert status == "recovered"
    assert pairing[:48] == baseline[:48]
    assert pairing[48:] == list(range(169, 201))
    _assert_monotonic(pairing, reference)


@pytest.mark.parametrize("tail_length", [12, 32])
def test_short_or_unrelated_random_tail_is_not_recovered(tail_length: int) -> None:
    prefix, tail, gap = _synthetic()
    entity = prefix + tail[:tail_length]
    reference = prefix + gap + _sequence(9, 80)
    baseline = align(entity, reference)

    pairing, status = enhance_alignment(entity, reference, baseline)

    assert status == "baseline"
    assert pairing == baseline


def test_high_identity_without_a_strong_unique_anchor_is_not_recovered() -> None:
    prefix, tail, gap = _synthetic()
    changed = list(tail)
    for offset in (7, 15, 23, 31):
        changed[offset] = "A" if changed[offset] != "A" else "G"
    entity = prefix + tail
    reference = prefix + gap + "".join(changed)
    baseline = align(entity, reference)
    assert baseline[48:] == [None] * 32

    pairing, status = enhance_alignment(entity, reference, baseline)

    assert status == "ambiguous"
    assert pairing == baseline


def test_equivalent_repeated_tails_are_ambiguous_and_preserve_the_baseline() -> None:
    prefix, tail, gap = _synthetic()
    entity = prefix + tail
    reference = prefix + gap + tail + _sequence(5, 60) + tail
    baseline = align(entity, reference)
    assert baseline[48:] == [None] * 32

    pairing, status = enhance_alignment(entity, reference, baseline)

    assert status == "ambiguous"
    assert pairing == baseline


def test_a_tied_breakpoint_preserves_baseline_and_recovers_only_the_unique_tail() -> None:
    prefix, tail, gap = _synthetic()
    boundary = "AAAA"
    entity = prefix + boundary + tail
    reference = prefix + boundary + gap + boundary + tail
    baseline = align(entity, reference)
    assert baseline[:52] == list(range(1, 53))
    assert baseline[52:] == [None] * len(tail)

    pairing, status = enhance_alignment(entity, reference, baseline)

    assert status == "recovered"
    assert pairing[:52] == baseline[:52]
    assert pairing[52:] == list(range(177, 209))
    _assert_monotonic(pairing, reference)


@pytest.mark.parametrize("unknown", ["X", "B", "Z", "J", "U", "O"])
def test_unknown_letters_do_not_count_toward_identity(unknown: str) -> None:
    prefix, tail, gap = _synthetic()
    candidate = tail[:20] + unknown * 12
    entity = prefix + candidate
    reference = prefix + gap + candidate
    baseline = align(entity, reference)

    pairing, status = enhance_alignment(entity, reference, baseline)

    assert status == "baseline"
    assert pairing == baseline


def test_unknown_letters_cannot_form_a_uniqueness_anchor() -> None:
    prefix, tail, gap = _synthetic()
    candidate = list(tail)
    for offset in (7, 15, 23, 31):
        candidate[offset] = "X"
    entity = prefix + "".join(candidate)
    reference = prefix + gap + "".join(candidate)
    baseline = align(entity, reference)

    pairing, status = enhance_alignment(entity, reference, baseline)

    assert status == "ambiguous"
    assert pairing == baseline


@pytest.mark.parametrize(("entity", "reference"), [("", "A"), ("A", "")])
def test_empty_sequences_cannot_be_enhanced(entity: str, reference: str) -> None:
    with pytest.raises(InputError, match="empty sequence"):
        enhance_alignment(entity, reference, [])


@pytest.mark.parametrize(
    ("baseline", "message"),
    [
        ([1], "positions for an entity sequence"),
        ([0, 1], "outside reference length"),
        ([2, 1], "not monotonic"),
    ],
)
def test_an_invalid_baseline_is_refused(baseline: list[int], message: str) -> None:
    with pytest.raises(InputError, match=message):
        enhance_alignment("AA", "AA", baseline)
