import dataclasses
import math
import re

import pytest
from helpers import GUIDE, golden_rows

import seedmatch
from seedmatch import (
    CustomSeed,
    Guide,
    Seed,
    SeedSpec,
    SeedThermodynamics,
    Target,
    ThermodynamicModel,
    WobbleMode,
    seed_thermodynamics,
)
from seedmatch.errors import InputError
from seedmatch.seed import seed_window

MIN_GUIDE_LENGTH = {
    Seed.MER7M8: 8,
    Seed.MER8: 8,
    Seed.MER6: 8,
    Seed.MER7A1: 8,
    Seed.FULL: 8,
    Seed.MER18: 19,
    Seed.MER15: 16,
}
SEED_NAMES = ["mer7m8", "mer8", "mer6", "mer7A1", "Full", "18mer", "15mer"]


def row_id(row):
    window = f"-{row.start}-{row.stop}" if row.start else ""
    return f"{row.guide[:8]}-{row.seed}{window}-wobble{row.wobble}"


@pytest.mark.parametrize("row", golden_rows("seed/targets.tsv"), ids=row_id)
def test_target_matches_r(row):
    seed = CustomSeed("custom", int(row.start), int(row.stop)) if row.start else Seed(row.seed)
    t = Guide(row.guide).target(seed, wobble=row.wobble == "TRUE")
    assert (t.sequence, t.seed_rna) == (row.target, row.seed_rna)


def test_seed_values_are_the_r_seed_names():
    assert [s.value for s in Seed] == SEED_NAMES


@pytest.mark.parametrize("value", ["bogus", "MER8", "full", 8, None])
def test_seed_rejects_a_value_that_is_not_a_seed_name(value):
    message = (
        f"seed {value!r} is not the name of a canonical seed; "
        f"expected one of {', '.join(SEED_NAMES)}"
    )
    with pytest.raises(InputError, match=f"^{re.escape(message)}$"):
        Seed(value)


@pytest.mark.parametrize("seed", list(Seed))
def test_d072_custom_seed_rejects_the_name_of_a_canonical_seed(seed):
    """D-072: R uses the canonical seed and ignores the window, but the port stops."""
    message = (
        f"custom seed name {seed.value!r} is the name of a canonical seed; "
        f"expected another name, or Seed.{seed.name}"
    )
    with pytest.raises(InputError, match=f"^{re.escape(message)}$"):
        CustomSeed(seed.value, 2, 5)


def test_custom_seed_accepts_a_canonical_name_in_another_case():
    """R compares the seed name with the canonical names with the case."""
    target = Guide(GUIDE).target(CustomSeed("MER8", 2, 8))
    assert (target.name, target.sequence) == ("MER8", "CTCTATA")


def test_top_level_package_exports_the_seed_types():
    assert (seedmatch.Guide, seedmatch.Seed, seedmatch.CustomSeed, seedmatch.Target) == (
        Guide,
        Seed,
        CustomSeed,
        Target,
    )
    assert SeedSpec == Seed | CustomSeed


def test_target_name_is_the_seed_value_or_the_custom_name():
    guide = Guide(GUIDE)
    assert guide.target(Seed.MER7A1).name == "mer7A1"
    assert guide.target(CustomSeed("g2-g9", 2, 9)).name == "g2-g9"


def test_guide_stores_uppercase_letters():
    assert Guide("uuauagagcaagaacacuguuuu").sequence == GUIDE
    assert Guide("UuAuAgAgCaAgAaCaCuGuUuU") == Guide(GUIDE)


def test_guide_is_immutable():
    guide = Guide(GUIDE)
    with pytest.raises(dataclasses.FrozenInstanceError):
        guide.sequence = "AAAAAAAA"


@pytest.mark.parametrize("thymine", ["T", "t"])
def test_guide_rejects_thymine_and_names_uracil(thymine):
    with pytest.raises(InputError, match=f"'{thymine}' at position 3.*use 'U'"):
        Guide(f"UU{thymine}UAGAGCAAGAACACUGUUUU")


def test_guide_rejects_thymine_at_position_one():
    with pytest.raises(InputError, match=r"'T' at position 1.*use 'U'"):
        Guide("TTAUAGAGCAAGAACACUGUUUU")


@pytest.mark.parametrize(
    ("text", "letter", "position"),
    [
        ("UUAUAG GCAAGAACACUGUUUU", " ", 7),
        ("UUAUAGAGCAAGAACACUGUUU-", "-", 23),
        ("UUßUAGAGCAAGAACACUGUUUU", "ß", 3),
    ],
)
def test_guide_rejects_a_letter_that_is_not_a_u_c_g_a_and_names_it(text, letter, position):
    pattern = f"{re.escape(repr(letter))} at position {position}.*expected.*A, C, G, or U"
    with pytest.raises(InputError, match=pattern):
        Guide(text)


@pytest.mark.parametrize("seed", list(Seed))
def test_canonical_seed_needs_its_minimum_guide_length(seed):
    minimum = MIN_GUIDE_LENGTH[seed]
    guide = GUIDE[:minimum]
    assert Guide(guide).target(seed).sequence
    message = f"{seed.value} needs a guide of at least {minimum} nt, got {minimum - 1}"
    with pytest.raises(InputError, match=f"^{re.escape(message)}$"):
        Guide(guide[:-1]).target(seed)


def test_canonical_seed_needs_eight_nucleotides():
    with pytest.raises(InputError, match="at least 8"):
        Guide("UUAUAGA").target(Seed.MER7M8)


def test_eighteen_mer_message_names_the_seed_and_both_lengths():
    with pytest.raises(InputError, match=r"^18mer needs a guide of at least 19 nt, got 18$"):
        Guide("UUAUAGAGCAAGAACACU").target(Seed.MER18)


def test_custom_window_must_lie_inside_the_guide():
    with pytest.raises(InputError, match=r"stop 24 .* length 23"):
        Guide("UUAUAGAGCAAGAACACUGUUUU").target(CustomSeed("x", 2, 24))


@pytest.mark.parametrize("letter", list("MRWSYKVHDBNmrwsykvhdbn"))
def test_d019_guide_rejects_each_ambiguity_letter(letter):
    """D-019: R accepts an IUPAC ambiguity letter in a guide; the port raises InputError."""
    pattern = f"{re.escape(repr(letter))} at position 3.*expected A, C, G, or U"
    with pytest.raises(InputError, match=pattern):
        Guide(f"UU{letter}UAGAGCAAGAACACUGUUUU")


@pytest.mark.parametrize("start", [0, -1])
def test_custom_window_start_is_one_based(start):
    with pytest.raises(InputError, match=rf"start {start} .*1"):
        Guide(GUIDE).target(CustomSeed("x", start, 8))


@pytest.mark.parametrize(("start", "stop"), [(8, 2), (24, 23)])
def test_d020_custom_window_start_must_not_pass_stop(start, stop):
    """D-020: R returns an empty target for start after stop; the port raises InputError."""
    with pytest.raises(InputError, match=rf"start {start} .*stop {stop}"):
        Guide(GUIDE).target(CustomSeed("x", start, stop))


def test_custom_window_may_hold_one_nucleotide_and_may_span_the_guide():
    guide = Guide(GUIDE)
    assert guide.target(CustomSeed("one", 1, 1)).sequence == "A"
    assert guide.target(CustomSeed("all", 1, 23)).seed_rna == GUIDE


def test_wobble_leaves_the_fixed_a_of_mer8_and_mer7a1():
    guide = Guide("UUUUUUUUUUUUUUUUUUUUUUU")
    assert guide.target(Seed.MER8, wobble=True).sequence == "RRRRRRRA"
    assert guide.target(Seed.MER7A1, wobble=True).sequence == "RRRRRRA"


def test_d018_lowercase_guide_gets_the_wobble_target_of_the_uppercase_guide():
    """D-018: R ignores the wobble for a lowercase guide; the port applies it."""
    lower = Guide("uuauagagcaagaacacuguuuu").target(Seed.MER7M8, wobble=True)
    assert lower.sequence == "CTCTRTR"
    assert lower == Guide(GUIDE).target(Seed.MER7M8, wobble=True)


@pytest.mark.parametrize("seed", ["mer7m8", "Mer7m8"])
def test_target_rejects_a_seed_name_as_text(seed):
    message = f"seed {seed!r} has type str; expected a Seed or a CustomSeed"
    with pytest.raises(InputError, match=re.escape(message)):
        Guide(GUIDE).target(seed)


def test_target_rejects_a_wobble_that_is_not_a_bool():
    with pytest.raises(InputError, match=re.escape("wobble 'no' has type str; expected a bool")):
        Guide(GUIDE).target(Seed.MER7M8, wobble="no")


@pytest.mark.parametrize(
    ("start", "stop", "message"),
    [
        (2.5, 8, "start 2.5 has type float; expected an integer"),
        (True, 8, "start True has type bool; expected an integer"),
        (2, "8", "stop '8' has type str; expected an integer"),
    ],
)
def test_custom_seed_rejects_a_window_position_that_is_not_an_integer(start, stop, message):
    with pytest.raises(InputError, match=re.escape(message)):
        CustomSeed("x", start, stop)


def test_seed_window_gives_g1_to_the_a_of_mer8_and_mer7a1():
    assert seed_window(Seed.MER8, 23) == (1, 8)
    assert seed_window(Seed.MER7A1, 23) == (1, 7)


@pytest.mark.parametrize(
    ("seed", "length", "window"),
    [
        (Seed.MER7M8, 23, (2, 8)),
        (Seed.MER6, 23, (2, 7)),
        (Seed.FULL, 23, (2, 23)),
        (Seed.FULL, 30, (2, 30)),
        (Seed.MER18, 23, (2, 19)),
        (Seed.MER15, 23, (2, 16)),
        (CustomSeed("custom", 3, 12), 23, (3, 12)),
    ],
)
def test_seed_window_gives_the_guide_positions_of_the_target(seed, length, window):
    assert seed_window(seed, length) == window


def test_wobble_mode_both_adds_guide_g_to_target_y():
    # Guide g2..g8 of "AUGACUAG" is "UGACUAG" -> rc is "CTAGTCA"
    # GUIDE_U: g2=U(t7=R), g6=U(t3=R) -> "CTRGTCR"
    # BOTH: g2=U(t7=R), g3=G(t6=Y), g6=U(t3=R), g8=G(t1=Y) -> "YTRGTYR"
    guide = Guide("AUGACUAG")
    assert guide.target(Seed.MER7M8, wobble=True).sequence == "CTRGTCR"
    both = guide.target(Seed.MER7M8, wobble=True, wobble_mode=WobbleMode.BOTH)
    assert both.sequence == "YTRGTYR"
    assert both.seed_rna == "YRACYAR"
    assert guide.target(Seed.MER8, wobble=True, wobble_mode=WobbleMode.BOTH).sequence == "YTRGTYRA"
    plain = guide.target(Seed.MER7M8, wobble=False, wobble_mode=WobbleMode.BOTH)
    assert plain.sequence == "CTAGTCA"


def test_target_rejects_invalid_wobble_mode():
    expected = (
        "wobble_mode 'both' is not valid; expected one of WobbleMode.GUIDE_U, WobbleMode.BOTH"
    )
    with pytest.raises(InputError, match=f"^{re.escape(expected)}$"):
        Guide(GUIDE).target(Seed.MER7M8, wobble=True, wobble_mode="both")


def test_seed_thermodynamics_matches_freier1986_and_xia1998():
    # Ttr D1 g2..g8 = "UAUAGAG" -> steps UA, AU, UA, AG, GA, AG
    # Freier 1986: dH = -8.1 - 5.7 - 8.1 - 7.6 - 13.3 - 7.6 = -50.4 kcal/mol
    #              dS = -10.8 - 22.6 - 15.5 - 22.6 - 19.2 - 35.5 - 19.2 = -145.4 cal/(mol*K)
    guide = Guide(GUIDE)
    freier = seed_thermodynamics(guide)
    assert isinstance(freier, SeedThermodynamics)
    assert freier.model is ThermodynamicModel.FREIER1986
    assert math.isclose(freier.delta_h, -50.4, rel_tol=1e-12)
    assert math.isclose(freier.delta_s, -145.4, rel_tol=1e-12)
    assert math.isclose(freier.delta_g, -50.4 - 310.15 * (-145.4) / 1000.0, rel_tol=1e-12)
    expected_tm = (
        (-50400.0) / (-145.4 + 1.987 * math.log(1e-7 / 4.0)) - 273.15 + 16.6 * math.log10(0.1)
    )
    assert math.isclose(freier.tm_celsius, expected_tm, rel_tol=1e-12)
    # MER8 pairs g2..g8 (t1A binds AGO2 pocket), so MER8 equals MER7M8.
    assert seed_thermodynamics(guide, Seed.MER8) == freier
    assert seed_thermodynamics(guide, Seed.MER7A1) == seed_thermodynamics(guide, Seed.MER6)

    # Xia 1998 on "UAUAGAG" (one terminal U at start, G at end -> 1 terminal AU penalty)
    # dH = 3.61 + 3.72 - 7.69 - 9.38 - 7.69 - 10.48 - 12.44 - 10.48 = -50.83
    # dS = -1.5 + 10.5 - 20.5 - 26.7 - 20.5 - 27.1 - 32.5 - 27.1 = -145.4
    xia = seed_thermodynamics(guide, model=ThermodynamicModel.XIA1998)
    assert xia.model is ThermodynamicModel.XIA1998
    assert math.isclose(xia.delta_h, -50.83, rel_tol=1e-12)
    assert math.isclose(xia.delta_s, -145.4, rel_tol=1e-12)
    # Both terminals GC -> 0 terminal AU penalties; both terminals AU -> 2 terminal AU penalties
    gc_guide = Guide("ACGCGCGC")
    xia_gc = seed_thermodynamics(gc_guide, model=ThermodynamicModel.XIA1998)
    assert xia_gc.tm_celsius > 21.5
    au_guide = Guide("AAUAUAUA")
    xia_au = seed_thermodynamics(au_guide, model=ThermodynamicModel.XIA1998)
    assert xia_au.tm_celsius < freier.tm_celsius
    # CustomSeed window works too
    custom = seed_thermodynamics(guide, CustomSeed("g2_g8", 2, 8))
    assert custom == freier
    # Full canonical seed (last=None) uses g2..end
    full_thermo = seed_thermodynamics(guide, Seed.FULL)
    assert full_thermo.tm_celsius > freier.tm_celsius
    assert (
        seedmatch.WobbleMode,
        seedmatch.ThermodynamicModel,
        seedmatch.SeedThermodynamics,
        seedmatch.seed_thermodynamics,
    ) == (WobbleMode, ThermodynamicModel, SeedThermodynamics, seed_thermodynamics)


def test_seed_thermodynamics_rejects_invalid_inputs():
    guide = Guide(GUIDE)
    with pytest.raises(InputError, match="guide has type str; expected a Guide"):
        seed_thermodynamics(GUIDE)
    with pytest.raises(InputError, match="seed 'mer7m8' has type str"):
        seed_thermodynamics(guide, "mer7m8")
    with pytest.raises(InputError, match="needs a guide of at least 8 nt, got 7"):
        seed_thermodynamics(Guide("UUAUAGA"))
    with pytest.raises(InputError, match="has 1 base; expected at least 2 bases"):
        seed_thermodynamics(guide, CustomSeed("one", 2, 2))
    with pytest.raises(InputError, match=re.escape("ThermodynamicModel.FREIER1986")):
        seed_thermodynamics(guide, model="freier1986")
    for bad in (0.0, -1e-7, float("nan"), float("inf")):
        with pytest.raises(InputError, match="expected a finite positive number"):
            seed_thermodynamics(guide, strand_conc_m=bad)
        with pytest.raises(InputError, match="expected a finite positive number"):
            seed_thermodynamics(guide, sodium_m=bad)
    with pytest.raises(InputError, match="non-negative entropy denominator"):
        seed_thermodynamics(guide, strand_conc_m=1e100)
