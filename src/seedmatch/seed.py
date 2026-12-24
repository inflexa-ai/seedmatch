"""The guide strand, its seeds, and the target sequences that a search looks for."""

import math
import re
from dataclasses import dataclass
from enum import StrEnum
from typing import Final, NoReturn, assert_never

from seedmatch._checks import as_flag, as_limit, as_member, as_number, check_type, shown
from seedmatch.errors import InputError
from seedmatch.sequence import reverse_complement

_NOT_RNA_LETTER: Final = re.compile(r"[^ACGUacgu]")
_MIN_GUIDE_LENGTH: Final = 8
_CANONICAL_START: Final = 2
_MIN_THERMO_LENGTH: Final = 2
_BOTH_WOBBLE_TABLE: Final = str.maketrans({"U": "Y", "G": "R"})
_GAS_CONSTANT: Final = 1.987
_BODY_TEMP_K: Final = 310.15
_CELSIUS_OFFSET: Final = 273.15
_SALT_SLOPE: Final = 16.6

# Freier et al. (1986), PNAS 83:9373-9377 — RNA/RNA Watson-Crick stacking parameters
# (Delta H in kcal/mol, Delta S in cal/(mol*K)), used in Ui-Tei et al. (2008), NAR 36:7100-7109.
_FREIER1986_INIT_H: Final = 0.0
_FREIER1986_INIT_S: Final = -10.8
_FREIER1986_NN: Final[dict[str, tuple[float, float]]] = {
    "AA": (-6.6, -18.4),
    "UU": (-6.6, -18.4),
    "AU": (-5.7, -15.5),
    "UA": (-8.1, -22.6),
    "CA": (-10.5, -27.8),
    "UG": (-10.5, -27.8),
    "CU": (-7.6, -19.2),
    "AG": (-7.6, -19.2),
    "GA": (-13.3, -35.5),
    "UC": (-13.3, -35.5),
    "GU": (-10.2, -26.2),
    "AC": (-10.2, -26.2),
    "CG": (-8.0, -19.4),
    "GC": (-14.2, -34.9),
    "GG": (-12.2, -29.7),
    "CC": (-12.2, -29.7),
}

# Xia et al. (1998), Biochemistry 37:14719-14735 — expanded RNA/RNA Watson-Crick nearest-neighbor
# model (Turner 1999/2004) with helix initiation and terminal AU penalties.
_XIA1998_INIT_H: Final = 3.61
_XIA1998_INIT_S: Final = -1.5
_XIA1998_TERM_AU_H: Final = 3.72
_XIA1998_TERM_AU_S: Final = 10.5
_XIA1998_NN: Final[dict[str, tuple[float, float]]] = {
    "AA": (-6.82, -19.0),
    "UU": (-6.82, -19.0),
    "AU": (-9.38, -26.7),
    "UA": (-7.69, -20.5),
    "CA": (-10.44, -26.9),
    "UG": (-10.44, -26.9),
    "CU": (-10.48, -27.1),
    "AG": (-10.48, -27.1),
    "GA": (-12.44, -32.5),
    "UC": (-12.44, -32.5),
    "GU": (-11.40, -29.5),
    "AC": (-11.40, -29.5),
    "CG": (-10.64, -26.7),
    "GC": (-14.88, -36.9),
    "GG": (-13.39, -32.7),
    "CC": (-13.39, -32.7),
}


class WobbleMode(StrEnum):
    """Which G:U wobble base pairs a wobble target allows.

    `GUIDE_U` matches SeedMatchR: only guide `U` pairs with target `A` or `G` (target IUPAC `R`).
    `BOTH` allows bidirectional G:U wobble pairing: guide `U` pairs with target `A` or `G` (`R`)
    and guide `G` pairs with target `C` or `T` (`Y`).
    """

    GUIDE_U = "guide_u"
    BOTH = "both"


class ThermodynamicModel(StrEnum):
    """Nearest-neighbor parameter set for `seed_thermodynamics`.

    `FREIER1986` uses Freier et al. (1986) as in Ui-Tei et al. (2008) (where the 7-mer seed
    melting temperature threshold is 21.5 degrees Celsius at 100 nM strand concentration and
    100 mM Na+). `XIA1998` uses the expanded Watson-Crick model of Xia et al. (1998) with
    explicit initiation and terminal AU penalties.
    """

    FREIER1986 = "freier1986"
    XIA1998 = "xia1998"


@dataclass(frozen=True)
class SeedThermodynamics:
    """Nearest-neighbor thermodynamic stability of an RNA/RNA seed duplex.

    `tm_celsius` is the melting temperature in degrees Celsius at the requested strand and sodium
    concentrations. `delta_g` (kcal/mol at 37 degrees Celsius, 1 M NaCl), `delta_h` (kcal/mol),
    and `delta_s` (cal/(mol*K)) are the standard-state duplex formation parameters under `model`.
    """

    tm_celsius: float
    delta_g: float
    delta_h: float
    delta_s: float
    model: ThermodynamicModel


class Seed(StrEnum):
    """A canonical seed. The value is the seed name in SeedMatchR."""

    MER7M8 = "mer7m8"
    MER8 = "mer8"
    MER6 = "mer6"
    MER7A1 = "mer7A1"
    FULL = "Full"
    MER18 = "18mer"
    MER15 = "15mer"

    @classmethod
    def _missing_(cls, value: object) -> NoReturn:
        """Raise `InputError` for a value that is not a seed name."""
        names = ", ".join(seed.value for seed in cls)
        message = (
            f"seed {shown(value)} is not the name of a canonical seed; expected one of {names}"
        )
        raise InputError(message)


_SEED_NAMES: Final = tuple(seed.value for seed in Seed)


@dataclass(frozen=True)
class CustomSeed:
    """A window of the guide from `start` to `stop`, 1-based and inclusive.

    The name of a canonical seed raises `InputError` (`D-072`). The comparison uses the case, as
    in R.
    """

    name: str
    start: int
    stop: int

    def __post_init__(self) -> None:
        """Reject a canonical name, and store `start` and `stop` as plain ints."""
        if self.name in _SEED_NAMES:
            message = (
                f"custom seed name {self.name!r} is the name of a canonical seed; "
                f"expected another name, or Seed.{Seed(self.name).name}"
            )
            raise InputError(message)
        # The dataclass is frozen, so the constructor is the one writer of the normalized values.
        object.__setattr__(self, "start", as_limit("start", self.start))
        object.__setattr__(self, "stop", as_limit("stop", self.stop))


SeedSpec = Seed | CustomSeed


@dataclass(frozen=True)
class Target:
    """The pattern that a search looks for.

    `sequence` is DNA. `seed_rna` is the reverse complement of `sequence` as RNA. Thus it holds the
    U of the A suffix of `mer8` and `mer7A1`, and a Y for each wobble position.
    """

    name: str
    sequence: str
    seed_rna: str


def _canonical_window(seed: Seed) -> tuple[int | None, str]:
    """Return the last guide position of the window (`None`: the guide end) and the suffix."""
    match seed:
        case Seed.FULL:
            stop, suffix = None, ""
        case Seed.MER18:
            stop, suffix = 19, ""
        case Seed.MER15:
            stop, suffix = 16, ""
        case Seed.MER7M8:
            stop, suffix = 8, ""
        case Seed.MER6:
            stop, suffix = 7, ""
        case Seed.MER8:
            stop, suffix = 8, "A"
        case Seed.MER7A1:
            stop, suffix = 7, "A"
        case _:
            assert_never(seed)
    return stop, suffix


def seed_window(seed: SeedSpec, guide_length: int) -> tuple[int, int]:
    """Return the first and the last guide position, 1-based, that the target of `seed` pairs with.

    The `A` at the end of the target of `Seed.MER8` and `Seed.MER7A1` pairs with g1. The function
    does not check that the seed fits the guide: `Guide.target` does.
    """
    if isinstance(seed, CustomSeed):
        return seed.start, seed.stop
    last, suffix = _canonical_window(seed)
    return (1 if suffix else _CANONICAL_START), (guide_length if last is None else last)


def _check_custom_window(seed: CustomSeed, length: int) -> None:
    prefix = f"custom seed {seed.name!r}"
    if seed.start < 1:
        message = (
            f"{prefix}: start {seed.start} is less than 1; expected a position from 1 to {length}"
        )
        raise InputError(message)
    if seed.stop > length:
        message = (
            f"{prefix}: stop {seed.stop} is beyond the guide length {length}; "
            f"expected a position from {seed.start} to {length}"
        )
        raise InputError(message)
    if seed.start > seed.stop:
        message = f"{prefix}: start {seed.start} is after stop {seed.stop}; expected start <= stop"
        raise InputError(message)


@dataclass(frozen=True)
class Guide:
    """The guide strand as RNA, 5' to 3'. The letters are A, C, G, and U, in either case."""

    sequence: str

    def __post_init__(self) -> None:
        """Reject a letter that is not A, C, G, or U, and store the guide in uppercase."""
        bad = _NOT_RNA_LETTER.search(self.sequence)
        if bad is not None:
            letter, position = bad.group(), bad.start() + 1
            hint = "use 'U', not 'T', for uracil; " if letter in "Tt" else ""
            message = (
                f"invalid guide letter {letter!r} at position {position}; {hint}"
                "expected A, C, G, or U in either case"
            )
            raise InputError(message)
        # The dataclass is frozen, so this is the one write of the field, before any reader sees the
        # instance. The check above leaves ASCII letters only, so upper() keeps their positions.
        object.__setattr__(self, "sequence", self.sequence.upper())

    def target(
        self,
        seed: SeedSpec,
        *,
        wobble: bool = False,
        wobble_mode: WobbleMode = WobbleMode.GUIDE_U,
    ) -> Target:
        """Return the DNA pattern that finds the window of the guide that `seed` names.

        With `wobble=True` and `wobble_mode=WobbleMode.GUIDE_U` (the default, matching SeedMatchR),
        each `U` of the guide becomes `Y` before the window is cut, so the target has `R` (`A`/`G`)
        at each guide-U position. With `wobble_mode=WobbleMode.BOTH`, each guide `G` also becomes
        `R`, giving target `Y` (`C`/`T`) for bidirectional G:U wobble pairing. In either mode,
        only a search with `fixed_pattern=False` matches the IUPAC ambiguity codes.
        """
        if not isinstance(seed, Seed | CustomSeed):
            message = (
                f"seed {shown(seed)} has type {type(seed).__name__}; "
                "expected a Seed or a CustomSeed"
            )
            raise InputError(message)
        wobble = as_flag("wobble", wobble)
        mode = as_member("wobble_mode", wobble_mode, WobbleMode)
        length = len(self.sequence)
        if isinstance(seed, CustomSeed):
            _check_custom_window(seed, length)
            name, start, stop, suffix = seed.name, seed.start, seed.stop, ""
        else:
            last, suffix = _canonical_window(seed)
            minimum = _MIN_GUIDE_LENGTH if last is None else max(_MIN_GUIDE_LENGTH, last)
            if length < minimum:
                message = f"{seed.value} needs a guide of at least {minimum} nt, got {length}"
                raise InputError(message)
            name, start, stop = seed.value, _CANONICAL_START, length if last is None else last
        if not wobble:
            guide = self.sequence
        elif mode is WobbleMode.GUIDE_U:
            guide = self.sequence.replace("U", "Y")
        else:
            guide = self.sequence.translate(_BOTH_WOBBLE_TABLE)
        window = guide[start - 1 : stop].replace("U", "T")
        sequence = reverse_complement(window) + suffix
        return Target(name, sequence, reverse_complement(sequence).replace("T", "U"))


def _positive_finite(name: str, value: float) -> float:
    number = as_number(name, value)
    if not math.isfinite(number) or number <= 0.0:
        message = f"{name} {shown(value)} is not valid; expected a finite positive number"
        raise InputError(message)
    return number


def _paired_guide_window(guide: Guide, seed: SeedSpec) -> str:
    """Return the Watson-Crick paired RNA slice of `guide` for `seed`."""
    if not isinstance(seed, Seed | CustomSeed):
        message = (
            f"seed {shown(seed)} has type {type(seed).__name__}; expected a Seed or a CustomSeed"
        )
        raise InputError(message)
    length = len(guide.sequence)
    if isinstance(seed, CustomSeed):
        _check_custom_window(seed, length)
        return guide.sequence[seed.start - 1 : seed.stop]
    last, _suffix = _canonical_window(seed)
    minimum = _MIN_GUIDE_LENGTH if last is None else max(_MIN_GUIDE_LENGTH, last)
    if length < minimum:
        message = f"{seed.value} needs a guide of at least {minimum} nt, got {length}"
        raise InputError(message)
    return guide.sequence[_CANONICAL_START - 1 : length if last is None else last]


def seed_thermodynamics(
    guide: Guide,
    seed: SeedSpec = Seed.MER7M8,
    *,
    model: ThermodynamicModel = ThermodynamicModel.FREIER1986,
    strand_conc_m: float = 1e-7,
    sodium_m: float = 0.1,
) -> SeedThermodynamics:
    """Return nearest-neighbor RNA/RNA duplex thermodynamics for the seed window of `guide`.

    Computes standard enthalpy (`delta_h`, kcal/mol), entropy (`delta_s`, cal/(mol*K)), 37 C
    Gibbs free energy (`delta_g`, kcal/mol at 1 M NaCl), and salt-corrected melting temperature
    (`tm_celsius`, C) via the nearest-neighbor model of Ui-Tei et al. (2008) (`FREIER1986`,
    default, matching Freier et al., 1986 at `strand_conc_m=1e-7` M and `sodium_m=0.1` M where
    `tm_celsius <= 21.5` C denotes low seed off-target propensity) or Xia et al. (1998)
    (`XIA1998`).

    For `Seed.MER8` and `Seed.MER7A1`, the target t1A nucleotide docks in the AGO2 t1 pocket
    rather than Watson-Crick pairing with g1, so stacking sums over the paired guide window
    (g2-g8 and g2-g7, respectively). A window shorter than 2 nucleotides raises `InputError`.
    """
    check_type("guide", guide, Guide)
    chosen = as_member("model", model, ThermodynamicModel)
    conc = _positive_finite("strand_conc_m", strand_conc_m)
    salt = _positive_finite("sodium_m", sodium_m)
    window = _paired_guide_window(guide, seed)
    if len(window) < _MIN_THERMO_LENGTH:
        message = (
            f"seed window {window!r} has {len(window)} base; "
            f"expected at least {_MIN_THERMO_LENGTH} bases for nearest-neighbor thermodynamics"
        )
        raise InputError(message)

    if chosen is ThermodynamicModel.FREIER1986:
        table = _FREIER1986_NN
        delta_h = _FREIER1986_INIT_H
        delta_s = _FREIER1986_INIT_S
    else:
        table = _XIA1998_NN
        delta_h = _XIA1998_INIT_H
        delta_s = _XIA1998_INIT_S
        for terminal in (window[0], window[-1]):
            if terminal in {"A", "U"}:
                delta_h += _XIA1998_TERM_AU_H
                delta_s += _XIA1998_TERM_AU_S

    for index in range(len(window) - 1):
        step_h, step_s = table[window[index : index + 2]]
        delta_h += step_h
        delta_s += step_s

    denom = delta_s + _GAS_CONSTANT * math.log(conc / 4.0)
    if denom >= 0.0:
        message = (
            f"strand_conc_m {shown(strand_conc_m)} yields non-negative entropy denominator "
            f"{denom:.4g}; expected a lower concentration for duplex melting"
        )
        raise InputError(message)

    delta_g = delta_h - (_BODY_TEMP_K * delta_s) / 1000.0
    tm_celsius = (
        (1000.0 * delta_h) / denom - _CELSIUS_OFFSET + _SALT_SLOPE * math.log10(salt)
    )
    return SeedThermodynamics(
        tm_celsius=float(tm_celsius),
        delta_g=float(delta_g),
        delta_h=float(delta_h),
        delta_s=float(delta_s),
        model=chosen,
    )
