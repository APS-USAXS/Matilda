"""One sample on several instruments: USAXS + SAXS + WAXS from the same model.

For a blank, :func:`~matilda.simulate.instrument_blank.companion_blanks`
finds the same blank on the other instruments (reference blanks with the same
suffix, or the same file name in the sibling ``_saxs`` / ``_waxs`` / ``_usaxs``
folders). :func:`combined_predictions` then predicts the sample on each, with
the same thickness, transmission and composition. Each prediction says over
which Q range that instrument will see the sample, so together they show the
coverage of the whole Q range (plans/scattering_simulator.md M5).

Core module: no Qt.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from typing import Any

from .forward import Prediction, PreparedModel, predict, prepare
from .instrument_blank import (
    InstrumentBlank,
    companion_blanks,
    instrument_of,
    load_instrument_blank,
)
from .model_curve import ModelCurve

#: Display order of the instruments.
INSTRUMENT_ORDER = ("usaxs", "saxs", "waxs")


@dataclass
class InstrumentResult:
    """The prediction on one instrument, or why there is none."""

    instrument: str                     # usaxs, saxs or waxs
    source: str                         # reference id or blank file
    prediction: Prediction | None = None
    error: str | None = None

    def summary(self) -> dict[str, Any]:
        """Short JSON-safe result (no curves): Q range, ratio per decade, dose, warnings."""
        out: dict[str, Any] = {"instrument": self.instrument, "blank": self.source}
        if self.prediction is None:
            out["error"] = self.error
            return out
        full = self.prediction.summary(n_points=10)
        out.update({k: full[k] for k in ("q_range", "ratio_by_decade", "dose", "warnings")})
        out["transmission"] = full["sample"]["transmission"]
        return out


def combined_predictions(
        blank: InstrumentBlank, model: ModelCurve, thickness_mm: float, *,
        model_density: float | None = None,
        loader: Callable[[str], InstrumentBlank] = load_instrument_blank,
        preparer: Callable[[InstrumentBlank, ModelCurve], PreparedModel] | None = None,
        primary: Prediction | None = None,
        **predict_kwargs) -> list[InstrumentResult]:
    """Predict the sample on the blank's instrument and on each companion.

    Args:
        blank: The selected blank.
        model: The model (a pinhole curve: SAXS/WAXS cannot use a smeared one).
        thickness_mm: Sample thickness.
        model_density: For a model in cm²/g.
        loader: Loads a companion by source (the GUI passes a caching one).
        preparer: ``prepare(blank, model)`` replacement (the GUI caches it).
        primary: The prediction already made on *blank*, reused when given.
        **predict_kwargs: ``transmission``, ``formula``, ``density`` as for
            :func:`~matilda.simulate.forward.predict`. ``exposure_s`` and
            ``flat_background`` apply to the selected instrument only;
            companions use their own blank's.

    Returns:
        One :class:`InstrumentResult` per instrument found, USAXS, SAXS, WAXS
        order. A failing companion carries its ``error`` and stops nothing.
    """
    def _prepare(b: InstrumentBlank) -> PreparedModel:
        if preparer is not None:
            return preparer(b, model)
        return prepare(b, model, model_density=model_density)

    own = instrument_of(blank.technique)
    results = {}
    try:
        pred = primary or predict(_prepare(blank), thickness_mm, **predict_kwargs)
        results[own] = InstrumentResult(own, blank.source, pred)
    except Exception as exc:                # noqa: BLE001 - reported, never raised
        results[own] = InstrumentResult(own, blank.source, error=str(exc))
    per_instrument = ("exposure_s", "flat_background")
    companion_kwargs = {k: v for k, v in predict_kwargs.items() if k not in per_instrument}
    for name, source in companion_blanks(blank).items():
        try:
            other = loader(source)
            pred = predict(_prepare(other), thickness_mm, **companion_kwargs)
            results[name] = InstrumentResult(name, source, pred)
        except Exception as exc:            # noqa: BLE001 - reported, never raised
            results[name] = InstrumentResult(name, source, error=f"{type(exc).__name__}: {exc}")
    return [results[n] for n in INSTRUMENT_ORDER if n in results]
