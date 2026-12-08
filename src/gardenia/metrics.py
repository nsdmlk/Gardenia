"""Metrics retain missing events as None, with an explicit explanation."""

from dataclasses import asdict
import math

from gardenia.solvers import SolveResult


def result_metrics(result: SolveResult) -> dict:
    return {
        "status": result.status,
        "stop_s": result.stop_s,
        "nfev": result.nfev,
        "message": result.message,
        "settings": asdict(result.settings),
    }


def pair_metrics(a: SolveResult, b: SolveResult, reference: float | None = None) -> dict:
    ratio = None
    error = None
    reason = None
    if a.status != "event_reached" or b.status != "event_reached":
        reason = f"Both events are required: A={a.status}, B={b.status}"
    elif b.stop_s is None or b.stop_s <= 0:
        reason = "B event time must be positive"
    else:
        ratio = a.stop_s / b.stop_s
        if not math.isfinite(ratio):
            ratio = None
            reason = "The event-time ratio is not finite"
    if reference is not None and not math.isfinite(reference):
        reference = None
    if ratio is not None and reference is not None and reference != 0:
        error = abs(ratio - reference) / abs(reference)
        if not math.isfinite(error):
            error = None
    return {
        "ratio_A_over_B": ratio,
        "ratio_reference": reference,
        "relative_error": error,
        "ratio_unavailable_reason": reason,
    }
