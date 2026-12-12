"""Explicit scalar contracts. Public time is seconds; dynamics return dW/ds."""
from dataclasses import dataclass
from typing import Protocol
from gardenia.validation import finite_real, positive_real


@dataclass(frozen=True)
class TimeScale:
    tau_s: float
    kind: str
    source: str

    def __post_init__(self):
        object.__setattr__(self, 'tau_s', positive_real('tau_s', self.tau_s))
        if self.kind not in ('calibrated', 'synthetic', 'physical_assumption'):
            raise ValueError('Unknown time scale kind')
        if not isinstance(self.source, str) or not self.source.strip():
            raise ValueError('Time scale source is required')


@dataclass(frozen=True)
class State:
    t_s: float
    w_m: float


@dataclass(frozen=True)
class Observation:
    t_s: float
    w_obs_m: float


@dataclass(frozen=True)
class LegacyECCDAction:
    enabled: bool
    offset_m: float

    def __post_init__(self):
        if not isinstance(self.enabled, bool):
            raise ValueError('enabled must be bool')
        offset = finite_real('offset_m', self.offset_m)
        if not 0 <= offset <= .02:
            raise ValueError('offset_m must lie in [0, .02] m')
        object.__setattr__(self, 'offset_m', offset)


@dataclass(frozen=True)
class VelocityAction:
    v_m_per_s: float

    def __post_init__(self):
        object.__setattr__(self, 'v_m_per_s', finite_real('velocity', self.v_m_per_s))


class Dynamics(Protocol):
    def rhs_norm(self, s: float, w_m: float, applied) -> float: ...


class Actuator(Protocol):
    def apply(self, command, state: State): ...


class Observer(Protocol):
    def observe(self, state: State) -> Observation: ...


@dataclass(frozen=True)
class IdealActuator:
    def apply(self, command, state):
        return command


@dataclass(frozen=True)
class ExactObserver:
    def observe(self, state):
        return Observation(state.t_s, state.w_m)


@dataclass(frozen=True)
class StepResult:
    observation: Observation
    step_id: int
    t_start_s: float
    t_end_s: float
    requested_dt_s: float
    command: object
    applied: object
    status: str
    terminated: bool
    truncated: bool
    event_time_s: float | None
    nfev: int
    message: str
