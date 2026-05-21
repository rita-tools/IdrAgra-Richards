# modflow.py

from __future__ import annotations

from collections.abc import Callable, Sequence
from pathlib import Path

import numpy as np
from pymf6.mf6 import MF6

from mf6_builder import build_simple_mf6_model
from mf6_params_reader import load_modflow_params

LogFn = Callable[..., None]
DEBUG_LOG_CELL = 1


def _heads_to_wtable_z(heads_1d: np.ndarray, top: float) -> np.ndarray:
    """
    Convert head elevation (m) to water-table depth below surface (m).
    The returned value is 0 at/above surface and positive below surface.
    """
    heads_1d = np.asarray(heads_1d, dtype=float)
    return np.maximum(top - heads_1d, 0.0)


class ModflowCoupler:
    """
    In-process IdrAgra/MODFLOW daily coupling.

    IdrAgra calls advance_one_day() after producing a full-domain percolation
    array. MODFLOW consumes that recharge for the same day and returns the
    water table depth to be used by IdrAgra on the next day.
    """

    def __init__(
        self,
        tot_cells: int,
        total_days: int,
        *,
        logi: LogFn,
        logw: LogFn,
        loge: LogFn,
    ) -> None:
        self.tot_cells = int(tot_cells)
        self.total_days = int(total_days)
        self.logi = logi
        self.logw = logw
        self.loge = loge
        self.params = load_modflow_params()

        self.model_ws = build_simple_mf6_model(
            self.tot_cells,
            self.total_days,
            logi=logi,
            logw=logw,
        )
        self.logi(f"Built MF6 model in {self.model_ws}")

        self.mf6, self.gwf, self._loop = self._init_mf6(self.model_ws)
        self._rch_bc = None
        self._current_day = -1
        self._last_wtable_z: np.ndarray | None = None

    def initial_wtable_z(self) -> list[float]:
        try:
            heads_1d = np.asarray(self.gwf.X, dtype=float).ravel()
            if heads_1d.size == self.tot_cells:
                wtable_z = _heads_to_wtable_z(heads_1d, self.params.top_elev)
                self._last_wtable_z = wtable_z.copy()
                return [float(x) for x in wtable_z]
        except Exception as exc:
            self.logw(f"Could not read initial MODFLOW heads directly; using strt_head fallback: {exc}")

        fallback = max(self.params.top_elev - self.params.strt_head, 0.0)
        wtable_z = np.full(self.tot_cells, fallback, dtype=float)
        self._last_wtable_z = wtable_z.copy()
        return [float(x) for x in wtable_z]

    def advance_one_day(self, day: int, recharge_mm: Sequence[float]) -> list[float]:
        recharge = np.asarray(recharge_mm, dtype=float).ravel()
        if recharge.size != self.tot_cells:
            raise RuntimeError(
                f"MODFLOW recharge has {recharge.size} cells, expected {self.tot_cells}"
            )

        for step in self._loop:
            state_name = getattr(step.state, "name", str(step.state))

            if state_name == "stress_period_start":
                self._current_day += 1
                if self._current_day != day:
                    raise RuntimeError(
                        f"MODFLOW day mismatch: expected day {day}, "
                        f"reached stress period {self._current_day}"
                    )
                self._ensure_recharge_bc()
                self._update_recharge(day, recharge)

            elif state_name == "timestep_end" and self._current_day == day:
                heads_1d = np.asarray(self.gwf.X, dtype=float).ravel()
                if heads_1d.size != self.tot_cells:
                    raise RuntimeError(
                        f"MODFLOW returned {heads_1d.size} heads, expected {self.tot_cells}"
                    )
                wtable_z = _heads_to_wtable_z(heads_1d, self.params.top_elev)
                self._log_wtable_update(wtable_z)
                self._last_wtable_z = wtable_z.copy()
                return [float(x) for x in wtable_z]

        raise RuntimeError(f"MODFLOW model loop ended before completing day {day}")

    def close(self) -> None:
        finalize = getattr(self.mf6, "finalize", None)
        if callable(finalize):
            try:
                finalize()
            except Exception as exc:
                self.logw(f"MODFLOW finalize reported a non-fatal issue: {exc}")
            return

        close = getattr(self.mf6, "close", None)
        if callable(close):
            try:
                close()
            except Exception as exc:
                self.logw(f"MODFLOW close reported a non-fatal issue: {exc}")

    def _init_mf6(self, sim_path: Path):
        self.logi(f"MODFLOW(pymf6): loading MF6 sim from {sim_path}")
        mf6 = MF6(sim_path=str(sim_path), advance_first_step=False)

        flow_models = mf6.models["gwf6"]
        if len(flow_models) != 1:
            raise RuntimeError(f"Expected 1 GWF model, found {list(flow_models.keys())}")

        modelname = next(iter(flow_models.keys()))
        gwf = flow_models[modelname]
        self.logi(f"MODFLOW(pymf6): attached to GWF model {modelname}")
        return mf6, gwf, mf6.model_loop()

    def _ensure_recharge_bc(self) -> None:
        if self._rch_bc is not None:
            return

        try:
            self._rch_bc = self.gwf.packages.rch_0.as_mutable_bc()
            self.logi("MODFLOW(pymf6): acquired mutable RCH boundary condition")
        except Exception as exc:
            raise RuntimeError(
                "MODFLOW(pymf6): could not get mutable RCH boundary condition; "
                "inspect gwf.packages and adjust the package name."
            ) from exc

    def _update_recharge(self, day: int, recharge_mm: np.ndarray) -> None:
        if self._rch_bc is None:
            raise RuntimeError("MODFLOW recharge boundary condition was not initialized")

        recharge_m_per_day = recharge_mm / 1000.0
        n_nodes = len(self._rch_bc.recharge)
        if n_nodes != recharge_m_per_day.size:
            raise RuntimeError(
                f"Recharge BC has {n_nodes} nodes, IdrAgra has "
                f"{recharge_m_per_day.size} cells; mapping needed."
            )

        self._rch_bc.recharge = recharge_m_per_day
        self._log_recharge(recharge_m_per_day)

    def _debug_log_index(self, values: np.ndarray) -> int:
        return min(max(DEBUG_LOG_CELL - 1, 0), values.size - 1)

    def _log_recharge(self, recharge_m_per_day: np.ndarray) -> None:
        if not self.params.debug_print_exchange:
            return

        idx = self._debug_log_index(recharge_m_per_day)
        self.logi(
            f"Modflow received recharge for {recharge_m_per_day[idx] * 1000:.6g} mm/day",
            cell=idx + 1,
        )

    def _log_wtable_update(self, wtable_z: np.ndarray) -> None:
        if not self.params.debug_print_exchange:
            return

        idx = self._debug_log_index(wtable_z)
        old = self._last_wtable_z[idx] if self._last_wtable_z is not None else float("nan")
        new = wtable_z[idx]
        self.logi(
            f"Modflow updated wtable depth from {old:.6g} m to {new:.6g} m",
            cell=idx + 1,
        )
