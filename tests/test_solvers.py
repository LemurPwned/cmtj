import numpy as np
import pytest
from cmtj import *
from cmtj import constants
from cmtj.utils.procedures import ResistanceParameters
from typing import Tuple


@pytest.mark.parametrize(
    "arg", ["single_layer_mtj", "two_layer_mtj", "tri_layer_mtj"], indirect=True
)
def test_base_solver(arg: Tuple[Junction, ResistanceParameters]):
    junction, _ = arg
    junction.runSimulation(10e-9, 1e-12, 1e-12)
    junction.runSimulation(10e-9, 1e-12, 1e-12, solverMode=SolverMode.EulerHeun)
    junction.runSimulation(10e-9, 1e-12, 1e-12, solverMode=SolverMode.Heun)


@pytest.mark.parametrize(
    "arg", ["single_layer_mtj", "two_layer_mtj", "tri_layer_mtj"], indirect=True
)
def test_base_solver(arg: Tuple[Junction, ResistanceParameters]):
    junction, _ = arg
    junction.setLayerTemperatureDriver("all", ScalarDriver.getConstantDriver(300))
    junction.runSimulation(10e-9, 1e-12, 1e-12)
    junction.runSimulation(10e-9, 1e-12, 1e-12, solverMode=SolverMode.EulerHeun)
    junction.runSimulation(10e-9, 1e-12, 1e-12, solverMode=SolverMode.Heun)


def _precessing_junction(n_layers: int, H: float):
    demag = [CVector(0, 0, 0)] * 3
    layers = [
        Layer(f"L{i}", CVector(1, 0, 0), CVector(0, 0, 1), 1.0, 1e-9, 1e-16, demag, 0.0)
        for i in range(n_layers)
    ]
    junction = Junction(layers)
    junction.setLayerExternalFieldDriver("all", AxialDriver(0, 0, H))
    return junction


def test_dormand_prince_time_axis():
    """Logged time must match the precession phase of a free spin."""
    H = 100e3
    total_time = 1e-9
    junction = _precessing_junction(1, H)
    junction.runSimulation(total_time, 1e-13, 1e-12, solverMode=SolverMode.DormandPrince)
    log = junction.getLog()
    t = np.asarray(log["time"])
    phase = np.unwrap(np.arctan2(log["L0_my"], log["L0_mx"]))
    omega = np.abs(phase[-1] - phase[0]) / (t[-1] - t[0])
    expected = constants.PhysicalConstants.gyromagnetic_ratio() * H
    assert omega == pytest.approx(expected, rel=1e-3)
    assert t[-1] <= total_time * (1 + 1e-9)


def test_dormand_prince_multilayer():
    total_time = 2e-10
    junction = _precessing_junction(2, 100e3)
    junction.setIECDriver("L0", "L1", ScalarDriver.getConstantDriver(1e-3))
    junction.runSimulation(total_time, 1e-13, 1e-12, solverMode=SolverMode.DormandPrince)
    t = np.asarray(junction.getLog()["time"])
    assert np.all(np.diff(t) > 0)
    assert t[-1] == pytest.approx(total_time, rel=1e-6)


def test_dormand_prince_multilayer_rejection_rollback():
    """A layer rejecting steps must not let its neighbour run ahead of time.

    L1 has a tight tolerance and a pulsed field, so it rejects steps that the
    freely precessing L0 accepts. L0's phase must still follow the logged time.
    """
    H = 100e3
    demag = [CVector(0, 0, 0)] * 3
    free = Layer("L0", CVector(1, 0, 0), CVector(0, 0, 1), 1.0, 1e-9, 1e-16, demag, 0.0)
    pulsed = Layer("L1", CVector(1, 0, 0), CVector(0, 0, 1), 1.0, 1e-9, 1e-16, demag, 0.01)
    params = AdaptiveIntegrationParams()
    params.abs_tol = 1e-9
    params.rel_tol = 1e-9
    pulsed.setAdaptiveParams(params)
    junction = Junction([free, pulsed])
    junction.setLayerExternalFieldDriver("L0", AxialDriver(0, 0, H))
    junction.setLayerExternalFieldDriver(
        "L1",
        AxialDriver(NullDriver(), NullDriver(), ScalarDriver.getPulseDriver(0, 300e3, 2e-11, 0.5)),
    )
    junction.runSimulation(5e-10, 1e-13, 1e-12, solverMode=SolverMode.DormandPrince)
    log = junction.getLog()
    t = np.asarray(log["time"])
    phase = np.abs(np.unwrap(np.arctan2(log["L0_my"], log["L0_mx"])))
    omega = constants.PhysicalConstants.gyromagnetic_ratio() * H
    assert np.abs(phase - omega * t).max() < 0.05


def _af_bilayer(J: float = -1e-3):
    """Two in-plane layers with antiferromagnetic coupling, started non-collinear."""
    demag = [CVector(0, 0, 0), CVector(0, 0, 0), CVector(0, 0, 1.0)]
    layers = [
        Layer("L0", CVector(1, 0, 0.1), CVector(1, 0, 0), 1.0, 1e-9, 1e-14, demag, 0.01),
        Layer("L1", CVector(-1, 0.3, -0.1), CVector(1, 0, 0), 1.0, 1e-9, 1e-14, demag, 0.01),
    ]
    junction = Junction(layers)
    junction.setIECDriver("L0", "L1", ScalarDriver.getConstantDriver(J))
    return junction


def _final_mags(junction: Junction, dt: float, mode=SolverMode.RK4, total_time: float = 2e-10):
    # pad total_time so that int(total_time / dt) does not drop the last step
    junction.runSimulation(total_time * (1 + 1e-9), dt, total_time, solverMode=mode)
    return np.array([[getattr(junction.getLayerMagnetisation(lid), c) for c in "xyz"] for lid in ("L0", "L1")])


def test_multilayer_rk4_is_fourth_order():
    """Coupled layers must see each other at every RK stage, not frozen at t."""
    ref = _final_mags(_af_bilayer(), 2.5e-14)
    # independent check that the coupling is integrated at all: Heun evaluates
    # neighbours on its own path, and J changes the result at this level
    heun = _final_mags(_af_bilayer(), 1e-15, SolverMode.Heun)
    assert np.abs(ref - heun).max() < 1e-6
    assert np.abs(ref - _final_mags(_af_bilayer(0.0), 2.5e-14)).max() > 1e-2
    dts = np.array([4e-13, 2e-13, 1e-13])
    errs = np.array([np.abs(_final_mags(_af_bilayer(), dt) - ref).max() for dt in dts])
    order = np.polyfit(np.log(dts), np.log(errs), 1)[0]
    assert order == pytest.approx(4, abs=0.3)


def test_multilayer_dormand_prince_matches_rk4_reference():
    ref = _final_mags(_af_bilayer(), 2.5e-14)
    junction = _af_bilayer()
    params = AdaptiveIntegrationParams()
    params.abs_tol = 1e-10
    params.rel_tol = 1e-10
    for lid in ("L0", "L1"):
        junction.getLayer(lid).setAdaptiveParams(params)
    # start at a step where fixed-step RK4 misses this tolerance (~5e-6), so the
    # test fails if DormandPrince silently falls back to fixed-step RK4
    dp = _final_mags(junction, 4e-13, SolverMode.DormandPrince)
    assert np.abs(dp - ref).max() < 1e-7
    assert np.abs(_final_mags(_af_bilayer(), 4e-13) - ref).max() > 1e-7


def test_multilayer_dormand_prince_rejects_afm():
    demag = [CVector(0, 0, 0), CVector(0, 0, 0), CVector(0, 0, 1.0)]
    fm = Layer("FM", CVector(1, 0, 0), CVector(1, 0, 0), 1.0, 1e-9, 1e-14, demag, 0.01)
    afm = Layer.createAFMLayer("AFM", CVector(1, 0, 0), 1.0, 1e-9, 1e-14, demag, 0.01)
    with pytest.raises(RuntimeError, match="AFM"):
        Junction([fm, afm]).runSimulation(1e-11, 1e-13, 1e-12, solverMode=SolverMode.DormandPrince)


def test_uncoupled_multilayer_rk4_matches_single_layer():
    """With no coupling, the multilayer RK4 must reproduce the single-layer one."""
    bilayer = _af_bilayer(0.0)
    single = []
    for lid in ("L0", "L1"):
        junction = Junction([bilayer.getLayer(lid)])
        junction.runSimulation(2e-10 * (1 + 1e-9), 1e-13, 2e-10)
        single.append([getattr(junction.getLayerMagnetisation(lid), c) for c in "xyz"])
    multi = _final_mags(_af_bilayer(0.0), 1e-13)
    np.testing.assert_allclose(multi, np.array(single), atol=1e-9)


def _driven_phase(n_layers: int, dt: float, f: float = 4e9) -> float:
    """Phase (deg) of the logged L0 m_y against a small sine field h_y(t) = sin(2 pi f t)."""
    demag = [CVector(0, 0, 0), CVector(0, 0, 0), CVector(0, 0, 1.0)]
    layers = [
        Layer(f"L{i}", CVector(1, 0, 0), CVector(1, 0, 0), 1.0, 1e-9, 1e-14, demag, 0.05) for i in range(n_layers)
    ]
    junction = Junction(layers)
    if n_layers > 1:
        junction.setIECDriver("L0", "L1", ScalarDriver.getConstantDriver(1e-4))
    junction.setLayerExternalFieldDriver(
        "all",
        AxialDriver(
            ScalarDriver.getConstantDriver(100e3),
            ScalarDriver.getSineDriver(0, 100, f, 0),
            NullDriver(),
        ),
    )
    junction.runSimulation(6e-9, dt, 1e-12)
    log = junction.getLog()
    t, my = np.asarray(log["time"]), np.asarray(log["L0_my"])
    keep = t > 3e-9
    w = 2 * np.pi * f * t[keep]
    (a, b, _), *_ = np.linalg.lstsq(np.column_stack([np.sin(w), np.cos(w), np.ones_like(w)]), my[keep], rcond=None)
    return np.degrees(np.arctan2(b, a))


@pytest.mark.parametrize("n_layers", [1, 2])
def test_logged_magnetisation_and_time_refer_to_same_instant(n_layers):
    """A one-step lag between logged m and time shows up as a 2 pi f dt phase shift."""
    assert _driven_phase(n_layers, 1e-12) == pytest.approx(_driven_phase(n_layers, 1e-13), abs=0.05)


@pytest.mark.parametrize("n_layers", [1, 2])
def test_dormand_prince_forced_acceptance_advances_magnetisation(n_layers):
    """With an unreachable tolerance every step is force-accepted.

    m must advance with t (free precession phase = omega t), and dt must not
    shrink to zero and stall the run.
    """
    H = 100e3
    demag = [CVector(0, 0, 0)] * 3
    params = AdaptiveIntegrationParams()
    params.abs_tol = 1e-30
    params.rel_tol = 1e-30
    layers = [Layer(f"L{i}", CVector(1, 0, 0), CVector(0, 0, 1), 1.0, 1e-9, 1e-16, demag, 0.0) for i in range(n_layers)]
    for layer in layers:
        layer.setAdaptiveParams(params)
    junction = Junction(layers)
    for i in range(n_layers):
        junction.setLayerExternalFieldDriver(f"L{i}", AxialDriver(0, 0, H))
    junction.runSimulation(2e-12, 1e-13, 1e-13, solverMode=SolverMode.DormandPrince)
    log = junction.getLog()
    t = np.asarray(log["time"])
    assert t[-1] == pytest.approx(2e-12, rel=1e-6)
    phase = np.abs(np.unwrap(np.arctan2(log["L0_my"], log["L0_mx"])))
    omega = constants.PhysicalConstants.gyromagnetic_ratio() * H
    assert np.abs(phase - omega * t).max() < 1e-6
