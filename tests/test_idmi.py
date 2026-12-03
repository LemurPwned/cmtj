"""Interlayer DMI: E = -D . (m_i x m_{i+1}) per unit area (same convention as the SB Solver's ilD)."""

import numpy as np

from cmtj import AxialDriver, CVector, Junction, Layer, ScalarDriver
from cmtj.models import LayerSB, Solver, VectorObj
from cmtj.utils import mu0

T, MS_T = 1e-9, 1.0  # thickness [m], Ms [T]
DT = 1e-12


def _const(v):
    return ScalarDriver.getConstantDriver(float(v))


def _axial(v):
    return AxialDriver(*(_const(c) for c in v))


def _m(j):
    return np.array([[getattr(j.getLayerMagnetisation(lid), c) for c in "xyz"] for lid in ("bottom", "top")])


def _cart(coords):
    t, p = coords[0::2], coords[1::2]
    return np.stack([np.sin(t) * np.cos(p), np.sin(t) * np.sin(p), np.cos(t)], -1)


def _junction(m0, D, Ku=(0.0, 0.0), Kphi=(0.0, 0.0), J1=0.0, H=(0, 0, 0), Nz=0.0, damping=0.5):
    demag = [CVector(0, 0, 0), CVector(0, 0, 0), CVector(0, 0, Nz)]
    layers = [
        Layer(
            lid,
            mag=CVector(*m),
            anis=CVector(np.cos(p), np.sin(p), 0),
            Ms=MS_T,
            thickness=T,
            cellSurface=1e-14,
            demagTensor=demag,
            damping=damping,
        )
        for lid, m, p in zip(("bottom", "top"), m0, Kphi)
    ]
    j = Junction(layers)
    for lid, k in zip(("bottom", "top"), Ku):
        j.setLayerAnisotropyDriver(lid, _const(k))
    j.setIECDriver("bottom", "top", _const(J1))
    j.setIDMIDriver("bottom", "top", _axial(D))
    j.setLayerExternalFieldDriver("all", _axial(H))
    return j


def test_idmi_only_bilayer_relaxes():
    """IDMI alone is conservative: with damping the energy decreases monotonically and the layers stop,
    at m_bottom x m_top = +z (energy -D)."""
    D = (0.0, 0.0, 1e-4)
    j = _junction([(1, 0, 0), (np.cos(np.pi / 4), np.sin(np.pi / 4), 0)], D)
    energy, m = [], None
    for _ in range(100):
        j.runSimulation(0.1e-9, DT, 0.1e-9)
        m_prev, m = m, _m(j)
        energy.append(-np.dot(D, np.cross(*m)))
    assert np.all(np.diff(energy) <= 1e-12 * abs(D[2]))
    assert np.abs(m - m_prev).max() < 1e-6  # |dm/dt| -> 0 (was ~97 deg/ns of rotation)
    assert np.allclose(energy[-1], -D[2], rtol=1e-4)


def test_llg_equilibrium_matches_sb():
    """IEC + IDMI + anisotropy + demag + field: LLG relaxes to the Smit-Beljers minimum (SB Ms in A/m)."""
    Ku, Kphi, J1, D, Nz = (5e4, 3e4), (0.0, np.deg2rad(60)), -1e-4, (3e-5, 0.0, 8e-5), 1.0
    H = (30e3 * np.cos(np.deg2rad(20)), 30e3 * np.sin(np.deg2rad(20)), 50e3)
    layers = [
        LayerSB(
            _id=i,
            thickness=T,
            Kv=VectorObj(np.pi / 2, Kphi[i], Ku[i]),
            Ks=0,
            Ms=MS_T / mu0,
            Ndemag=VectorObj.from_cartesian(0, 0, Nz),
        )
        for i in range(2)
    ]
    solver = Solver(
        layers=layers, J1=[J1], J2=[0.0], H=VectorObj.from_cartesian(*H), ilD=[VectorObj.from_cartesian(*D)]
    )
    init = np.array([np.pi / 2, 0.3, np.pi / 2, 2.5])
    m_sb = _cart(solver.adam_gradient_descent(init, max_steps=200000, tol=1e-12, perturbation=0))

    j = _junction(_cart(init), D, Ku, Kphi, J1, H, Nz)
    j.runSimulation(10e-9, DT, 10e-9)
    m_llg = _m(j)
    assert np.allclose(m_llg, m_sb, atol=1e-3), (m_llg, m_sb)
