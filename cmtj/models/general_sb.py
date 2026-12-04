import math
import numbers
import threading
import time
import warnings
from collections import OrderedDict
from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from functools import lru_cache, wraps
from typing import Literal, Optional, Union

import numpy as np
import sympy as sym
from numba import njit
from sympy.printing.pycode import PythonCodePrinter
from tqdm import tqdm

from ..utils import Constants, VectorObj, perturb_position
from .analytical_utils import (
    EPS,
    OMEGA,
    _berkowitz_det,
    _default_matrix_conversion,
    _lu_decomposition_det,
    _root_solver_analytical,
    _root_solver_numerical,
)


def coordinate(require: Literal["spherical", "cartesian"]):
    """Decorator to ensure layers use the required coordinate system."""

    def decorator(func):
        @wraps(func)
        def wrapper(self: "Solver", *args, **kwargs):
            systems = {layer.coordinate_system for layer in self.layers}

            if len(systems) > 1:
                raise ValueError(f"Mixed coordinate systems: {systems}")

            if require in systems:
                return func(self, *args, **kwargs)

            # Convert temporarily
            original_layers = self.layers
            self.layers = [_convert_layer(layer, require) for layer in self.layers]

            try:
                return func(self, *args, **kwargs)
            finally:
                self.layers = original_layers

        return wrapper

    return decorator


def _convert_layer(layer, target_system):
    """Convert layer coordinate system by recreating the layer."""
    if isinstance(layer, LayerDynamic):
        return LayerDynamic(
            _id=layer._id,
            thickness=layer.thickness,
            Kv=layer.Kv,
            Ks=layer.Ks,
            Ms=layer.Ms,
            Hdmi=layer.Hdmi,
            Ndemag=layer.Ndemag,
            coordinate_system=target_system,
            alpha=layer.alpha,
            torque_par=layer.torque_par,
            torque_perp=layer.torque_perp,
        )
    elif isinstance(layer, LayerSB):
        return LayerSB(
            _id=layer._id,
            thickness=layer.thickness,
            Kv=layer.Kv,
            Ks=layer.Ks,
            Ms=layer.Ms,
            Hdmi=layer.Hdmi,
            Ndemag=layer.Ndemag,
            coordinate_system=target_system,
        )
    else:
        raise ValueError(f"Unknown layer type: {type(layer)}")


@njit
def fast_norm(x):  # sourcery skip: for-index-underscore, sum-comprehension
    """Fast norm function for 1D arrays."""
    sum_ = 0
    for x_ in x:
        sum_ += x_**2
    return math.sqrt(sum_)


@lru_cache
def general_hessian_functional(N: int):
    """Create a generalised hessian functional for N layers.
    :param N: number of layers.
    ! WARNING: remember Ms Symbols must match!!!
    """
    all_symbols = []
    for i in range(N):
        # indx_i = str(i + 1) # for display purposes
        indx_i = str(i)
        all_symbols.extend((sym.Symbol(r"\theta_" + indx_i), sym.Symbol(r"\phi_" + indx_i)))
    energy_functional_expr = sym.Function("E")(*all_symbols)
    return (
        get_hessian_from_energy_expr(N, energy_functional_expr),
        energy_functional_expr,
    )


@lru_cache
def get_hessian_from_energy_expr(N: int, energy_functional_expr: sym.Expr):
    """
    Computes the Hessian matrix of the energy functional expression with respect to the spin angles and phases.

    :param N (int): The number of spins.
    :param energy_functional_expr (sympy.Expr): The energy functional expression.

    returns: sympy.Matrix: The Hessian matrix of the energy functional expression.
    """
    hessian = [[0 for _ in range(2 * N)] for _ in range(2 * N)]
    for i in range(N):
        # indx_i = str(i + 1) # for display purposes
        indx_i = str(i)
        # z = sym.Symbol("Z")
        # these here must match the Ms symbols!
        z = (
            OMEGA
            * sym.Symbol(r"M_{" + indx_i + "}")
            * sym.sin(sym.Symbol(r"\theta_" + indx_i))
            * sym.Symbol(r"t_{" + indx_i + "}")
        )
        for j in range(i, N):
            # indx_j = str(j + 1) # for display purposes
            indx_j = str(j)
            s1 = sym.Symbol(r"\theta_" + indx_i)
            s2 = sym.Symbol(r"\theta_" + indx_j)

            expr = sym.diff(energy_functional_expr, s1, s2)
            hessian[2 * i][2 * j] = expr
            hessian[2 * j][2 * i] = expr
            s1 = sym.Symbol(r"\phi_" + indx_i)
            s2 = sym.Symbol(r"\phi_" + indx_j)
            expr = sym.diff(energy_functional_expr, s1, s2)
            hessian[2 * i + 1][2 * j + 1] = expr
            hessian[2 * j + 1][2 * i + 1] = expr

            s1 = sym.Symbol(r"\theta_" + indx_i)
            s2 = sym.Symbol(r"\phi_" + indx_j)
            expr = sym.diff(energy_functional_expr, s1, s2)
            if i == j:
                hessian[2 * i + 1][2 * j] = expr + sym.I * z
                hessian[2 * i][2 * j + 1] = expr - sym.I * z
            else:
                hessian[2 * i][2 * j + 1] = expr
                hessian[2 * j + 1][2 * i] = expr

                s1 = sym.Symbol(r"\phi_" + indx_i)
                s2 = sym.Symbol(r"\theta_" + indx_j)
                expr = sym.diff(energy_functional_expr, s1, s2)
                hessian[2 * i + 1][2 * j] = expr
                hessian[2 * j][2 * i + 1] = expr
    return sym.Matrix(hessian)


@lru_cache
def solve_for_determinant(N: int):
    """Solve for the determinant of the hessian functional.
    :param N: number of layers.
    """
    hessian, energy_functional_expr = general_hessian_functional(N)
    if N == 1:
        return hessian.det(), energy_functional_expr

    # LU decomposition
    _, U, _ = hessian.LUdecomposition()
    return U.det(), energy_functional_expr


@lru_cache
def find_analytical_roots(N: int):
    det_expr, energy_functional_expr = solve_for_determinant(N)
    solutions = sym.solve(sym.simplify(det_expr), OMEGA)
    return solutions, energy_functional_expr


def get_all_second_derivatives(energy_functional_expr, energy_expression, subs=None):
    """Get all second derivatives of the energy expression.
    :param energy_functional_expr: symbolic energy_functional expression
    :param energy_expression: symbolic energy expression (from solver)
    :param subs: substitutions to be made."""
    if subs is None:
        subs = {}
    second_derivatives = subs
    symbols = energy_expression.free_symbols
    for i, s1 in enumerate(symbols):
        for j, s2 in enumerate(symbols):
            if i <= j:
                org_diff = sym.diff(energy_functional_expr, s1, s2)
                if subs is not None:
                    second_derivatives[org_diff] = sym.diff(energy_expression, s1, s2).subs(subs)
                else:
                    second_derivatives[org_diff] = sym.diff(energy_expression, s1, s2)
    return second_derivatives


@dataclass
class LayerSB:
    """Basic Layer for Smit-Beljers model.
    :param thickness: thickness of the FM layer (effective).
    :param Kv: volumetric (in-plane) anisotropy. Only phi and mag count [J/m^3].
    :param Ks: surface anisotropy (out-of plane, or perpendicular) value [J/m^3].
    :param Ms: magnetisation saturation value in [A/m].
    :param Hdmi: DMI field in the layer. Defaults to [0, 0, 0].
    :param Ndemag: demagnetisation tensor diagonal. Defaults to [0, 0, 1] (thin film).
                  for sphere, use [1/3, 1/3, 1/3].
    """

    _id: int
    thickness: float
    Kv: VectorObj
    Ks: float
    Ms: float
    Hdmi: VectorObj = None  # TODO: change when we support py3.10 upwards (field(kw_only=True, default=None))
    Ndemag: VectorObj = VectorObj.from_cartesian(0, 0, 1)
    coordinate_system: Literal["spherical", "cartesian"] = "spherical"

    def __post_init__(self):
        if self._id > 9:
            raise ValueError("Only up to 10 layers supported.")
        if self.Hdmi is None:
            self.Hdmi = [0, 0, 0]
        self.Hdmi = _default_matrix_conversion(self.Hdmi)
        self.Ndemag = _default_matrix_conversion(self.Ndemag)

        self.anisotropy_axis = _default_matrix_conversion([sym.cos(self.Kv.phi), sym.sin(self.Kv.phi), 0])

        if self.coordinate_system == "spherical":
            self.phi = sym.Symbol(r"\phi_" + str(self._id))
            self.theta = sym.Symbol(r"\theta_" + str(self._id))
            self.m = _default_matrix_conversion(
                [
                    sym.sin(self.theta) * sym.cos(self.phi),
                    sym.sin(self.theta) * sym.sin(self.phi),
                    sym.cos(self.theta),
                ]
            )
            self.get_coord_sym = self.get_coord_sym_spherical
        elif self.coordinate_system == "cartesian":
            self.x = sym.Symbol("m_{" + "x," + f"{self._id}" + "}")
            self.y = sym.Symbol("m_{" + "y," + f"{self._id}" + "}")
            self.z = sym.Symbol("m_{" + "z," + f"{self._id}" + "}")
            self.m = _default_matrix_conversion(
                [
                    self.x,
                    self.y,
                    self.z,
                ]
            )
            self.get_coord_sym = self.get_coord_sym_cartesian

    def get_coord_sym_spherical(self):
        """Returns the symbolic coordinates of the layer."""
        return self.theta, self.phi

    def get_coord_sym_cartesian(self):
        """Returns the symbolic coordinates of the layer."""
        return self.x, self.y, self.z

    def get_m_sym(self):
        """Returns the magnetisation vector."""
        return self.m

    @lru_cache(3)  # noqa: B019
    def total_symbolic_layer_energy(
        self,
        H: sym.ImmutableMatrix,
        J1top: float,
        J1bottom: float,
        J2top: float,
        J2bottom: float,
        top_layer: "LayerSB",
        down_layer: "LayerSB",
    ):
        """Returns the symbolic expression for the energy of the layer.
        Coupling contribution comes only from the bottom layer (top-down crawl)"""
        m = self.get_m_sym()

        eng_non_interaction = self.no_interaction_symbolic_energy(H) * self.thickness

        top_iec_energy = 0
        bottom_iec_energy = 0

        if top_layer is not None:
            other_m = top_layer.get_m_sym()
            mdot = m.dot(other_m)
            top_iec_energy = -J1top * mdot - J2top * mdot**2
        if down_layer is not None:
            other_m = down_layer.get_m_sym()
            mdot = m.dot(other_m)
            bottom_iec_energy = -J1bottom * mdot - J2bottom * mdot**2
        return eng_non_interaction + top_iec_energy + bottom_iec_energy

    def no_interaction_symbolic_energy(self, H: sym.ImmutableMatrix):
        """Returns the symbolic expression for the energy of the layer.
        Coupling contribution comes only from the bottom layer (top-down crawl)"""
        m = self.get_m_sym()

        alpha = sym.ImmutableMatrix([sym.cos(self.Kv.phi), sym.sin(self.Kv.phi), 0])

        field_energy = -Constants.mu0() * self.Ms * m.dot(H)
        hdmi_energy = -Constants.mu0() * self.Ms * m.dot(self.Hdmi)
        # old surface anisotropy only took into account the thin slab demag
        # surface_anistropy = (-self.Ks + (1.0 / 2.0) * mu0 * self.Ms**2) * (m[-1] ** 2)
        surface_anistropy = -self.Ks * (m[-1] ** 2)
        volume_anisotropy = -self.Kv.mag * (m.dot(alpha) ** 2)
        m_2 = sym.ImmutableMatrix([m_i**2 for m_i in m])
        demagnetisation_energy = 0.5 * Constants.mu0() * (self.Ms**2) * m_2.dot(self.Ndemag)

        return field_energy + surface_anistropy + volume_anisotropy + hdmi_energy + demagnetisation_energy

    def sb_correction(self):
        """
        Using gamma here instead of gamma_rad for two reason:
        1. It seems to provide more stable solutinos
        2. Root finding needs to be done over smaller range of frequencies
            (gamma_rad is 2pi times larger than gamma) which is faster

        Just remember NOT to divide by 2pi when returning the roots!
        """
        return (OMEGA / Constants.gamma()) * self.Ms * sym.sin(self.theta) * self.thickness

    def __hash__(self) -> int:
        return hash(str(self))

    def __eq__(self, __value: "LayerSB") -> bool:
        return (
            self._id == __value._id
            and self.thickness == __value.thickness
            and self.Kv == __value.Kv
            and self.Ks == __value.Ks
            and self.Ms == __value.Ms
        )


def _number(name: str, value):
    """`value` if it is a number or a sympy expression. Anything else (notably a str, which sympy would parse
    and evaluate) raises TypeError."""
    if not isinstance(value, (numbers.Number, sym.Basic)):
        raise TypeError(f"{name} must be a number, got {type(value).__name__}.")
    return value


@dataclass
class LayerDynamic(LayerSB):
    """Layer for the dynamic (linearised LLG) Smit-Beljers solver.

    :param alpha: Gilbert damping.
    :param torque_par: damping-like torque amplitude of the `Vp` excitation (layer frame).
    :param torque_perp: field-like torque amplitude of the `Vp` excitation (layer frame).
    :param hoe_direction: direction (VectorObj or (x, y, z)) of the rf field of the `Hoe` excitation, fixed in
        the lab frame (e.g. z x j for the Oersted field of a current along j). None (default): the rf field is
        always in-plane and perpendicular to m, so its torque does not depend on where m points.
    :param hoe_dl_ratio: damping-like torque of the same excitation relative to the rf field, as an
        effective field hoe_dl_ratio * (m x hoe_direction); complex values give a DL torque out of
        phase with the field-like one. Used only with `hoe_direction`.
    :param hoe_amplitude: relative (complex) amplitude of this layer's `Hoe` drive, multiplying both the
        field-like and the damping-like part. Lets layers in one stack see different drives, e.g. the
        Oersted field alone on one layer and Oersted + spin-orbit torques on the layer next to a heavy metal.
    """

    alpha: float = 0.01
    torque_par: float = 0
    torque_perp: float = 0
    hoe_direction: Optional[Union[VectorObj, Sequence[float]]] = None
    hoe_dl_ratio: complex = 0
    hoe_amplitude: complex = 1

    def __post_init__(self):
        super().__post_init__()
        _ = self._hoe_cartesian  # validate hoe_direction
        _number("hoe_dl_ratio", self.hoe_dl_ratio)
        _number("hoe_amplitude", self.hoe_amplitude)

    @property
    def _hoe_cartesian(self):
        """`hoe_direction` as an [x, y, z] list (None for the default drive), read at use time."""
        d = self.hoe_direction
        if d is None:
            return None
        xyz = list(d.get_cartesian() if isinstance(d, VectorObj) else d)
        if len(xyz) != 3:
            raise ValueError(f"hoe_direction must have 3 components (x, y, z), got {len(xyz)}.")
        for c in xyz:
            _number("hoe_direction component", c)
        if not any(xyz):
            raise ValueError("hoe_direction must be a non-zero vector (or None for the default drive).")
        return xyz

    @staticmethod
    def get_hoe_ex_symbol():
        return sym.Symbol(r"H_{oe}")

    @staticmethod
    def get_Vp_symbol():
        return sym.Symbol(r"V_{p}")

    def rhs_spherical_llg(
        self,
        U: sym.Matrix,
        osc: bool = False,
    ):
        """Returns the symbolic expression for the RHS of the spherical LLG equation.
        Coupling contribution comes only from the bottom layer (top-down crawl)

        :param H: external field
        :param U: energy expression of the layer
        """
        # sum all components
        prefac = Constants.gamma_rad() / (1.0 + self.alpha**2)
        inv_sin = 1.0 / (sym.sin(self.theta) + EPS)
        dUdtheta = sym.diff(U, self.theta)
        dUdphi = sym.diff(U, self.phi)

        # Hoe can be used only for excitation, unlike Vp which controls torquances
        Hoe = LayerDynamic.get_hoe_ex_symbol() if osc else 0
        # rf field components along theta-hat and phi-hat; default: along phi-hat only
        h_theta, h_phi = self._hoe_components() if self.hoe_direction is not None else (0, 1)
        amp = sym.nsimplify(_number("hoe_amplitude", self.hoe_amplitude))
        h_theta, h_phi = amp * h_theta, amp * h_phi
        dtheta = -inv_sin * dUdphi - self.alpha * dUdtheta + self.Ms * Hoe * (h_phi + self.alpha * h_theta)
        dphi = (
            inv_sin * dUdtheta
            - self.alpha * dUdphi * (inv_sin) ** 2
            + self.Ms * Hoe * inv_sin * (self.alpha * h_phi - h_theta)
        )
        return prefac * (sym.Matrix([dtheta, dphi]) + self.torque(osc=osc)) / self.Ms

    def _hoe_components(self):
        """theta-hat and phi-hat components of h = d + hoe_dl_ratio (m x d), d = unit hoe_direction."""
        d = sym.ImmutableMatrix(self._hoe_cartesian)
        d = d / sym.sqrt(d.dot(d))
        h = d + sym.nsimplify(_number("hoe_dl_ratio", self.hoe_dl_ratio)) * self.m.cross(d)
        theta_hat = sym.ImmutableMatrix(
            [sym.cos(self.theta) * sym.cos(self.phi), sym.cos(self.theta) * sym.sin(self.phi), -sym.sin(self.theta)]
        )
        phi_hat = sym.ImmutableMatrix([-sym.sin(self.phi), sym.cos(self.phi), 0])
        return h.dot(theta_hat), h.dot(phi_hat)

    def torque(self, osc: bool = True):
        # cannot be 0 because you may want to use Hoe + torques
        Vp = LayerDynamic.get_Vp_symbol() if osc else 1
        torque_ex_par = self.torque_par * Vp
        torque_ex_perp = self.torque_perp * Vp

        return sym.ImmutableMatrix(
            [
                sym.sin(self.theta) * (-torque_ex_par - self.alpha * torque_ex_perp),
                -torque_ex_perp + self.alpha * torque_ex_par,
            ]
        )

    def __eq__(self, __value: "LayerDynamic") -> bool:
        return (
            super().__eq__(__value)
            and self.alpha == __value.alpha
            and str(self.hoe_direction) == str(__value.hoe_direction)
            and self.hoe_dl_ratio == __value.hoe_dl_ratio
            and self.hoe_amplitude == __value.hoe_amplitude
        )

    def __hash__(self) -> int:
        return super().__hash__()


# compiled SB functions (spin diode scans, path relaxation), keyed by layout, shared by all solvers, LRU
_DIODE_FN_CACHE: OrderedDict = OrderedDict()
_DIODE_FN_CACHE_SIZE = 32
# ponytail: one global lock held for lookup + compile, so distinct layouts also compile one at a time
_DIODE_FN_LOCK = threading.Lock()


def clear_diode_cache():
    """Drop all compiled SB functions (`Solver.linearised_spin_diode_scan`, `Solver.relax_field_path`)."""
    with _DIODE_FN_LOCK:
        _DIODE_FN_CACHE.clear()


def _cached_fns(key, compile_fns):
    """`compile_fns()` once per (`key`, constants), kept in the shared LRU cache. The constants are baked into
    the compiled functions, so a changed one compiles a new entry."""
    with _DIODE_FN_LOCK:
        consts = (Constants.mu0(), Constants.gamma_rad())
        key = (*key, *consts)
        fns = _DIODE_FN_CACHE.get(key)
        if fns is None:
            fns = compile_fns()
            if (Constants.mu0(), Constants.gamma_rad()) != consts:
                raise RuntimeError("Constants changed while compiling SB functions; retry")
            _DIODE_FN_CACHE[key] = fns
            if len(_DIODE_FN_CACHE) > _DIODE_FN_CACHE_SIZE:
                _DIODE_FN_CACHE.popitem(last=False)
        _DIODE_FN_CACHE.move_to_end(key)
    return fns


def _row_kernel(row_syms: list, param_syms: list, exprs: list):
    """numba kernel (R (m, len(row_syms)), P (len(param_syms),), out (m, len(exprs))) setting out[k] to `exprs`
    at row_syms = R[k], param_syms = P, with common subexpressions computed once per row."""
    names = {s: sym.Symbol(f"_r{i}") for i, s in enumerate(row_syms)}
    names.update({s: sym.Symbol(f"_p{i}") for i, s in enumerate(param_syms)})
    repl, red = sym.cse([sym.sympify(e).xreplace(names) for e in exprs])
    pr = PythonCodePrinter()
    lines = ["def kernel(R, P, out):", " for k in range(R.shape[0]):"]
    lines += [f"  _r{i} = R[k, {i}]" for i in range(len(row_syms))]
    lines += [f"  _p{i} = P[{i}]" for i in range(len(param_syms))]
    lines += [f"  {a} = {pr.doprint(b)}" for a, b in repl]
    lines += [f"  out[k, {j}] = {pr.doprint(r)}" for j, r in enumerate(red)]
    ns = {"math": math}
    exec("\n".join(lines), ns)  # noqa: S102  # source generated above from the solver's own energy
    return njit(ns["kernel"])


def _energy_layer_values(layer: LayerSB) -> list:
    """Numeric energy parameters of a layer in the order of `_symbolic_energy_layer`."""
    return [layer.thickness, layer.Ms, layer.Ks, layer.Kv.phi, layer.Kv.mag, *layer.Hdmi, *layer.Ndemag]


def _symbolic_energy_layer(i: int) -> list:
    """Symbols of `_energy_layer_values` for layer i."""
    names = ["t", "Ms", "Ks", "Kphi", "Kmag", "Hdmix", "Hdmiy", "Hdmiz", "Nx", "Ny", "Nz"]
    return [sym.Symbol(f"{name}_{i}", real=True) for name in names]


def _layer_kwargs(p: list) -> dict:
    t, Ms, Ks, Kphi, Kmag = p[:5]
    return dict(thickness=t, Kv=VectorObj(0, Kphi, Kmag), Ks=Ks, Ms=Ms, Hdmi=list(p[5:8]), Ndemag=list(p[8:11]))


def _diode_layer_values(layer: "LayerDynamic") -> list:
    """Numeric parameters of a layer in the order of `_symbolic_diode_layer`."""
    xyz = layer._hoe_cartesian
    hoe = [*xyz, layer.hoe_dl_ratio] if xyz is not None else []
    extra = [layer.alpha, layer.torque_par, layer.torque_perp, layer.hoe_amplitude, *hoe]
    return _energy_layer_values(layer) + extra


def _symbolic_diode_layer(i: int, with_hoe: bool) -> tuple["LayerDynamic", list]:
    """LayerDynamic whose parameters are symbols, and those symbols in the order of `_diode_layer_values`."""
    p = _symbolic_energy_layer(i)
    alpha, tpar, tperp = (sym.Symbol(f"{name}_{i}", real=True) for name in ("alpha", "tpar", "tperp"))
    amp = sym.Symbol(f"hoeamp_{i}")  # complex: per-layer drive amplitude, an argument so it never recompiles
    hoe = [*(sym.Symbol(f"hoe{c}_{i}", real=True) for c in "xyz"), sym.Symbol(f"hoedl_{i}")] if with_hoe else []
    layer = LayerDynamic(
        _id=i,
        **_layer_kwargs(p),
        alpha=alpha,
        torque_par=tpar,
        torque_perp=tperp,
        hoe_direction=hoe[:3] or None,
        hoe_dl_ratio=hoe[3] if hoe else 0,
        hoe_amplitude=amp,
    )
    return layer, [*p, alpha, tpar, tperp, amp, *hoe]


def _symbolic_twin(layers: list, dipole: bool) -> tuple["Solver", list]:
    """Solver over symbolic `layers` whose J1, J2, ilD (and dipole tensors) are symbols too, and those symbols
    in the order of `Solver._coupling_values`."""
    n = len(layers)
    J1 = [sym.Symbol(f"J1_{i}", real=True) for i in range(n - 1)]
    J2 = [sym.Symbol(f"J2_{i}", real=True) for i in range(n - 1)]
    twin = Solver(layers=list(layers), J1=list(J1), J2=list(J2))
    twin.ilD = [sym.ImmutableMatrix([sym.Symbol(f"D{c}_{i}", real=True) for c in "xyz"]) for i in range(n - 1)]
    params = [*J1, *J2, *(c for d in twin.ilD for c in d)]
    if dipole:
        twin.Ndipole = "symbolic"  # str(twin) keys create_energy's cache: keep the two layouts apart
        twin.dipoleMatrix = [
            sym.Matrix(3, 3, [sym.Symbol(f"Ndip{k}_{i}", real=True) for k in range(9)]) for i in range(n - 1)
        ]
        params += [c for mat in twin.dipoleMatrix for c in mat]
    return twin, params


def spin_diode_mr_channels(
    zero_pos: np.ndarray,
    amplitudes: np.ndarray,
    current_direction,
    AMR: Union[list[float], None] = None,
    SMR: Union[list[float], None] = None,
) -> np.ndarray:
    """Complex resistance changes of a spin diode scan, per channel, to first order in the amplitudes.

    AMR channel: first-order change of sum_i [AMR_i (m_i . j)^2 + SMR_i (m_i . y)^2] with y = z x j, the
    longitudinal resistance of `cmtj.utils.resistance.compute_resistance` (R_xx,i = R_x0 + AMR_i m_x^2 + SMR_i m_y^2)
    in the frame of the current. Defaults AMR_i = 1, SMR_i = 0 give sum_i (m_i . j)^2. Sign convention as in
    `compute_resistance`: spin Hall MR of a heavy-metal interface (R lowest for m along the spin polarisation
    y) is SMR_i < 0. GMR channel: sum over neighbouring layers (1 - m_i . m_i+1) / 2, per unit magnetoresistance.
    The rectified voltage of a line is Re(e^{i phase} (a_AMR dR_AMR + a_GMR dR_GMR)) with the rf current
    I(t) = cos(w t - phase).

    :param zero_pos: equilibria (steps, 2N) as (theta_0, phi_0, theta_1, ...).
    :param amplitudes: complex amplitudes (steps, 2N), e.g. from `Solver.linearised_spin_diode_scan`.
    :param current_direction: in-plane/3D current direction j (normalised here).
    :param AMR: per-layer AMR coefficients, one per layer (default 1 for every layer).
    :param SMR: per-layer SMR coefficients, one per layer (default 0 for every layer). Non-zero SMR needs a
        current with an in-plane component (y = z x j is undefined for j along z): ValueError otherwise.
    :return: complex (steps, 2): [dR_AMR, dR_GMR].
    """
    zero_pos, amplitudes = np.atleast_2d(zero_pos), np.atleast_2d(amplitudes)
    j = np.asarray(current_direction, float)
    j = j / np.linalg.norm(j)
    th, ph = zero_pos[:, 0::2], zero_pos[:, 1::2]
    n_layers = th.shape[1]
    amr = np.ones(n_layers) if AMR is None else np.asarray(AMR, float)
    smr = np.zeros(n_layers) if SMR is None else np.asarray(SMR, float)
    for name, coef in (("AMR", amr), ("SMR", smr)):
        if coef.shape != (n_layers,):
            raise ValueError(f"{name} needs one value per layer ({n_layers}), got shape {coef.shape}.")
    y = np.cross([0.0, 0.0, 1.0], j)
    if np.any(smr) and np.linalg.norm(y) < 1e-12:
        raise ValueError("SMR needs a current with an in-plane component: y = z x j is undefined for j along z.")
    st, ct, sp, cp = np.sin(th), np.cos(th), np.sin(ph), np.cos(ph)
    m = np.stack([st * cp, st * sp, ct], -1)  # (steps, layer, xyz)
    dm = np.stack([np.stack([ct * cp, ct * sp, -st], -1), np.stack([-st * sp, st * cp, np.zeros_like(st)], -1)], 2)
    dm = np.einsum("slcx,slc->slx", dm, amplitudes.reshape(*th.shape, 2))  # first-order dm per layer
    amr_ch = np.sum(2 * amr * (m @ j) * (dm @ j), -1)
    if np.any(smr):
        y = y / np.linalg.norm(y)
        amr_ch = amr_ch + np.sum(2 * smr * (m @ y) * (dm @ y), -1)
    gmr = -0.5 * np.sum(np.sum(dm[:, :-1] * m[:, 1:] + m[:, :-1] * dm[:, 1:], -1), -1)
    return np.stack([amr_ch, gmr], -1)


@dataclass
class Solver:
    """General solver for the system.

    :param layers: list of layers in the system.
    :param J1: list of interlayer exchange constants. Goes (i)-(i+1), i = 0, 1, 2, ...
        with i being the index of the layer.
    :param J2: list of interlayer exchange constants.
    :param ilD: list of interlayer DMI vectors, e.g. (0, 0, D).,
        energy -ilD . (m_i x m_{i+1}), same convention as Junction.setIDMIDriver.
    :param H: external field.
    :param Ndipole: list of dipole fields for each layer. Defaults to None.
        Goes (i)-(i+1), i = 0, 1, 2, ... with i being the index of the layer.
    """

    layers: list[Union[LayerSB, LayerDynamic]]
    J1: list[float]
    J2: list[float]
    H: VectorObj = None
    ilD: list[VectorObj] = None
    Ndipole: list[list[VectorObj]] = None

    # Configuration options as regular fields
    prefer_numerical_roots: bool = True
    use_LU_decomposition: bool = True

    def __post_init__(self):
        if len(self.layers) != len(self.J1) + 1:
            raise ValueError("Number of layers must be 1 more than J1.")
        if len(self.layers) != len(self.J2) + 1:
            raise ValueError("Number of layers must be 1 more than J2.")
        if self.ilD is None:
            # this is optional, if not provided, we assume zero DMI
            self.ilD = [VectorObj(0, 0, 0) for _ in range(len(self.layers) - 1)]
        if len(self.layers) != len(self.ilD) + 1:
            raise ValueError("Number of layers must be 1 more than ilD.")
        if not all(isinstance(d, VectorObj) for d in self.ilD):
            raise ValueError("ilD must be a list of VectorObj.")

        self.ilD = [sym.ImmutableMatrix(d.get_cartesian()) for d in self.ilD]
        self.dipoleMatrix: list[sym.Matrix] = None
        if self.Ndipole is not None:
            if len(self.layers) != len(self.Ndipole) + 1:
                raise ValueError("Number of layers must be 1 more than number of tensors.")
            self.dipoleMatrix = [sym.Matrix([d.get_cartesian() for d in dipole]) for dipole in self.Ndipole]

        id_sets = {layer._id for layer in self.layers}
        ideal_set = set(range(len(self.layers)))
        if id_sets != ideal_set:
            raise ValueError("Layer ids must be 0, 1, 2, ... and unique.Ids must start from 0.")

        self.det_solver: callable = None
        self.root_solver: callable = None

        if not self.prefer_numerical_roots and self.use_LU_decomposition:
            warnings.warn(
                "LU sometimes causes slow numerical convergence for analytical solve. "
                "Setting use_LU_decomposition to False.",
                stacklevel=2,
            )
            self.use_LU_decomposition = False
        self.root_solver = _root_solver_numerical if self.prefer_numerical_roots else _root_solver_analytical
        self.det_solver = _lu_decomposition_det if self.use_LU_decomposition else _berkowitz_det

    def get_layer_references(self, layer_indx: int, interaction_constant: list[float]):
        """Returns the references to the layers above and below the layer
        with index layer_indx."""
        if len(self.layers) == 1:
            return None, None, 0, 0
        if layer_indx == 0:
            return None, self.layers[layer_indx + 1], 0, interaction_constant[0]
        elif layer_indx == len(self.layers) - 1:
            return self.layers[layer_indx - 1], None, interaction_constant[-1], 0
        return (
            self.layers[layer_indx - 1],
            self.layers[layer_indx + 1],
            interaction_constant[layer_indx - 1],
            interaction_constant[layer_indx],
        )

    def _heff_per_m(self, e, m):
        """Effective field H_eff = -∂e/∂m, with e = E/(μ0 Ms_i t_i)."""
        return -sym.Matrix([sym.diff(e, mi) for mi in m])

    def compose_llg_jacobian(self, H, form: Literal["energy", "field"] = "energy"):
        if form not in ("energy", "field"):
            raise ValueError("form must be either 'energy' or 'field'")
        if isinstance(H, VectorObj):
            H = sym.ImmutableMatrix(H.get_cartesian())

        symbols, vecs = [], []
        U = self.create_energy(H=H, volumetric=False)  # energy per area
        # mu0, Constants.gamma_rad() = sym.Symbol(r"\mu_0"), sym.Symbol(r"\gamma")
        for layer in self.layers:
            if form == "energy":
                symbols.extend((layer.theta, layer.phi))
                expr = layer.rhs_spherical_llg(U / layer.thickness, osc=False)
            else:
                m = layer.get_m_sym()  # (x,y,z) 3×1
                symbols.extend((layer.x, layer.y, layer.z))
                # e_i = E/(μ0 Ms_i t_i) in field units
                e_i = U / (Constants.mu0() * layer.thickness * layer.Ms)
                H_eff_i = self._heff_per_m(e_i, m)  # 3×1
                expr = -Constants.mu0() * Constants.gamma_rad() * m.cross(H_eff_i)  # 3×1: F_i(m)
            vecs.append(expr)

        F = sym.Matrix.vstack(*vecs)  # 3N × 1
        J = F.jacobian(symbols)  # 3N × 3N
        return J, symbols

    @coordinate(require="cartesian")
    def linearised_frequencies(
        self,
        H,
        linearisation_axis: Literal["x", "y", "z"],
        configuration: Union[list[float], None] = None,
    ):
        J, symbols = self.compose_llg_jacobian(H=H, form="field")

        # partition symbols by axis and indices by axis
        axis_pos = {"x": 0, "y": 1, "z": 2}
        by_axis_syms = {a: [s for i, s in enumerate(symbols) if i % 3 == p] for a, p in axis_pos.items()}
        by_axis_idx = {a: [i for i in range(len(symbols)) if i % 3 == p] for a, p in axis_pos.items()}
        n = len(self.layers)

        # evaluate at equilibrium: set non-linearised axes to 0, linearised axis to ±1
        hold = linearisation_axis
        subs_zero = {s: 0 for a, syms in by_axis_syms.items() if a != hold for s in syms}
        J0 = J.subs(subs_zero)

        if configuration is None:
            if hold == "z":
                P_vals = {by_axis_syms["z"][i]: 1 for i in range(n)}
                AP_vals = {by_axis_syms["z"][i]: (1 if i % 2 == 0 else -1) for i in range(n)}
                drop = by_axis_idx["z"]
            elif hold == "x":
                P_vals = {by_axis_syms["x"][i]: 1 for i in range(n)}
                AP_vals = {by_axis_syms["x"][i]: (1 if i % 2 == 0 else -1) for i in range(n)}
                drop = by_axis_idx["x"]
            else:  # hold == "y"
                P_vals = {by_axis_syms["y"][i]: 1 for i in range(n)}
                AP_vals = {by_axis_syms["y"][i]: (1 if i % 2 == 0 else -1) for i in range(n)}
                drop = by_axis_idx["y"]

        else:
            assert len(configuration) == n, f"Incorrect configuration size. Given: {len(configuration)}, expected: {n}"
            P_vals = {by_axis_syms[linearisation_axis][i]: configuration[i] for i in range(n)}
            AP_vals = {
                by_axis_syms[linearisation_axis][i]: (1 if i % 2 == 0 else -1) * configuration[i] for i in range(n)
            }
            drop = by_axis_idx[linearisation_axis]
        J0_P = J0.subs(P_vals)
        J0_AP = J0.subs(AP_vals)

        # remove the fixed-axis rows/cols (those components are second-order small)
        keep = [i for i in range(J0.shape[0]) if i not in drop]
        J0_P = J0_P.extract(keep, keep)
        J0_AP = J0_AP.extract(keep, keep)

        omega = sym.Symbol(r"\omega", complex=True)
        char_P = sym.I * omega * sym.eye(J0_P.shape[0]) - J0_P
        char_AP = sym.I * omega * sym.eye(J0_AP.shape[0]) - J0_AP
        return char_P, char_AP, J0_P, J0_AP

    def create_energy(
        self,
        H: Union[VectorObj, sym.ImmutableMatrix, None] = None,
        volumetric: bool = False,
    ):
        """Creates the symbolic energy expression.

        Due to problematic nature of coupling, there is an issue of
        computing each layer's FMR in the presence of IEC.
        If volumetric = True then we use the thickness of the layer to multiply the
        energy and hence avoid having to divide J by the thickness of a layer.
        If volumetric = False the J constant is divided by weighted thickness
        and included in every layer's energy, correcting FMR automatically.
        """
        return self._create_energy(H, volumetric, Constants.mu0())

    @lru_cache(3)  # noqa: B019  # cache for 3 calls; mu0 is baked into the expression, so it keys the cache
    def _create_energy(self, H, volumetric: bool, _mu0: float):
        if H is None:
            h = self.H.get_cartesian()
            H = sym.ImmutableMatrix(h)
        energy = sum(layer.no_interaction_symbolic_energy(H) * layer.thickness for layer in self.layers)

        for i in range(len(self.layers) - 1):
            l1m = self.layers[i].get_m_sym()
            l2m = self.layers[i + 1].get_m_sym()

            # IEC
            ldot = l1m.dot(l2m)
            energy -= self.J1[i] * ldot
            energy -= self.J2[i] * (ldot) ** 2

            # IDMI, sign is the same J1
            lcross = l1m.cross(l2m)
            energy -= self.ilD[i].dot(lcross)

            # dipole fields
            if self.dipoleMatrix is not None:
                mat = self.dipoleMatrix[i]
                # is positive, just like demag
                energy += (
                    (Constants.mu0() / 2.0)
                    * l1m.dot(mat * l2m)
                    * self.layers[i].Ms
                    * self.layers[i + 1].Ms
                    * self.layers[i].thickness
                )
                energy += (
                    (Constants.mu0() / 2.0)
                    * l2m.dot(mat * l1m)
                    * self.layers[i].Ms
                    * self.layers[i + 1].Ms
                    * self.layers[i + 1].thickness
                )
        return energy

    def create_energy_hessian(self, equilibrium_position: list[float]):
        """Creates the symbolic hessian of the energy expression."""
        energy = self.create_energy(volumetric=False)
        subs = self.get_subs(equilibrium_position)
        N = len(self.layers)
        hessian = [[0 for _ in range(2 * N)] for _ in range(2 * N)]
        for i in range(N):
            z = self.layers[i].sb_correction()
            theta_i, phi_i = self.layers[i].get_coord_sym()
            for j in range(i, N):
                # dtheta dtheta
                theta_j, phi_j = self.layers[j].get_coord_sym()

                expr = sym.diff(sym.diff(energy, theta_i), theta_j)
                hessian[2 * i][2 * j] = expr
                hessian[2 * j][2 * i] = expr

                # dphi dphi
                expr = sym.diff(sym.diff(energy, phi_i), phi_j)
                hessian[2 * i + 1][2 * j + 1] = expr
                hessian[2 * j + 1][2 * i + 1] = expr

                expr = sym.diff(sym.diff(energy, theta_i), phi_j)
                # mixed terms
                if i == j:
                    hessian[2 * i + 1][2 * j] = expr + sym.I * z
                    hessian[2 * i][2 * j + 1] = expr - sym.I * z
                else:
                    hessian[2 * i][2 * j + 1] = expr
                    hessian[2 * j + 1][2 * i] = expr

                    expr = sym.diff(sym.diff(energy, phi_i), theta_j)
                    hessian[2 * i + 1][2 * j] = expr
                    hessian[2 * j][2 * i + 1] = expr

        hes = sym.ImmutableMatrix(hessian)
        return hes, subs

    def get_gradient_expr(self, accel="math"):
        """Returns the symbolic gradient of the energy expression."""
        energy = self.create_energy(volumetric=False)
        grad_vector = []
        symbols = []
        for layer in self.layers:
            (theta, phi) = layer.get_coord_sym()
            grad_vector.extend((sym.diff(energy, theta), sym.diff(energy, phi)))
            symbols.extend((theta, phi))
        return sym.lambdify(symbols, grad_vector, accel)

    def adam_gradient_descent(
        self,
        init_position: np.ndarray,
        max_steps: int,
        tol: float = 1e-8,
        learning_rate: float = 1e-4,
        first_momentum_decay: float = 0.9,
        second_momentum_decay: float = 0.999,
        perturbation: float = 1e-6,
    ):
        """
        A naive implementation of Adam gradient descent.
        See: ADAM: A METHOD FOR STOCHASTIC OPTIMIZATION, Kingma et Ba, 2015
        :param max_steps: maximum number of gradient steps.
        :param tol: tolerance of the solution.
        :param learning_rate: the learning rate (descent speed).
        :param first_momentum_decay: constant for the first momentum.
        :param second_momentum_decay: constant for the second momentum.
        """
        step = 0
        gradfn = self.get_gradient_expr()
        current_position = init_position
        if perturbation:
            current_position = perturb_position(init_position, perturbation)
        m = np.zeros_like(current_position)  # first momentum
        v = np.zeros_like(current_position)  # second momentum
        eps = 1e-12
        # history = []
        while True:
            step += 1
            grad = np.asarray(gradfn(*current_position))
            m = first_momentum_decay * m + (1.0 - first_momentum_decay) * grad
            v = second_momentum_decay * v + (1.0 - second_momentum_decay) * grad**2
            m_hat = m / (1.0 - first_momentum_decay**step)
            v_hat = v / (1.0 - second_momentum_decay**step)
            new_position = current_position - learning_rate * m_hat / (np.sqrt(v_hat) + eps)
            if step > max_steps:
                break
            if fast_norm(current_position - new_position) < tol:
                break
            current_position = new_position
            # history.append(current_position)
        # return np.asarray(current_position), np.asarray(history)
        return np.asarray(current_position)

    def amsgrad_gradient_descent(
        self,
        init_position: np.ndarray,
        max_steps: int,
        tol: float = 1e-8,
        learning_rate: float = 1e-4,
        first_momentum_decay: float = 0.9,
        second_momentum_decay: float = 0.999,
        perturbation: float = 1e-6,
    ):
        """
        A naive implementation of AMSGrad gradient descent.
        See: On the Convergence of Adam and Beyond, Reddi et al., 2018
        :param max_steps: maximum number of gradient steps.
        :param tol: tolerance of the solution.
        :param learning_rate: the learning rate (descent speed).
        :param first_momentum_decay: constant for the first momentum.
        :param second_momentum_decay: constant for the second momentum.
        """
        step = 0
        gradfn = self.get_gradient_expr()
        current_position = init_position
        if perturbation:
            current_position = perturb_position(init_position, perturbation)
        m = np.zeros_like(current_position)
        v = np.zeros_like(current_position)
        v_hat = np.zeros_like(current_position)
        eps = 1e-12
        while True:
            step += 1
            grad = np.asarray(gradfn(*current_position))
            m = first_momentum_decay * m + (1.0 - first_momentum_decay) * grad
            v = second_momentum_decay * v + (1.0 - second_momentum_decay) * grad**2
            v_hat = np.maximum(v_hat, v)
            new_position = current_position - learning_rate * m / (np.sqrt(v_hat) + eps)
            if step > max_steps:
                break
            if fast_norm(current_position - new_position) < tol:
                break
            current_position = new_position
        return np.asarray(current_position)

    def single_layer_resonance(self, layer_indx: int, eq_position: np.ndarray):
        """We can compute the equilibrium position of a single layer directly.
        :param layer_indx: the index of the layer to compute the equilibrium
        :param eq_position: the equilibrium position vector"""
        layer = self.layers[layer_indx]
        theta_eq = eq_position[2 * layer_indx]
        theta, phi = self.layers[layer_indx].get_coord_sym()
        energy = self.create_energy(volumetric=True)
        subs = self.get_subs(eq_position)
        d2Edtheta2 = sym.diff(sym.diff(energy, theta), theta).subs(subs)
        d2Edphi2 = sym.diff(sym.diff(energy, phi), phi).subs(subs)
        # mixed, assuming symmetry
        d2Edthetaphi = sym.diff(sym.diff(energy, theta), phi).subs(subs)
        vareps = 1e-18

        fmr = (d2Edtheta2 * d2Edphi2 - d2Edthetaphi**2) / np.power(np.sin(theta_eq + vareps) * layer.Ms, 2)
        fmr = np.sqrt(float(fmr)) * Constants.gamma_rad() / (2 * np.pi)
        return fmr

    @coordinate(require="cartesian")
    def solve_linearised_frequencies(
        self,
        H: VectorObj,
        linearisation_axis: Literal["x", "y", "z"],
        configuration: Union[list[float], None] = None,
    ):
        """Solves the linearised frequencies of the system.
        Select linearisation axis and solve characteristic equation to get the frequencies.
        Requires the system to be in cartesian coordinates.

        WARNING: This circumvents gradient descent and solves the system analytically
        and is only valid for small amplitudes (e.g. when the system is close to equilibrium along
        the linearised axis).

        :param H: the magnetic field.
        :param linearisation_axis: the axis to linearise around.
        :param configuration: the configuration of the layers along the linearisation axis. Optional.
            Defaults to P and AP (alternating).
        :return: the solutions for the frequencies in the P and AP states.
        """

        char_P, char_AP, _, _ = self.linearised_frequencies(
            H=H, linearisation_axis=linearisation_axis, configuration=configuration
        )
        poly_P = self.det_solver(char_P)
        poly_AP = self.det_solver(char_AP)
        roots_P = self.root_solver(poly_P, n_layers=len(self.layers), normalise_roots_by_2pi=True)
        roots_AP = self.root_solver(poly_AP, n_layers=len(self.layers), normalise_roots_by_2pi=True)
        return roots_P, roots_AP

    def solve(
        self,
        init_position: np.ndarray,
        max_steps: int = 1e9,
        learning_rate: float = 1e-4,
        adam_tol: float = 1e-8,
        first_momentum_decay: float = 0.9,
        second_momentum_decay: float = 0.999,
        perturbation: float = 1e-3,
        ftol: float = 0.01e9,
        max_freq: float = 80e9,
        force_single_layer: bool = False,
        force_sb: bool = False,
    ):
        """Solves the system.
        For dynamic LayerDynamic, the return is different, check :return.
        1. Computes the energy functional.
        2. Computes the gradient of the energy functional.
        3. Performs a gradient descent to find the equilibrium position.
        Returns the equilibrium position and frequencies in [GHz].
        If there's only one layer, the frequency is computed analytically.
        For full analytical solution, see: `analytical_field_scan`
        :param init_position: initial position for the gradient descent.
                              Must be a 1D array of size 2 * number of layers (theta, phi)
        :param max_steps: maximum number of gradient steps.
        :param learning_rate: the learning rate (descent speed).
        :param adam_tol: tolerance for the consecutive Adam minima.
        :param first_momentum_decay: constant for the first momentum.
        :param second_momentum_decay: constant for the second momentum.
        :param perturbation: the perturbation to use for the numerical gradient computation.
        :param ftol: tolerance for the frequency search. [numerical only]
        :param max_freq: maximum frequency to search for. [numerical only]
        :param force_single_layer: whether to force the computation of the frequencies
                                   for each layer individually.
        :param force_sb: whether to force the computation of the frequencies.
                        Takes effect only if the layers are LayerDynamic, not LayerSB.
        :return: equilibrium position and frequencies in [GHz] (and eigenvectors if LayerDynamic instead of LayerSB).
        """
        if self.H is None:
            raise ValueError("H must be set before solving the system numerically.")
        assert len(init_position) == 2 * len(self.layers), (
            f"Incorrect initial position size. Given: {len(init_position)}, expected: {2 * len(self.layers)}"
        )
        eq = self.adam_gradient_descent(
            init_position=init_position,
            max_steps=max_steps,
            tol=adam_tol,
            learning_rate=learning_rate,
            first_momentum_decay=first_momentum_decay,
            second_momentum_decay=second_momentum_decay,
            perturbation=perturbation,
        )
        if not force_sb and isinstance(self.layers[0], LayerDynamic):
            eigenvalues, eigenvectors = self.dynamic_layer_solve(eq)
            return eq, eigenvalues / 1e9, eigenvectors
        N = len(self.layers)
        if N == 1:
            return eq, [self.single_layer_resonance(0, eq) / 1e9]
        if force_single_layer:
            frequencies = []
            for indx in range(N):
                frequency = self.single_layer_resonance(indx, eq) / 1e9
                frequencies.append(frequency)
            return eq, frequencies
        return self.hessian_to_roots(eq, ftol=ftol, max_freq=max_freq)

    def dynamic_layer_solve(self, eq: list[float]):
        """Return the FMR frequencies and modes for N layers using the
        dynamic RHS model
        :param eq: the equilibrium position of the system.
        :return: frequencies and eigenmode vectors."""
        jac, symbols = self.compose_llg_jacobian(self.H)
        subs = {symbols[i]: eq[i] for i in range(len(eq))}
        jac = jac.subs(subs)
        jac = np.asarray(jac, dtype=np.float32)
        eigvals, eigvecs = np.linalg.eig(jac)
        eigvals_im = np.imag(eigvals) / (2 * np.pi)
        indx = np.argwhere(eigvals_im > 0).ravel()
        return eigvals_im[indx], eigvecs[indx]

    def hessian_to_roots(self, eq: list[float], ftol: float = 0.01e9, max_freq: float = 80e9):
        hes, subs = self.create_energy_hessian(eq)
        omega_expr = self.det_solver(hes).subs(subs)
        # We do not normalise the roots by 2pi here because of the SB correction
        roots = self.root_solver(
            omega_expr,
            n_layers=len(self.layers),
            normalise_roots_by_2pi=False,
            ftol=ftol,
            max_freq=max_freq,
        )
        return eq, roots

    def analytical_roots(self):
        """Find & cache the analytical roots of the system.
        Returns a list of solutions.
        Ineffecient for more than 2 layers (can try though).
        """
        Hsym = sym.Matrix(
            [
                sym.Symbol(r"H_{x}"),
                sym.Symbol(r"H_{y}"),
                sym.Symbol(r"H_{z}"),
            ]
        )
        N = len(self.layers)
        if N > 2:
            warnings.warn(
                "Analytical solutions for over 2 layers may be computationally expensive.",
                stacklevel=2,
            )
        system_energy = self.create_energy(H=Hsym, volumetric=False)
        root_expr, energy_functional_expr = find_analytical_roots(N)
        subs = get_all_second_derivatives(energy_functional_expr, energy_expression=system_energy, subs={})
        subs.update(self.get_ms_subs())
        return [s.subs(subs) for s in root_expr]

    def get_subs(self, equilibrium_position: list[float]):
        """Returns the substitution dictionary for the energy expression."""
        subs = {}
        for i in range(len(self.layers)):
            theta, phi = self.layers[i].get_coord_sym()
            subs[theta] = equilibrium_position[2 * i]
            subs[phi] = equilibrium_position[(2 * i) + 1]
        return subs

    def get_ms_subs(self):
        """Returns a dictionary of substitutions for the Ms symbols."""
        a = {r"M_{" + str(layer._id) + "}": layer.Ms for layer in self.layers}
        b = {r"t_{" + str(layer._id) + r"}": layer.thickness for layer in self.layers}
        return a | b

    def set_H(self, H: VectorObj):
        """Sets the external field."""
        self.H = H

    def analytical_field_scan(
        self,
        Hrange: list[VectorObj],
        init_position: Union[list[float], None] = None,
        max_steps: int = 1e9,
        learning_rate: float = 1e-4,
        first_momentum_decay: float = 0.9,
        second_momentum_decay: float = 0.999,
        disable_tqdm: bool = False,
    ) -> Iterable[tuple[list[float], list[float], VectorObj]]:
        """Performs a field scan using the analytical solutions.
        :param Hrange: the range of fields to scan.
        :param init_position: the initial position for the gradient descent.
                              If None, the first field in Hrange will be used.
        :param max_steps: maximum number of gradient steps.
        :param learning_rate: the learning rate (descent speed).
        :param first_momentum_decay: constant for the first momentum.
        :param second_momentum_decay: constant for the second momentum.
        :param disable_tqdm: disable the progress bar.
        :return: an iterable of (equilibrium position, frequencies, field)
        """
        s1 = time.time()
        global_roots = self.analytical_roots()
        s2 = time.time()
        if not disable_tqdm:
            print(f"Analytical roots found in {s2 - s1:.2f} seconds.")
        if init_position is None:
            start = Hrange[0]
            start.mag = 1
            init_position = []
            # align with the first field
            for _ in self.layers:
                init_position.extend([start.theta, start.phi])
        Hsym = sym.Matrix(
            [
                sym.Symbol(r"H_{x}"),
                sym.Symbol(r"H_{y}"),
                sym.Symbol(r"H_{z}"),
            ]
        )
        current_position = init_position
        for Hvalue in tqdm(Hrange, disable=disable_tqdm):
            self.set_H(Hvalue)
            hx, hy, hz = Hvalue.get_cartesian()
            eq = self.adam_gradient_descent(
                init_position=current_position,
                max_steps=max_steps,
                tol=1e-9,
                learning_rate=learning_rate,
                first_momentum_decay=first_momentum_decay,
                second_momentum_decay=second_momentum_decay,
            )
            step_subs = self.get_subs(eq)
            step_subs.update(self.get_ms_subs())
            step_subs.update({Hsym[0]: hx, Hsym[1]: hy, Hsym[2]: hz})
            roots = [s.subs(step_subs) for s in global_roots]
            # TODO fix scaling by gamma below
            roots = np.asarray(roots, dtype=np.float32) * Constants.gamma_rad() / (2.0 * np.pi) / 1e9
            yield eq, roots, Hvalue
            current_position = eq

    def _independent_linearised_jacobian_expr(
        self,
        Vdc_ex_variable: sym.Expr,
        Vdc_ex_value: float,
        zero_pos: list[float],
        H: Union[VectorObj, None] = None,
        frequency: float = None,
    ):
        """Avoid recomputing the same expression for the same system given fixed
        parameters. Computes a linearised Jacobian matrix and its inverse.
        :param Vdc_ex_variable: the variable to use for the excitation (Vp or Hoe).
        :param Vdc_ex_value: the value of the excitation.
        :param zero_pos: the equilibrium position of the system.
        :param H: the external field. If None, the H symbol is used.
        :param frequency: the frequency of the external field. If None, the omega symbol is used.
        :return: the inverse of the Jacobian matrix and the V matrix.
        """
        n = len(self.layers)
        H = (
            sym.ImmutableMatrix(H.get_cartesian())
            if H is not None
            else sym.ImmutableMatrix([sym.Symbol(r"H_{x}"), sym.Symbol(r"H_{y}"), sym.Symbol(r"H_{z}")])
        )
        A_matrix, V_matrix = self._compute_A_and_V_matrices(
            n=n,
            Vdc_ex_variable=Vdc_ex_variable,
            H=H,
            frequency=frequency,
        )
        subs = {
            Vdc_ex_variable: Vdc_ex_value,
            OMEGA: 2 * sym.pi * frequency,
            sym.Symbol(r"H_{x}"): H[0],
            sym.Symbol(r"H_{y}"): H[1],
            sym.Symbol(r"H_{z}"): H[2],
        }
        dummy_vp = LayerDynamic.get_Vp_symbol()
        dummy_hoe = LayerDynamic.get_hoe_ex_symbol()
        # subs for dummy variables if one of the excitations is present
        if dummy_vp not in subs:
            subs[dummy_vp] = 0
        if dummy_hoe not in subs:
            subs[dummy_hoe] = 0

        for i, layer in enumerate(self.layers):
            theta, phi = layer.get_coord_sym()
            subs[theta] = zero_pos[2 * i]
            subs[phi] = zero_pos[2 * i + 1]
        A_matrix = sym.ImmutableMatrix(A_matrix)
        # linear response: the Jacobian is taken at zero excitation and V (= d rhs / d excitation)
        # is scaled by the excitation amplitude
        A_matrix = A_matrix.subs({**subs, Vdc_ex_variable: 0})
        V_matrix = V_matrix.subs(subs) * Vdc_ex_value
        return A_matrix, V_matrix

    def _diode_functions(self, Vdc_ex_variable: sym.Expr):
        """numpy functions (theta_0, phi_0, ..., Hx, Hy, Hz, omega, *parameters) -> entries of A (at zero
        excitation) and V = d rhs / d excitation, plus this solver's parameter values.

        The functions are compiled once per layout (number of layers, excitation, which layers have a
        lab-frame rf field, dipole coupling) from a twin solver whose parameters are symbols, so a new
        parameter set costs no symbolic work."""
        n = len(self.layers)
        with_hoe = tuple(layer._hoe_cartesian is not None for layer in self.layers)
        dipole = self.dipoleMatrix is not None
        values = [v for layer in self.layers for v in _diode_layer_values(layer)] + self._coupling_values()

        def compile_fns():
            layers, params = zip(*(_symbolic_diode_layer(i, h) for i, h in enumerate(with_hoe)))
            twin, coupling = _symbolic_twin(layers, dipole)
            Hsym = sym.ImmutableMatrix([sym.Symbol(r"H_{x}"), sym.Symbol(r"H_{y}"), sym.Symbol(r"H_{z}")])
            A, V = twin._compute_A_and_V_matrices(n=n, Vdc_ex_variable=Vdc_ex_variable, H=Hsym, frequency=None)
            zero = {LayerDynamic.get_Vp_symbol(): 0, LayerDynamic.get_hoe_ex_symbol(): 0}
            args = [c for layer in twin.layers for c in layer.get_coord_sym()] + [*Hsym, OMEGA]
            args += [p for ps in params for p in ps] + coupling
            return (
                sym.lambdify(args, list(sym.ImmutableMatrix(A).subs(zero)), "numpy", cse=True),
                sym.lambdify(args, list(V.subs(zero)), "numpy", cse=True),
            )

        fns = _cached_fns((n, Vdc_ex_variable, with_hoe, dipole), compile_fns)
        return (*fns, [complex(v) if np.iscomplexobj(v) else float(v) for v in values])

    def _coupling_values(self) -> list:
        """Numeric J1, J2, ilD (and dipole tensors) in the order of `_symbolic_twin`."""
        dipole = [c for mat in self.dipoleMatrix for c in mat] if self.dipoleMatrix is not None else []
        return [*self.J1, *self.J2, *(c for d in self.ilD for c in d), *dipole]

    def _relax_functions(self):
        """`_row_kernel`s with rows (theta_0, phi_0, ..., Hx, Hy, Hz) -> energy per area [mJ/m^2] and
        (energy, gradient, upper Hessian triangle), plus this solver's parameter values. Compiled once per
        layout (number of layers, dipole coupling) like `_diode_functions`."""
        n = len(self.layers)
        dipole = self.dipoleMatrix is not None
        values = [v for layer in self.layers for v in _energy_layer_values(layer)] + self._coupling_values()

        def compile_fns():
            params = [_symbolic_energy_layer(i) for i in range(n)]
            twin, coupling = _symbolic_twin([LayerSB(_id=i, **_layer_kwargs(p)) for i, p in enumerate(params)], dipole)
            Hsym = sym.symbols("H_x H_y H_z", real=True)
            # mJ/m^2: the scale of the relaxation tolerances
            energy = 1e3 * twin.create_energy(H=sym.ImmutableMatrix(Hsym), volumetric=False)
            coords = [c for layer in twin.layers for c in layer.get_coord_sym()]
            grad = [sym.diff(energy, c) for c in coords]
            hess = [sym.diff(grad[i], coords[j]) for i, j in zip(*np.triu_indices(2 * n))]
            rows, args = [*coords, *Hsym], [*(p for ps in params for p in ps), *coupling]
            return _row_kernel(rows, args, [energy]), _row_kernel(rows, args, [energy, *grad, *hess])

        fns = _cached_fns(("relax", n, dipole), compile_fns)
        return (*fns, np.array(values, float))

    def relax_field_path(
        self,
        Hpath: np.ndarray,
        directions: np.ndarray,
        init: Union[np.ndarray, None] = None,
        tol: float = 1e-9,
        max_iter: int = 60,
        return_hessian: bool = False,
    ):
        """Equilibria along a field sweep, for many field directions at once (hysteresis loops, angular scans).

        The sweep is followed step by step, each step starting from the previous equilibrium, so metastable
        states persist until they lose stability (hysteresis). All directions are relaxed together but
        independently: per direction a saddle-free damped Newton step (|eigenvalues| of the Hessian, at most
        0.3 rad) with its own backtracking line search, so no direction can push another over a barrier.
        A converged point with negative curvature (a saddle, e.g. exactly antiparallel to the field) is
        nudged along that mode, as thermal noise would, at most 3 times per step. A direction whose line
        search fails is at the numerical floor and counts as converged. Theta is kept in [1e-6, pi - 1e-6]
        (trials are clipped before their energy is checked). Points still above `tol` (or at a
        saddle) after `max_iter` iterations, and saddles left after 3 nudges, are kept as they are and counted
        in one RuntimeWarning.
        Energy, gradient and Hessian come from `create_energy` (all terms), compiled once per layout with the
        material parameters as arguments: a new parameter set needs no symbolic work.

        :param Hpath: field magnitudes along the sweep (steps,) [A/m], signed: H = Hpath[k] * direction.
        :param directions: field directions, unit vectors (n, 3) or in-plane angles (n,) [rad].
        :param init: start (n, 2N) or (2N,) as (theta_0, phi_0, theta_1, ...). Default: every layer along
            the first field (in-plane phi of layer i shifted by +-1e-5 rad to break the exact symmetry).
        :param tol: convergence: max |dE/d angle| [mJ/m^2 per rad] of the energy per area.
        :param max_iter: Newton iterations per field step.
        :param return_hessian: also return the energy Hessian at each equilibrium [J/m^2 per rad^2].
        :return: equilibria (steps, n, 2N) as (theta_0, phi_0, theta_1, ...); with `return_hessian`,
            (equilibria, Hessians (steps, n, 2N, 2N)). m_i = (sin t cos p, sin t sin p, cos t).
        """
        if any(layer.coordinate_system != "spherical" for layer in self.layers):
            raise ValueError("relax_field_path: only spherical-coordinate layers are supported")
        energy_fn, egh_fn, values = self._relax_functions()
        dim = 2 * len(self.layers)
        upper = np.triu_indices(dim)
        directions = np.asarray(directions, float)
        if directions.ndim == 1:
            directions = np.column_stack([np.cos(directions), np.sin(directions), np.zeros_like(directions)])
        if directions.ndim != 2 or directions.shape[1] != 3:
            raise ValueError("relax_field_path: directions must be (n, 3) vectors or (n,) angles")
        if not np.all(np.isfinite(directions)):
            raise ValueError("relax_field_path: directions must be finite")
        norm = np.linalg.norm(directions, axis=1, keepdims=True)
        if not np.all(norm > 0):
            raise ValueError("relax_field_path: every direction must be a non-zero vector")
        u = directions / norm
        n = len(u)
        Hpath = np.asarray(Hpath, float)
        if Hpath.ndim != 1 or not len(Hpath):
            raise ValueError("relax_field_path: Hpath must be a non-empty 1-D array of field magnitudes")
        if not np.all(np.isfinite(Hpath)):
            raise ValueError("relax_field_path: Hpath must be finite")
        if init is None:
            start = u if Hpath[0] >= 0 else -u
            theta = np.arccos(np.clip(start[:, 2], -1, 1))
            phi = np.arctan2(start[:, 1], start[:, 0])
            init = np.column_stack([v for i in range(dim // 2) for v in (theta, phi + 1e-5 * (-1) ** i)])

        def clip(x):
            x[:, 0::2] = np.clip(x[:, 0::2], 1e-6, np.pi - 1e-6)
            return x

        x = clip(np.array(np.broadcast_to(init, (n, dim)), float))

        def egh(x, h):
            out = np.empty((len(x), 1 + dim + len(upper[0])))
            egh_fn(np.hstack([x, h]), values, out)
            hess = np.empty((len(x), dim, dim))
            hess[:, upper[0], upper[1]] = hess[:, upper[1], upper[0]] = out[:, 1 + dim :]
            return out[:, 0], out[:, 1 : 1 + dim], hess

        def energy(x, h):
            out = np.empty((len(x), 1))
            energy_fn(np.hstack([x, h]), values, out)
            return out[:, 0]

        out = np.empty((len(Hpath), n, dim))
        hessians = np.empty((len(Hpath), n, dim, dim)) if return_hessian else None
        unconverged = 0
        for k, h in enumerate(Hpath):
            hk = h * u
            act = np.arange(n)  # directions not yet converged at this step
            frozen, nudges = np.zeros(n, bool), np.zeros(n, int)
            for it in range(max_iter + 1):  # the last pass only checks convergence
                e, g, hess = egh(x[act], hk[act])
                lam, vec = np.linalg.eigh(hess)
                done = (np.max(np.abs(g), axis=1) < tol) | frozen[act]
                negative = done & (lam[:, 0] < -1e-9)
                saddle = negative & (nudges[act] < 3)  # cap: a clipped-theta "saddle" never resolves
                unconverged += np.count_nonzero(negative & ~saddle)  # still a saddle after 3 nudges
                nudges[act] += saddle
                keep = ~done | saddle
                act, e, g, lam, vec, saddle = act[keep], e[keep], g[keep], lam[keep], vec[keep], saddle[keep]
                if not len(act) or it == max_iter:
                    break
                step = -np.einsum("nij,nj->ni", vec, np.einsum("nji,nj->ni", vec, g) / np.maximum(np.abs(lam), 1e-6))
                step[saddle] = 1e-3 * vec[saddle, :, 0]
                step *= np.minimum(1.0, 0.3 / np.maximum(np.max(np.abs(step), axis=1), 1e-300))[:, None]
                alpha, test = np.ones(len(act)), ~saddle  # backtracking, only on directions still going uphill
                for _ in range(30):
                    idx = np.flatnonzero(test)
                    if not len(idx):
                        break
                    trial = clip(x[act[idx]] + alpha[idx, None] * step[idx])
                    test[idx] = energy(trial, hk[act[idx]]) > e[idx] + 1e-15 * np.abs(e[idx])
                    alpha[idx[test[idx]]] *= 0.5
                alpha[test] = 0.0
                frozen[act[test]] = True
                x[act] = clip(x[act] + alpha[:, None] * step)
            unconverged += len(act)
            out[k] = x
            if return_hessian:
                hessians[k] = egh(x, hk)[2] / 1e3
        if unconverged:
            warnings.warn(
                f"relax_field_path: {unconverged} of {out.shape[0] * n} (field step, direction) points did not"
                f" converge to tol={tol} in max_iter={max_iter} iterations",
                RuntimeWarning,
                stacklevel=2,
            )
        return (out, hessians) if return_hessian else out

    def linearised_spin_diode_scan(
        self,
        H: np.ndarray,
        frequency: float,
        zero_pos: np.ndarray,
        Vdc_ex_variable: sym.Expr,
        Vdc_ex_value: float = 1.0,
    ) -> np.ndarray:
        """Vectorised `linearised_N_spin_diode` over a field scan, with the symbolic system compiled once.

        :param H: fields (steps, 3) in A/m.
        :param frequency: excitation frequency in Hz.
        :param zero_pos: equilibria (steps, 2N) as (theta_0, phi_0, theta_1, ...), one per field.
        :param Vdc_ex_variable: `LayerDynamic.get_Vp_symbol()` or `LayerDynamic.get_hoe_ex_symbol()`.
        :param Vdc_ex_value: amplitude of the excitation.
        :return: complex amplitudes (steps, 2N); see `spin_diode_mr_channels` for the resistance.
        """
        H, zero_pos = np.atleast_2d(H), np.atleast_2d(zero_pos)
        steps, n = len(H), 2 * len(self.layers)
        A_fn, V_fn, values = self._diode_functions(Vdc_ex_variable)
        args = [*zero_pos.T, *H.T, 2 * np.pi * frequency, *values]
        A = np.stack([np.broadcast_to(e, steps) for e in A_fn(*args)], -1).reshape(steps, n, n)
        V = np.stack([np.broadcast_to(e, steps) for e in V_fn(*args)], -1) * Vdc_ex_value
        return np.linalg.solve(A.astype(complex), V.astype(complex)[..., None])[..., 0]

    def _compute_numerical_inverse(self, A_matrix):
        # Use NumPy for faster matrix inversion
        A_np = np.asarray(A_matrix, dtype=np.complex128)
        A_inv_np = np.linalg.inv(A_np)
        return sym.Matrix(A_inv_np)

    def _compute_A_and_V_matrices(self, n, Vdc_ex_variable, H, frequency):
        A_matrix = sym.zeros(2 * n, 2 * n)
        V_matrix = sym.zeros(2 * n, 1)
        U = self.create_energy(H=H, volumetric=False)
        omega = OMEGA if frequency is None else 2 * sym.pi * frequency
        for i, layer in enumerate(self.layers):
            rhs = layer.rhs_spherical_llg(U / layer.thickness, osc=True)
            alpha_factor = 1 + layer.alpha**2
            V_matrix[2 * i] = sym.diff(rhs[0] * alpha_factor, Vdc_ex_variable)
            V_matrix[2 * i + 1] = sym.diff(rhs[1] * alpha_factor, Vdc_ex_variable)
            theta, phi = layer.get_coord_sym()
            fn_theta = (omega * sym.I * theta - rhs[0]) * alpha_factor
            fn_phi = (omega * sym.I * phi - rhs[1]) * alpha_factor
            # the functions are only valid for that row i (theta) and i + 1 (phi)
            # so we only need to compute the derivatives for the other layers
            # for the other layers, the derivatives are zero
            for j, layer_j in enumerate(self.layers):
                theta_, phi_ = layer_j.get_coord_sym()
                A_matrix[2 * i, 2 * j] = sym.diff(fn_theta, theta_)
                A_matrix[2 * i, 2 * j + 1] = sym.diff(fn_theta, phi_)
                A_matrix[2 * i + 1, 2 * j] = sym.diff(fn_phi, theta_)
                A_matrix[2 * i + 1, 2 * j + 1] = sym.diff(fn_phi, phi_)
        return A_matrix, V_matrix

    @lru_cache(maxsize=1000)  # noqa: B019
    def _compute_A_and_V_matrices_old(self, n, Vdc_ex_variable, H, frequency):
        A_matrix = sym.zeros(2 * n, 2 * n)
        V_matrix = sym.zeros(2 * n, 1)
        U = self.create_energy(H=H, volumetric=False)
        omega = OMEGA if frequency is None else 2 * sym.pi * frequency
        for i, layer in enumerate(self.layers):
            rhs = layer.rhs_spherical_llg(U / layer.thickness, osc=True)
            V_matrix[2 * i] = sym.diff(rhs[0], Vdc_ex_variable)
            V_matrix[2 * i + 1] = sym.diff(rhs[1], Vdc_ex_variable)
            alpha_factor = 1 + layer.alpha**2
            for j, layer_j in enumerate(self.layers):
                theta_, phi_ = layer_j.get_coord_sym()
                A_matrix[2 * i, 2 * j] = -sym.diff(rhs[0], theta_) * alpha_factor
                A_matrix[2 * i + 1, 2 * j + 1] = -sym.diff(rhs[1], phi_) * alpha_factor
                A_matrix[2 * i, 2 * j + 1] = -sym.diff(rhs[0], phi_) * alpha_factor
                A_matrix[2 * i + 1, 2 * j] = -sym.diff(rhs[1], theta_) * alpha_factor
                if i == j:
                    A_matrix[2 * i, 2 * j] += alpha_factor * omega * sym.I
                    A_matrix[2 * i + 1, 2 * j + 1] += alpha_factor * omega * sym.I
        return A_matrix, V_matrix

    def linearised_N_spin_diode(
        self,
        H: Union[VectorObj, np.ndarray],
        frequency: float,
        Vdc_ex_variable: sym.Expr,
        Vdc_ex_value: float,
        zero_pos: np.ndarray,
        phase_shift: float = 0,
        cache_var: str = "H",
        return_complex: bool = False,
    ):
        """Linearised N-spin diode. Use `LayerDynamic.get_Vp_symbol()`
        or `LayerDynamic.get_hoe_ex_symbol()` for Vdc_ex_variable.
        :param H: the external field.
        :param frequency: the frequency of the external field.
        :param Vdc_ex_variable: the variable to use for the excitation (Vp or Hoe).
        :param Vdc_ex_value: the value of the excitation.
        :param zero_pos: the equilibrium position of the system.
        :param phase_shift: the phase shift of the external field.
        :param return_complex: return the complex amplitudes (theta_0, phi_0, theta_1, ...) instead of
            their real part, e.g. to rectify against a current of a different phase.
        :return: the N-spin diode angle variations.
        """
        # allow only if the layers are LayerDynamic
        if not all(isinstance(layer, LayerDynamic) for layer in self.layers):
            raise ValueError("Linearised N-spin diode only works with LayerDynamic.")
        H = VectorObj.from_cartesian(*H) if isinstance(H, np.ndarray) else H

        extra_args = {}
        extra_subs = {}
        if cache_var == "H":
            extra_args["frequency"] = frequency
            Hcart = H.get_cartesian()
            extra_subs = {
                sym.Symbol(r"H_{x}"): Hcart[0],
                sym.Symbol(r"H_{y}"): Hcart[1],
                sym.Symbol(r"H_{z}"): Hcart[2],
            }
        elif cache_var == "f":
            extra_args["H"] = H
            extra_subs = {
                OMEGA: 2 * sym.pi * frequency,
            }

        A_matrix, V_matrix = self._independent_linearised_jacobian_expr(
            Vdc_ex_variable=Vdc_ex_variable,
            Vdc_ex_value=Vdc_ex_value,
            zero_pos=tuple(zero_pos.tolist()),  # for hashing & caching
            **extra_args,
        )
        A_matrix = A_matrix.subs(extra_subs)
        V_matrix = V_matrix.subs(extra_subs)

        A_inv = self._compute_numerical_inverse(A_matrix)
        fstep = A_inv * V_matrix * sym.exp(sym.I * phase_shift)
        fstep = np.asarray(fstep.evalf(), dtype=np.complex128)
        return fstep if return_complex else np.real(fstep)

    def __hash__(self):
        return hash(str(self))

    def __eq__(self, other):
        return str(self) == str(other)
