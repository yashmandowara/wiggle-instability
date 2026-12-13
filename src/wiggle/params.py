"""Physical parameters of one simulation."""

from __future__ import annotations

from dataclasses import asdict, dataclass


@dataclass(frozen=True)
class PhysicalParams:
    """Parameters of the local spiral-arm model (paper Sect. 2, units Omega_0 = 1).

    Attributes:
        lx: Box size along x, i.e. the spacing between spiral arms L_x.
        cs: Isothermal sound speed c_s.
        phi0: Amplitude of the spiral potential, Phi_s = phi0 * cos(2 pi x / lx).
        q: Shear parameter (0 = no shear, 1 = flat rotation curve, 1.5 = Keplerian).
        omega: Rotation frequency Omega_0.
        fx: External force along x.
        fy: External force along y (F in the paper).
    """

    lx: float
    cs: float
    phi0: float
    q: float = 0.0
    omega: float = 1.0
    fx: float = 0.0
    fy: float = 1.0

    def __post_init__(self) -> None:
        if self.lx <= 0:
            raise ValueError(f"lx must be positive, got {self.lx}")
        if self.cs <= 0:
            raise ValueError(f"cs must be positive, got {self.cs}")
        if self.omega <= 0:
            raise ValueError(f"omega must be positive, got {self.omega}")

    @property
    def label(self) -> str:
        """Short run name, e.g. ``L1.0_cs0.6_phi0.25`` or ``L1.0_cs0.6_phi0.25_q1.5``."""
        name = f"L{self.lx:g}_cs{self.cs:g}_phi{self.phi0:g}"
        if self.q != 0.0:
            name += f"_q{self.q:g}"
        return name

    def as_dict(self) -> dict[str, float]:
        return asdict(self)
