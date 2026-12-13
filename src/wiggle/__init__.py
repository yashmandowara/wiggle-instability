"""Simulations of the wiggle instability of galactic spiral shocks with PLUTO.

Reproduces the setup of Mandowara, Sormani, Sobacchi & Klessen (2022),
"The physical origin and the properties of arm spurs/feathers in local
simulations of the wiggle instability", MNRAS 513, 5052.
"""

from .params import PhysicalParams
from .steady_state import ShockNotFoundError, SteadyState, solve_steady_state

__all__ = ["PhysicalParams", "ShockNotFoundError", "SteadyState", "solve_steady_state"]
__version__ = "1.0.0"
