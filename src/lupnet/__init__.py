"""LuPNet - Lung Perfusion Network model.

Two symmetric binary trees (pulmonary arterial/venous and airway) that share
their N = 2^G terminal lung units. Units are lost (fibrotic or honeycomb) with a
hazard that depends on surfactant loss, collapse and neighbours (and on
tidal strain if beta > 0); after every step the vascular tree
remodels by a local shear set-point rule (one target law for every vessel with law="shared"), the
breathing pattern is re-chosen by minimum mechanical power, and O2 exchange is
solved unit by unit.
"""
__version__ = "0.5.0"
from .params import Params
from .lung import Lung

__all__ = ["Params", "Lung", "__version__"]
