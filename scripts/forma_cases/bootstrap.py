"""Runs a Forma worker under OCP 7.9. The workers import the array classes
from `OCP.collections`, a module of OCP 8; this gives them the 7.9 classes of
the same arrays and then runs the unchanged script."""
import runpy
import sys
import types

try:
    import OCP.collections  # noqa: F401
except ImportError:
    from OCP.TColgp import TColgp_Array1OfPnt, TColgp_Array1OfPnt2d, TColgp_Array2OfPnt
    from OCP.TColStd import (TColStd_Array1OfInteger, TColStd_Array1OfReal,
                             TColStd_Array2OfReal)

    module = types.ModuleType("OCP.collections")
    module.Array1_gp_Pnt = TColgp_Array1OfPnt
    module.Array1_gp_Pnt2d = TColgp_Array1OfPnt2d
    module.Array2_gp_Pnt = TColgp_Array2OfPnt
    module.Array1_double = TColStd_Array1OfReal
    module.Array2_double = TColStd_Array2OfReal
    module.Array1_int = TColStd_Array1OfInteger
    sys.modules["OCP.collections"] = module

sys.argv = sys.argv[1:]
runpy.run_path(sys.argv[0], run_name="__main__")
