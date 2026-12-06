"""IBScript - a small language for astronomical simulations.

    import ibscript
    ibscript.run_source('''
        system "Two body" {
          body Sun   { mass 1 Msun }
          body Earth { mass 3e-6 Msun; orbit Sun { a 1 AU } }
        }
        simulate 5 yr step 1 day using leapfrog
        report elements of Earth
    ''')
"""
from .errors import (AssertionFailed, IBScriptError, LexError, ParseError, PhysicsError,
                     RuntimeError_, UnitError)
from .interpreter import Interpreter, check_source, run_file, run_source
from .parser import parse
from .units import Quantity, quantity

__version__ = "1.0.0"
__all__ = [
    "run_source", "run_file", "check_source", "parse", "Interpreter",
    "Quantity", "quantity", "IBScriptError", "LexError", "ParseError",
    "UnitError", "PhysicsError", "RuntimeError_", "AssertionFailed", "__version__",
]
