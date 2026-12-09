"""AST node definitions for IBScript."""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional, Tuple


@dataclass
class Node:
    line: int = 0
    col: int = 0


# --- expressions -----------------------------------------------------------
@dataclass
class Literal(Node):
    value: Any = None            # a units.Quantity


@dataclass
class VectorLit(Node):
    parts: List[Any] = field(default_factory=list)


@dataclass
class Name(Node):
    name: str = ""


@dataclass
class Unary(Node):
    op: str = ""
    operand: Any = None


@dataclass
class Binary(Node):
    op: str = ""
    left: Any = None
    right: Any = None


@dataclass
class ListLit(Node):
    items: List[Any] = field(default_factory=list)


@dataclass
class Index(Node):
    base: Any = None
    index: Any = None


@dataclass
class Call(Node):
    func: str = ""
    args: List[Any] = field(default_factory=list)


@dataclass
class Attribute(Node):
    """`Earth.position` - a dotted path used by record/plot targets."""
    path: List[str] = field(default_factory=list)


# --- declarations ----------------------------------------------------------
@dataclass
class Prop(Node):
    """One `keyword value...` line inside a block."""
    key: str = ""
    value: Any = None            # expression or None
    extra: Dict[str, Any] = field(default_factory=dict)


@dataclass
class BodyDecl(Node):
    name: str = ""
    props: List[Prop] = field(default_factory=list)


@dataclass
class SystemDecl(Node):
    name: str = ""
    units: Dict[str, str] = field(default_factory=dict)
    bodies: List[BodyDecl] = field(default_factory=list)
    options: List[Prop] = field(default_factory=list)
    template: str = ""           # `system Pair(1 AU, 0.1)`: build from a template
    args: List[Any] = field(default_factory=list)


@dataclass
class SystemTemplate(Node):
    name: str = ""
    params: List[str] = field(default_factory=list)
    types: List[Any] = field(default_factory=list)
    decl: Any = None             # the SystemDecl it builds


@dataclass
class StarDecl(Node):
    name: str = ""
    props: List[Prop] = field(default_factory=list)


@dataclass
class PopulationDecl(Node):
    name: str = ""
    props: List[Prop] = field(default_factory=list)


@dataclass
class InUnits(Node):
    """`expr in km/s` inside a print: show a value in a chosen unit."""
    expr: Any = None
    label: str = ""
    factor: float = 1.0
    dims: Any = None


@dataclass
class PlanetDecl(Node):
    """A planet designed from the inside out."""
    name: str = ""
    props: List[Prop] = field(default_factory=list)
    blocks: Dict[str, List[Prop]] = field(default_factory=dict)


@dataclass
class ObserverDecl(Node):
    props: List[Prop] = field(default_factory=list)


# --- statements ------------------------------------------------------------
@dataclass
class LetStmt(Node):
    name: str = ""
    value: Any = None


@dataclass
class SimulateStmt(Node):
    system: Optional[str] = None
    duration: Any = None
    step: Any = None
    integrator: str = "leapfrog"
    sample: Any = None
    softening: Any = None
    until: Any = None            # stop condition, checked at every snapshot
    options: Dict[str, Any] = field(default_factory=dict)
    events: List[Any] = field(default_factory=list)  # `on COND { }` blocks


@dataclass
class Event(Node):
    condition: Any = None
    body: List[Any] = field(default_factory=list)
    once: bool = False


@dataclass
class BurnStmt(Node):
    """`burn Probe 2 km/s prograde [relative to Earth]`."""
    body: str = ""
    dv: Any = None
    direction: str = ""          # prograde, retrograde, radial, inward, normal, antinormal
    ref: Optional[str] = None


@dataclass
class SetBodyStmt(Node):
    """`set Probe.velocity = (...)`."""
    body: str = ""
    field: str = ""              # position or velocity
    value: Any = None


@dataclass
class StopStmt(Node):
    """`stop`, inside an `on` block: end the run here."""


@dataclass
class RecordStmt(Node):
    targets: List[Attribute] = field(default_factory=list)
    every: Any = None
    path: str = ""


@dataclass
class RecordExpr(Node):
    """An expression column of a `record`: evaluated at every snapshot."""
    expr: Any = None             # an expression, or InUnits
    label: Optional[str] = None


@dataclass
class PlotStmt(Node):
    kind: str = ""
    subjects: List[str] = field(default_factory=list)
    path: str = ""
    options: Dict[str, Any] = field(default_factory=dict)


@dataclass
class AnimateStmt(Node):
    kind: str = "orbits"
    subjects: List[str] = field(default_factory=list)
    path: str = ""
    options: Dict[str, Any] = field(default_factory=dict)


@dataclass
class ViewStmt(Node):
    kind: str = "orbits"
    subjects: List[str] = field(default_factory=list)
    path: str = ""
    options: Dict[str, Any] = field(default_factory=dict)


@dataclass
class ReportStmt(Node):
    kind: str = ""
    subjects: List[str] = field(default_factory=list)
    options: Dict[str, Any] = field(default_factory=dict)


@dataclass
class ObserveStmt(Node):
    kind: str = ""
    subjects: List[str] = field(default_factory=list)
    around: Optional[str] = None
    path: Optional[str] = None
    options: Dict[str, Any] = field(default_factory=dict)


@dataclass
class ForStmt(Node):
    name: str = ""
    start: Any = None
    stop: Any = None
    step: Any = None
    count: Any = None
    values: List[Any] = field(default_factory=list)
    body: List[Any] = field(default_factory=list)
    parallel: Any = None
    more: List[Any] = field(default_factory=list)   # further ForStmt specs: a grid
    repeat: bool = False         # written `repeat N { }`: trials 1..N


@dataclass
class FitParam(Node):
    name: str = ""
    low: Any = None              # a uniform (or log-uniform) prior: low to high
    high: Any = None
    log: bool = False
    prior: Any = None            # or a Gaussian prior: an `x +- s` expression
    start: Any = None            # where the walkers begin, if not across the prior


@dataclass
class FitStmt(Node):
    params: List[Any] = field(default_factory=list)
    options: Dict[str, Any] = field(default_factory=dict)
    path: Optional[str] = None
    body: List[Any] = field(default_factory=list)


@dataclass
class LikelihoodStmt(Node):
    kind: str = "value"          # value, rv or transits
    value: Any = None
    subjects: List[str] = field(default_factory=list)
    around: Optional[str] = None
    path: Optional[str] = None   # the data


@dataclass
class IfStmt(Node):
    branches: List[Any] = field(default_factory=list)  # (condition, [statements])
    otherwise: Optional[List[Any]] = None


@dataclass
class TypeSpec(Node):
    kind: str = "dims"           # dims, text, body, list or any
    dims: Any = None             # for kind "dims"
    label: str = ""              # as written: "length", "km/s"


@dataclass
class FunctionDef(Node):
    name: str = ""
    params: List[str] = field(default_factory=list)
    body: Any = None             # an expression
    types: List[Any] = field(default_factory=list)   # a TypeSpec or None per parameter
    returns: Any = None          # a TypeSpec or None


@dataclass
class SeedStmt(Node):
    value: Any = None


@dataclass
class AssertStmt(Node):
    condition: Any = None
    message: Any = None          # an expression, usually a string


@dataclass
class IncludeStmt(Node):
    path: str = ""
    alias: str = ""              # `include "lib.ibs" as lib`


@dataclass
class Logical(Node):
    """`a and b`, `a or b`, `not a` - short-circuiting."""
    op: str = ""
    left: Any = None
    right: Any = None


@dataclass
class CollectStmt(Node):
    columns: List[Any] = field(default_factory=list)   # (label, expression)
    path: str = ""


@dataclass
class PrintStmt(Node):
    parts: List[Any] = field(default_factory=list)


@dataclass
class Program(Node):
    statements: List[Any] = field(default_factory=list)
