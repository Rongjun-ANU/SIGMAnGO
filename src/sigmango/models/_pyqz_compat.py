"""Adapt a verified local pyqz 0.8.4.0 installation for Python 3.

Read statements and messages from the installed files. Only the syntax
changes and the replacement contour backend belong to this adapter.
The converted files must match the validated runtime byte for byte.
"""

import re
from textwrap import indent


def _sub(source, pattern, replacement, label, *, expected=1):
    updated, count = re.subn(pattern, replacement, source, flags=re.MULTILINE)
    if count != expected:
        raise RuntimeError(
            f"pyqz runtime patch {label!r} expected {expected} source matches, "
            f"but found {count}."
        )
    return updated


def _aliases(source, **counts):
    for name, expected in counts.items():
        replacement = "np.inf" if name == "infty" else name
        source = _sub(source, rf"np\.{name}\b", replacement, name, expected=expected)
    return source


def _print_call(match):
    """Retain the local message and any continued formatting arguments."""
    margin, expression, continuation = match.groups()
    expression = expression.rstrip()
    if continuation:
        expression += "\n" + continuation
    # Separate the second argument of the elapsed-time message.
    expression = re.sub(r"',(?=\w)", "', ", expression)
    return f"{margin}print({expression})"


def _unpack_parameters(match):
    """Move tuple unpacking from the function signature into its body."""
    name, parameters = match.groups()
    fields = "\n     ".join(line.strip() for line in parameters.splitlines())
    return f"def {name}(args):\n    ({fields}) = args"


def _guard_divisions(match):
    margin = match[1]
    guard = "with np.errstate(divide='ignore', invalid='ignore'):"
    return margin + guard + "\n" + indent(match[0], "    ")


# The old private Matplotlib contour API disappeared. Use the validated
# serial contourpy path, preserving the estimator and contour level.
_CONTOURS = """\
            contour_generator = contourpy.contour_generator(
                x=QZs_grid[qzs[0]], y=QZs_grid[qzs[1]], z=gridZ, name='serial'
            )
            paths = [Path(vertices) for vertices in
                     contour_generator.lines(pyqzm.PDF_cont_level)]
            npaths = len(paths)"""


def patch(filename: str, source: str) -> str:
    """Convert only the modules verified by compatibility.model_runtime."""
    if filename not in ("__init__.py", "pyqz_tools.py", "pyqz.py"):
        return source
    source = _sub(source, r"^from (pyqz_\w+) ", r"from .\1 ", "relative version import")
    if filename == "__init__.py":
        return _sub(
            source, r"^from (\w+) import \*.*$", r"from .\1 import * # Runtime Python-3 overlay",
            "package relative import",
        )

    tools = filename == "pyqz_tools.py"
    source = _sub(
        source, r"^import (pyqz_\w+ as \w+)$", r"from . import \1",
        "relative module imports", expected=1 if tools else 2,
    )
    source = _sub(
        source, r"^( +)print (.+?)(?:\\\n(.+))?$", _print_call,
        "print statements", expected=5 if tools else 8,
    )
    if tools:
        return _aliases(source, int=4, float=2, str=12)

    source = _aliases(source, int=4, float=1, str=3, infty=2)
    source = _sub(source, r"^import matplotlib\._cntr\b.*$", "import contourpy", "contour backend")
    source = _sub(
        source, r"^def (\w+)\(\(([\w, \n]+)\)\):$", _unpack_parameters,
        "tuple parameter unpacking",
    )
    source = _sub(source, r"^( +nlines = .*)/2$", r"\1//2", "integer line count")
    source = _sub(source, r"^( +\w+ = )(map\(.+\)) *$", r"\1list(\2)", "eager map results")
    source = _sub(
        source, r"^ +xv,yv = np\.meshgrid\((?s:.*?)^ +\(p,path\) in enumerate.*$",
        _CONTOURS, "contour extraction",
    )
    return _sub(
        source, r"^( +)check1 = .*\\\n.+\n\1check2 = .*\\\n.+$",
        _guard_divisions, "zero-dispersion warning guard",
    )
