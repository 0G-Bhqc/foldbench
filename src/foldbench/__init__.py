"""foldbench: a reproduction layer for structure-prediction scoring.

Every number foldbench emits is traceable to frozen inputs, fixed code and an
explicit convention.  foldbench does not rerun models and never fits a
parameter; it rescores published prediction artifacts and attributes
differences between conventions.
"""

__version__ = "0.3.0"
