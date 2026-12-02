#!/usr/bin/env python3

"""
Shared DR/DL axis ranges for the publication figures
====================================================

Figure 2 panel C fixes the one DR and DL scale every figure draws on, so a gene,
a term or a module lands at the same coordinates in every panel. The figure
scripts import these tuples instead of deriving limits from their own data.

A point outside the window is not drawn: the final figures unclip scatter
markers, so an off-limit marker would land outside its axes. ``inside_limits``
returns the mask that keeps clouds and example sets inside the shared window.
"""

import numpy as np

DR_AXIS_LIMITS = (-1.5, 0.3)
DL_AXIS_LIMITS = (0.0, 10.0)


def inside_limits(dr: np.ndarray, dl: np.ndarray) -> np.ndarray:
    """Return the mask of points inside the shared DR/DL window."""
    return (
        (dr >= DR_AXIS_LIMITS[0])
        & (dr <= DR_AXIS_LIMITS[1])
        & (dl >= DL_AXIS_LIMITS[0])
        & (dl <= DL_AXIS_LIMITS[1])
    )
