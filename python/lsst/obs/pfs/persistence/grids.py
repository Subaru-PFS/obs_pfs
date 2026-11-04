"""Grids: the granularity a model parameter varies over, and its expansion to pixels.

Dose, state, prediction and correction are always per pixel. A model's
coefficients need not be: each parameter declares a grid mapping image pixels
to the units it varies over, from one value per pixel to one for the whole
detector, or arbitrary groups such as fibre traces. The engine expands every
parameter to the pixels of the row band it is processing before calling the
model, so a model sees per-pixel arrays and never handles grids itself.

A parameter's trailing axes are its units: ``(ny, nx)`` for a `BlockGrid`,
``(nLabel,)`` for a `LabelGrid`. Any leading axes (e.g. one value per trap
class) are the parameter's own and pass through expansion unchanged.

In FITS, each parameter is an image HDU named after it whose header records
the grid (``GRIDTYPE`` = ``BLOCK`` with ``GRIDBY``, ``GRIDBX``; or ``LABEL``
with ``GRIDLABS`` naming the HDU that holds the labels). Label maps shared by
several parameters are written once.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Mapping, Sequence, Tuple, Union

import numpy as np
from astropy.io import fits

__all__ = ("BlockGrid", "LabelGrid", "Grid", "Parameter", "expandParameters",
           "parametersToHdus", "parametersFromHdus", "nativeArray")


class BlockGrid:
    """Regular blocks of ``by`` image rows by ``bx`` image columns.

    ``BlockGrid(1, 1)`` is per pixel, ``BlockGrid(32, 1)`` a span (one
    column, 32 rows), ``BlockGrid(4096, 1)`` a column and
    ``BlockGrid(4096, 4096)`` global on an H4. Blocks at the image's far
    edges may be partial.

    Parameters
    ----------
    by, bx : `int`
        Block height (image rows) and width (image columns), positive.
    """

    gridType = "BLOCK"
    nUnitAxes = 2

    def __init__(self, by: int, bx: int) -> None:
        by, bx = int(by), int(bx)
        if by < 1 or bx < 1:
            raise ValueError(f"block sizes must be positive, got ({by}, {bx})")
        self.by = by
        self.bx = bx

    def __repr__(self) -> str:
        return f"BlockGrid({self.by}, {self.bx})"

    def __eq__(self, other: object) -> bool:
        return isinstance(other, BlockGrid) and (self.by, self.bx) == (other.by, other.bx)

    def __hash__(self) -> int:
        return hash((self.gridType, self.by, self.bx))

    def unitShape(self, shape: Tuple[int, int]) -> Tuple[int, int]:
        """Number of blocks ``(ny, nx)`` covering an image of ``shape``."""
        height, width = shape
        return (-(-height//self.by), -(-width//self.bx))

    def expand(self, values: np.ndarray, shape: Tuple[int, int], rows: slice) -> np.ndarray:
        """Values at each pixel of image rows ``rows``; see `Parameter.expand`."""
        unitShape = self.unitShape(shape)
        if values.shape[-2:] != unitShape:
            raise ValueError(f"{self} on an image of {shape} needs trailing axes {unitShape}, "
                             f"got {values.shape}")
        start, stop, _ = rows.indices(shape[0])
        iy = np.arange(start, stop)//self.by
        ix = np.arange(shape[1])//self.bx
        return np.asarray(values[..., iy, :][..., ix], dtype=float)

    def toHeader(self, header: fits.Header) -> None:
        """Record the grid in a parameter HDU's header."""
        header["GRIDTYPE"] = (self.gridType, "parameter grid: regular blocks")
        header["GRIDBY"] = (self.by, "block height, image rows")
        header["GRIDBX"] = (self.bx, "block width, image columns")


class LabelGrid:
    """Arbitrary groups of pixels, from an integer label per pixel.

    Parameters
    ----------
    labels : `np.ndarray`
        ``(H, W)`` integer group of each pixel, ``0 .. nLabel - 1``, or -1
        for a pixel in no group. Expanded parameters are NaN there.
    """

    gridType = "LABEL"
    nUnitAxes = 1

    def __init__(self, labels: np.ndarray) -> None:
        labels = np.asarray(labels)
        if labels.ndim != 2 or not np.issubdtype(labels.dtype, np.integer):
            raise ValueError(f"labels must be a 2-d integer array, got {labels.dtype} {labels.shape}")
        if np.any(labels < -1):
            raise ValueError("labels must be -1 (no group) or non-negative")
        self.labels = np.asarray(labels, dtype=np.int32)
        self.nLabel = int(self.labels.max()) + 1 if self.labels.size else 0

    def __repr__(self) -> str:
        return f"LabelGrid(shape={self.labels.shape}, nLabel={self.nLabel})"

    def __eq__(self, other: object) -> bool:
        return isinstance(other, LabelGrid) and np.array_equal(self.labels, other.labels)

    __hash__ = None  # mutable array contents

    def unitShape(self, shape: Tuple[int, int]) -> Tuple[int]:
        """``(nLabel,)``; ``shape`` must be the labels' shape."""
        self._checkShape(shape)
        return (self.nLabel,)

    def expand(self, values: np.ndarray, shape: Tuple[int, int], rows: slice) -> np.ndarray:
        """Values at each pixel of image rows ``rows``; see `Parameter.expand`."""
        unitShape = self.unitShape(shape)
        if values.shape[-1:] != unitShape:
            raise ValueError(f"{self} needs a trailing axis of {unitShape}, got {values.shape}")
        labels = self.labels[rows]
        out = np.asarray(values, dtype=float)[..., np.maximum(labels, 0)]
        out[..., labels < 0] = np.nan
        return out

    def toHeader(self, header: fits.Header, labelsName: str) -> None:
        """Record the grid in a parameter HDU's header."""
        header["GRIDTYPE"] = (self.gridType, "parameter grid: labelled groups")
        header["GRIDLABS"] = (labelsName, "HDU holding the (H, W) labels")

    def _checkShape(self, shape: Tuple[int, int]) -> None:
        if tuple(shape) != self.labels.shape:
            raise ValueError(f"labels are {self.labels.shape} but the image is {tuple(shape)}")


Grid = Union[BlockGrid, LabelGrid]


@dataclass
class Parameter:
    """A model parameter: its values and the grid they vary over.

    Attributes
    ----------
    values : `np.ndarray`
        The parameter's own leading axes followed by the grid's unit axes.
    grid : `BlockGrid` or `LabelGrid`
        How pixels map to units.
    """

    values: np.ndarray
    grid: Grid

    def __post_init__(self) -> None:
        self.values = np.asarray(self.values)
        if self.values.ndim < self.grid.nUnitAxes:
            raise ValueError(f"{self.grid} needs at least {self.grid.nUnitAxes} trailing axes, "
                             f"got {self.values.shape}")

    @property
    def leadingShape(self) -> Tuple[int, ...]:
        """The parameter's own axes, before the grid's (`tuple`)."""
        return self.values.shape[:self.values.ndim - self.grid.nUnitAxes]

    def expand(self, shape: Tuple[int, int], rows: slice = slice(None)) -> np.ndarray:
        """The parameter at every pixel of a band of image rows.

        Parameters
        ----------
        shape : `tuple` of `int`
            ``(H, W)`` of the whole image.
        rows : `slice`
            Image rows of the band; the whole image by default.

        Returns
        -------
        values : `np.ndarray`
            ``leadingShape + (nRows, W)`` float64; NaN at pixels a
            `LabelGrid` puts in no group.

        Raises
        ------
        ValueError
            If the values' unit axes do not fit the grid on this image.
        """
        return self.grid.expand(self.values, tuple(shape), rows)


def expandParameters(parameters: Mapping[str, Parameter], shape: Tuple[int, int],
                     rows: slice = slice(None)) -> Dict[str, np.ndarray]:
    """Expand every parameter to the pixels of a band; see `Parameter.expand`."""
    return {name: parameter.expand(shape, rows) for name, parameter in parameters.items()}


def parametersToHdus(parameters: Mapping[str, Parameter],
                     labelsPrefix: str = "LABELS") -> List[fits.ImageHDU]:
    """One image HDU per parameter, named after it, then each label map once.

    Values are written at their own dtype, so a round trip is bit-for-bit.
    Label maps are named ``labelsPrefix``, ``labelsPrefix + "2"``, ...; two
    calls writing into one file need different prefixes.
    """
    hdus = []
    labelHdus: List[Tuple[LabelGrid, fits.ImageHDU]] = []
    for name, parameter in parameters.items():
        hdu = fits.ImageHDU(data=parameter.values, name=name.upper())
        hdu.header["PARNAME"] = (name, "parameter name")
        grid = parameter.grid
        if isinstance(grid, LabelGrid):
            labelsHdu = next((h for g, h in labelHdus if g is grid), None)
            if labelsHdu is None:
                labelsName = labelsPrefix + (str(len(labelHdus) + 1) if labelHdus else "")
                labelsHdu = fits.ImageHDU(data=grid.labels, name=labelsName)
                labelHdus.append((grid, labelsHdu))
            grid.toHeader(hdu.header, labelsHdu.name)
        else:
            grid.toHeader(hdu.header)
        hdus.append(hdu)
    return hdus + [h for _, h in labelHdus]


def parametersFromHdus(hdus: fits.HDUList, names: Sequence[str]) -> Dict[str, Parameter]:
    """Read the named parameters written by `parametersToHdus`.

    Parameters sharing a label map on write share one `LabelGrid` on read.
    """
    labelGrids: Dict[str, LabelGrid] = {}
    out = {}
    for name in names:
        hdu = hdus[name.upper()]
        header = hdu.header
        gridType = header["GRIDTYPE"]
        if gridType == BlockGrid.gridType:
            grid: Grid = BlockGrid(header["GRIDBY"], header["GRIDBX"])
        elif gridType == LabelGrid.gridType:
            labelsName = header["GRIDLABS"]
            if labelsName not in labelGrids:
                labelGrids[labelsName] = LabelGrid(np.asarray(hdus[labelsName].data))
            grid = labelGrids[labelsName]
        else:
            raise ValueError(f"parameter {name!r} has an unknown grid type {gridType!r}")
        out[name] = Parameter(nativeArray(hdu.data), grid)
    return out


def nativeArray(data: np.ndarray) -> np.ndarray:
    """A copy of FITS image data in native byte order, values unchanged."""
    return np.array(data, dtype=data.dtype.newbyteorder("="))
