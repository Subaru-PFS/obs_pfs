from typing import TYPE_CHECKING, Optional

import numpy as np
import astropy.io.fits
import fitsio

from astro_metadata_translator import fix_header
from lsst.afw.fits import readMetadata
from lsst.afw.image import ImageF

from pfs.datamodel.utils import astropyHeaderFromDict

from .translator import PfsTranslator

if TYPE_CHECKING:
    from lsst.daf.base import PropertyList

__all__ = ("ImageCube",)


class ImageCube:
    """A cube of images

    The images are stored in a FITS file, with each image in a separate HDU
    (in addition to a header-only primary HDU). The HDUs are named
    ``"IMAGE_<index>"``, where ``<index>`` is a 1-based integer. The image ids outside
    the file are 0-based.
    There is no enforcement of common dimensions or type for the images.

    Images are not read until they are requested, and are cached once read.

    A new image cube can be created with the ``empty`` method, and images can be
    added with the ``__setitem__`` method, before calling ``write`` to save the
    cube to disk.

    This class holds a reference to the FITS file, so be sure to call it within
    a context manager (``with`` statement) to ensure the file is closed. You
    can use an instance of this class as that context manager, or explicitly
    delete the instance to close the file (if ``closeOnDel`` is True).

    Parameters
    ----------
    fits : `astropy.io.fits.HDUList`
        FITS file containing the images.
    metadata : `lsst.daf.base.PropertyList`
        Metadata (FITS header) for the images.
    closeOnDel : `bool`, optional
        If True, close the FITS file when the instance is deleted.
    """
    def __init__(
            self, fits: astropy.io.fits.HDUList, metadata: "PropertyList", closeOnDel: bool = True,
            path: Optional[str] = None
    ) -> None:
        self.fits = fits
        self.metadata = metadata
        self._images: dict[int, ImageF] = {}
        self._closeOnDel = closeOnDel
        # Pixels are read through cfitsio rather than the HDUList above.
        # ``astropy.io.fits`` caches ``hdu.data`` on the HDU permanently, which
        # defeats ``getReadArray``'s contract and pins a whole dark cube in
        # memory; it is also ~1.7x slower per compressed frame. The HDUList is
        # kept for headers, structure and writing, and is never asked for
        # ``.data``.
        self._path = path
        self._reader: Optional[fitsio.FITS] = None

        if self.fits is not None:
            try:
                self.nreads = self.fits[0].header['NREADS']
            except IndexError:
                self.nreads = 0
            except KeyError:
                names = [hdu.name for hdu in self.fits if hdu.name.startswith("IMAGE_")]
                self.nreads = max([self._getHduIndex(name) for name in names]) + 1
        else:
            self.nreads = 0

    def __reduce__(self):
        """How to pickle

        We can't pickle the open file handles. For a cube backed by a file,
        we pickle the path (the file is re-opened when unpickling) along with
        any images that have been read or set; for an in-memory cube, we pickle
        the images.
        """
        fits = None if self._path is not None else self.fits
        return _unpickleImageCube, (
            type(self),
            self._path,
            fits,
            self.metadata,
            self._images,
            self.nreads,
            self._closeOnDel,
        )

    @property
    def reader(self) -> Optional[fitsio.FITS]:
        """The cfitsio reader for the backing file, or None if in memory."""
        if self._reader is None and self._path is not None:
            self._reader = fitsio.FITS(self._path)
        return self._reader

    def _readHduArray(self, index: int) -> np.ndarray:
        """Read one image from the file, without caching it anywhere."""
        name = self._getHduName(index)
        reader = self.reader
        if reader is None:
            # In-memory cube (``empty``/``fromCube``): no file to read from.
            return self.fits[name].data.astype(np.float32, copy=False)
        try:
            hdu = reader[name]
        except Exception as exc:
            # cfitsio reports a missing extension its own way; callers rely on
            # a missing read raising KeyError, which is how a dark that is
            # shorter than the ramp gets caught rather than passing silently.
            raise KeyError(name) from exc
        return np.asarray(hdu.read(), dtype=np.float32)

    def _closeReader(self) -> None:
        if self._reader is not None:
            self._reader.close()
            self._reader = None

    def __enter__(self) -> "ImageCube":
        """Enter context"""
        return self

    def __exit__(self, exc_type, exc_value, traceback) -> None:
        """Exit context"""
        self._closeReader()
        self.fits.close()

    def __del__(self):
        """Delete object"""
        self._closeReader()
        if self._closeOnDel:
            self.fits.close()

    @classmethod
    def empty(cls, metadata: "PropertyList") -> "ImageCube":
        """Construct an empty cube

        Parameters
        ----------
        metadata : `lsst.daf.base.PropertyList`
            Metadata (FITS header) for the images.

        Returns
        -------
        cube : `ImageCube`
            An empty cube.
        """
        return cls(astropy.io.fits.HDUList(), metadata)

    @classmethod
    def fromFile(cls, path: str) -> "ImageCube":
        """Construct from a file

        To ensure the file is closed, it is recommended to use the instance
        returned from this method as a context manager, e.g.: ::
            with ImageCube.fromFile(path) as cube:
                # do something with cube

        Parameters
        ----------
        path : `str`
            Path to the FITS file.

        Returns
        -------
        cube : `ImageCube`
            The image cube.
        """
        fits = astropy.io.fits.open(path)
        metadata = readMetadata(path, 0)
        fix_header(metadata, translator_class=PfsTranslator, filename=path)
        return cls(fits, metadata, path=path)

    @classmethod
    def fromCube(cls, data: np.ndarray, metadata: "PropertyList") -> "ImageCube":
        """Construct ourselves from a data cube

        Note: this does *not* copy the data

        Parameters
        ----------
        data : `np.ndarray`
            The data to load from.
        metadata : `lsst.daf.base.PropertyList`
            Metadata (FITS header) for the images.

        Returns
        -------
        cube : `ImageCube`
            The image cube.
        """

        self = cls.empty(metadata)
        for i in range(len(data)):
            self[i] = ImageF(data[i].astype(np.float32, copy=False))
        self.nreads = len(data)
        return self

    def flush(self) -> None:
        """Flush the cache"""
        self._images.clear()

    @classmethod
    def _getHduName(cls, index: int) -> str:
        """Return the name of the HDU for the image of interest

        The HDU name is ``"IMAGE_<N>"``, where ``<N>`` is a 1-based integer.

        Parameters
        ----------
        index : `int`
            The index of the image. 0-based.

        Returns
        -------
        hduName : `str`
            The name of the HDU.
        """
        return f"IMAGE_{index+1}"

    @classmethod
    def _getHduIndex(cls, hduName: str) -> int:
        """Return the index of the image of interest

        The HDU name is ``"IMAGE_<N>"``, where ``<N>`` is a 1-based integer.
        The read index is 0-based.

        Parameters
        ----------
        hduName : `str`
            The name of the HDU.

        Returns
        -------
        index : `int`
            The index of the image. 0-based
        """
        return int(hduName.split("_")[-1])-1

    def __getitem__(self, index: int) -> ImageF:
        """Return the image for the given index"""
        if index in self._images:
            return self._images[index]
        image = ImageF(self._readHduArray(index))
        self._images[index] = image
        return image

    def __setitem__(self, index: int, image: ImageF) -> None:
        """Add the image for the given index"""
        if not isinstance(index, int):
            raise ValueError(f"Index must be an integer, not {index!r}")
        self._images[index] = image

    def getNumReads(self) -> int:
        """Return the number of images in the cube.

        Sugar to match the method name in PfsRaw
        """
        return self.nreads

    def readAll(self) -> None:
        """Read all images into cache"""
        for hdu in self.fits[1:]:
            index = self._getHduIndex(hdu.name)
            self[index] = ImageF(self._readHduArray(index))

    def getReadArray(self, index: int) -> np.ndarray:
        """Return the image for the given index, but do *not* cache it if it is not already cached

        Parameters
        ----------
        index : `int`
            The index of the image. 0-based.

        Returns
        -------
        image : `np.ndarray`
            The image.
        """
        if index in self._images:
            return self._images[index].array
        return self._readHduArray(index)

    def getImageCube(self, nreads: Optional[int] = None) -> np.ndarray:
        """Return the image cube as a 3D numpy array, trying not to cache new reads.

        The images are stacked along the first axis, so the shape of the
        returned array is (nreads, height, width).

        Parameters
        ----------
        nreads : `int`
            The number of reads to return. If None, return all reads.

        Returns
        -------
        imageCube : `np.ndarray`
            The (nreads, height, width) ndarray.
        """

        if nreads is None:
            nreads = self.nreads
        if nreads <= 0:
            return np.empty((0, 0, 0), dtype=np.float32)
        first = self.getReadArray(0)
        ret = np.empty((nreads, *first.shape), dtype=np.float32)
        ret[0] = first
        for i in range(1, nreads):
            ret[i] = self.getReadArray(i)
        return ret

    def writeFits(self, path: str) -> None:
        """Write the images

        Note that we only write images that have been explicitly read or set.

        Parameters
        ----------
        path : `str`
            Path to the output FITS file.
        """
        fits = astropy.io.fits.HDUList()

        header = astropyHeaderFromDict(self.metadata)
        header['NREADS'] = self.nreads
        fits.append(astropy.io.fits.PrimaryHDU(data=None, header=header))
        for index in sorted(self._images):
            fits.append(astropy.io.fits.CompImageHDU(self._images[index].array, name=self._getHduName(index)))
        with open(path, "wb") as fd:
            fits.writeto(fd)

    @classmethod
    def writeCubeData(cls, path: str, data: np.ndarray, metadata: "PropertyList") -> None:
        """Directly write the data to a FITS file

        Parameters
        ----------
        path : `str`
            Path to the output FITS file.
        data : `np.ndarray`
            The data to write.
        metadata : `lsst.daf.base.PropertyList`
            Metadata (FITS header) for the images.
        """

        with astropy.io.fits.open(path, mode='append') as fits:
            header = astropyHeaderFromDict(metadata)
            header['NREADS'] = len(data)
            phdu = astropy.io.fits.PrimaryHDU(data=None, header=header)
            fits.append(phdu)
            for i in range(len(data)):
                imHdu = astropy.io.fits.CompImageHDU(data[i], name=cls._getHduName(i))
                fits.append(imHdu)
                fits.flush()

    @classmethod
    def readFits(cls, path: str) -> "ImageCube":
        """Read the FITS file

        Parameters
        ----------
        path : `str`
            Path to the FITS file.

        Returns
        -------
        cube : `ImageCube`
            The image cube.
        """
        return cls.fromFile(path)


def _unpickleImageCube(
    cls: type[ImageCube],
    path: Optional[str],
    fits: Optional[astropy.io.fits.HDUList],
    metadata: "PropertyList",
    images: dict[int, ImageF],
    nreads: int,
    closeOnDel: bool,
) -> ImageCube:
    """Construct an ImageCube when unpickling

    Parameters
    ----------
    cls : `type`
        Class to construct.
    path : `str` or `None`
        Path to the FITS file backing the cube, or `None` for an in-memory
        cube.
    fits : `astropy.io.fits.HDUList` or `None`
        FITS file for an in-memory cube, or `None` for a file-backed cube.
    metadata : `lsst.daf.base.PropertyList`
        Metadata (FITS header) for the images.
    images : `dict` [`int`, `lsst.afw.image.ImageF`]
        Images that have been read or set.
    nreads : `int`
        Number of images in the cube.
    closeOnDel : `bool`
        Close the FITS file when the instance is deleted?

    Returns
    -------
    cube : `ImageCube`
        Unpickled cube.
    """
    if path is not None:
        fits = astropy.io.fits.open(path)
    self = cls(fits, metadata, closeOnDel=closeOnDel, path=path)
    self._images.update(images)
    self.nreads = nreads
    return self
