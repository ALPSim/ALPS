# ALPS Project: Algorithms and Libraries for Physics Simulations
# Copyright (C) 2026 by the ALPS collaboration
# SPDX-License-Identifier: MIT
"""RealObservable and friends: observables of <alps/alea/observables.hpp>
under the names they had in ALPS 3.1, for Python simulations such as the code-01 tutorials.
"""

import numpy as _np

from .cxx import pyalea_c as _alea
from .cxx.pyngshdf5_c import hdf5_archive_impl as _archive_type
from .pytools import hdf5_name_encode as _encode

__all__ = ["RealObservable", "RealVectorObservable",
           "RealTimeSeriesObservable", "RealVectorTimeSeriesObservable"]


class RealObservable:
    """Measurements of a number, with binning analysis and bins for functions
    of results. ``observable << value`` adds a measurement; ``save(filename)``
    writes the result to ``/simulation/results/<name>``."""
    _vector = False

    def __init__(self, name, bins=0):
        self._name = name
        self._bins = bins
        create = (_alea.createRealVectorObservable if self._vector
                  else _alea.createRealObservable)
        self._observable = create(name, bins)

    @property
    def name(self):
        return self._name

    def __lshift__(self, value):
        if self._vector:
            value = _np.ascontiguousarray(value, dtype=float)
        elif not isinstance(value, (int, float)):
            value = float(value)
        self._observable << value
        return self

    def __deepcopy__(self, memo):
        out = type(self)(self._name, self._bins)
        out._observable.merge(self._observable)
        return out

    def __repr__(self):
        return self._name

    def _result(self):
        return _alea.observable2result(self._observable)

    def _numbers(self, name):
        values = _np.asarray(getattr(self._result(), name))
        return values if self._vector else values[0]

    @property
    def count(self):
        return self._observable.count

    @property
    def mean(self):
        return self._numbers("mean_vector")

    @property
    def error(self):
        return self._numbers("error_vector")

    @property
    def tau(self):
        return self._numbers("tau_vector")

    @property
    def variance(self):
        return self._numbers("variance_vector")

    @property
    def converged_errors(self):
        """0 converged, 1 maybe converged, 2 not converged."""
        return _np.asarray(self._result().converged_vector, dtype=_np.int32) if self._vector \
            else int(self._result().converged_vector[0])

    def result(self):
        """The result, as an MCScalarData or MCVectorData."""
        from ._mcdata import MCScalarData, MCVectorData
        return (MCVectorData if self._vector else MCScalarData)._wrap(self._result())

    def save(self, filename):
        """Write the result to ``/simulation/results/<name>`` in the file
        ``filename``, or at the context of an archive given instead."""
        from .hdf5 import archive
        if isinstance(filename, _archive_type):
            self._result().save(filename)
            return
        with archive(filename, "a") as ar:
            ar["/simulation/results/" + _encode(self._name)] = self._result()


class RealVectorObservable(RealObservable):
    """Measurements of a vector, all of the size of the first."""
    _vector = True


class _TimeSeries:
    """Keeps every sample. The result has them as its bins of one sample, for
    the time series functions of pyalps.alea; the error is that of the binning
    analysis, and functions of results use longer bins."""

    def __init__(self, name, bins=0):
        super().__init__(name, bins)
        self._samples = []
        self._series = None         # the result for the samples so far

    def __lshift__(self, value):
        super().__lshift__(value)
        self._samples.append(_np.array(value, dtype=float) if self._vector else float(value))
        self._series = None
        return self

    def __deepcopy__(self, memo):
        out = super().__deepcopy__(memo)
        out._samples = list(self._samples)
        return out

    def _result(self):
        if self._series is None:
            create = (_alea.createRealVectorObservable if self._vector
                      else _alea.createRealObservable)
            observable = create(self._name, len(self._samples))
            if self._samples:
                observable.extend(_np.array(self._samples).reshape(len(self._samples), -1))
            self._series = _alea.observable2result(observable)
        return self._series


class RealTimeSeriesObservable(_TimeSeries, RealObservable):
    """A RealObservable that keeps the time series."""


class RealVectorTimeSeriesObservable(_TimeSeries, RealVectorObservable):
    """A RealVectorObservable that keeps the time series."""
