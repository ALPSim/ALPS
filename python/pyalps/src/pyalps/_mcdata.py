# ALPS Project: Algorithms and Libraries for Physics Simulations
# Copyright (C) 2026 by the ALPS collaboration
# SPDX-License-Identifier: MIT
"""MCScalarData and MCVectorData: Monte Carlo results with errors.

A value is the sum of two independent parts:

- a result of ``<alps/alea/observables.hpp>`` (bound in ``pyalps.cxx.pyalea_c``), for
  values measured or loaded from a file. Functions of results with bins
  propagate errors by the jackknife over the bins, so correlations between
  observables of one simulation are kept.
- a linear dependence on independent numbers with errors, made with
  ``MCScalarData(mean, error)`` or ``MCVectorData(mean, error)``. Functions of
  them propagate errors to first order and remember which numbers a value
  depends on, so that ``x + x`` has twice the error of ``x`` and ``x - x``
  none, as in the ``uncertainties`` package.

A result without bins, such as one read from XML, enters functions like such a
number, but its correlation with other results is not known: functions of two of
them are refused, unless one is exact, with an error of 0.
"""

import copy as _copy
import numbers as _numbers
import operator as _operator

import numpy as _np
from scipy import sparse as _sparse

from .cxx import pyalea_c as _results
from .cxx.pyngshdf5_c import hdf5_archive_impl as _archive_type

__all__ = ["MCScalarData", "MCVectorData"]


class _Source:
    """An independent number (or vector of numbers) with these errors."""
    __slots__ = ("sigma",)

    def __init__(self, sigma):
        self.sigma = sigma


class _Unbinned(_Source):
    """The numbers of the result `core`, which has no bins."""
    __slots__ = ("core",)

    def __init__(self, core, sigma):
        super().__init__(sigma)
        self.core = core

    def __eq__(self, other):
        return isinstance(other, _Unbinned) and self.core is other.core

    def __hash__(self):
        return id(self.core)


_REMEDY = ("If they are independent, combine numbers with errors, "
           "MCScalarData(x.mean, x.error) or MCVectorData(x.mean, x.error).")


def _refuse_unknown_correlations(core, grad):
    """Raise if errors would be added up of numbers that may be correlated."""
    unbinned = [source for source in grad if isinstance(source, _Unbinned)]
    if not unbinned:
        return
    several = core is not None or len(unbinned) > 1
    if not several:
        matrix = grad[unbinned[0]]
        entries = matrix != 0
        several = _np.any(_np.asarray(entries.sum(axis=1)) > 1)
    if several:
        raise ValueError("the correlation of a result that has no bins with another result, or "
                         "between its components, is not known. " + _REMEDY)


def _vector(values):
    out = _np.array(values, dtype=float, ndmin=1)
    if out.ndim != 1:
        raise ValueError("means and errors must be numbers or one-dimensional")
    return out


# A gradient is a matrix with a row per component of the value and a column per
# component of the source. It is sparse for long vectors, where a dense one
# would need memory quadratic in the length.

def _identity(n):
    return _np.eye(n) if n <= 32 else _sparse.identity(n, format="csr")


def _scale_rows(factors, matrix):
    """factors[i] * matrix[i]; a matrix of one row stands for equal rows."""
    if matrix.shape[0] == 1 and len(factors) != 1:
        matrix = matrix[_np.zeros(len(factors), dtype=int)]
    if _sparse.issparse(matrix):
        return _sparse.diags(factors, format="csr") @ matrix
    return factors[:, None] * matrix


def _is_zero(matrix):
    return matrix.count_nonzero() == 0 if _sparse.issparse(matrix) else not _np.any(matrix)


def _squared_errors(matrix, sigma):
    """The squared error of each row, for independent errors `sigma`."""
    if _sparse.issparse(matrix):
        entries = matrix.tocoo()
        return _np.bincount(entries.row, (entries.data * sigma[entries.col]) ** 2, matrix.shape[0])
    # An entry of 0 means independent, also if the error is infinite.
    return (_np.where(matrix == 0, 0.0, matrix) ** 2
            * _np.where(matrix == 0, 0.0, sigma) ** 2).sum(axis=1)


def _is_numeric(x):
    """Is `x` a real number, or a list or array of real numbers?"""
    if isinstance(x, (str, bytes)) or x is None:
        return False
    return isinstance(x, _numbers.Real) or _np.asarray(x).dtype.kind in "biuf"


def _elementwise(x):
    """An array whose entries are numbers or MCScalarData."""
    if isinstance(x, MCScalarData):
        items, shape = [x], ()
    elif isinstance(x, MCVectorData):
        items, shape = list(x), (len(x),)
    else:
        return x
    out = _np.empty(len(items), dtype=object)
    out[:] = items
    return out.reshape(shape)


class _MCData:
    """Common implementation; see the module documentation."""

    def __array_ufunc__(self, ufunc, method, *inputs, **kwargs):
        # numpy functions and operators of arrays: np.sqrt(x), array * x. An
        # array of objects or of several dimensions is combined entry by entry.
        if method == "__call__" and not kwargs:
            if len(inputs) == 1 and ufunc in _UFUNC_UNARY:
                return self._unary(_UFUNC_UNARY[ufunc])
            if len(inputs) == 2 and ufunc in _UFUNC_BINARY:
                other = inputs[1] if inputs[0] is self else inputs[0]
                if isinstance(other, _MCData) or (_is_numeric(other) and _np.ndim(other) <= 1):
                    return (self._binary(other, _UFUNC_BINARY[ufunc]) if inputs[0] is self
                            else self._binary(other, _UFUNC_BINARY[ufunc], True))
        return getattr(ufunc, method)(*[_elementwise(x) for x in inputs], **kwargs)

    def _operator(self, other, op, reflected=False):
        if isinstance(other, _MCData):
            return self._binary(other, op, reflected)
        if isinstance(other, (list, tuple)):
            other = _np.array(other)
        if _is_numeric(other) and _np.ndim(other) <= 1:
            return self._binary(other, op, reflected)
        if isinstance(other, _np.ndarray) and other.dtype.kind in "biufO":
            a, b = _elementwise(self), other
            return _PYTHON[op](b, a) if reflected else _PYTHON[op](a, b)
        return NotImplemented

    def _init(self, core=None, mean=None, grad=None, count=0):
        self._core = core
        self._mean = mean
        self._grad = {} if grad is None else grad
        self._count = count

    def _set(self, other):
        self._init(other._core, other._mean, other._grad, other._count)
        return self

    # ---- construction -------------------------------------------------

    @classmethod
    def _make(cls, core=None, mean=None, grad=None, count=0):
        out = cls.__new__(cls)
        out._init(core, mean, grad, count)
        return out

    @classmethod
    def _wrap(cls, core):
        """A value of the measured or loaded result `core`."""
        if core.count == 0:
            return cls._make(mean=_np.zeros(0 if cls is MCVectorData else 1))
        if cls is MCScalarData and core.size != 1:
            raise TypeError("a result with %d components is not a MCScalarData" % core.size)
        return cls._make(core=core)

    # ---- numbers ------------------------------------------------------

    def _empty(self):
        """No measurements: a new MCScalarData(), or an observable without samples."""
        return self._core is None and self._count == 0

    def _means(self):
        if self._core is not None:
            return _np.asarray(self._core.mean_vector, dtype=float)
        if self._empty():
            raise RuntimeError("No measurements available.")
        return self._mean

    def _size(self):
        return len(self._means())

    def _errors(self):
        n = self._size()
        square = _np.zeros(n)
        if self._core is not None:
            square += _np.asarray(self._core.error_vector) ** 2
        for source, g in self._grad.items():
            square += _np.broadcast_to(_squared_errors(g, source.sigma), (n,))
        return _np.sqrt(square)

    def _measured(self, name):
        if self._core is None:
            return _np.full(self._size(), _np.nan)
        return _np.asarray(getattr(self._core, name), dtype=float)

    @property
    def count(self):
        """Number of samples of a measured result; 1 for a number with an error."""
        return self._core.count if self._core is not None else self._count

    @property
    def bins(self):
        """Bin means of the measured part, one row per bin for a vector."""
        if self._core is None or not self._core.has_bins:
            return _np.zeros((0,) if self._scalar else (0, self._size()))
        matrix = _np.asarray(self._core.bin_matrix)
        return matrix[:, 0].copy() if self._scalar else matrix

    @property
    def has_bins(self):
        """Can the value enter functions together with other results?"""
        return self._core is None or bool(self._core.has_bins)

    # ---- arithmetic ---------------------------------------------------

    @staticmethod
    def _operand(x):
        if isinstance(x, _MCData):
            return x
        return MCVectorData._make(mean=_vector(x), count=1)

    def _kind(self, other):
        scalar = self._scalar and (other._scalar if isinstance(other, _MCData)
                                   else _np.ndim(other) == 0)
        return MCScalarData if scalar else MCVectorData

    @staticmethod
    def _combine(terms, n):
        """Sum of d_k * G_k over the operands' gradients, d_k of shape (n,)."""
        grad = {}
        for derivative, g in terms:
            derivative = _np.asarray(derivative, dtype=float)
            keep = _np.all(derivative == 1.0)
            if keep and not grad and all(m.shape[0] == n for m in g.values()):
                grad = dict(g)      # quick, for long sums
                continue
            for source, matrix in g.items():
                part = matrix if keep and matrix.shape[0] == n else _scale_rows(derivative, matrix)
                if source in grad:
                    part = grad[source] + part
                if _is_zero(part):
                    grad.pop(source, None)
                else:
                    grad[source] = part
        return grad

    def _has_unbinned(self):
        return any(isinstance(source, _Unbinned) for source in self._grad)

    def _first_order(self):
        """The value with a result that has no bins as numbers with errors."""
        core = self._core
        if core is None or core.has_bins:
            return self
        sigma = _np.asarray(core.error_vector, dtype=float)
        grad = dict(self._grad)
        if _np.any(sigma):
            # Components without an error are exact.
            grad[_Unbinned(core, sigma)] = _scale_rows((sigma != 0).astype(float), _identity(len(sigma)))
        return type(self)._make(mean=self._means(), grad=grad, count=core.count)

    def _binary(self, other, op, reflected=False):
        kind = self._kind(other)
        a, b = self, self._operand(other)
        if reflected:
            a, b = b, a
        # A result without bins scales and shifts by numbers as a result.
        if b._core is not None and (op == "div" or a._core is not None or a._has_unbinned()):
            b = b._first_order()
        if a._core is not None and (b._core is not None or b._has_unbinned()):
            a = a._first_order()
        f, da, db = _BINARY[op]
        ma, mb = a._means(), b._means()
        if len(ma) != len(mb) and 1 not in (len(ma), len(mb)):
            raise ValueError("operands of %d and %d components do not combine" % (len(ma), len(mb)))
        mean = _np.asarray(f(ma, mb), dtype=float)
        n = len(mean)
        grad = self._combine([(_np.broadcast_to(da(ma, mb), (n,)), a._grad),
                              (_np.broadcast_to(db(ma, mb), (n,)), b._grad)], n)
        _refuse_unknown_correlations(a._core if a._core is not None else b._core, grad)
        if a._core is None and b._core is None:
            return kind._make(mean=mean, grad=grad, count=max(a._count, b._count))
        if a._core is not None and b._core is not None:
            try:
                core = _PYTHON[op](a._core, b._core)
            except ValueError as e:
                raise ValueError("%s. %s" % (e, _REMEDY)) from None
        elif op == "div" and b._core is not None:
            core = _results.transform(lambda x: f(ma, x), [b._core])
        else:
            measured, x = (a, mb) if a._core is not None else (b, ma)
            x = _np.broadcast_to(x, (n,))
            scale = {"add": 1.0, "mul": x, "div": 1.0 / x if op == "div" else None,
                     "sub": 1.0 if measured is a else -1.0}[op]
            shift = {"add": x, "sub": -x if measured is a else x}.get(op, 0.0)
            core = measured._linear(range(n) if measured._size() == n else [0] * n,
                                    scale, shift, kind is MCScalarData)
        return kind._make(core=core, grad=grad)

    def _linear(self, components, scale, shift, scalar):
        """These components of the measured result, scaled and shifted; exact."""
        components = list(components)
        scale, shift = (_np.broadcast_to(x, (len(components),)).tolist() for x in (scale, shift))
        return _results.linear(self._core, components, scale, shift, scalar)

    def _unary(self, op, *args):
        if op != "neg" and self._core is not None and not self._core.has_bins:
            return self._first_order()._unary(op, *args)
        f, df = _UNARY[op]
        m = self._means()
        grad = self._combine([(df(m, *args), self._grad)], len(m))
        if self._core is None:
            return type(self)._make(mean=_np.asarray(f(m, *args), dtype=float),
                                    grad=grad, count=self._count)
        if op == "neg":
            core = -self._core
        else:
            core = _results.transform(lambda x: f(x, *args), [self._core])
        return type(self)._make(core=core, grad=grad)

    def __add__(self, other): return self._operator(other, "add")
    def __radd__(self, other): return self._operator(other, "add", True)
    def __sub__(self, other): return self._operator(other, "sub")
    def __rsub__(self, other): return self._operator(other, "sub", True)
    def __mul__(self, other): return self._operator(other, "mul")
    def __rmul__(self, other): return self._operator(other, "mul", True)
    def __truediv__(self, other): return self._operator(other, "div")
    def __rtruediv__(self, other): return self._operator(other, "div", True)

    def _in_place(self, value, other):
        """As in ALPS 3.1, other references see the new value, except where a
        vector is combined with a number. A number combined with an array or a
        vector becomes one, which leaves the number itself as it was."""
        number = other._scalar if isinstance(other, _MCData) else _np.ndim(other) == 0
        if type(value) is not type(self) or (number and not self._scalar):
            return value
        return self._set(value)

    def __iadd__(self, other): return self._in_place(self + other, other)
    def __isub__(self, other): return self._in_place(self - other, other)
    def __imul__(self, other): return self._in_place(self * other, other)
    def __itruediv__(self, other): return self._in_place(self / other, other)

    def __pos__(self): return type(self)._make(self._core, self._mean, dict(self._grad), self._count)
    def __neg__(self): return self._unary("neg")
    def __abs__(self): return self._unary("abs")

    def __pow__(self, exponent):
        if not isinstance(exponent, _numbers.Real):
            return NotImplemented
        return self._unary("pow", float(exponent))

    def sq(self): return self._unary("sq")
    def cb(self): return self._unary("cb")
    def sqrt(self): return self._unary("sqrt")
    def cbrt(self): return self._unary("cbrt")
    def exp(self): return self._unary("exp")
    def log(self): return self._unary("log")
    def sin(self): return self._unary("sin")
    def cos(self): return self._unary("cos")
    def tan(self): return self._unary("tan")
    def asin(self): return self._unary("asin")
    def acos(self): return self._unary("acos")
    def atan(self): return self._unary("atan")
    def sinh(self): return self._unary("sinh")
    def cosh(self): return self._unary("cosh")
    def tanh(self): return self._unary("tanh")
    def asinh(self): return self._unary("asinh")
    def acosh(self): return self._unary("acosh")
    def atanh(self): return self._unary("atanh")

    # ---- copies, merging, files ---------------------------------------

    def __copy__(self):
        return +self

    def __deepcopy__(self, memo):
        # The copy depends on the same numbers as the original: x - copy(x) is 0.
        return +self

    def merge(self, other):
        """Add the measurements of an independent run, in place."""
        if other._empty():
            return self
        if self._empty():
            return self._set(+other)
        if self._core is not None and other._core is not None and not self._grad and not other._grad:
            self._core = _results.join([self._core, other._core])
            return self
        if self._core is None and other._core is None:
            total = self._count + other._count
            merged = (self * self._count + other * other._count) / total
            merged._count = total
            return self._set(merged)
        raise ValueError("measurements and numbers with errors cannot be merged")

    def _result(self):
        """The value as a result, to write to a file."""
        if self._core is not None and not self._grad:
            return self._core
        if self._core is not None:
            raise ValueError("a function of measured results and numbers with errors cannot be "
                             "written; write its parts")
        return _results.stored(list(self._means()), list(self._errors()), self._count,
                               self._scalar)

    def save(self, filename, observable_name=None):
        """Write to the path ``observable_name`` in the file ``filename``. An
        archive can be given instead of a file name, and is written at its
        context if there is no path."""
        target, path, result = filename, observable_name, self._result()
        if isinstance(target, _archive_type):
            if path is not None:
                target[path] = result
            else:
                result.save(target)
            return
        from .hdf5 import archive
        with archive(target, "a") as ar:
            ar[path] = result

    def load(self, filename, observable_name=None):
        """Read from the path ``observable_name`` in the file ``filename``. An
        archive can be given instead of a file name, and is read at its context
        if there is no path."""
        source, path = filename, observable_name
        core = _results.result()
        if isinstance(source, _archive_type):
            if path is None:
                core.load(source)
            else:
                context = source.context
                full = path if path.startswith("/") else context.rstrip("/") + "/" + path
                source.set_context(full)
                try:
                    core.load(source)
                finally:
                    source.set_context(context)
        else:
            from .hdf5 import archive
            with archive(source, "r") as ar:
                ar.set_context(path)
                core.load(ar)
        return self._set(type(self)._wrap(core))

    # ---- printing -----------------------------------------------------

    def _lines(self, spec):
        if self._empty():
            return ["No measurements available."]
        return ["%s +/- %s" % (format(m, spec), format(e, spec))
                for m, e in zip(self._means(), self._errors())]


class MCScalarData(_MCData):
    """A number with an error: ``MCScalarData(mean, error)``, or the result
    of an observable from a file (see ``load``)."""
    _scalar = True

    def __init__(self, mean=None, error=0.0):
        if mean is None:
            self._init(mean=_np.zeros(1))
            return
        mean, error = float(mean), float(error)
        grad = {_Source(_np.array([error])): _np.ones((1, 1))} if error else {}
        self._init(mean=_np.array([mean]), grad=grad, count=1)

    @property
    def mean(self): return float(self._means()[0])

    @property
    def error(self): return float(self._errors()[0])

    @property
    def tau(self): return float(self._measured("tau_vector")[0])

    @property
    def variance(self): return float(self._measured("variance_vector")[0])

    def __repr__(self):
        return self._lines("g")[0]

    def __format__(self, spec):
        return self._lines(spec)[0]


class MCVectorData(_MCData):
    """Numbers with errors, ``MCVectorData(means, errors)``, independent of
    each other, or the result of a vector observable from a file."""
    _scalar = False

    def __init__(self, mean=None, error=None):
        if mean is None:
            self._init(mean=_np.zeros(0))
            return
        mean = _vector(mean)
        error = _np.zeros(len(mean)) if error is None else _vector(error)
        if len(error) != len(mean):
            raise ValueError("%d means but %d errors" % (len(mean), len(error)))
        grad = {_Source(error): _identity(len(mean))} if _np.any(error) else {}
        self._init(mean=mean, grad=grad, count=1)

    @property
    def mean(self): return self._means().copy()

    @property
    def error(self): return self._errors()

    @property
    def tau(self): return self._measured("tau_vector")

    @property
    def variance(self): return self._measured("variance_vector")

    def __len__(self):
        return 0 if self._empty() else self._size()

    @property
    def shape(self): return (len(self),)

    def tolist(self):
        """A list of the components, each an MCScalarData."""
        return list(self)

    def sum(self, axis=None, dtype=None, out=None):
        """The sum of all components, also for ``numpy.sum``."""
        if axis not in (None, 0, -1) or dtype is not None or out is not None:
            raise TypeError("the sum of an MCVectorData is over all components")
        if self._core is not None and not self._core.has_bins:
            return self._first_order().sum()
        n = self._size()
        ones = _np.ones((1, n))
        grad = {}
        for source, g in self._grad.items():
            total = n * g if g.shape[0] == 1 and n != 1 else _np.asarray(ones @ g)
            if not _is_zero(total):
                grad[source] = total
        _refuse_unknown_correlations(self._core, grad)
        if self._core is None:
            return MCScalarData._make(mean=_np.array([self._mean.sum()]), grad=grad, count=self._count)
        core = _results.transform(lambda x: [x.sum()], [self._core])
        return MCScalarData._make(core=core, grad=grad)

    def _select(self, indices, kind):
        indices = list(indices)
        grad = {s: g[indices if g.shape[0] > 1 else [0] * len(indices)]
                for s, g in self._grad.items()}
        if self._core is None:
            return kind._make(mean=self._mean[indices], grad=grad, count=self._count)
        if not indices:
            return kind._make(mean=_np.zeros(0), count=self.count)
        core = self._linear(indices, 1.0, 0.0, kind is MCScalarData)
        return kind._make(core=core, grad=grad)

    def __getitem__(self, key):
        # Everything that selects from a one-dimensional numpy array
        if isinstance(key, list) and not key:
            key = slice(0, 0)
        indices = _np.arange(len(self))[key]
        if _np.ndim(indices) == 0:
            return self._select([int(indices)], MCScalarData)
        if indices.ndim != 1:
            raise IndexError("an MCVectorData has one dimension")
        return self._select(indices.tolist(), MCVectorData)

    def __iter__(self):
        return (self[i] for i in range(len(self)))

    def __eq__(self, other):
        if not isinstance(other, MCVectorData):
            return NotImplemented
        return (_np.array_equal(self._means(), other._means())
                and _np.array_equal(self._errors(), other._errors()))

    __hash__ = None

    def __contains__(self, value):
        if not isinstance(value, MCScalarData):
            return False
        return any(m == value.mean and e == value.error
                   for m, e in zip(self._means(), self._errors()))

    def __repr__(self):
        return "\n".join(self._lines("g"))

    def __format__(self, spec):
        return "\n".join(self._lines(spec))


def _cbrt_derivative(x):
    return 1.0 / (3.0 * _np.cbrt(x) ** 2)


_BINARY = {
    "add": (lambda a, b: a + b, lambda a, b: 1.0, lambda a, b: 1.0),
    "sub": (lambda a, b: a - b, lambda a, b: 1.0, lambda a, b: -1.0),
    "mul": (lambda a, b: a * b, lambda a, b: b, lambda a, b: a),
    "div": (lambda a, b: a / b, lambda a, b: 1.0 / b, lambda a, b: -a / (b * b)),
}

_PYTHON = {
    "add": _operator.add, "sub": _operator.sub, "mul": _operator.mul, "div": _operator.truediv,
}

_UFUNC_BINARY = {
    _np.add: "add", _np.subtract: "sub", _np.multiply: "mul", _np.divide: "div",
}

_UNARY = {
    "neg": (lambda x: -x, lambda x: -_np.ones_like(x)),
    # At 0 the error is that of the number, not 0.
    "abs": (_np.abs, lambda x: _np.where(x < 0, -1.0, 1.0)),
    "pow": (lambda x, e: x ** e, lambda x, e: e * x ** (e - 1.0)),
    "sq": (lambda x: x * x, lambda x: 2.0 * x),
    "cb": (lambda x: x * x * x, lambda x: 3.0 * x * x),
    "sqrt": (_np.sqrt, lambda x: 0.5 / _np.sqrt(x)),
    "cbrt": (_np.cbrt, _cbrt_derivative),
    "exp": (_np.exp, _np.exp),
    "log": (_np.log, lambda x: 1.0 / x),
    "sin": (_np.sin, _np.cos),
    "cos": (_np.cos, lambda x: -_np.sin(x)),
    "tan": (_np.tan, lambda x: 1.0 / _np.cos(x) ** 2),
    "asin": (_np.arcsin, lambda x: 1.0 / _np.sqrt(1.0 - x * x)),
    "acos": (_np.arccos, lambda x: -1.0 / _np.sqrt(1.0 - x * x)),
    "atan": (_np.arctan, lambda x: 1.0 / (1.0 + x * x)),
    "sinh": (_np.sinh, _np.cosh),
    "cosh": (_np.cosh, _np.sinh),
    "tanh": (_np.tanh, lambda x: 1.0 - _np.tanh(x) ** 2),
    "asinh": (_np.arcsinh, lambda x: 1.0 / _np.sqrt(x * x + 1.0)),
    "acosh": (_np.arccosh, lambda x: 1.0 / _np.sqrt(x * x - 1.0)),
    "atanh": (_np.arctanh, lambda x: 1.0 / (1.0 - x * x)),
}

_UFUNC_UNARY = {
    _np.negative: "neg", _np.absolute: "abs", _np.fabs: "abs", _np.square: "sq",
    _np.sqrt: "sqrt", _np.cbrt: "cbrt", _np.exp: "exp", _np.log: "log",
    _np.sin: "sin", _np.cos: "cos", _np.tan: "tan",
    _np.arcsin: "asin", _np.arccos: "acos", _np.arctan: "atan",
    _np.sinh: "sinh", _np.cosh: "cosh", _np.tanh: "tanh",
    _np.arcsinh: "asinh", _np.arccosh: "acosh", _np.arctanh: "atanh",
}
