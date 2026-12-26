"""pyalps.alea after the C++ ALEA bindings: exact numbers for the NumPy time
series functions, and how errors combine."""

import numpy as np
import pytest

import pyalps
from pyalps import alea


def test_autocorrelation_of_an_exact_series():
    x = np.array([1., -1., 1., -1., 1., -1.])
    series = alea.MCScalarTimeseries(x)
    # mean 0, variance 6/5; lag i sums (6 - i) products of (-1)^i
    expected = [(-1) ** i * (6 - i) / (1.2 * (6 - i)) for i in (1, 2, 3)]
    np.testing.assert_allclose(alea.autocorrelation(series, _distance=3).timeseries(), expected)
    # stops at the first value below 0.5 times the first (-5/6): lag 2 is 5/6
    np.testing.assert_allclose(alea.autocorrelation(series, _limit=0.5).timeseries(), expected[:1])

    vector = alea.MCVectorTimeseries(np.column_stack([x, 2 * x]))
    np.testing.assert_allclose(alea.autocorrelation(vector, _distance=2).timeseries(),
                               np.column_stack([expected[:2], expected[:2]]))


def test_cuts_share_the_measurements():
    series = alea.MCScalarTimeseries(np.array([1., .8, .5, .3, .1]))
    head = alea.cut_head(series, _distance=2)
    assert isinstance(head, alea.MCScalarTimeseriesView)
    np.testing.assert_array_equal(head.timeseries(), [.5, .3, .1])
    np.testing.assert_array_equal(alea.cut_tail(head, _distance=-1).timeseries(), [.5])
    # up to and including the first value <= 0.5 times the first
    np.testing.assert_array_equal(alea.cut_head(series, _limit=0.5).timeseries(), [.3, .1])
    np.testing.assert_array_equal(alea.cut_tail(series, _limit=0.5).timeseries(), [1., .8, .5])


def test_exponential_fit_recovers_an_exact_exponential():
    lags = np.arange(1, 11)
    correlation = alea.MCScalarTimeseries(0.9 * np.exp(-lags / 3.))
    fit = alea.exponential_autocorrelation_time(correlation, _from=2, _to=8)
    assert isinstance(fit, alea.StdPairDouble)
    assert fit.first == pytest.approx(0.9)
    assert fit.second == pytest.approx(-1. / 3.)
    ranged = alea.exponential_autocorrelation_time(correlation, _max=0.8, _min=0.1)
    assert (ranged.first, ranged.second) == pytest.approx((0.9, -1. / 3.))
    tail = (0.9 * 3.) * np.exp(-10.5 / 3.)
    assert alea.integrated_autocorrelation_time(correlation, fit) == \
        pytest.approx(correlation.timeseries().sum() + tail)


def test_binning_error_is_that_of_a_real_observable():
    samples = np.random.default_rng(3).normal(size=1024)
    observable = alea.RealObservable("x")
    for sample in samples:
        observable << sample
    assert alea.error(samples, alea.binning) == observable.error
    assert observable.mean == pytest.approx(samples.mean(), rel=1e-12)


def test_numbers_with_errors_remember_what_they_depend_on():
    a = alea.MCScalarData(2.0, 0.1)
    b = alea.MCScalarData(3.0, 0.2)
    assert (a + a).error == pytest.approx(0.2)
    assert (a - a).error == 0.0
    assert (a * b / a).error == pytest.approx(0.2)
    assert (a + b).error == pytest.approx(np.hypot(0.1, 0.2))
    vector = alea.MCVectorData([1.0, 2.0], [0.1, 0.1])
    assert (vector[0] - vector[0]).error == 0.0
    assert (vector[0] + vector[1]).error == pytest.approx(np.hypot(0.1, 0.1))
    assert (vector * a - a * vector).error == pytest.approx([0.0, 0.0])


def test_measured_results_combine_by_jackknife():
    rng = np.random.default_rng(5)
    observable = alea.RealVectorObservable("x")
    for sample in rng.normal(size=(4096, 2)):
        observable << sample
    x = observable.result()
    assert x.has_bins and x.count == 4096
    assert (x - x).error == pytest.approx([0.0, 0.0], abs=1e-15)
    np.testing.assert_allclose((2 * x + 1).error, 2 * x.error, rtol=1e-12)
    # A number with an error is independent of the measurements.
    c = alea.MCScalarData(1.0, 0.5)
    np.testing.assert_allclose((x[0] + c).error, np.hypot(x.error[0], 0.5), rtol=1e-12)


def test_functions_of_a_result_without_bins(tmp_path):
    path = str(tmp_path / "stored.h5")

    def loaded(value, name):
        value.save(path, "/simulation/results/" + name)
        result = type(value)()
        result.load(path, "/simulation/results/" + name)
        assert not result.has_bins
        return result

    a = loaded(alea.MCScalarData(2.0, 0.1), "a")
    assert (3 * a - 1).error == pytest.approx(0.3)
    assert (a / alea.MCScalarData(4.0, 0.2)).error == pytest.approx(np.hypot(0.1 / 4, 2 * 0.2 / 16))
    # To first order, and a value stays correlated with itself.
    assert a.sqrt().error == pytest.approx(0.05 / np.sqrt(2))
    assert (1 / a).error == pytest.approx(0.1 / 4)
    assert (a + a).error == pytest.approx(0.2)
    assert (a * a / a - a).error == pytest.approx(0, abs=1e-15)
    # The correlation with other results is not known, unless one is exact.
    b, volume = loaded(alea.MCScalarData(3.0, 0.2), "b"), loaded(alea.MCScalarData(8.0), "V")
    measured = alea.RealObservable("x")
    for sample in np.random.default_rng(3).normal(1, 1, size=1024):
        measured << sample
    x = measured.result()
    for wrong in (lambda: a + b, lambda: a.sq() * b.sq(), lambda: x * a, lambda: a.sq() / x):
        with pytest.raises(ValueError, match="correlation.*MCScalarData"):
            wrong()
    assert (a * volume).error == pytest.approx(0.8)
    assert (x / volume).error == pytest.approx(x.error / 8)
    # The same holds for the components of a vector.
    v = loaded(alea.MCVectorData([1.0, 2.0], [0.1, 0.0]), "v")
    assert (v * v).error == pytest.approx([0.2, 0])
    assert v.sum().error == pytest.approx(0.1)
    w = loaded(alea.MCVectorData([1.0, 2.0], [0.1, 0.1]), "w").sq()
    with pytest.raises(ValueError, match="correlation"):
        w.sum()
    with pytest.raises(ValueError, match="correlation"):
        w[0] + w[1]


def test_functions_of_a_loaded_function(tmp_path):
    path = str(tmp_path / "function.h5")
    observable = alea.RealObservable("E")
    for sample in np.random.default_rng(4).normal(3, 1, size=8192):
        observable << sample
    energy = observable.result()
    squared = energy * energy
    squared.save(path, "/simulation/results/E2")
    energy.save(path, "/simulation/results/E")
    loaded, e = alea.MCScalarData(), alea.MCScalarData()
    loaded.load(path, "/simulation/results/E2")
    e.load(path, "/simulation/results/E")
    assert (loaded.mean, loaded.error) == pytest.approx((squared.mean, squared.error))
    assert loaded.log().error == pytest.approx(squared.log().error, rel=1e-3)
    # The correlation with the measured result is kept.
    assert (loaded / e).error == pytest.approx(e.error, rel=1e-3)
    with pytest.raises(RuntimeError, match="no bins of its own"):
        loaded.bins


def test_numpy_operands_and_functions():
    a, b = alea.MCScalarData(2.0, 0.1), alea.MCScalarData(3.0, 0.2)
    objects = np.array([a, b], dtype=object)
    for product in (objects * a, a * objects):
        assert [p.mean for p in product] == [4.0, 6.0]
        assert product[0].error == pytest.approx(0.4)
    assert (np.ones((2, 3)) * a).shape == (2, 3)
    assert np.sqrt(a).error == a.sqrt().error
    vector = alea.MCVectorData([1.0, 4.0], [0.1, 0.1])
    assert np.sqrt(vector).mean.tolist() == [1.0, 2.0]
    assert (np.array([1.0, 2.0]) - vector).mean.tolist() == [0.0, -2.0]
    for wrong in (None, "1", np.array([1j, 2j])):
        with pytest.raises(TypeError):
            vector * wrong


def test_long_vectors_with_errors():
    # Dense gradients would need 80 GB here.
    n = 100000
    x = alea.MCVectorData(np.arange(1.0, n + 1), np.full(n, 0.5))
    y = 2 * x - x
    assert np.all(y.error == 0.5)
    assert (y[7] - x[7]).error == 0.0
    assert alea.MCVectorData([1.0, 2.0], [np.inf, 1.0]).error.tolist() == [np.inf, 1.0]


def test_components_and_scaling_are_exact():
    # 5000 samples leave a bin that is not full.
    observable = alea.RealVectorObservable("x")
    for sample in np.random.default_rng(6).normal(size=(5000, 2)):
        observable << sample
    x = observable.result()
    for i in range(2):
        for name in ("mean", "error", "tau", "variance"):
            assert getattr(x[i], name) == getattr(x, name)[i]
        assert x[i].bins.tolist() == x.bins[:, i].tolist()
    y = np.array([2.0, -3.0]) * x + 1
    assert y.error.tolist() == (np.array([2.0, 3.0]) * x.error).tolist()
    assert y.tau.tolist() == x.tau.tolist()
    # The bin that is not full takes part in functions as before.
    np.testing.assert_allclose((y * y).mean, ((x * [2.0, -3.0] + 1) * y).mean, rtol=1e-13)


def test_merged_runs_keep_bins_of_different_length():
    rng = np.random.default_rng(7)
    long, short = alea.RealObservable("x"), alea.RealObservable("x")
    samples = rng.normal(size=16384 + 4096) + 3
    for sample in samples[:16384]:
        long << sample
    for sample in samples[16384:]:
        short << sample
    merged = alea.MCScalarData()
    merged.merge(long.result())
    assert merged.count == 16384 and long.count == 16384
    merged.merge(short.result())
    assert merged.has_bins and long.count == 16384
    assert merged.mean == pytest.approx(samples.mean(), rel=1e-12)
    assert merged.variance == pytest.approx(1.0, abs=0.05)
    # Each bin has its own weight, so x * x / x is x.
    ratio = merged * merged / merged
    assert ratio.mean == pytest.approx(merged.mean, rel=1e-12)
    assert ratio.error == pytest.approx(merged.error, rel=0.2)


def test_saved_vector_loads_with_its_errors(tmp_path):
    path = str(tmp_path / "parm.task1.out.h5")
    alea.MCVectorData([1.0, 2.0], [0.1, 0.2]).save(path, "/simulation/results/v")
    with pyalps.hdf5.archive(path, "a") as archive:
        archive["/parameters/L"] = 2
    loaded = pyalps.loadMeasurements([path], ["v"])[0][0]
    assert loaded.y.error.tolist() == [0.1, 0.2]


def test_cuts_beyond_the_length_are_refused():
    with pytest.raises(ValueError):
        alea.cut_tail(np.arange(10.0), _distance=11)
    with pytest.raises(ValueError):
        alea.cut_head(np.arange(10.0), _distance=-11)


def test_in_place_operators_do_not_lose_components():
    x = y = alea.MCScalarData(2.0, 0.1)
    y *= 3
    assert x.mean == 6.0                    # the same object, as in 3.1
    y *= np.array([1.0, 2.0])
    assert y.mean.tolist() == [6.0, 12.0] and x.mean == 6.0
    v = w = alea.MCVectorData([1.0, 2.0], [0.1, 0.1])
    w += np.array([1.0, 1.0])
    assert v.mean.tolist() == [2.0, 3.0]
    w *= 2
    assert w.mean.tolist() == [4.0, 6.0] and v.mean.tolist() == [2.0, 3.0]


def test_no_measurements_are_not_zero(tmp_path):
    for empty in (alea.MCScalarData(), alea.RealObservable("x").result()):
        assert empty.count == 0 and "No measurements" in repr(empty)
        for use in (lambda: empty.mean, lambda: empty.error, lambda: empty + 1, lambda: empty.exp(),
                    lambda: empty.save(str(tmp_path / "empty.h5"), "/x")):
            with pytest.raises(RuntimeError, match="[Nn]o measurements"):
                use()
    assert len(alea.MCVectorData()) == 0


def test_time_series_observables_keep_the_series(tmp_path):
    path = str(tmp_path / "series.h5")
    rng = np.random.default_rng(8)
    x, samples = 0.0, []
    series, plain = alea.RealTimeSeriesObservable("a/b"), alea.RealObservable("plain")
    for _ in range(5001):
        x = 0.9 * x + rng.normal()
        samples.append(x)
        series << x
        plain << x
    series.save(path)
    loaded = alea.MCScalarData()
    loaded.load(path, "/simulation/results/a&#47;b")
    np.testing.assert_allclose(alea.MCScalarTimeseries(loaded).timeseries(), samples, rtol=1e-15)
    for result in (series.result(), loaded):
        assert result.error == plain.error
        # Functions of a correlated series use longer bins.
        assert (result * result).error == pytest.approx((plain.result() * plain.result()).error)


def test_signed_observable_loads_with_its_bins(tmp_path):
    path = str(tmp_path / "signed.h5")
    rng = np.random.default_rng(9)
    sign, samples = alea.RealObservable("Sign"), alea.RealObservable("Sign * x")
    for _ in range(4096):
        s = 1.0 if rng.random() < 0.8 else -1.0
        sign << s
        samples << s * (2 + rng.normal())
    sign.save(path)
    samples.save(path)
    ratio = samples.result() / sign.result()
    alea.MCScalarData(ratio.mean, ratio.error).save(path, "/simulation/results/x")
    with pyalps.hdf5.archive(path, "a") as archive:
        archive["/simulation/results/x/@sign"] = "Sign"
    x = alea.MCScalarData()
    x.load(path, "/simulation/results/x")
    assert (x * x).error == pytest.approx((ratio * ratio).error)
    with pytest.raises(pyalps.hdf5.PathNotFound):
        x.load(filename=path, observable_name="/simulation/results/y")


def test_vector_data_selects_like_an_array():
    v = np.array([1.0, 2.0, 3.0]) * alea.MCVectorData([1.0, 1.0, 1.0], [0.1, 0.2, 0.3])
    assert v.shape == (3,) and len(v.tolist()) == 3
    assert v[::2].mean.tolist() == [1.0, 3.0] and v[::-1].mean.tolist() == [3.0, 2.0, 1.0]
    assert v[[2, 0]].mean.tolist() == v[np.array([2, 0])].mean.tolist() == [3.0, 1.0]
    assert v[np.array([True, False, True])].mean.tolist() == [1.0, 3.0]
    assert v[-1].mean == 3.0
    with pytest.raises(IndexError):
        v[3]
    total = np.sum(v)
    assert total.mean == 6.0
    assert total.error == pytest.approx(np.sqrt(0.1 ** 2 + 0.4 ** 2 + 0.9 ** 2))
    assert (total - sum(v)).error == pytest.approx(0.0, abs=1e-15)


def test_long_calculations_stay_quick():
    total = 0
    for _ in range(3000):
        total = total + alea.MCScalarData(1.0, 0.1)
    assert total.error == pytest.approx(0.1 * np.sqrt(3000))
    observable = alea.RealObservable("x")
    for sample in np.random.default_rng(10).normal(size=1024):
        observable << 1 + 0.01 * sample
    y = x = observable.result()
    for _ in range(40):                     # would take 2^40 evaluations
        y = (y * y).sqrt()
    assert y.error == pytest.approx(x.error, rel=1e-6)
    assert abs(alea.MCScalarData(0.0, 0.1)).error == 0.1
