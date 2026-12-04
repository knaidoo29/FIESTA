import numpy as np
import pytest

pytest.importorskip("mpi4py")
import shift
from shift.mpiutils import MPI

from fiesta.maths import dfdx, dfdy, dfdz, mpi_dfdx, mpi_dfdy, mpi_dfdz


def collect_arrays(mpi, local_array):
    collected = mpi.gather(local_array)
    if mpi.rank == 0:
        return np.concatenate(collected)
    return None


def test_mpi_dfdx_matches_serial_derivative_nonperiodic():
    mpi = MPI()
    npoints = max(16, mpi.size * 4)
    xedges, xgrid = shift.cart.mpi_grid1D(1.0, npoints, mpi, origin=0.0)
    f_local = np.sin(xgrid)

    result_local = mpi_dfdx(xgrid, f_local, mpi, periodic=False)
    assert result_local.shape == xgrid.shape
    assert np.all(np.isfinite(result_local))

    x_global = collect_arrays(mpi, xgrid)
    result_global = collect_arrays(mpi, result_local)

    if mpi.rank == 0:
        expected = dfdx(x_global, np.sin(x_global), periodic=False)
        assert np.allclose(result_global, expected, atol=1e-8, rtol=1e-6)


def test_mpi_dfdx_matches_serial_derivative_periodic():
    mpi = MPI()
    npoints = max(16, mpi.size * 4)
    xedges, xgrid = shift.cart.mpi_grid1D(1.0, npoints, mpi, origin=0.0)
    f_local = np.sin(2.0 * np.pi * xgrid)

    result_local = mpi_dfdx(xgrid, f_local, mpi, periodic=True)
    assert result_local.shape == xgrid.shape
    assert np.all(np.isfinite(result_local))

    x_global = collect_arrays(mpi, xgrid)
    result_global = collect_arrays(mpi, result_local)

    if mpi.rank == 0:
        expected = dfdx(x_global, np.sin(2.0 * np.pi * x_global), periodic=True)
        assert np.allclose(result_global, expected, atol=1e-8, rtol=1e-6)


def test_mpi_dfdx_2d_matches_serial_derivative_nonperiodic():
    mpi = MPI()
    npoints = max(16, mpi.size * 4)
    _, xgrid = shift.cart.mpi_grid1D(1.0, npoints, mpi, origin=0.0)

    ygrid = np.linspace(0.0, 1.0, 8)
    X, Y = np.meshgrid(xgrid, ygrid, indexing="ij")
    f_local = np.sin(X) * np.cos(Y)

    result_local = mpi_dfdx(xgrid, f_local, mpi, periodic=False)

    assert result_local.shape == f_local.shape
    assert np.all(np.isfinite(result_local))

    x_global = collect_arrays(mpi, xgrid)
    f_global = collect_arrays(mpi, f_local)
    result_global = collect_arrays(mpi, result_local)

    if mpi.rank == 0:
        expected = dfdx(x_global, f_global, periodic=False)
        assert np.allclose(result_global, expected, atol=1e-8, rtol=1e-6)


def test_mpi_dfdx_2d_matches_serial_derivative_periodic():
    mpi = MPI()
    npoints = max(16, mpi.size * 4)
    _, xgrid = shift.cart.mpi_grid1D(1.0, npoints, mpi, origin=0.0)

    ygrid = np.linspace(0.0, 1.0, 8)
    X, Y = np.meshgrid(xgrid, ygrid, indexing="ij")
    f_local = np.sin(2.0 * np.pi * X) * np.cos(Y)

    result_local = mpi_dfdx(xgrid, f_local, mpi, periodic=True)

    assert result_local.shape == f_local.shape
    assert np.all(np.isfinite(result_local))

    x_global = collect_arrays(mpi, xgrid)
    f_global = collect_arrays(mpi, f_local)
    result_global = collect_arrays(mpi, result_local)

    if mpi.rank == 0:
        expected = dfdx(x_global, f_global, periodic=True)
        assert np.allclose(result_global, expected, atol=1e-8, rtol=1e-6)


def test_mpi_dfdx_3d_matches_serial_derivative_nonperiodic():
    mpi = MPI()
    npoints = max(16, mpi.size * 4)
    _, xgrid = shift.cart.mpi_grid1D(1.0, npoints, mpi, origin=0.0)

    ygrid = np.linspace(0.0, 1.0, 6)
    zgrid = np.linspace(0.0, 1.0, 5)
    X, Y, Z = np.meshgrid(xgrid, ygrid, zgrid, indexing="ij")
    f_local = np.sin(X) * np.cos(Y) * np.cos(Z)

    result_local = mpi_dfdx(xgrid, f_local, mpi, periodic=False)

    assert result_local.shape == f_local.shape
    assert np.all(np.isfinite(result_local))

    x_global = collect_arrays(mpi, xgrid)
    f_global = collect_arrays(mpi, f_local)
    result_global = collect_arrays(mpi, result_local)

    if mpi.rank == 0:
        expected = dfdx(x_global, f_global, periodic=False)
        assert np.allclose(result_global, expected, atol=1e-8, rtol=1e-6)


def test_mpi_dfdx_3d_matches_serial_derivative_periodic():
    mpi = MPI()
    npoints = max(16, mpi.size * 4)
    _, xgrid = shift.cart.mpi_grid1D(1.0, npoints, mpi, origin=0.0)

    ygrid = np.linspace(0.0, 1.0, 6)
    zgrid = np.linspace(0.0, 1.0, 5)
    X, Y, Z = np.meshgrid(xgrid, ygrid, zgrid, indexing="ij")
    f_local = np.sin(2.0 * np.pi * X) * np.cos(Y) * np.cos(Z)

    result_local = mpi_dfdx(xgrid, f_local, mpi, periodic=True)

    assert result_local.shape == f_local.shape
    assert np.all(np.isfinite(result_local))

    x_global = collect_arrays(mpi, xgrid)
    f_global = collect_arrays(mpi, f_local)
    result_global = collect_arrays(mpi, result_local)

    if mpi.rank == 0:
        expected = dfdx(x_global, f_global, periodic=True)
        assert np.allclose(result_global, expected, atol=1e-8, rtol=1e-6)


def test_mpi_dfdy_matches_serial_derivative_nonperiodic():
    mpi = MPI()
    ygrid = np.linspace(0.0, 1.0, 10)
    xgrid = np.linspace(0.0, 1.0, 5)
    _, Y = np.meshgrid(xgrid, ygrid, indexing="ij")
    f = np.sin(Y)

    result = mpi_dfdy(ygrid, f, mpi, periodic=False)
    expected = dfdy(ygrid, f, periodic=False)

    assert result.shape == expected.shape
    assert np.all(np.isfinite(result))
    assert np.allclose(result, expected, atol=1e-8, rtol=1e-6)


def test_mpi_dfdy_matches_serial_derivative_periodic():
    mpi = MPI()
    ygrid = np.linspace(0.0, 2.0 * np.pi, 10, endpoint=False)
    xgrid = np.linspace(0.0, 1.0, 5)
    _, Y = np.meshgrid(xgrid, ygrid, indexing="ij")
    f = np.sin(Y)

    result = mpi_dfdy(ygrid, f, mpi, periodic=True)
    expected = dfdy(ygrid, f, periodic=True)

    assert result.shape == expected.shape
    assert np.all(np.isfinite(result))
    assert np.allclose(result, expected, atol=1e-8, rtol=1e-6)


def test_mpi_dfdy_3d_matches_serial_derivative_nonperiodic():
    mpi = MPI()
    ygrid = np.linspace(0.0, 1.0, 10)
    xgrid = np.linspace(0.0, 1.0, 5)
    zgrid = np.linspace(0.0, 1.0, 6)
    X, Y, Z = np.meshgrid(xgrid, ygrid, zgrid, indexing="ij")
    f = np.sin(Y) * np.cos(X) * np.cos(Z)

    result = mpi_dfdy(ygrid, f, mpi, periodic=False)
    expected = dfdy(ygrid, f, periodic=False)

    assert result.shape == expected.shape
    assert np.all(np.isfinite(result))
    assert np.allclose(result, expected, atol=1e-8, rtol=1e-6)


def test_mpi_dfdy_3d_matches_serial_derivative_periodic():
    mpi = MPI()
    ygrid = np.linspace(0.0, 2.0 * np.pi, 10, endpoint=False)
    xgrid = np.linspace(0.0, 1.0, 5)
    zgrid = np.linspace(0.0, 1.0, 6)
    X, Y, Z = np.meshgrid(xgrid, ygrid, zgrid, indexing="ij")
    f = np.sin(Y) * np.cos(X) * np.cos(Z)

    result = mpi_dfdy(ygrid, f, mpi, periodic=True)
    expected = dfdy(ygrid, f, periodic=True)

    assert result.shape == expected.shape
    assert np.all(np.isfinite(result))
    assert np.allclose(result, expected, atol=1e-8, rtol=1e-6)


def test_mpi_dfdz_matches_serial_derivative_nonperiodic():
    mpi = MPI()
    zgrid = np.linspace(0.0, 1.0, 10)
    xgrid = np.linspace(0.0, 1.0, 3)
    ygrid = np.linspace(0.0, 1.0, 4)
    _, _, Z = np.meshgrid(xgrid, ygrid, zgrid, indexing="ij")
    f = np.sin(Z)

    result = mpi_dfdz(zgrid, f, mpi, periodic=False)
    expected = dfdz(zgrid, f, periodic=False)

    assert result.shape == expected.shape
    assert np.all(np.isfinite(result))
    assert np.allclose(result, expected, atol=1e-8, rtol=1e-6)


def test_mpi_dfdz_matches_serial_derivative_periodic():
    mpi = MPI()
    zgrid = np.linspace(0.0, 2.0 * np.pi, 10, endpoint=False)
    xgrid = np.linspace(0.0, 1.0, 3)
    ygrid = np.linspace(0.0, 1.0, 4)
    _, _, Z = np.meshgrid(xgrid, ygrid, zgrid, indexing="ij")
    f = np.sin(Z)

    result = mpi_dfdz(zgrid, f, mpi, periodic=True)
    expected = dfdz(zgrid, f, periodic=True)

    assert result.shape == expected.shape
    assert np.all(np.isfinite(result))
    assert np.allclose(result, expected, atol=1e-8, rtol=1e-6)


# Grids small enough that some ranks hold a single x-plane: npoints equal to
# the number of ranks gives every rank one plane, and size + 1 and
# 2 * size - 1 give a mix of one and two. A rank with one plane can't read the spacing off its own grid,
# and without periodic boundaries the edge ranks need two planes beyond the
# boundary point, so both used to fail on that rank and leave the others
# waiting.
@pytest.mark.parametrize("extra", ["none", "one", "size - 1"])
@pytest.mark.parametrize("periodic", [True, False])
@pytest.mark.parametrize("ndim", [1, 3])
def test_mpi_dfdx_with_single_plane_slabs_matches_serial(ndim, periodic, extra):
    mpi = MPI()
    npoints = max(3, mpi.size + {"none": 0, "one": 1, "size - 1": mpi.size - 1}[extra])
    _, xgrid = shift.cart.mpi_grid1D(1.0, npoints, mpi, origin=0.0)
    other = np.linspace(0.0, 1.0, 4)
    shape = (len(xgrid),) + (len(other),) * (ndim - 1)

    def field(x):
        f = np.sin(2.0 * np.pi * x) + x ** 2
        return np.broadcast_to(f.reshape((-1,) + (1,) * (ndim - 1)), (len(x),) + shape[1:]).copy()

    result_local = mpi_dfdx(xgrid, field(xgrid), mpi, periodic=periodic)
    assert result_local.shape == shape
    assert np.all(np.isfinite(result_local))

    x_global = collect_arrays(mpi, xgrid)
    result_global = collect_arrays(mpi, result_local)
    if mpi.rank == 0:
        expected = dfdx(x_global, field(x_global), periodic=periodic)
        assert np.allclose(result_global, expected, atol=1e-12, rtol=1e-12)
