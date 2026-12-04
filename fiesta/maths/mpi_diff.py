import numpy as np

from . import diff


def mpi_dfdx(
    xgrid: np.ndarray, f: np.ndarray, MPI: object, periodic: bool = False
) -> np.ndarray:
    """
    Differentiate using a symmetric two-point derivative and the non-symmetric
    three point derivative estimator.

    Parameters
    ----------
    xgrid : array
        X-axis.
    f : array
        Function values at x.
    MPI : object
        shift.mpiutils MPI object.
    periodic : bool, optional
        Sets periodic boundary conditions.

    Returns
    -------
    dfdx : array
        Numerical differentiation values for f evaluated at points x.
    """
    if MPI.size == 1:
        return diff.dfdx(xgrid, f, periodic=periodic)

    def send_up(plane):
        # Receive the plane sent by the rank below (rank 0 receives from the
        # last rank).
        return np.reshape(MPI.Send_up(plane), np.shape(plane))

    def send_down(plane):
        # Receive the plane sent by the rank above (the last rank receives
        # from rank 0).
        return np.reshape(MPI.Send_down(plane), np.shape(plane))

    # Grid spacing. A rank holding a single x-plane can't read it off its own
    # grid, so every rank also measures the gap to the first plane of the rank
    # above, and all ranks agree on the smallest. Ranks with two or more planes
    # keep using their own spacing, as before.
    x_above = send_down(np.array([xgrid[0]]))
    if MPI.rank < MPI.size - 1:
        gaps = np.array([x_above[0] - xgrid[-1]])
    else:
        # The rank above the last one is rank 0, across the boundary.
        gaps = np.diff(xgrid[:2])
    dx_all = MPI.Min(gaps)
    dx = xgrid[1] - xgrid[0] if len(xgrid) > 1 else dx_all

    # One ghost plane on each side: the last plane of the rank below and the
    # first plane of the rank above. Central differences need nothing more.
    below = send_up(f[-1])
    above = send_down(f[0])
    _f = np.concatenate([below[np.newaxis], f, above[np.newaxis]])

    if periodic is True:
        nghost = 1
    else:
        # Without periodic boundaries the first and last points of the whole
        # grid use a one-sided three-point formula, which needs two planes
        # beyond the edge point. A rank holding a single plane has only one of
        # its own, so exchange a second ghost plane: the plane before the last
        # one of the rank below, and the plane after the first one of the rank
        # above (each taken from that rank's own padded array, so it is right
        # even if that rank also holds a single plane).
        below2 = send_up(_f[-3])
        above2 = send_down(_f[2])
        _f = np.concatenate([below2[np.newaxis], _f, above2[np.newaxis]])
        nghost = 2
    n = len(xgrid)
    _xgrid = xgrid[0] + dx*np.arange(-nghost, n + nghost)

    if periodic is False and MPI.rank == 0:
        # The planes below rank 0 belong to the far side of the box: drop them.
        _xgrid, _f = _xgrid[nghost:], _f[nghost:]
        return diff.dfdx(_xgrid, _f, periodic=False)[:n]
    if periodic is False and MPI.rank == MPI.size - 1:
        # Likewise the planes above the last rank.
        _xgrid, _f = _xgrid[:-nghost], _f[:-nghost]
        return diff.dfdx(_xgrid, _f, periodic=False)[-n:]
    return diff.dfdx(_xgrid, _f, periodic=False)[nghost:nghost + n]


# TODO: MPI is kept in mpi_dfdy and mpi_dfdz to mirror mpi_dfdz, but is not used in those functions, should we removed it?


def mpi_dfdy(
    ygrid: np.ndarray, f: np.ndarray, MPI: object, periodic: bool = False
) -> np.ndarray:
    """
    Differentiate using a symmetric two-point derivative and the non-symmetric
    three point derivative estimator.

    Parameters
    ----------
    ygrid : array
        Y-axis.
    f : array
        Function values at y.
    MPI : object
        shift.mpiutils MPI object.
    periodic : bool, optional
        Sets periodic boundary conditions.

    Returns
    -------
    dfdy : array
        Numerical differentiation values for f evaluated at points y.
    """
    dfdy = diff.dfdy(ygrid, f, periodic=periodic)
    return dfdy


def mpi_dfdz(
    zgrid: np.ndarray, f: np.ndarray, MPI: object, periodic: bool = False
) -> np.ndarray:
    """
    Differentiate using a symmetric two-point derivative and the non-symmetric
    three point derivative estimator.

    Parameters
    ----------
    zgrid : array
        Z-axis.
    f : array
        Function values at z.
    MPI : object
        shift.mpiutils MPI object.
    periodic : bool, optional
        Sets periodic boundary conditions.

    Returns
    -------
    dfdz : array
        Numerical differentiation values for f evaluated at points z.
    """
    dfdz = diff.dfdz(zgrid, f, periodic=periodic)
    return dfdz
