import numpy as np
import pytest
from shift.mpiutils import MPI

from fiesta.p2g.mpi_part2grid import (
    _validate_pcs_slabs,
    mpi_part2grid2D,
    mpi_part2grid3D,
)


class SlabMPI:
    # Use the real decomposition without initializing an MPI communicator.
    split = MPI.split

    def __init__(self, rank, size):
        self.rank = rank
        self.size = size


@pytest.mark.parametrize("ndim", [2, 3])
@pytest.mark.parametrize("nxgrid", [2, 3, 5])
@pytest.mark.parametrize("scalar_grid", [True, False])
@pytest.mark.parametrize("check_distributed", [True, False])
def test_pcs_rejects_thin_slabs_on_every_rank(
    ndim, nxgrid, scalar_grid, check_distributed
):
    assign = mpi_part2grid2D if ndim == 2 else mpi_part2grid3D
    ngrid = nxgrid if scalar_grid else [nxgrid] + [4] * (ndim - 1)
    for rank in range(3):
        mpi = SlabMPI(rank, 3)
        with pytest.raises(ValueError, match="at least two x-grid cells per MPI rank"):
            assign(
                *([np.empty(0)] * ndim),
                boxsize=1.0,
                ngrid=ngrid,
                MPI=mpi,
                method="pcs",
                check_distributed=check_distributed,
            )


@pytest.mark.parametrize("nxgrid", [6, 7])
def test_pcs_accepts_at_least_two_cells_per_rank(nxgrid):
    _validate_pcs_slabs("PCS", nxgrid, SlabMPI(0, 3))


@pytest.mark.parametrize("method", ["NGP", "CIC", "TSC"])
def test_other_methods_allow_one_cell_per_rank(method):
    _validate_pcs_slabs(method, 3, SlabMPI(0, 3))
