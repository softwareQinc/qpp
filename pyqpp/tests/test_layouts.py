import pytest

import pyqpp as qpp


@pytest.mark.parametrize("cls", [qpp.Lattice, qpp.PeriodicBoundaryLattice])
def test_constructor(cls):
    assert cls([3, 4, 5]).get_dims() == [3, 4, 5]
    assert cls(3, 4, 5).get_dims() == [3, 4, 5]


@pytest.mark.parametrize("cls", [qpp.Lattice, qpp.PeriodicBoundaryLattice])
def test_indexing(cls):
    lattice = cls(3, 4, 5)

    assert lattice([1, 2, 3]) == 33
    assert lattice(1, 2, 3) == 33
    assert lattice.to_coordinates(33) == [1, 2, 3]


@pytest.mark.parametrize("cls", [qpp.Lattice, qpp.PeriodicBoundaryLattice])
def test_roundtrip(cls):
    lattice = cls(3, 4, 5)

    for i in range(60):
        assert lattice(lattice.to_coordinates(i)) == i


def test_periodic_boundary():
    lattice = qpp.PeriodicBoundaryLattice(3, 4, 5)

    assert lattice(4, 6, 8) == lattice(1, 2, 3)
    assert lattice([4, 6, 8]) == lattice([1, 2, 3])
    assert lattice(3, 4, 5) == 0


def test_inheritance():
    lattice = qpp.Lattice(3, 4)
    periodic = qpp.PeriodicBoundaryLattice(3, 4)

    assert isinstance(lattice, qpp.ILayout)
    assert isinstance(periodic, qpp.ILayout)
    assert isinstance(periodic, qpp.Lattice)


def test_abstract_interface():
    with pytest.raises(TypeError):
        qpp.ILayout()
