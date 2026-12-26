import pytest

from entmassey import TransferredStructure, exterior_dga, m3_obstruction


def test_torus_is_formal():
    ts = TransferredStructure(exterior_dga(3, {}))
    assert ts.betti == {1: 3, 2: 3, 3: 1}
    assert all(ts.norm(n) < 1e-12 for n in (3, 4, 5))


def test_heisenberg_nilmanifold_is_not_formal():
    # dx_2 = x_0 x_1: the textbook example of a nonzero triple Massey product
    dga = exterior_dga(3, {2: {(0, 1): 1.0}})
    ts = TransferredStructure(dga)
    assert max(dga.axiom_defects().values()) < 1e-12
    assert ts.betti == {1: 2, 2: 2, 3: 1}
    assert m3_obstruction(ts).nontrivial


@pytest.mark.parametrize("arity", [3, 4, 5])
def test_stasheff_relations_on_filiform_algebra(arity):
    dga = exterior_dga(5, {2: {(0, 1): 1.0}, 3: {(0, 2): 1.0}, 4: {(0, 3): 1.0}})
    ts = TransferredStructure(dga)
    assert max(dga.axiom_defects().values()) < 1e-12
    assert ts.norm(3) > 1e-3 and ts.norm(4) > 1e-3
    assert ts.stasheff_defect(arity) < 1e-9
