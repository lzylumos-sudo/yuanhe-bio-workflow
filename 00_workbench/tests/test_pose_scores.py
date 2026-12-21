import pytest
from pipeline_bridge import best_scored_pose


@pytest.mark.parametrize("poses", [None, [], [{}], [None], [{"vina_affinity_kcal_mol": x}
    for x in (float("nan"), float("inf"))], [{"vina_affinity_kcal_mol": True}]])
def test_bad_pose_records_cannot_qualify(poses):
    with pytest.raises(ValueError):
        best_scored_pose(poses)


def test_minimum_finite_affinity():
    assert best_scored_pose([{"vina_affinity_kcal_mol": x} for x in [-4,-6]])["vina_affinity_kcal_mol"] == -6
