import sys
from pathlib import Path
from uuid import UUID

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "uniform" / "v33"))
from core_crosswalk import build_crosswalk


def core(number, kind, name, area, image="A"):
    return dict(image=image, object_id=str(UUID(int=number)), old_class=kind,
                old_name=name, core_area_um2=area)


def test_full_outline_boundary_singles_and_stable_links():
    rows = [core(1, "EndocrineCluster", "Cluster_2", "962"),
            core(2, "Islet", "Islet_3", "961.9999999999"),
            core(3, "EndocrineSingle", "Single_1", "1200"),
            core(4, "Islet", "Islet_9", "970"),
            core(1, "Islet", "Islet_3", "10", image="B")]
    prior = [dict(image="A", object_id=rows[0]["object_id"], object_name="Old_name",
                  core_complete="False", exclusion_reason="preclip_edge_component"),
             dict(image="A", object_id=str(UUID(int=99)), object_name="removed")]
    result, unmatched = build_crosswalk(rows, prior)
    assert [r["new_name"] for r in result] == ["Islet_10", "Cluster_3", "Single_1", "Islet_9", "Cluster_1"]
    assert build_crosswalk(rows[::-1], prior) == (result, unmatched)
    assert result[0]["prior_exclusion_reason"] == "preclip_edge_component"
    assert result[0]["prior_object_name"] == "Old_name"
    assert not result[-1]["prior_audit_match"]
    assert unmatched == [prior[1]]


def test_duplicate_or_unmeasured_outline_is_an_error():
    row = core(1, "Islet", "Islet_1", "962")
    with pytest.raises(ValueError, match="Duplicate"):
        build_crosswalk([row, row], [])
    with pytest.raises(ValueError, match="area"):
        build_crosswalk([dict(row, core_area_um2="NaN")], [])
