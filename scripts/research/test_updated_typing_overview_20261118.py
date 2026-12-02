"""Synthetic-only checks; never reads a cohort or candidate data root."""
import unittest
from pathlib import Path
import json
import tempfile
from unittest.mock import patch
import numpy as np
import pandas as pd
from updated_typing_overview_20261118 import binary_state, complete_counts, prepare_cells, registry, summarize_state, main


class OverviewChecks(unittest.TestCase):
    def setUp(self):
        self.manifest={"labels":["Beta cell","CD8a Tcell","CD68+CD163+Macrophage_LGALS3+CD4+","CD68-CD163+Macrophage_LGALS3-CD4-","Conflict Myeloid/T"],"label_groups":{"endocrine":["Beta cell"],"immune":["CD8a Tcell","CD68+CD163+Macrophage_LGALS3+CD4+","CD68-CD163+Macrophage_LGALS3-CD4-"]}}
        self.mapping,self.groups=registry(self.manifest)
        self.cells=pd.DataFrame({"object_id":["a","b","c","d"],"phenotype":self.manifest["labels"][:4],"Ki67_pos":[1,0,np.nan,1]})

    def test_legacy_macrophages_form_two_gal3_leaves(self):
        self.assertEqual(self.mapping.identity_leaf.iloc[2],"Macrophage_LGALS3+")
        self.assertEqual(self.mapping.identity_leaf.iloc[3],"Macrophage_LGALS3-")
        self.assertEqual(len(self.groups["immune"]),3)

    def test_unknown_state_stays_unknown_and_joint_partition(self):
        d,a=prepare_cells(self.cells,"112",self.mapping,["Ki67_pos","CD44_pos"])
        self.assertTrue(pd.isna(d.loc[d.object_id.eq("c"),"Ki67_pos"]).all())
        self.assertTrue(d.CD44_pos.isna().all())
        self.assertTrue(d.loc[d.object_id.eq("c"),"state_vector"].iloc[0].startswith("Ki67_pos=?"))
        self.assertEqual(d.groupby("detailed_category").size().sum(),4)
        self.assertTrue(a["acquisition_edge_status"].startswith("unknown"))

    def test_state_denominator_excludes_uncallable(self):
        d,_=prepare_cells(self.cells,"112",self.mapping,["Ki67_pos"])
        donors=pd.DataFrame({"case_id":["112"],"donor_status":["ND"],"included_cells":[4]})
        out=summarize_state(d,donors,["ALL_CELLS","Macrophage_LGALS3+"],["Ki67_pos"])
        total=out[out.identity_leaf.eq("ALL_CELLS")].iloc[0]
        self.assertEqual((total.callable_cells,total.uncallable_cells,total.positive_cells),(3,1,2))
        self.assertAlmostEqual(total.positive_fraction_callable,2/3)
        self.assertTrue(pd.isna(out[out.identity_leaf.eq("Macrophage_LGALS3+")].positive_fraction_callable.iloc[0]))

    def test_duplicate_physical_cell_is_rejected(self):
        cells=self.cells.copy();cells.loc[1,"object_id"]="a"
        with self.assertRaisesRegex(ValueError,"unique"):
            prepare_cells(cells,"112",self.mapping,["Ki67_pos"])

    def test_binary_state_rejects_nonbinary_values(self):
        with self.assertRaises(ValueError):binary_state(pd.Series([0,2,None]),"test")
        with self.assertRaises(ValueError):binary_state(pd.Series([0,"unknown"]),"test")

    def test_explicit_edge_filter_is_an_id_join(self):
        edge=pd.DataFrame({"object_id":["d","b","c","a"],"edge_analysis_eligible":[1,0,1,1]})
        d,a=prepare_cells(self.cells,"112",self.mapping,["Ki67_pos"],edge)
        self.assertEqual(set(d.object_id),{"a","c","d"})
        self.assertEqual(a["edge_excluded_cells"],1)
        with self.assertRaisesRegex(ValueError,"known"):
            prepare_cells(self.cells,"112",self.mapping,["Ki67_pos"],edge.iloc[:-1])

    def test_zero_population_count_is_zero_but_total_is_preserved(self):
        d,_=prepare_cells(self.cells,"112",self.mapping,["Ki67_pos"])
        donors=pd.DataFrame({"case_id":["112"],"donor_status":["ND"],"included_cells":[4]})
        out=complete_counts(d,donors,"identity_leaf",sorted(self.mapping.identity_leaf.unique()))
        self.assertEqual(out.cells.sum(),4)
        self.assertEqual(out.loc[out.identity_leaf.eq("Conflict Myeloid/T"),"cells"].iloc[0],0)
        self.assertAlmostEqual(out.proportion.sum(),1)

    def test_excluded_donor_is_rejected(self):
        with self.assertRaisesRegex(ValueError,"excluded donor"):
            prepare_cells(self.cells,"0078",self.mapping,["Ki67_pos"])

    def test_full_cli_on_synthetic_sources_only(self):
        with tempfile.TemporaryDirectory(prefix="islet-overview-synthetic-") as temporary:
            base=Path(temporary);app=base/"synthetic_source";out=base/"result";edge=base/"edge"
            (app/"cell_types").mkdir(parents=True);edge.mkdir()
            manifest={**self.manifest,"donors":3,"cells_analysed":12,"status":"synthetic-test-only"}
            (app/"uniform_release.json").write_text(json.dumps(manifest))
            cases=["112","6090","6520"]
            pd.DataFrame({"case_id":cases,"donor_status":["ND","Aab+","T1D"]}).to_csv(app/"endocrine_objects_by_donor.csv",index=False)
            for case in cases:
                cells=self.cells.assign(case_id=case)
                cells.to_parquet(app/f"cell_types/{case}.parquet",index=False)
                pd.DataFrame({"object_id":["d","c","b","a"],"edge_analysis_eligible":[1,1,1,0 if case=="112" else 1]}).to_parquet(edge/f"{case}.parquet",index=False)
            with patch("sys.argv",["overview","--app-root",str(app),"--output",str(out),"--edge-cell-dir",str(edge),"--require-edge-flags"]):
                main()
            proof=json.loads((out/"source_provenance.json").read_text())
            self.assertEqual((proof["source_cells"],proof["included_cells"],proof["donors"]),(12,11,3))
            self.assertTrue(proof["acquisition_edge_eligibility_known"])
            self.assertTrue(proof["identity_and_joint_state_partition_reconciled"])
            self.assertEqual(len(list((out/"figures").glob("*.png"))),2)
            joint=pd.read_csv(out/"data/joint_identity_state_partition_by_donor.csv")
            self.assertEqual(joint.cells.sum(),11)
            self.assertEqual(proof["tests_performed"],0)


if __name__=="__main__":unittest.main()
