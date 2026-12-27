from types import SimpleNamespace
from zvss.select.qualify import _pose_qa

def test_failed_qa_retains_reason_without_crashing_selection():
 class DB:
  run_id='test'
  def query(self,*a):return []
  def one(self,*a):return {'assess_status':'fail','reason_code':'bad_geometry'}
 result=_pose_qa(SimpleNamespace(db=DB()),{'pose_id':'pose'})
 assert result['status']=='fail' and result['reason_code']=='bad_geometry'

def test_live_counts_are_unique_compounds_not_poses():
 from zvss.stages import live_counts
 rows=[{'compound_id':'A','assess_status':'pass'},{'compound_id':'A','assess_status':'fail'},{'compound_id':'B','assess_status':'fail'},{'compound_id':'C','assess_status':'not_evaluated'}]
 c=live_counts(rows,qa_finished=True)
 assert c=={'imported':3,'qa_usable':1,'qa_pending':1,'qa_failed':1}
 c=live_counts(rows,{'primary':[{'compound_id':'A'}],'preliminary':[{'compound_id':'A'},{'compound_id':'C'}]},True)
 assert c['remaining']==2 and c['formal']==1 and c['preliminary']==1
