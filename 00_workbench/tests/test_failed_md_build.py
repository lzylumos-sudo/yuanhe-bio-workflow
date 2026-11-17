import pytest
from webui.studio import md_build_budget

def old(status='failed',compound='C1',ident='MD_old'):
 return {'id':ident,'compound_id':compound,'status':status}

def test_failed_requires_explicit_review():
 with pytest.raises(ValueError,match='Explicitly'):md_build_budget([old()],{'compound_id':'C1'},1)

def test_failed_retry_preserves_lineage_without_new_candidate():
 data={'compound_id':'C1','rebuild_failed':True,'rebuild_reason':'Correct exported particle masses'}
 result=md_build_budget([old(),old(ident='MD_older')],data,1)
 assert result['rebuilds_failed_systems']==['MD_old','MD_older']
 assert 'rebuilds_failed_systems' not in data

@pytest.mark.parametrize('status',['built','building','completed','unknown'])
def test_usable_or_unfinished_still_blocked(status):
 with pytest.raises(ValueError,match='resume'):md_build_budget([old(status)],{'compound_id':'C1','rebuild_failed':True,'rebuild_reason':'x'},1)

def test_candidate_limit_cannot_be_reused_for_different_compound():
 with pytest.raises(ValueError,match='budget'):md_build_budget([old()],{'compound_id':'C2'},1)

def test_no_fake_failed_rebuild():
 with pytest.raises(ValueError,match='No failed'):md_build_budget([],{'compound_id':'C1','rebuild_failed':True,'rebuild_reason':'x'},1)

def test_missing_reason_rejected():
 with pytest.raises(ValueError,match='Explicitly'):md_build_budget([old()],{'compound_id':'C1','rebuild_failed':True,'rebuild_reason':' '},1)

def test_new_candidate_within_budget():
 assert md_build_budget([],{'compound_id':'C1'},1)=={'compound_id':'C1'}

def test_failed_status_cannot_hide_existing_md_evidence():
 record={**old(),'has_md_evidence':True}
 with pytest.raises(ValueError,match='checkpoint'):
  md_build_budget([record],{'compound_id':'C1','rebuild_failed':True,'rebuild_reason':'x'},1)

def test_rebuild_lineage_is_server_generated():
 result=md_build_budget([],{'compound_id':'C1','rebuild_of':['forged'],'rebuilds_failed_systems':['forged']},1)
 assert 'rebuild_of' not in result and 'rebuilds_failed_systems' not in result
