const hints = {
  prepare:'Check the uploaded chains and residue range, then run complex preparation.',
  peptide2mol:'Run Peptide2Mol and inspect the generated seeds.',
  reinvent4:'Select the seed core atoms and save your review before running REINVENT4.',
  risk:'Run structural alerts. Review any flagged molecules in the evidence form.',
  availability:'Run pre-docking screening and inspect the candidate decisions and synthesis routes.',
  docking:'Prepare the receptor, preview the box and apply the review before starting docking.',
  screening:'Run screening on the docked poses and inspect the resulting candidate list.',
  gromacs:'Select a pose, build its membrane system, then review the system and start or resume the queue.'
};
const toolsFor = {reinvent4:['core'],docking:['receptor'],gromacs:['build','queue']};
export function openResearchSettings(run,stage,el){
  const dialog=document.querySelector('#stageDialog'),body=document.querySelector('#stageFields');
  const rec=run.stages.find(s=>s.key===stage);
  document.querySelector('#settingsTitle').textContent=rec.label;
  document.querySelector('#settingsError').textContent='';
  const submit=document.querySelector('#stageForm [type="submit"]');submit.hidden=true;
  dialog.addEventListener('close',()=>{submit.hidden=false;},{once:true});
  body.replaceChildren(el('p',hints[stage]));
  const keys=stage==='screening'?['screen']:toolsFor[stage]||[];
  for(const key of keys){
    const tool=document.querySelector('#studioTools [data-tool="'+key+'"]');
    if(!tool)continue;
    const open=el('button',tool.dataset.caption);open.type='button';open.onclick=()=>{dialog.close();tool.click();};body.append(open);
  }
  if(stage==='risk'||stage==='availability'){
    const revise=document.querySelector('#preflightRevision');
    if(rec.status!=='pending'&&!revise.disabled){
      const b=el('button','Revise pre-docking evidence (preserve records)');b.type='button';b.onclick=()=>{dialog.close();revise.click();};body.append(b);
    }
  }
  const copy=el('button','Copy settings to new run','subtle');copy.type='button';
  copy.onclick=()=>{dialog.close();document.querySelector('#copyConfig').click();};body.append(copy);
  dialog.showModal();
}
export function legacyLibraryRoute(run){
  const cfg=run.config;
  return (cfg.candidate_source||'auto')==='auto'&&
    !!(cfg.imported_candidates||cfg.research?.external_library||cfg.research?.supplier_library||run.reviews?.risk?.imported_candidates)&&
    run.stages.filter(s=>s.key==='peptide2mol'||s.key==='reinvent4').every(s=>s.status==='pending');
}
export function updateJourney(run,current,el,selectStage){
  const guide=document.querySelector('#stageGuide');
  const next=run.stages.find(s=>s.status!=='completed'&&!(legacyLibraryRoute(run)&&['peptide2mol','reinvent4'].includes(s.key)));
  const tools=next?(toolsFor[current.key]||[]):['analysis','export'];
  const text=next?hints[current.key]:'Open the trajectory plots or export the results and review package.';
  const key=[run.id,current.key,current.status,next?.key,text].join('/');
  if(guide.dataset.view===key)return;
  guide.dataset.view=key;guide.hidden=false;guide.replaceChildren(el('p',text));
  if(next&&next.key!==current.key){
    const go=el('button','Go to next unfinished stage');go.type='button';go.onclick=()=>selectStage(next.key);guide.append(go);
  }
  for(const key of tools){
    const tool=document.querySelector('#studioTools [data-tool="'+key+'"]');
    if(tool){
      const b=el('button',tool.dataset.caption,'subtle');b.type='button';b.onclick=()=>tool.click();guide.append(b);
    }
  }
}
export function planSummary(plan){
  const t=text=>window.YuanheUITranslation?.translate(text)||text;
  return [
    t('Initial docking limit')+' '+plan.parent_limits.initial,
    t('Refined docking limit')+' '+plan.parent_limits.refine,
    t('MD candidate limit')+' '+plan.md_candidates,
    t('Production per candidate (ns)')+' '+plan.production_ns_per_candidate
  ].join(' · ');
}
