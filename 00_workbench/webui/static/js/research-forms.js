// Form controls edit a copy of the frozen configuration. Installed model paths
// and settings not shown on the form carry through from the original plan.
const numberLabels = {
  peptide_attempts:'Peptide2Mol samples', core_limit:'Maximum reviewed cores',
  reinvent_attempts:'REINVENT4 samples', generated_unique_limit:'Generated molecule limit',
  external_limit:'Imported molecule limit', initial_limit:'Initial docking limit',
  refine_limit:'Refined docking limit', review_limit:'Structural review limit',
  md_limit:'MD candidate limit', md_production_ns:'Production per candidate (ns)',
  md_concurrency:'Simultaneous MD jobs', wetlab_min:'Wet-lab target minimum',
  wetlab_max:'Wet-lab target maximum', generation_workers:'Generation workers',
  vina_workers:'Concurrent Vina jobs', vina_cpu:'CPU threads per Vina job',
  vina_thread_budget:'Total Vina CPU threads', md_task_timeout_seconds:'MD timeout (seconds)',
  disk_reserve_gb:'Reserved disk space (GiB)', peptide_gpu_memory_mib:'Peptide2Mol GPU memory (MiB)',
  md_gpu_min_free_mib:'Minimum free GPU memory for MD (MiB)'
};
const shortPlan = {
  peptide_attempts:24, core_limit:1, reinvent_attempts:8, generated_unique_limit:8,
  external_limit:1, initial_limit:4, refine_limit:1, review_limit:1, md_limit:1,
  md_production_ns:1, md_concurrency:1, wetlab_min:1, wetlab_max:1,
  generation_workers:1, vina_workers:1, vina_cpu:2, vina_thread_budget:2
};
function select(parent, el, label, options, value) {
  const wrap=el('label',label), control=el('select');
  for(const [key,caption] of options) control.append(new Option(caption,key));
  control.value=value; wrap.append(control); parent.append(wrap); return control;
}
export function researchControls(parent,cfg,el,field){
  const rc=cfg.research;
  const depth=select(parent,el,'Screening depth',[
    ['quick','Quick screening: skip redocking'],['redock_trial','Redocking trial: up to 5 molecules × 3 seeds'],
    ['full','Full screening: up to 200 molecules redocked']
  ],cfg.screening_budget||'quick');
  depth.dataset.key='screening_budget';
  const source=select(parent,el,'Candidate source',[
    ['combined','Models and uploaded library'],['generated','Generate with both models'],
    ['library','Uploaded library only'],['auto','Choose sources from available inputs']
  ],cfg.candidate_source||'auto');
  source.dataset.key='candidate_source';
  const preset=select(parent,el,'Compute plan',[
    ['saved','Use configured plan'],['short','Short workflow verification (1 ns)']
  ],'saved');
  preset.id='researchPlanPreset';
  const budget=el('details');budget.open=true;
  budget.append(el('summary','Sampling and MD budget'));
  const grid=el('div',undefined,'form-grid');budget.append(grid);parent.append(budget);
  for(const [key,label] of Object.entries(numberLabels)){
    if(typeof rc[key]==='number')field(grid,'research.'+key,label,rc[key],'number');
  }
  const phaseGrid=el('div',undefined,'form-grid');
  const search=el('details');search.append(el('summary','Docking search settings'),phaseGrid);parent.append(search);
  const dims={receptors:'Receptors',states:'Ligand states',seeds:'Docking seeds',exhaustiveness:'Exhaustiveness',num_modes:'Poses per search'};
  for(const phase of ['initial','refine']){
    const box=el('fieldset');box.append(el('legend',phase==='initial'?'Initial docking':'Refined docking'));phaseGrid.append(box);
    for(const [key,label] of Object.entries(dims))field(box,'research.'+phase+'.'+key,label,rc[phase][key],'number');
  }
  const selection=select(search,el,'Selection criterion',[['diversity','Diversity'],['score','Docking score']],rc.selection_mode);
  selection.dataset.key='research.selection_mode';
  const device=select(search,el,'REINVENT4 device',[['auto','Automatic'],['cuda','CUDA'],['cpu','CPU']],rc.reinvent_device);
  device.dataset.key='research.reinvent_device';
  preset.onchange=()=>{
    const short=preset.value==='short';
    for(const [key,value] of Object.entries(shortPlan)) grid.querySelector('[data-key="research.'+key+'"]').value=short?value:rc[key];
    for(const phase of ['initial','refine']){
      for(const key of ['receptors','states','seeds']){
        phaseGrid.querySelector('[data-key="research.'+phase+'.'+key+'"]').value=short?1:rc[phase][key];
      }
    }
  };
}

export function showPdbChains(parent,pdb,el){
  parent.querySelector('#pdbChainSummary')?.remove();
  const chains=new Map();
  for(const line of pdb.split(/\r?\n/)){
    if(!line.startsWith('ATOM  '))continue;
    const id=line.slice(21,22).trim(),raw=line.slice(22,26).trim();
    if(!id||!/^[-+]?\d+$/.test(raw))continue;
    const residue=Number(raw),range=chains.get(id)||[residue,residue];
    range[0]=Math.min(range[0],residue);range[1]=Math.max(range[1],residue);chains.set(id,range);
  }
  if(!chains.size)return;
  const box=el('div');box.id='pdbChainSummary';
  const options=el('datalist');options.id='pdbChainChoices';
  for(const [id,range] of chains)options.append(new Option(id+' · '+range.join('–'),id));
  const receptor=parent.querySelector('[data-key="receptor_chain"]');
  for(const key of ['receptor_chain','peptide_chain'])parent.querySelector('[data-key="'+key+'"]').setAttribute('list',options.id);
  const use=el('button','Use selected receptor chain residue range','subtle');use.type='button';
  use.onclick=()=>{
    const range=chains.get(receptor.value);
    if(range){
      parent.querySelector('[data-key="range_start"]').value=range[0];
      parent.querySelector('[data-key="range_end"]').value=range[1];
    }
  };
  const sync=()=>{use.disabled=!chains.has(receptor.value);};receptor.oninput=sync;sync();
  box.append(el('span','Chains in uploaded PDB'),el('p',[...chains].map(([id,r])=>id+' · '+r.join('–')).join(' / ')),options,use);
  parent.prepend(box);
}

function formDialog(el,id,title,submitText) {
  const dialog=el('dialog'); dialog.id=id; dialog.className='tool-dialog';
  const form=el('form',undefined,'tool-body'), body=el('div');
  const error=el('p',undefined,'tool-error'); error.setAttribute('role','alert');
  const submit=el('button',submitText,'primary');submit.type='submit';
  const cancel=el('button','Close','subtle');cancel.type='button';cancel.onclick=()=>dialog.close();
  form.append(el('h2',title),body,error,submit,cancel);dialog.append(form);document.body.append(dialog);
  dialog.onclose=()=>dialog.remove();
  return {body,open(action){
    form.onsubmit=async event=>{
      event.preventDefault();submit.disabled=true;cancel.disabled=true;error.textContent='';
      try{await action();dialog.close();}catch(e){error.textContent=e.message;}
      finally{submit.disabled=false;cancel.disabled=false;}
    };
    dialog.oncancel=e=>{if(submit.disabled)e.preventDefault();};dialog.showModal();
  }};
}
export function deriveSelection({el,field,run,api,loadChild}){
  const {body,open}=formDialog(el,'deriveSelection','Derive Top N selection (reuse verified results)','Create derived run');
  const cfg=run.config.research;
  for(const key of ['refine_limit','review_limit','md_limit','wetlab_min','wetlab_max'])
    field(body,key,numberLabels[key],cfg[key],'number');
  const mode=select(body,el,'Selection criterion',[['diversity','Diversity'],['score','Docking score']],cfg.selection_mode);
  open(async()=>{
    const changes={selection_mode:mode.value};
    for(const input of body.querySelectorAll('[data-key]'))changes[input.dataset.key]=Number(input.value);
    const child=await api('/api/research/run/'+run.id+'/derive',changes);await loadChild(child.id);
  });
}
export async function reviewHandoff({el,run,api,onExport}){
  const path='/api/research/run/'+run.id+'/handoff';
  const {candidates}=await api(path);
  const {body,open}=formDialog(el,'handoffReview','Review and export wet-lab handoff','Export review package');
  body.append(el('p','Leave unreviewed candidates pending. Approval records the named reviewer’s assessment.'));
  const records=new Map();
  function input(parent,caption,type){
    const label=el('label',caption), control=el('input');control.type=type;
    label.append(control);parent.append(label);return control;
  }
  for(const {compound_id:cid,synthesis_evidence:evidence} of candidates){
    const group=el('fieldset');group.append(el('legend',cid));body.append(group);
    const reviewer=input(group,'Reviewer','text'), date=input(group,'Review date','date');
    const structural=input(group,'Structural evidence reviewed','checkbox');
    if(evidence){
      const link=el('a','Download candidate synthesis evidence');link.href='/artifacts/'+run.id+'/'+evidence.run_artifact;group.append(link);
    }
    const synthesis=input(group,'Synthesis evidence reviewed','checkbox');synthesis.disabled=!evidence;
    const uncertainties=input(group,'Uncertainties and limitations','text');
    const approved=input(group,'Approve this candidate for handoff','checkbox');
    records.set(cid,()=>{
      if(approved.checked&&(!reviewer.value.trim()||!date.value||!structural.checked||!synthesis.checked||!uncertainties.value.trim()))
        throw Error('Complete the review fields before approving a candidate');
      return {reviewer:reviewer.value.trim(),date:date.value,structural_reviewed:structural.checked,synthesis_reviewed:synthesis.checked,
        synthesis_evidence:synthesis.checked?evidence:null,uncertainties:uncertainties.value.trim(),approved:approved.checked};
    });
  }
  open(async()=>{
    const reviews=Object.fromEntries([...records].map(([id,read])=>[id,read()]));
    onExport(await api(path,reviews),run.id);
  });
}
