let pipelineRenderKey=null;
import {PLATFORM_VERSION} from './platform-version.js';
import {openEvidenceRevision} from './evidence-revision.js';
import {legacyLibraryRoute,updateJourney,planSummary,openResearchSettings} from './journey.js';
import {researchControls,deriveSelection,reviewHandoff,showPdbChains} from './research-forms.js';
import {screeningControls, readScreening, screeningDetail} from './predocking.js';
const $=s=>document.querySelector(s),el=(tag,text,cls)=>{const e=document.createElement(tag);if(text!==undefined)e.textContent=text;if(cls)e.className=cls;return e};
let inventory,run=null,stage='prepare',offset=0,total=0,atoms=[],boxOverlay=null,angle=.35,tilt=.15,zoom=1,loading=false,versionCompatible=false;
let selectedRunId='',runRequest=0,rowsRequest=0,logsRequest=0,structureRequest=0;
let pendingUploads=0,configSession=0;
const latestUpload=new Map();
const runReady=()=>run&&run.id===selectedRunId;
const labels={pending:'Not run',running:'Running',completed:'Computation complete',failed:'Execution failed',blocked:'Prerequisites missing',cancelled:'Stopped',interrupted:'Run interrupted'};
const counts={completed:'Completed',passed:'Passed',excluded:'Excluded',review:'Review or evidence pending',duplicates:'Exact structure duplicates',labels:'Synthesis route label counts',failure_reasons:'Main rejection reasons',shortfall:'Qualified count shortfall',imported:'Imported unique molecules',qa_usable:'Molecules available after QC',qa_pending:'QC pending',qa_failed:'All poses failed QC',input:'Input molecules',remaining:'Remaining molecules',requested:'Requested samples',sampled:'Sampled',unique:'Unique molecules',failed:'Failed molecules',processed:'Processed molecules',poses:'Docked poses',complexes:'Complex',receptor_atoms:'Receptor atoms',pocket_atoms:'Pocket atoms',simulations_completed:'Completed trajectories',scientifically_validated:'Experimental validation',md_quality_passed:'Short-MD quality passed',formal:'Qualified molecules',preliminary:'Preliminary/Exploratory candidates'};
async function api(path,body){if(body!==undefined&&!/\/cancel(?:-operation)?$/.test(path)){try{versionStatus(await api('/api/v1/versions'));}catch{versionCompatible=false;}if(!versionCompatible)throw Error('Frontend and service versions are not verified to match. Reload the page or deploy matching files before saving or starting computation.');}const r=await fetch(path,body===undefined?{}:{method:'POST',headers:{'Content-Type':'application/json','X-Yuanhe-UI-Version':PLATFORM_VERSION},body:JSON.stringify(body)});const v=await r.json();if(!r.ok){const error=Error(v.error||`HTTP ${r.status}`);error.code=v.error_code;throw error;}return v}
function message(e){if(e.code==='UI_VERSION_MISMATCH'){versionCompatible=false;$('#runForm button[type="submit"]').disabled=true;$('#stageForm button[type="submit"]').disabled=true;$('#execute').disabled=true;$('#notice').textContent='Service version changed. Reload the page or deploy matching frontend and backend files before submitting jobs.';}$('#error').textContent=e.code==='RESOURCE_BUSY'?'Compute resource occupied. This request has not been queued. Wait for the active task to finish, refresh, then start again.':e.message||String(e)}
function versionStatus(version){const commit=version.source?.commit||version.git?.commit||'unknown';versionCompatible=version.software_version===PLATFORM_VERSION;$('#platformVersion').textContent='Platform '+version.software_version+' · Source '+commit.slice(0,12)+(version.git?.dirty?' · Local changes':'');$('#platformVersion').title='Server source: '+commit+'; UI version: '+PLATFORM_VERSION;$('#runForm button[type="submit"]').disabled=!versionCompatible||pendingUploads>0;$('#stageForm button[type="submit"]').disabled=!versionCompatible;if(!versionCompatible){$('#execute').disabled=true;$('#notice').textContent='UI '+PLATFORM_VERSION+' differs from service '+version.software_version+'. Reload the page or deploy matching frontend and backend files before submitting jobs.';}}
async function init(){try{inventory=await api('/api/project');$('#newRun').disabled=false;$('#notice').textContent=inventory.notice;versionStatus(inventory.version);$('#connection').dataset.state='connected';$('#connection').textContent=versionCompatible?'Service connected':'Version mismatch';$('#modules').replaceChildren(...inventory.registered_modules.map(m=>el('span',m.module_id+' · '+m.name+' · '+m.readiness,'module'+(m.present?'':' missing'))));const select=$('#runs'),old=select.value;select.replaceChildren(new Option('Select run', ''),...inventory.runs.map(x=>new Option(x,x)));if(inventory.runs.includes(old))select.value=old;if(run)await load(run.id,false);else renderEmpty()}catch(e){versionCompatible=false;$('#newRun').disabled=true;$('#runForm button[type="submit"]').disabled=true;$('#execute').disabled=true;$('#connection').dataset.state='failed';$('#connection').textContent='Service unavailable';$('#notice').textContent='Reconnect to load modules and research runs.';message(e)}}
function renderEmpty(){pipelineRenderKey=null;const definitions=[['prepare','Complex preparation'],['peptide2mol','Peptide2Mol'],['reinvent4','REINVENT4'],['risk','Substructure risk screening'],['availability','Pre-Docking Screening'],['docking','AutoDock Vina'],['screening','Virtual screening'],['gromacs','GROMACS']];$('#pipeline').replaceChildren(...definitions.map(([k,l],i)=>{let b=el('button',undefined,'step');b.append(el('span',`0${i+1}`,'step-number'),el('strong',l),el('span','Create a run to begin','status'));b.onclick=()=>openConfig();return b}))}
async function load(id,structure=true){
  if(structure){
    if(selectedRunId!==id){
      if(handoffLinks.dataset.run!==id)handoffLinks.replaceChildren();
      $('#stageGuide').hidden=true;$('#stageGuide').dataset.view='';
      handoffButton.disabled=true;deriveButton.disabled=true;
      selectedRunId=id;run=null;rowsRequest++;logsRequest++;
      for(const key of ['execute','cancelStage','cancel','copyConfig','rescreen','stageConfig','preflightRevision']){const button=$('#'+key);if(button)button.disabled=true;}
      for(const button of document.querySelectorAll('#pipeline button'))button.disabled=true;
      for(const key of ['tableHead','tableBody','metrics','artifacts'])$('#'+key).replaceChildren();
      $('#log').textContent='';$('#rowCount').textContent='';$('#detailTitle').textContent='Loading selected run…';
      atoms=[];boxOverlay=null;draw();$('#structureCaption').textContent='Loading selected run…';
    }
  }else if(selectedRunId&&selectedRunId!==id)return;
  const request=++runRequest,structureToken=structure?++structureRequest:null;
  const current=()=>request===runRequest&&selectedRunId===id;
  try{
    const loaded=await api(`/api/project/run/${id}`);if(!current())return;
    run=loaded;if(!run.stages.some(item=>item.key===stage))stage=run.stages[0].key;
    $('#runs').value=id;render();showRunRecords();await Promise.all([rows(),logs()]);
    if(structure&&selectedRunId===id&&structureToken===structureRequest){
      const result=await api(`/api/project/run/${id}/structure`);
      if(selectedRunId!==id||structureToken!==structureRequest)return;
      boxOverlay=null;atoms=result.atoms;zoom=1;draw();$('#structureCaption').textContent=`${atoms.length.toLocaleString()} atoms · Cyan: receptor chain ${run.config.receptor_chain} · Violet: peptide chain ${run.config.peptide_chain} · Drag to rotate`;
    }
  }catch(error){if(current())throw error;}
}
function render(){if(!runReady())return;let revision=$('#preflightRevision');if(!revision){revision=el('button','Revise pre-docking evidence (preserve records)');revision.id='preflightRevision';$('#stageConfig').parentElement.append(revision);revision.onclick=async()=>{if(!runReady())return;try{await openEvidenceRevision({api,runId:run.id,stage,reload:id=>load(id,false),el})}catch(e){message(e)}}}revision.hidden=!['risk','availability'].includes(stage);revision.disabled=run.stages.some(s=>s.status==='running')||run.stages.find(s=>s.key==='docking')?.status!=='pending';const done=run.stages.filter(s=>s.status==='completed').length;$('#runProgress').value=done;$('#runProgress').max=run.stages.length;$('#progressCount').textContent=`${done} / ${run.stages.length} stages`;$('#progressLabel').textContent=run.stages.some(s=>s.status==='running')?'Computation in progress':done===run.stages.length?'Workflow complete':'Workflow progress';const current=run.stages.find(x=>x.key===stage);updateJourney(run,current,el,async key=>{
  stage=key;offset=0;render();try{await rows();await logs();}catch(e){message(e);}
});$('#stageCount').textContent=String(run.stages.length);
$('#deriveSelectionButton').disabled=!run.config.research||run.stages.find(s=>s.key==='availability')?.status!=='completed';
$('#handoffButton').disabled=!run.config.research||run.stages.find(s=>s.key==='gromacs')?.status!=='completed';
const nextPipelineKey=JSON.stringify([run.id,stage,run.stages.map(s=>[s.key,s.label,s.status,s.counts?.remaining,s.counts?.complexes,s.counts?.recovered])]);if(nextPipelineKey!==pipelineRenderKey){$('#pipeline').replaceChildren(...run.stages.map((s,i)=>{const b=el('button',undefined,'step'+(s.key===stage?' selected':''));const n=s.counts?.remaining??(s.key==='prepare'?s.counts?.complexes:null);b.append(el('span',`0${i+1}`,'step-number'),el('span',n===null||n===undefined?'—':n.toLocaleString(),'count'),el('strong',s.label),el('span',s.counts?.recovered?'Partial outputs verified':labels[s.status]||s.status,'status '+s.status));b.onclick=async()=>{stage=s.key;offset=0;render();try{await rows();await logs()}catch(e){message(e)}};return b}));pipelineRenderKey=nextPipelineKey};$('#detailTitle').textContent=current.label;$('#stageBadge').dataset.state=current.status;$('#stageBadge').textContent=current.counts?.recovered?'Partial outputs verified':labels[current.status]||current.status;$('#description').textContent=current.description+(current.substage?' · Current substage:'+current.substage:'');$('#metrics').replaceChildren(...Object.entries(current.counts||{}).map(([k,v])=>{const d=el('div',undefined,'metric'+(typeof v==='object'?' metric-details':''));d.append(el('b',typeof v==='object'?(Object.entries(v).map(([label,n])=>label+' · '+n).join('； ')||'—'):v.toLocaleString()),el('span',current.key==='gromacs'&&k==='remaining'?'MD-assessed molecules':counts[k]||k));return d}));$('#error').textContent=current.error||'';const i=run.stages.indexOf(current);$('#execute').disabled=!versionCompatible||!['pending','failed','blocked','cancelled'].includes(current.status)||run.stages.some(x=>x.status==='running')||(i>0&&run.stages[i-1].status!=='completed'&&!(stage==='risk'&&legacyLibraryRoute(run)&&run.stages.find(s=>s.key==='prepare')?.status==='completed'));$('#cancelStage').disabled=!['running','interrupted'].includes(current.status);$('#cancel').disabled=!run.stages.some(x=>['running','interrupted'].includes(x.status));$('#copyConfig').disabled=false;$('#rescreen').disabled=!versionCompatible||stage!=='screening'||!['pending','completed','failed','cancelled','blocked'].includes(current.status)||run.stages.some(x=>x.status==='running');$('#stageConfig').disabled=!['pending','failed','blocked','cancelled'].includes(current.status);$('#artifacts').replaceChildren(...Object.keys(current.artifacts||{}).filter(p=>/\.(csv|json|sdf|pdb|log|gro|xtc|dcd|png|html)$/.test(p)).slice(0,20).map(p=>{const a=el('a',p.split('/').pop());a.href='/artifacts/'+run.id+'/'+p.split('/').map(encodeURIComponent).join('/');return a}))}
async function rows(){
  if(!run||run.id!==selectedRunId)return;
  const id=run.id,key=stage,pageOffset=offset,search=$('#search').value,request=++rowsRequest;
  const matches=()=>selectedRunId===id&&run?.id===id&&stage===key&&offset===pageOffset&&$('#search').value===search;
  const current=()=>request===rowsRequest&&matches();
  try{
    const data=await api(`/api/project/run/${id}/rows/${key}?offset=${pageOffset}&search=${encodeURIComponent(search)}`);
    if(!current())return;
    total=data.total;const available=[...new Set(data.rows.flatMap(Object.keys))];const preferred=['compound_id','id','smiles','decision','labels','status_labels','severity','reason','qualification','pose_id','tier','evidence_score'];const cols=[...preferred.filter(k=>available.includes(k)),...available.filter(k=>!preferred.includes(k))].slice(0,10);const tr=el('tr');cols.forEach(c=>tr.append(el('th',c)));$('#tableHead').replaceChildren(tr);$('#tableBody').replaceChildren(...data.rows.map(r=>{const tr=el('tr');cols.forEach(c=>{const td=el('td',typeof r[c]==='object'?JSON.stringify(r[c]):r[c]??'');td.title=r[c]??'';tr.append(td)});tr.onclick=async()=>{if(!matches())return;const token=++structureRequest,viewCurrent=()=>matches()&&token===structureRequest;const smi=r.smiles||r.canonical_smiles;try{const pose=await api(`/api/project/run/${id}/pose/${key}?id=${encodeURIComponent(r.pose_id||r.id||r.compound_id||'')}`);if(!viewCurrent())return;if(pose.atoms.length){atoms=pose.atoms;boxOverlay=null;zoom=1;draw();$('#structureCaption').textContent=pose.caption}const detail=['risk','availability'].includes(key)?await api(`/api/project/run/${id}/predocking/${key}?id=${encodeURIComponent(r.id)}`):null;const data=detail||(smi?await api('/api/mol2d?smiles='+encodeURIComponent(smi)):{});if(!viewCurrent())return;let panel=$('#predockingDetails');if(!panel){panel=el('div');panel.id='predockingDetails';panel.style.cssText='white-space:pre-wrap;max-height:420px;overflow:auto;font-size:12px';$('#moleculeImage').parentElement.append(panel)}if(detail)screeningDetail(panel,detail,el);else panel.replaceChildren();$('#moleculeImage').replaceChildren();if(data.svg){const doc=new DOMParser().parseFromString(data.svg,'image/svg+xml');const svg=doc.documentElement;if(svg.tagName.toLowerCase()==='svg')$('#moleculeImage').append(document.importNode(svg,true))}else $('#moleculeImage').textContent=data.reason||'No structure image'}catch(e){if(viewCurrent())message(e)}};return tr}));$('#empty').hidden=data.rows.length>0;$('#rowCount').textContent=`· ${total} records`;$('#pageInfo').textContent=total?`${offset+1}–${Math.min(offset+100,total)} / ${total}`:'0';$('#prev').disabled=offset===0;$('#next').disabled=offset+100>=total
  }catch(error){if(current())throw error;}
}
async function logs(){
  if(!run||run.id!==selectedRunId)return;
  const id=run.id,key=stage,request=++logsRequest;
  const current=()=>request===logsRequest&&selectedRunId===id&&run?.id===id&&stage===key;
  try{const result=await api(`/api/project/run/${id}/log/${key}`);if(current())$('#log').textContent=result.text||'No logs yet';}
  catch(error){if(current())throw error;}
}
function openConfig(config){if(!inventory){message('Service unavailable. Reconnect before creating a run.');return;}configSession++;for(const id of ['structureUpload','candidatesUpload'])$('#'+id).value='';for(const id of ['uploadStatus','candidatesUploadStatus'])$('#'+id).textContent='';const draft=structuredClone(config||inventory.defaults);
if(!config&&draft.research&&draft.candidate_source==='auto')draft.candidate_source=(draft.imported_candidates||draft.research.external_library)?'combined':'generated';
$('#config').value=JSON.stringify(draft,null,2);$('#formError').textContent='';basicForm(draft);$('#dialog').showModal()}
$('#newRun').onclick=()=>openConfig();$('#copyConfig').onclick=()=>{if(!runReady())return;const cfg={...run.config};delete cfg.input_sha256;openConfig(cfg)};$('#closeDialog').onclick=()=>$('#dialog').close();$('#refresh').onclick=init;$('#overview').onclick=()=>window.scrollTo({top:0,behavior:'smooth'});$('#runs').onchange=async e=>{if(e.target.value)try{offset=0;await load(e.target.value)}catch(e){message(e)}};
$('#runForm').onsubmit=async e=>{e.preventDefault();try{if(pendingUploads)throw Error('Wait for input uploads to finish');const cfg=readBasic();const preview=await api('/api/research/preview',cfg);if(!window.confirm('Create frozen research task (no computation starts yet)?\n'+planSummary(preview.plan)))return;const r=await api('/api/project/runs',cfg);$('#dialog').close();await init();await load(r.id)}catch(e){$('#formError').textContent=e.message}};
$('#execute').onclick=async()=>{if(!runReady())return;try{if(run.research_plan&&!window.confirm('Start this stage with frozen configuration?\n'+planSummary(run.research_plan)))return;$('#execute').disabled=true;await api(`/api/project/run/${run.id}/start/${stage}`,{});await load(run.id,false)}catch(e){message(e)}};
$('#cancelStage').onclick=async()=>{if(!runReady())return;try{await api(`/api/project/run/${run.id}/cancel`,{stage});await load(run.id,false)}catch(e){message(e)}};
$('#cancel').onclick=async()=>{if(!runReady())return;try{await api(`/api/project/run/${run.id}/cancel`,{});await load(run.id,false)}catch(e){message(e)}};
$('#prev').onclick=()=>{offset=Math.max(0,offset-100);rows().catch(message)};$('#next').onclick=()=>{offset+=100;rows().catch(message)};let searchTimer;$('#search').oninput=()=>{clearTimeout(searchTimer);searchTimer=setTimeout(()=>{offset=0;rows().catch(message)},250)};
const canvas=$('#structure'),ctx=canvas.getContext('2d');function draw(){const w=canvas.width,h=canvas.height;ctx.clearRect(0,0,w,h);$('#structureEmpty').hidden=atoms.length>0;if(!atoms.length)return;const center=[0,1,2].map(i=>atoms.reduce((s,a)=>s+a.p[i],0)/atoms.length),extent=Math.max(...[0,1,2].map(i=>Math.max(...atoms.map(a=>a.p[i]))-Math.min(...atoms.map(a=>a.p[i])))),scale=Math.min(w,h)*.75/Math.max(extent,1)*zoom;const ca=Math.cos(angle),sa=Math.sin(angle),ct=Math.cos(tilt),st=Math.sin(tilt);const points=atoms.map(a=>{let [x,y,z]=a.p.map((v,i)=>v-center[i]);let xx=x*ca+z*sa,zz=-x*sa+z*ca;return {...a,x:w/2+xx*scale,y:h/2+(y*ct-zz*st)*scale,z:y*st+zz*ct}}).sort((a,b)=>a.z-b.z);points.forEach(p=>{ctx.globalAlpha=p.name==='CA'?.95:.35;ctx.fillStyle=(p.chain==='LIG'||p.chain===run?.config.peptide_chain)?'#725091':'#146f76';ctx.beginPath();ctx.arc(p.x,p.y,p.name==='CA'?3:1.2,0,Math.PI*2);ctx.fill()});ctx.globalAlpha=1;if(boxOverlay){const corners=[];for(let a=0;a<8;a++){const p=boxOverlay.center.map((v,i)=>v+((a>>i)&1?1:-1)*boxOverlay.size[i]/2);let[x,y,z]=p.map((v,i)=>v-center[i]);let xx=x*ca+z*sa,zz=-x*sa+z*ca;corners.push([w/2+xx*scale,h/2+(y*ct-zz*st)*scale])}ctx.strokeStyle='#9b5b16';ctx.lineWidth=2;for(let a=0;a<8;a++)for(let i=0;i<3;i++){let b=a^(1<<i);if(b>a){ctx.beginPath();ctx.moveTo(...corners[a]);ctx.lineTo(...corners[b]);ctx.stroke()}}}}
let pointer;canvas.onpointerdown=e=>{pointer=[e.clientX,e.clientY];canvas.setPointerCapture(e.pointerId)};canvas.onpointermove=e=>{if(pointer){angle+=(e.clientX-pointer[0])*.01;tilt+=(e.clientY-pointer[1])*.01;pointer=[e.clientX,e.clientY];draw()}};canvas.onpointerup=canvas.onpointercancel=()=>pointer=null;canvas.addEventListener('wheel',e=>{e.preventDefault();zoom=Math.max(.3,Math.min(5,zoom*Math.exp(-e.deltaY*.001)));draw()},{passive:false});draw();init();setInterval(async()=>{if(!run||loading||document.querySelector('dialog[open]'))return;loading=true;try{await load(run.id,false)}catch(e){message(e)}finally{loading=false}},4000);

const settings={risk:[['predocking','Risk rules, policies and exceptions (JSON); synthesis settings are saved with the run'],['imported_candidates','External molecule library CSV / SDF path (both gates remain required)']],availability:[['predocking','Retrosynthesis model/time/depth, batch concurrency and route reviews (JSON)']],peptide2mol:[['peptide_python','Peptide2Mol Python Path']],reinvent4:[['reinvent_executable','REINVENT4 Executable path'],['core_selections','Reviewed core selections (JSON array, e.g. [{"seed_id":"seed_00000","key_atom_indices":[1,2]}])']],docking:[['vina','Official AutoDock Vina 1.2.7 executable'],['docking_cpu','CPU threads per task'],['docking_workers','Concurrent CPU tasks'],['docking_total_threads','Total CPU thread budget'],['exhaustiveness','Search exhaustiveness'],['num_modes','Maximum poses'],['energy_range','Energy range / kcal mol-1'],['docking_seeds','Docking seeds (JSON array; [] uses run seed)'],['docking_receptor','Reviewed full receptor PDB Path'],['docking_box','Reviewed docking box / Å (JSON, e.g. {"center":[0,0,0],"size":[20,20,20]})']],screening:[['screen_python','Virtual screening Python Path'],['screening_budget','Screening budget:quick / redock_trial / full']],gromacs:[['gmx','GROMACS gmx Executable path'],['gromacs_tpr','Prepared and equilibrated production.tpr Path'],['gromacs_system_reviewed','I confirmed membrane system, force field, equilibration and candidate consistency']]};
function field(parent,key,label,value,type='text'){const wrap=el('label',label),input=el(type==='textarea'?'textarea':'input');input.dataset.key=key;if(type!=='textarea')input.type=type;if(type==='number'){input.step=['energy_range','research.md_production_ns','research.disk_reserve_gb','research.estimated_md_gb_per_candidate'].includes(key)?'any':'1';input.required=true;}if(type==='checkbox')input.checked=!!value;else input.value=typeof value==='object'?JSON.stringify(value):value??'';wrap.append(input);parent.append(wrap)}
function basicForm(cfg){
 const parent=$('#basicFields');parent.replaceChildren();
 field(parent,'structure','Complex PDB(project-relative path)',cfg.structure);
 field(parent,'imported_candidates','External molecules CSV (project-relative path; optional)',cfg.imported_candidates||'');
 field(parent,'receptor_chain','Receptor chain',cfg.receptor_chain);
 field(parent,'peptide_chain','Peptide chain',cfg.peptide_chain);
 field(parent,'range_start','First receptor residue',cfg.receptor_range[0],'number');
 field(parent,'range_end','Last receptor residue',cfg.receptor_range[1],'number');
 if(cfg.research){
   const label=el('label','Screening target profile'), profile=el('select');
   const profiles=inventory.target_profiles||[cfg.target_profile||'generic'];
   const profileNames={
     a2a_public:'A2A / 4EIY — crystallographic ZMA pocket',
     generic:'Generic — use the uploaded receptor',
     ecmurj:'EcMurJ — bundled 9NU4 structure and P0AF16 sequence'
   };
   for(const value of profiles)profile.append(new Option(profileNames[value]||value,value));
   profile.dataset.key='target_profile';profile.value=cfg.target_profile;label.append(profile);parent.append(label);
   const info=el('p','4EIY uses the bound ZMA ligand to define the pocket. No peptide chain is used.');
   const box=k=>parent.querySelector('[data-key="'+k+'"]');
   const initial={};
   const preset={structure:'00_workbench/public_blind/scoring/DEV/receptor.pdb',receptor_chain:'A',peptide_chain:'B',range_start:2,range_end:307};
   for(const key in preset)initial[key]=box(key).value;
   function updateReference(){
     const active=profile.value==='a2a_public';
     info.hidden=!active;
     for(const key in preset){
       const input=box(key);
       if(active){initial[key]=input.value;input.value=preset[key]}
       else if(input.readOnly)input.value=initial[key];
       input.readOnly=active;
     }
     box('peptide_chain').closest('label').hidden=active;
   }
   profile.addEventListener('change',updateReference);
   parent.append(info);updateReference();
   researchControls(parent,cfg,el,field);
 }else field(parent,'budget','Historical sampling budget',cfg.budget,'number');
 field(parent,'seed','Random seed',cfg.seed,'number');
 const screening=el('details');screening.append(el('summary','Pre-docking model settings'));parent.append(screening);
 screeningControls(screening,cfg,el);
}
function readBasic(){
 const cfg=JSON.parse($('#config').value);
 for(const e of $('#basicFields').querySelectorAll('[data-key]')){
   const key=e.dataset.key,val=e.type==='number'?Number(e.value):e.value;
   if(key==='range_start')cfg.receptor_range[0]=val;
   else if(key==='range_end')cfg.receptor_range[1]=val;
   else {
     const parts=key.split('.'),last=parts.pop();parts.reduce((obj,k)=>obj[k],cfg)[last]=val;
   }
 }
 readScreening($('#basicFields'),cfg);return cfg;
}
$('#stageConfig').onclick=()=>{
 if(!runReady())return;
 if(run.config.research){openResearchSettings(run,stage,el);return;}
 const fields=settings[stage]||[], values={...run.config,...run.reviews[stage]};
 const body=$('#stageFields');body.replaceChildren();
 $('#settingsTitle').textContent=run.stages.find(s=>s.key===stage).label+' · Settings';
 $('#settingsError').textContent='';
 for(const [key,label] of fields){
   let type='text';
   if(key==='gromacs_system_reviewed')type='checkbox';
   else if(['core_selections','docking_box','docking_seeds'].includes(key))type='textarea';
   else if(['docking_cpu','docking_workers','docking_total_threads','exhaustiveness','num_modes','energy_range'].includes(key))type='number';
   field(body,key,label,values[key],type);
 }
 if(!fields.length)body.textContent='This stage uses the structure and chain settings saved when the run was created.';
 $('#stageDialog').showModal();
};
$('#closeSettings').onclick=()=>$('#stageDialog').close();$('#stageForm').onsubmit=async e=>{e.preventDefault();try{let payload={};for(const x of $('#stageFields').querySelectorAll('input,textarea'))payload[x.dataset.key]=x.type==='checkbox'?x.checked:x.tagName==='TEXTAREA'?JSON.parse(x.value):x.type==='number'?Number(x.value):x.value;await api(`/api/project/run/${run.id}/review/${stage}`,payload);$('#stageDialog').close();await load(run.id,false)}catch(e){$('#settingsError').textContent=e.message}};

import {mountStudio} from './studio-tools.js';
mountStudio({api,getRun:()=>runReady()?run:null,getInventory:()=>inventory,reload:()=>run?load(run.id,false):init(),refresh:init,showScene:(a,b,caption)=>{atoms=a;boxOverlay=b||null;zoom=1;draw();$('#structureCaption').textContent=caption},message});
async function uploadInput(e,kind,key,statusId){
 const file=e.target.files[0];if(!file)return;const session=configSession,request=Symbol();latestUpload.set(kind,request);pendingUploads++;
 $('#runForm button[type="submit"]').disabled=true;
 try{
  if(file.size>8*1024*1024)throw Error('Maximum input file size 8 MB');
  const contents=await file.text();
  const saved=await api('/api/studio/upload',{kind,name:file.name,text:contents});
  if(session!==configSession||latestUpload.get(kind)!==request)return;
  $('#basicFields input[data-key="'+key+'"]').value=saved[key];
  if(kind==='structure')showPdbChains($('#basicFields'),contents,el);
  const mode=$('#basicFields [data-key="candidate_source"]');
  if(kind==='candidates'&&mode?.value==='generated')mode.value='combined';
  $('#'+statusId).textContent=file.name+(kind==='candidates'?' · '+saved.rows+' rows · File saved; chemistry will be screened':' · Input snapshot saved');
  $('#formError').textContent='';
 }catch(error){if(session===configSession&&latestUpload.get(kind)===request)$('#formError').textContent=error.message}
 finally{pendingUploads--;$('#runForm button[type="submit"]').disabled=!versionCompatible||pendingUploads>0;}
}
$('#structureUpload').onchange=e=>uploadInput(e,'structure','structure','uploadStatus');
$('#candidatesUpload').onchange=e=>uploadInput(e,'candidates','imported_candidates','candidatesUploadStatus');

$('#rescreen').onclick=async()=>{if(!runReady())return;try{$('#rescreen').disabled=true;await api(`/api/project/run/${run.id}/rescreen`,{});await load(run.id,false)}catch(e){message(e)}};

// Research controls use the same API and frozen schema as the CLI.
const researchPanel=el('section',undefined,'panel');researchPanel.append(el('h2','Research configuration / MD / wet-lab handoff'));
const researchDetails=el('pre'),recordsDetail=el('details');recordsDetail.append(el('summary','Frozen settings and execution records'),researchDetails);
const deriveButton=el('button','Derive Top N selection (reuse verified results)');
deriveButton.id='deriveSelectionButton';deriveButton.onclick=()=>{if(runReady()&&run.config.research)deriveSelection({el,field,run,api,loadChild:async id=>{await init();await load(id);}});};
const handoffButton=el('button','Review and export wet-lab handoff');
handoffButton.id='handoffButton';handoffButton.onclick=async()=>{
 if(!runReady()||!run.config.research)return;
 try{await reviewHandoff({el,api,run,onExport:(result,id)=>{
   const link=el('a',`Download handoff (${result.wetlab_ready} ready)`);
   const summary=el('a','Download review manifest (JSON)');
   link.href='/artifacts/'+id+'/'+result.artifact;summary.href='/artifacts/'+id+'/'+result.manifest;
   handoffLinks.dataset.run=id;handoffLinks.replaceChildren(link,summary);
 }})}catch(e){message(e)}
};
deriveButton.disabled=true;handoffButton.disabled=true;
const handoffLinks=el('div',undefined,'artifacts');
researchPanel.append(deriveButton,handoffButton,handoffLinks,recordsDetail);document.querySelector('main').append(researchPanel);
function showRunRecords(){
 if(!recordsDetail.open||!runReady())return;
 researchDetails.textContent=JSON.stringify({versions:run.manifest||{status:'Historical run: original versions only; unknown values are not inferred'},resolved:run.resolved_configuration,config:run.config.research,plan:run.research_plan,md:run.md_progress},null,2);
}
recordsDetail.ontoggle=showRunRecords;

$('#config').addEventListener('change',()=>{try{basicForm(JSON.parse($('#config').value))}catch(e){$('#formError').textContent=e.message}});

$('#systemVersions').onclick=async()=>{try{
 const [versions,modules,protocols]=await Promise.all([api('/api/v1/versions'),api('/api/v1/modules'),api('/api/v1/protocols')]);
 const dialog=el('dialog'),close=el('button','Close'),heading=el('h2','Yuanhe Bio Platform · System & Versions');
 close.onclick=()=>{dialog.close();dialog.remove()};dialog.append(heading,close);
 dialog.append(el('p','AI-Driven Drug Discovery Platform'));
 dialog.append(el('pre',JSON.stringify(versions,null,2)));
 for(const backend of modules.backends)dialog.append(el('p',backend.backend_id+' · '+backend.readiness+' · implemented: '+backend.implemented+' · installed: '+backend.installed+' · verified: '+backend.verified+' · runnable: '+backend.runnable));
 dialog.append(el('h3','Scientific protocols'));
 for(const p of protocols.protocols)dialog.append(el('p',p.protocol_id+'@'+p.protocol_version+' · '+p.scientific_validation));
 dialog.append(el('p',run?.manifest?'Selected run: '+run.manifest.software_version+' / '+run.manifest.protocol_id+'@'+run.manifest.protocol_version:'Select a run to see its original identities.'));
 document.body.append(dialog);dialog.showModal();
}catch(e){message(e)}};
