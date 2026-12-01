import {scientificChart} from './scientific-chart.js';
const E=(tag,text)=>{const x=document.createElement(tag);if(text!==undefined)x.textContent=text;return x};
export function mountStudio(ctx){
 const {api,getRun,getInventory,reload,showScene,message}=ctx;
 let dialog=null,error=null,polling=false;
 const route=(action)=>{const r=getRun();if(!r)throw Error('Create or select a research run first');return `/api/studio/run/${r.id}/${action}`};
 const fail=e=>{if(error)error.textContent=e.message||String(e);else message(e)};
 function button(parent,text,action){const b=E('button',text);b.type='button';b.className='subtle';b.onclick=async()=>{b.disabled=true;try{await action()}catch(e){fail(e)}finally{b.disabled=false}};parent.append(b);return b}
 function open(title){if(dialog){dialog.close();dialog.remove()}dialog=E('dialog');dialog.className='tool-dialog';const head=E('div');head.className='panel-title';head.append(E('h2',title));button(head,'Close',()=>dialog.close());dialog.append(head);const body=E('div');body.className='tool-body';dialog.append(body);error=E('p');error.className='tool-error';dialog.append(error);document.body.append(dialog);dialog.showModal();return body}
 function note(parent,text){const n=E('p',text);n.className='review-note';parent.append(n)}
 function input(parent,label,value,type='text',options){const l=E('label',label),x=E(options?'select':type==='textarea'?'textarea':'input');if(options)for(const [v,t] of options)x.append(new Option(t,v));else if(type!=='textarea')x.type=type;if(type==='number'){x.step='any';x.required=true;}if(type==='checkbox')x.checked=!!value;else x.value=value??'';l.append(x);parent.append(l);return x}
 function grid(parent){const g=E('div');g.className='form-grid';parent.append(g);return g}
 function table(parent,object){const t=E('table');t.className='detail-table';for(const [k,v] of Object.entries(object||{})){const tr=E('tr');tr.append(E('th',k),E('td',typeof v==='object'?JSON.stringify(v,null,2):String(v)));t.append(tr)}parent.append(t)}
 async function launch(kind,payload){const result=await api(route(kind),payload);dialog?.close();await poll();return result}
 async function poll(){if(!getRun()||polling)return;polling=true;const rid=getRun().id;try{const data=await api(`/api/studio/run/${rid}/operations`);if(getRun()?.id!==rid)return;const list=document.querySelector('#operationList');list.replaceChildren();const active=data.operations.filter(x=>x.status==='running');document.querySelector('#operationStatus').textContent=active.length?'Executing: '+active.map(x=>x.kind).join(', '):'No preparation task running';if(active.length||data.operations.some(x=>x.status==='interrupted'))document.querySelector('#cancel').disabled=false;for(const op of data.operations){const d=E('details');d.className='operation-card';d.append(E('summary',`${op.kind} · ${op.status} · ${op.id}`));if(['running','interrupted'].includes(op.status))button(d,'Stop this operation',async()=>{await api(`/api/studio/run/${rid}/cancel-operation`,{operation:op.id});await poll();await reload()});if(op.error)d.append(E('p',op.error));table(d,op.result);d.append(E('pre',op.log||'No log yet'));list.append(d)}}catch(e){message(e)}finally{polling=false}}
 const tools=document.querySelector('#studioTools');
 function tool(key,caption,action){
  const control=button(tools,caption,action);
  control.dataset.tool=key;control.dataset.caption=caption;
  return control;
 }
 button(tools,'Verify upstream and continue MD',async()=>{const body=open('MD continuation audit');const result=await api(route('continue-md'),{});table(body,result);note(body,'Original generation, docking and screening outputs are hash-verified. Exploratory MD does not change formal qualification.');});
 tool('receptor','① Prepare and review receptor / Docking box',async()=>{
  const r=getRun();if(!r)throw Error('Create a run first');const body=open('Receptor preparation and docking box');
  note(body,'Available after complex preparation, including while molecular generation is running. CPU preparation has an independent slot; review and apply the result before docking. Construct and existing heavy-atom coordinates are preserved; protonation, artificial termini and new side chains require review.');
  const g=grid(body),ph=input(g,'Preparation pH',7.4,'number'),repair=input(g,'Allow missing side-chain completion (no missing-loop rebuilding)',false,'checkbox');
  const fragments=input(g,'Allow missing regions as independent chain fragments (artificial termini; exploratory only)',false,'checkbox');
  note(body,'Long peptide connections are blocked by default. Fragment preparation adds explicit chain breaks and artificial termini while preserving author residue identifiers and existing heavy atoms; it does not rebuild missing loops.');
  const rebuild=input(g,'Explicitly rebuild selected sidechains (backbone and all other original heavy atoms stay fixed)',false,'checkbox');
  const rebuildIds=input(g,'Sidechains to rebuild: author chain:residue, comma-separated (for example A:165)','');
  const rebuildReason=input(g,'Side-chain reconstruction rationale','','textarea');
  note(body,'Existing sidechains are not rebuilt automatically. Selected sidechains are local models, not recovered experimental conformations. Amber14 prepares hydrogens after original heavy atoms are fixed.');
  const templateIds=input(body,'Missing sidechains: one-template initialization (author chain:residue)','');
  const templateReason=input(body,'Missing-sidechain template rationale','','textarea');
  button(body,'Add hydrogens and inspect receptor',()=>launch('receptor',{pH:Number(ph.value),repair_sidechains:repair.checked,allow_chain_fragments:fragments.checked,allow_sidechain_rebuild:rebuild.checked,sidechain_residues:rebuildIds.value.split(',').map(x=>x.trim()).filter(Boolean),sidechain_reason:rebuildReason.value,template_missing_residues:templateIds.value.split(',').map(x=>x.trim()).filter(Boolean),template_reason:templateReason.value}));
  const data=await api(route('operations'));const ops=data.operations.filter(x=>x.kind==='receptor'&&x.status==='completed');
  const chosen=input(body,'Select prepared receptor',ops[0]?.id,'text',ops.map(x=>[x.id,`${x.id} · pH ${x.result.pH}`]));
  const receptorAudit=E('div');body.append(receptorAudit);const showAudit=()=>{receptorAudit.replaceChildren();const op=ops.find(x=>x.id===chosen.value);if(op)table(receptorAudit,{connectivity:op.result.connectivity_output,topology:op.result.topology_output,fragmentation:op.result.fragmentation,sidechain_rebuild:op.result.sidechain_rebuild,hydrogen_geometry:op.result.hydrogen_geometry,hydrogen_forcefield:op.result.hydrogen_forcefield,added_atom_refinement:op.result.added_atom_refinement,meeko_check:op.result.meeko_check,template_initialization:op.result.template_initialization});};chosen.onchange=showAudit;showAudit();
  const residues=input(body,'Pocket residue numbers (comma-separated)','50,51,53,54,237,240,241,244');
  const boxgrid=grid(body);const values=(r.reviews.docking||{}).docking_box||r.config.docking_box||{center:[0,0,0],size:[20,20,20]};
  const center=values.center.map((v,i)=>input(boxgrid,`Center ${'XYZ'[i]} / Å`,v,'number')),size=values.size.map((v,i)=>input(boxgrid,`Side lengths ${'XYZ'[i]} / Å`,v,'number'));let scene=null;
  const inlineScene=E('div');body.append(inlineScene);const displayBox=(atoms,b,caption)=>{inlineScene.replaceChildren();miniViewer(inlineScene,atoms,b);note(inlineScene,caption);showScene(atoms,b,caption)};
  const currentBox=()=>({center:center.map(x=>Number(x.value)),size:size.map(x=>Number(x.value))});
  button(body,'Calculate and preview box from selected residues',async()=>{scene=await api(route('box'),{residues:residues.value.split(',').map(x=>Number(x.trim())),padding:5});scene.box.center.forEach((v,i)=>center[i].value=v.toFixed(3));scene.box.size.forEach((v,i)=>size[i].value=v.toFixed(3));displayBox(scene.atoms,currentBox(),'Orange wireframe: docking box; cyan: receptor; violet: reference peptide');});
  button(body,'Preview adjusted box',async()=>{if(!scene)scene=await api(route('box'),{residues:residues.value.split(',').map(x=>Number(x.trim())),padding:5});displayBox(scene.atoms,currentBox(),'Box adjusted; save review to apply');});
  const review=input(body,'I reviewed the receptor, termini,pH assumptions and box coverage',false,'checkbox');
  button(body,'Apply receptor and docking box',async()=>{if(!chosen.value)throw Error('Wait for receptor preparation, then reopen this wizard');await api(route('receptor-apply'),{operation:chosen.value,box:currentBox(),reviewed:review.checked});dialog.close();await reload()});
 });
 tool('core','② Select molecular core',async()=>{
  const body=open('Select core atoms to preserve');note(body,'Select key atoms that must be retained. The core also automatically retains the complete ring/linker framework and shortest paths to selected atoms. Indices follow the actual SDF heavy-atom order. LibInvent requires exactly one attachment boundary; record the rationale.');
  const seeds=(await api(route('seeds'))).rows;if(!seeds.length)throw Error('First complete Peptide2Mol Generate');
  const select=input(body,'Seed',seeds[0].id,'text',seeds.map(s=>[s.id,s.id+' · '+s.smiles]));
  const suggestions=E('div'),panel=E('div'),status=E('div');panel.className='core-canvas';status.setAttribute('aria-live','polite');
  body.append(suggestions,panel,status);
  const reason=input(body,'Core retention rationale','','textarea');
  const save=E('button','Save core');save.type='button';save.className='subtle';body.append(save);
  const remove=button(body,'Remove this reviewed core',async()=>{await api(route('core-remove'),{seed_id:select.value});dialog.close();await reload()});
  remove.hidden=true;
  let seedVersion=0,previewVersion=0,picked=new Set(),selectedInfo=null,overlay=null,valid=false,saving=false;
  const svgNode=name=>document.createElementNS('http://www.w3.org/2000/svg',name);
  const values=()=>[...picked].sort((a,b)=>a-b);
  const syncSave=()=>{save.disabled=saving||!valid||!reason.value.trim()};
  reason.oninput=syncSave;
  function paint(result){
   overlay?.replaceChildren();
   for(const dot of panel.querySelectorAll('.core-hit')){
    const active=picked.has(Number(dot.dataset.atom));dot.classList.toggle('selected',active);dot.setAttribute('aria-pressed',String(active));
   }
   for(const edge of result?.boundary||[]){
    const from=selectedInfo.atoms[edge.inside-1],to=selectedInfo.atoms[edge.outside-1],line=svgNode('line');
    for(const [key,value] of Object.entries({x1:from.x,y1:from.y,x2:to.x,y2:to.y,stroke:'#cd520c','stroke-width':5,'stroke-dasharray':'6 4'}))line.setAttribute(key,value);
    overlay.append(line);
   }
  }
  function facts(label,value){const p=E('p');p.append(E('strong',label),document.createTextNode(' '+value));status.append(p)}
  async function preview(){
   const version=++previewVersion,seed=select.value;valid=false;syncSave();paint();status.replaceChildren();
   if(!picked.size){status.append(E('p','Choose atoms or a suggested core to preview the attachment boundary.'));return}
   facts('Selected atoms',values().join(', '));
   let result;
   try{result=await api(route('core-preview'),{seed_id:seed,indices:values()})}
   catch(err){if(version===previewVersion)fail(err);return}
   if(version!==previewVersion||seed!==select.value||!panel.isConnected)return;
   valid=result.valid;syncSave();paint(result);
   facts('Retained atoms',result.retained.join(', ')||'—');
   facts('Attachment bonds (retained → outside)',result.boundary.map(b=>b.inside+' → '+b.outside+' ('+b.bond+')').join(', ')||'0');
   if(valid)facts('LibInvent scaffold',result.scaffold);else status.append(E('p',result.reason));
  }
  async function show(){
   const version=++seedVersion,seed=select.value;++previewVersion;selectedInfo=null;overlay=null;valid=false;picked=new Set();
   reason.value='';remove.hidden=true;syncSave();panel.replaceChildren();status.replaceChildren();suggestions.replaceChildren();
   let info;try{info=await api(route('core')+'?id='+encodeURIComponent(seed))}
   catch(err){if(version===seedVersion)fail(err);return}
   if(version!==seedVersion||seed!==select.value||!panel.isConnected)return;
   selectedInfo=info;
   const prev=(getRun().reviews.reinvent4?.core_selections||getRun().config.core_selections||[]).find(x=>x.seed_id===seed);
   picked=new Set(prev?.key_atom_indices||[]);reason.value=prev?.review_reason||'';remove.hidden=!prev;
   if(info.suggestions.length){
    suggestions.append(E('h3','Editable single-attachment suggestions'));
    for(const option of info.suggestions){
     const b=button(suggestions,option.indices.join(', ')+' · '+option.boundary[0].inside+' → '+option.boundary[0].outside,async()=>{picked=new Set(option.indices);await preview()});
     b.dataset.coreSuggestion=option.indices.join(',');
    }
   }else suggestions.append(E('p',info.suggestion_reason));
   const doc=new DOMParser().parseFromString(info.svg,'image/svg+xml'),svg=document.importNode(doc.documentElement,true);
   panel.append(svg);overlay=svgNode('g');overlay.setAttribute('pointer-events','none');svg.append(overlay);
   for(const a of info.atoms){
    const dot=svgNode('circle');
    for(const [key,value] of Object.entries({cx:a.x,cy:a.y,r:13,class:'core-hit',tabindex:'0',role:'button','aria-label':'Atom '+a.index+' '+a.element}))dot.setAttribute(key,value);
    dot.dataset.atom=a.index;
    const toggle=()=>{if(picked.has(a.index))picked.delete(a.index);else picked.add(a.index);preview().catch(fail)};
    dot.onclick=toggle;dot.onkeydown=e=>{if(e.key==='Enter'||e.key===' '){e.preventDefault();toggle()}};svg.append(dot);
   }
   await preview();
  }
  select.onchange=()=>show().catch(fail);
  save.onclick=async()=>{
   if(save.disabled)return;saving=true;syncSave();
   try{await api(route('core'),{seed_id:select.value,indices:values(),reason:reason.value});dialog.close();await reload()}
   catch(err){fail(err)}finally{saving=false;syncSave()}
  };
  await show();
 });
 tool('screen','③ Choose screening depth',async()=>{
  const body=open('Virtual screening and redocking'),r=getRun();if(!r)throw Error('Create a run first');
  note(body,'Quick screening skips multiseed redocking. Redocking trials and/full screening retain strict qualification rules; preliminary and qualified candidates are counted separately.');
  const sel=input(body,'Budget',(r.reviews.screening||{}).screening_budget||r.config.screening_budget||'quick','text',[['quick','Quick screening: skip redocking'],['redock_trial','Redocking trial: up to 5 molecules × 3 seeds'],['full','Full screening: up to 200 molecules redocked']]);
  if(r.config.research){
   sel.disabled=true;note(body,'This research run uses the screening depth selected at creation.');
   button(body,'Copy this plan and choose a different screening depth',()=>{dialog.close();document.querySelector('#copyConfig').click();});return;
  }
  button(body,'Save screening plan',async()=>{await api(`/api/project/run/${r.id}/review/screening`,{screen_python:r.config.screen_python||r.config.chem_python,screening_budget:sel.value});dialog.close();await reload()});
 });
 tool('build','④ Select candidate and build membrane',async()=>{
  const body=open('Build ligand/–MurJ membrane system');const r=getRun();if(!r)throw Error('Create a run first');
  const candidateData=await api(route('candidates')),orientation=candidateData.orientation;
  const rows=candidateData.rows.filter(row=>!row.md_skip_reason);
  for(const row of candidateData.rows.filter(x=>x.md_skip_reason))note(body,[row.compound_id,row.pose_id,row.md_skip_reason].filter(Boolean).join(' · '));
  if(!rows.length){note(body,'No screened pose is available for construction.');return}
  const poseLabel=row=>[row.compound_id,row.pose_id,row.research_receptor?.sha256?.slice(0,12),row.qualification].filter(Boolean).join(' · ');
  const options=rows.map((row,index)=>[String(index),poseLabel(row)]);
  const selection=row=>Object.fromEntries(['compound_id','pose_id','sdf'].filter(key=>row[key]).map(key=>[key,row[key]]));
  const parent=row=>row.research_compound_id||row.compound_id;
  note(body,'Uses Amber14/Lipid17 + GAFF2 / HF-RESP to construct an idealized single-lipid bilayer. Pure POPE/POPC does not represent a complete bacterial membrane. Preview and review orientation first; the default Z direction is not a validated membrane orientation.');
  const g=grid(body),candidate=input(g,'Screening candidate','0','text',options);
  const lipid=input(g,'Idealized membrane lipid','POPE','text',['POPE','POPC','DPPC','DOPC'].map(x=>[x,x]));
  const salt=input(g,'Salt concentration / mol/L',.15,'number'),temp=input(g,'Temperature / K',310,'number'),padding=input(g,'Solvent padding / nm',1.2,'number'),equil=input(g,'NPT Total equilibration duration / ns',2,'number'),production=input(g,'Single trajectory production / ns',r.config.research?.md_production_ns??500,'number');
  const gpu=input(g,'GPU device index',0,'number'),alignment=input(g,'Stable backbone / TM core selection','protein and backbone'),thickness=input(g,'Reviewed PB slab thickness / Å',30,'number'),pbsource=input(g,'Membrane PB geometry source / rationale',''),pback=input(g,'I reviewed PB slab geometry and parameters',false,'checkbox');
  const velocitySeed=input(g,'Initial velocity seed (one trajectory)',17,'number'),outputInterval=input(g,'Trajectory output interval / ps',10,'number'),checkpoint=input(g,'Checkpoint interval / wall-clock minutes',2,'number'),qmThreads=input(g,'HF / RESP CPU threads',4,'number');
  const pbEnabled=input(g,'Enable MM/PBSA analysis (formal production window)',true,'checkbox');
  const pbStart=input(g,'PB window start / ns',400,'number'),pbEnd=input(g,'PB window end / ns',500,'number'),pbStride=input(g,'PB sampling stride / saved frames',10,'number'),pbIn=input(g,'PB solute dielectric',1,'number'),pbOut=input(g,'PB solvent dielectric',80,'number'),pbMem=input(g,'PB membrane dielectric',2,'number'),pbPore=input(g,'PB pore treatment (poretype)',1,'number');
  note(body,'One 500 ns trajectory; core report: ligand heavy-atom RMSD after protein alignment, 400–500 ns mean and sample SD. PB uses the same window; entropy is not included.');
  const pbStatus=E('p');pbStatus.className='review-note';body.append(pbStatus);
  const updatePB=()=>{for(const control of [pbStart,pbEnd,pbStride,pbIn,pbOut,pbMem,pbPore,thickness,pbsource,pback])control.disabled=!pbEnabled.checked;pbStatus.textContent=pbEnabled.checked?'MM/PBSA is enabled and requires a complete formal production trajectory of at least 500 ns, reviewed membrane geometry and a valid sampling window.':'MM/PBSA is explicitly disabled for this system. Trajectory analysis remains available; short runs cannot provide the formal 400–500 ns statistics or PB energies.';};pbEnabled.onchange=updatePB;updatePB();
  const center=[0,1,2].map(i=>input(g,`Membrane center ${'XYZ'[i]} / Å`,orientation?.center[i]??(r.reviews.docking?.docking_box||r.config.docking_box)?.center[i]??0,'number'));const normal=(orientation?.normal||[0,0,1]).map((v,i)=>input(g,`Membrane normal ${'XYZ'[i]}`,v,'number'));
  const source=input(body,'Orientation source or positioning rationale',orientation?JSON.stringify(orientation):'','textarea'),ack=input(body,'I reviewed membrane orientation, receptor construct and candidate pose',false,'checkbox'),explore=input(body,'Explicitly treat unqualified candidates as exploratory simulations',false,'checkbox');
  const rebuild=input(body,'Rebuild previously failed construction and preserve its evidence',false,'checkbox'),rebuildReason=input(body,'Reason for rebuilding failed construction','','textarea');
  const mdReceptor=input(body,'Use the reviewed hydrogenated receptor for MD',false,'checkbox');
  const extra=[];
  if(rows.length>1){
   const additional=input(body,'Additional screened pose','0','text',options);
   const list=E('ol');body.append(list);
   const render=()=>{list.replaceChildren();for(const row of extra){const item=E('li',poseLabel(row));button(item,'Remove',()=>{extra.splice(extra.indexOf(row),1);render()});list.append(item)}};
   button(body,'Add to batch in this order',()=>{const row=rows[Number(additional.value)];if([rows[Number(candidate.value)],...extra].some(x=>parent(x)===parent(row)))throw Error('Choose one pose per candidate');extra.push(row);render()});
  }
  const preview=E('div');body.append(preview);button(body,'Preview membrane orientation',async()=>{const view=await api(route('membrane-preview'),{...selection(rows[Number(candidate.value)]),use_reviewed_md_receptor:mdReceptor.checked,center:center.map(x=>Number(x.value)),normal:normal.map(x=>Number(x.value))});preview.replaceChildren();miniViewer(preview,view.atoms,view.box);preview.append(E('p',view.caption));});
  button(body,'Parameterize and build membrane system',()=>{if(pbEnabled.checked&&Number(production.value)<500)throw Error('Formal MM/PBSA requires at least 500 ns. For a short engineering run, explicitly disable MM/PBSA; formal trajectory statistics remain unavailable.');const chosen=[rows[Number(candidate.value)],...extra];if(new Set(chosen.map(parent)).size!==chosen.length)throw Error('Choose one pose per candidate');return launch('md_build',{use_reviewed_md_receptor:mdReceptor.checked,selected_poses:chosen.map(selection),compound_id:chosen[0].compound_id,lipid:lipid.value,salt_M:Number(salt.value),temperature_K:Number(temp.value),padding_nm:Number(padding.value),equilibration_ns:Number(equil.value),production_ns:Number(production.value),replica_seed:Number(velocitySeed.value),output_interval_ps:Number(outputInterval.value),checkpoint_minutes:Number(checkpoint.value),qm_threads:Number(qmThreads.value),gpu_id:String(gpu.value),alignment_selection:alignment.value,mmpbsa:{enabled:pbEnabled.checked,start_ns:Number(pbStart.value),end_ns:Number(pbEnd.value),stride:Number(pbStride.value),interior_dielectric:Number(pbIn.value),exterior_dielectric:Number(pbOut.value),salt_molar:Number(salt.value),membrane:true,entropy:false,membrane_model:{reviewed:pback.checked,source:pbsource.value,normal:[0,0,1],thickness_A:Number(thickness.value),dielectric:Number(pbMem.value),poretype:Number(pbPore.value)}},center:center.map(x=>Number(x.value)),normal:normal.map(x=>Number(x.value)),orientation_source:source.value,orientation_reviewed:ack.checked,exploratory_ack:explore.checked,rebuild_failed:rebuild.checked,rebuild_reason:rebuildReason.value});});
 });
 tool('queue','⑤ Equilibration, production and checkpoint recovery',async()=>{
  const body=open('GROMACS Run and resume');note(body,'Execute minimization,NVT, two restrained NPT stages and unrestrained production in sequence. Input hash changes block resume; a checkpoint is required after cancellation.');const systems=(await api(route('md'))).systems;note(body,'If every simulation phase is complete, starting this stage only verifies saved hashes, step counts and checkpoints, then analyzes on CPU. Incomplete or changed evidence is rejected; no new dynamics are launched by CPU finalization.');
  const visible=systems.filter(s=>['built','completed'].includes(s.status));
  const available=visible.filter(s=>s.resume?.action!=='blocked');
  for(const row of systems.filter(s=>!available.includes(s)))note(body,[row.id,row.compound_id,row.pose_id,row.status,row.resume?.reason||row.error].filter(Boolean).join(' · '));
  if(!visible.length){note(body,'No built systems are available.');return}
  const label=s=>[s.id,s.compound_id,s.pose_id,s.status,s.resume?.action,s.resume?.phase].filter(Boolean).join(' · ');
  const sel=input(body,'Built systems',visible[0].id,'text',visible.map(s=>[s.id,label(s)]));
  const details=E('details');body.append(details);
  const section=E('section'),history=E('div');section.dataset.mdExtensions='true';body.append(section);
  section.append(E('h3','Extend a completed trajectory from its verified checkpoint'));
  note(section,'The extension is a linked job. The original production duration and candidate qualification stay frozen.');
  const amount=input(section,'Additional production time / ns',0.1,'number');amount.min=.001;amount.max=1000;
  let version=0,pollTimer,rows=[],submitting=false;
  const extend=button(section,'Start / resume checkpoint extension',async()=>{
   submitting=true;
   try{await api(route('md_extend'),{system_id:sel.value,extension_ns:Number(amount.value)});await refreshExtensions();await poll()}
   finally{submitting=false;setTimeout(updateExtend,0)}
  });
  extend.dataset.action='extend-checkpoint';section.append(history);
  function updateExtend(){
   const ns=Number(amount.value),already=rows.some(j=>j.parent.extension_ns===ns&&['running','completed'].includes(j.status));
   extend.disabled=submitting||visible.find(s=>s.id===sel.value)?.resume?.action==='blocked'||!Number.isFinite(ns)||ns<.001||ns>1000||already||rows.some(j=>j.status==='running');
  }
  amount.oninput=updateExtend;
  async function refreshExtensions(){
   clearTimeout(pollTimer);const mark=++version,system=sel.value;
   const data=await api(route('md-extensions')+'?id='+encodeURIComponent(system));
   if(mark!==version||sel.value!==system||!section.isConnected||!section.closest('dialog').open)return;
   const expanded=new Set([...history.querySelectorAll('details[open]')].map(x=>x.dataset.id));rows=data.jobs;history.replaceChildren();
   for(const job of rows){
    const detail=E('details');detail.dataset.id=job.id;detail.open=expanded.has(job.id);history.append(detail);
    detail.append(E('summary',job.parent.system_id+' · +'+job.parent.extension_ns+' ns · '+job.status+' · '+job.id));
    if(job.plan){const timeline=E('p');timeline.append(E('strong','Verified trajectory interval'),document.createTextNode(' '+job.plan.resume_time_ps/1000+' → '+job.plan.final_time_ps/1000+' ns · '+job.plan.resume_step+' → '+job.plan.final_step));detail.append(timeline)}
    if(job.error)detail.append(E('p',job.error));
    table(detail,{source_run:job.parent.source_run,system_id:job.parent.system_id,checkpoint_step:job.parent.final_step,checkpoint_sha256:job.parent.files['production.cpt'],tpr_sha256:job.parent.files['production.tpr']});
    for(const filename of job.artifacts){const link=E('a',filename.split('/').at(-1));link.href='/artifacts/'+getRun().id+'/'+filename.split('/').map(encodeURIComponent).join('/');link.download='';const p=E('p');p.append(link);detail.append(p)}
   }
   updateExtend();if(rows.some(j=>j.status==='running'))pollTimer=setTimeout(()=>refreshExtensions().catch(fail),4000);
  }
  function show(){
   const system=visible.find(s=>s.id===sel.value);details.replaceChildren(E('summary','System details'));table(details,system);
   ++version;clearTimeout(pollTimer);rows=[];history.replaceChildren();section.hidden=system.status!=='completed';updateExtend();
   if(!section.hidden)refreshExtensions().catch(fail);
  }
  sel.onchange=show;show();
  const builtPreview=E('div');body.append(builtPreview);button(body,'Preview built membrane system',async()=>{const result=await api(route('md-structure')+'?id='+encodeURIComponent(sel.value));builtPreview.replaceChildren();miniViewer(builtPreview,result.atoms,null);note(builtPreview,result.caption)});
  const ack=input(body,'I reviewed system structure, candidate mapping, parameters and equilibration plan',false,'checkbox');
  const run=getRun(),saved=run.reviews.gromacs?.md_system_ids||run.config.md_system_ids||[];
  const picks=run.config.research?available.map(s=>({id:s.id,x:input(body,label(s),saved.length?saved.includes(s.id):s.id===available[0]?.id,'checkbox')})):[];
  const chosen=()=>run.config.research?picks.filter(item=>item.x.checked).map(item=>item.id):[sel.value];
  async function saveQueue(){
   if(!ack.checked)throw Error('Review the system first');
   const ids=chosen();if(!ids.length||ids.some(id=>!available.some(s=>s.id===id)))throw Error('Choose built systems for the queue');
   if(!run.reviews.gromacs?.gromacs_system_reviewed||JSON.stringify(saved)!==JSON.stringify(ids))
    await api(`/api/project/run/${run.id}/review/gromacs`,{gmx:run.config.gmx,md_system_ids:ids,gromacs_system_reviewed:true});
  }
  button(body,'Use for GROMACS stage',async()=>{await saveQueue();dialog.close();await reload()});
  button(body,'Start / Resume from checkpoint',async()=>{
   if(!run.config.research)return launch('md_run',{system_id:sel.value,system_reviewed:ack.checked});
   await saveQueue();await api(`/api/project/run/${run.id}/start/gromacs`,{});dialog.close();await reload();
  });
  button(body,'Analyze completed production trajectory',()=>launch('md_analyze',{system_id:sel.value}));
 });
 tool('analysis','⑥ Trajectory and analysis plots',async()=>{
  const rid=getRun().id;const body=open('Trajectory and traceable analysis');
  const visible=()=>body.closest('dialog')?.open && getRun()?.id===rid;
  const systems=(await api(route('md'))).systems;if(!visible())return;const sel=input(body,'System',systems[0]?.id,'text',systems.map(x=>[x.id,x.id+' · '+x.compound_id]));const controls=E('div');controls.className='trajectory-controls';const slider=E('input');slider.type='range';slider.setAttribute('aria-label','Trajectory frame');slider.min=0;slider.value=0;const label=E('span');controls.append(slider,label);body.append(controls);const view=E('div');body.append(view);const charts=E('div');body.append(charts);let plot;const detail=E('div');body.append(detail);let data,revision=0;
  const frame=()=>{const t=data?.trajectory,f=t?.frames?.[Number(slider.value)];if(!f)return;view.replaceChildren();miniViewer(view,t.atoms.map((a,i)=>({...a,p:f.positions[i]})),null);showScene(t.atoms.map((a,i)=>({...a,p:f.positions[i]})),null,`${sel.value} · ${f.time_ns.toFixed(3)} ns · Backbone alignment`);label.textContent=f.time_ns.toFixed(3)+' ns'};slider.oninput=frame;
  async function show(){
   const request=++revision;
   data=null;slider.disabled=true;slider.value=0;label.textContent='';
   detail.replaceChildren();view.replaceChildren();plot?._ybChartResize?.disconnect();charts.replaceChildren();
   showScene([],null,'');
   if(!sel.value){note(detail,'No MD systems in this project.');return}
   let result;
   try{result=await api(route('trajectory')+'?id='+encodeURIComponent(sel.value))}
   catch(e){if(request===revision && visible())throw e;return}
   if(request!==revision || !visible())return;
   data=result;
   if(!data.trajectory.frames?.length){note(detail,'No analysis yet. Run Analyze completed production trajectory first.');return}slider.disabled=false;slider.max=data.trajectory.frames.length-1;slider.value=0;frame();plot=E('canvas');plot.className='plot';charts.append(plot);scientificChart(plot,Array.isArray(data.series)?data.series:[],'time_ns',[{key:'backbone_rmsd_A',label:'Backbone RMSD',unit:'Å',color:'#63d9ce'},{key:'ligand_rmsd_A',label:'Ligand RMSD',unit:'Å',color:'#b1a5ff'}],'Time / ns','RMSD / Å');if(data.analysis.rmsf?.length)linePlot(detail,data.analysis.rmsf,'resid','rmsf_A','Residue RMSF / Å');for(const [key,label] of [['Temperature','Temperature / K'],['Pressure','Pressure / bar'],['Potential','Potential energy / kJ mol⁻¹']])if(data.thermodynamics?.length)linePlot(detail,data.thermodynamics,'time_ns',key,label);const core=data.analysis.last100ns;if(core){detail.append(E('h3','Core metric: protein-aligned ligand RMSD, 400–500 ns'));table(detail,{status:core.status,window_ns:core.window_ns,mean_A:core.mean??null,sample_sd_A:core.sample_sd??null,frames:core.n??0,alignment:core.alignment_selection,reference:core.reference,between_repeat_comparison:'Not applicable: one trajectory',interpretation:core.interpretation});}const pb=data.analysis.mmpbsa;if(pb){detail.append(E('h3','MM/PBSA (kcal/mol; entropy not included)'));table(detail,{method:pb.method,window_ns:[pb.settings.start_ns,pb.settings.end_ns],parameters:pb.parameters,energy_components:pb.components,uncertainty:pb.uncertainty,interpretation:pb.interpretation});}const {rmsf,...summary}=data.analysis;table(detail,summary);const raw=E('details');raw.append(E('summary','Full analysis and per-residue data'));table(raw,{rmsf});detail.append(raw)}sel.onchange=()=>show().catch(fail);await show();
 });
 tool('export','Export reproduction records',async()=>{const body=open('Export this run');note(body,'Includes inputs, frozen parameters, reviews, logs and analysis. Large trajectories are excluded unless requested. Active runs cannot be exported.');const full=input(body,'Include raw trajectories and large binary artifacts',false,'checkbox');button(body,'Build and download archive',async()=>{const result=await api(route('export'),{full:full.checked});const a=E('a','Download run records ZIP');a.href=result.url;a.download='';body.append(a);table(body,{files:result.files,omitted:result.omitted});a.click()})});
 button(tools,'⑦ Optional controls and trajectory comparison',async()=>{
  const body=open('Optional controls and additional trajectories');
  note(body,'The standard workflow uses one trajectory from steps ④–⑥. These controls and additional independent trajectories support further analysis; assess activity experimentally and convergence with trajectory diagnostics.');
  const cleanPython=input(body,'Independent Python path (blank uses configured environment)','');
  button(body,'Run independent docking: 1DRF crystal ligand, three seeds',()=>launch('md_validation',{mode:'docking_control',python:cleanPython.value}));
  button(body,'Reassess archived redocking and formal qualification',()=>launch('md_validation',{mode:'screening_reassessment'}));
  button(body,'Compare peptide contacts, geometric controls and ranking ablation',()=>launch('md_validation',{mode:'peptide_evidence'}));
  const systems=(await api(route('md'))).systems.filter(s=>['built','completed'].includes(s.status));
  if(!systems.length){note(body,'Build the candidate membrane system before creating repeats.');return;}
  const chosen=input(body,'Starting system for repeats',systems[0].id,'text',systems.map(s=>[s.id,s.id+' · '+s.compound_id]));
  const ack=input(body,'Reviewed starting coordinates and velocity seed 17 for this optional additional trajectory',false,'checkbox');
  button(body,'Create an optional additional trajectory (seed 17)',()=>launch('md_validation',{mode:'replicas',system_id:chosen.value,seeds:[17],reviewed:ack.checked}));
  const reps=systems.filter(s=>s.replica);const picks=reps.map(s=>({s,x:input(body,'Select repeat '+s.id+' · seed '+s.replica.velocity_seed,false,'checkbox')}));
  const ids=()=>picks.filter(v=>v.x.checked).map(v=>v.s.id);
  button(body,'Use selected trajectories for GROMACS stage',async()=>{if(!ack.checked||ids().length<1)throw Error('Review and select the production trajectory');const r=getRun();await api(`/api/project/run/${r.id}/review/gromacs`,{gmx:r.config.gmx,md_system_ids:ids(),gromacs_system_reviewed:true});dialog.close();await reload()});
  button(body,'Compare selected repeat trajectories and block statistics',()=>launch('md_validation',{mode:'replica_summary',system_ids:ids()}));
 });
 document.querySelector('#environment').onclick=async()=>{try{const body=open('Runtime environment and capability checks');note(body,'After installation, select executable paths and save. New runs use these settings; existing runs remain frozen. Diagnostics do not run the target experiment.');const g=grid(body),fields={};const cfg=getInventory()?.defaults||{};for(const [key,name] of Object.entries({chem_python:'Chemistry Python',screen_python:'Virtual screening Python',prep_python:'Receptor preparation Python',pymol_python:'PyMOL scene renderer Python',peptide_python:'Peptide2Mol Python',reinvent_executable:'REINVENT4 Executable',reinvent_python:'REINVENT4 Python (optional; resolved from executable)',vina:'Official Vina 1.2.7 Executable',md_python:'Membrane construction / Analysis Python',gmx:'GROMACS Executable'}))fields[key]=input(g,name,cfg[key]||'');button(body,'Save environment settings',async()=>{await api('/api/studio/environment',Object.fromEntries(Object.entries(fields).map(([k,v])=>[k,v.value])));dialog.close();await ctx.refresh()});note(body,'Dependency installation and service restarts are managed by the administrator. Use deployment/WORKBENCH_DEPLOYMENT.md for the complete installation.');const diagnosticPanel=E('div');body.append(diagnosticPanel);
 const diagnose=async(run_id)=>{await api('/api/studio/diagnostics',run_id?{run_id}:{});const update=async()=>{const result=await api('/api/studio/diagnostics');diagnosticPanel.replaceChildren();note(diagnosticPanel,`Deployment readiness: ${result.status}`);for(const [key,check] of Object.entries(result.checks||{})){const item=E('details');item.append(E('summary',`${check.ok?'PASS':check.required?'BLOCKED':'WARNING'} · ${key}`),E('p',check.remedy||''),E('pre',JSON.stringify(check,null,2)));diagnosticPanel.append(item)}if(result.report)note(diagnosticPanel,'Saved report: '+result.report);if(result.error)note(diagnosticPanel,result.error);if(result.status==='running'&&diagnosticPanel.isConnected&&dialog.open)setTimeout(()=>update().catch(fail),2000)};await update()};
 button(body,'Check saved environment before creating a run',()=>diagnose(null));
 if(getRun())button(body,'Check selected run and frozen settings',()=>diagnose(getRun().id));
 button(body,'Show latest deployment diagnostic report',async()=>{const result=await api('/api/studio/diagnostics');diagnosticPanel.replaceChildren();table(diagnosticPanel,result)});
 note(body,'Save path edits before checking. This checks dependencies, model hashes, configured supply evidence and GPU runtime availability; it does not validate scientific results.');}catch(e){fail(e)}};
 setInterval(poll,3000);
}

function miniViewer(parent,atoms,box){const canvas=E('canvas');canvas.width=800;canvas.height=350;canvas.style.width='100%';canvas.style.background='#0c1420';parent.append(canvas);const ctx=canvas.getContext('2d');let angle=.4,tilt=.1,pointer;  const center=[0,1,2].map(i=>atoms.reduce((s,a)=>s+a.p[i],0)/atoms.length);const extent=Math.max(50,...[0,1,2].map(i=>Math.max(...atoms.map(a=>a.p[i]))-Math.min(...atoms.map(a=>a.p[i]))));function point(p){let[x,y,z]=p.map((v,i)=>v-center[i]),xx=x*Math.cos(angle)+z*Math.sin(angle),zz=-x*Math.sin(angle)+z*Math.cos(angle);return [400+xx*280/extent,175+(y*Math.cos(tilt)-zz*Math.sin(tilt))*280/extent]}function draw(){ctx.clearRect(0,0,800,350);for(const a of atoms){ctx.fillStyle=(a.chain==='LIG'||a.role==='peptide')?'#b1a5ff':a.role==='lipid'?'#d7b875':a.role==='ion'?'#7cbdff':'#63d9ce';ctx.globalAlpha=(a.name==='CA'||a.chain==='LIG'||a.role==='peptide')?.9:.25;ctx.beginPath();ctx.arc(...point(a.p),a.chain==='LIG'?3:1.5,0,Math.PI*2);ctx.fill()}ctx.globalAlpha=1;if(box){const corners=Array.from({length:8},(_,a)=>point(box.center.map((v,i)=>v+((a>>i)&1?1:-1)*box.size[i]/2)));ctx.strokeStyle='#ffce80';for(let a=0;a<8;a++)for(let i=0;i<3;i++){const b=a^(1<<i);if(b>a){ctx.beginPath();ctx.moveTo(...corners[a]);ctx.lineTo(...corners[b]);ctx.stroke()}}}}canvas.onpointerdown=e=>{pointer=[e.clientX,e.clientY];canvas.setPointerCapture(e.pointerId)};canvas.onpointermove=e=>{if(pointer){angle+=(e.clientX-pointer[0])*.01;tilt+=(e.clientY-pointer[1])*.01;pointer=[e.clientX,e.clientY];draw()}};canvas.onpointerup=canvas.onpointercancel=()=>pointer=null;draw()}

function linePlot(parent,rows,xKey,yKey,label){parent.append(E('h3',label));const canvas=E('canvas');canvas.className='plot';parent.append(canvas);scientificChart(canvas,rows,xKey,[{key:yKey,label,color:'#63d9ce'}],xKey==='time_ns'?'Time / ns':'Residue index',label)}
