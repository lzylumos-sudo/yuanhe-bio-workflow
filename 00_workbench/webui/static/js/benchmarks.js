import {PLATFORM_VERSION} from './platform-version.js';

const byId = id => document.getElementById(id);
const node = (tag, text) => {
  const el = document.createElement(tag);
  if (text != null) el.textContent = text;
  return el;
};
const runPath = id => '/api/blind/runs/' + encodeURIComponent(id);
let packages = [], jobs = [], current = null, selected = new URLSearchParams(location.search).get('run') || '';
let compatible = false, writing = false, catalogRequest = 0, detailRequest = 0, lastDetail = '';
let replayId = '';
const promptPackage = 'Choose a dataset', promptRun = 'Choose a benchmark run';
const stateLabels = {
  frozen: 'Inputs frozen', preparing: 'Preparing input files', running: 'Running', docking: 'Vina docking',
  screening: 'Scoring predictions', completed: 'Completed', failed: 'Failed',
  interrupted: 'Interrupted', cancelled: 'Stopped'
};
const errorText = error => error.message || String(error);
async function request(path, body) {
  const response = await fetch(path, body === undefined ? {cache:'no-store'} : {
    method:'POST', headers:{'Content-Type':'application/json','X-Yuanhe-UI-Version':PLATFORM_VERSION},
    body:JSON.stringify(body)
  });
  const result = await response.json();
  if (!response.ok) throw new Error(result.error || result.message || 'HTTP ' + response.status);
  return result;
}
async function versionMatches() {
  try { return (await request('/api/v1/versions')).software_version === PLATFORM_VERSION; }
  catch { return false; }
}
function setOptions(select, placeholder, entries) {
  const signature = JSON.stringify(entries);
  if (select.dataset.entries === signature) return;
  const value = select.value;
  select.replaceChildren(new Option(placeholder, ''), ...entries.map(([id,label]) => new Option(label,id)));
  select.dataset.entries = signature;
  if (entries.some(([id]) => id === value)) select.value = value;
}
function facts(container, pairs) {
  const cells = [];
  for (const [label, value] of pairs) {
    if (value == null || value === '') continue;
    const pair = node('div');
    pair.append(node('dt',label),node('dd',String(value)));
    cells.push(pair);
  }
  container.replaceChildren(...cells);
}
function chosenPackage() { return packages.find(item => item.id === byId('blindPackage').value); }
function splitHint(split) {
  return split === 'DEV' ? 'Development panel. Its results guide method selection.' :
    'Confirmation panel. Both holdouts in this group must finish before labels can be opened.';
}
function renderPackage() {
  const item = chosenPackage();
  const groupJobs = item ? jobs.filter(job => job.group === item.group) : [];
  const replays = [...new Set(groupJobs.filter(job => job.is_replay && job.replay_id).map(job => job.replay_id))];
  if (!replays.includes(replayId)) replayId = '';
  setOptions(byId('blindReplay'),'Original registration',replays.map(id => [id,id]));
  byId('blindReplay').value = replayId;
  byId('replayScope').hidden = !replays.length;
  byId('replayHint').hidden = !replayId;
  byId('newBlindReplay').hidden = !(item?.split === 'DEV' && groupJobs.some(j => !j.is_replay && j.can_create_replay));
  byId('packageState').textContent = item ? splitHint(item.split) : packages.length ?
    'Select an installed dataset to inspect its frozen scope.' : 'No public datasets are installed.';
  facts(byId('packageFacts'),item ? [['Dataset ID',item.id],['Split',item.split],['Benchmark group',item.group],
    ['Target',item.target],['PDB',item.pdb_id],['Molecules',item.count]] : []);
}
function controls() {
  const writable = compatible && !writing;
  byId('actionState').hidden = !writing;
  byId('freezeBlind').disabled = !writable || !chosenPackage();
  byId('newBlindReplay').disabled = !writable;
  byId('blindReplay').disabled = writing;
  byId('startBlind').disabled = !writable || !current?.can_start;
  byId('cancelBlind').disabled = writing || current?.status !== 'running';
  byId('evaluateBlind').disabled = !writable || !current?.can_evaluate || !current?.scores_frozen || !!current?.evaluation;
  byId('blindRun').disabled = writing;
  byId('blindPackage').disabled = writing;
  byId('refreshBlind').disabled = writing;
}
function downloadLinks(holder, artifacts, label, showHash=false) {
  const links = [];
  for (const item of artifacts) {
    const prefix = runPath(current.id) + '/artifacts/';
    let url;
    try { url = new URL(item.href,location.origin); } catch { continue; }
    if (url.origin !== location.origin || url.pathname !== prefix + encodeURIComponent(item.name)) continue;
    const link = node('a',label || item.name);
    link.href = url.href; link.download = item.name;
    if (label) link.title = item.name;
    const entry = node('div');
    entry.append(link);
    if (showHash && item.sha256) entry.append(node('code',item.sha256));
    links.push(entry);
  }
  holder.replaceChildren(...links);
}
const number = n => Number.isFinite(n) ? n.toFixed(3) : '—';
const interval = xs => Array.isArray(xs) && xs.length === 2 && xs.every(Number.isFinite)
  ? '[' + xs.map(number).join(', ') + ']' : '—';
function resultTable(parent, headings, rows) {
  const wrap = node('div'), table = node('table'), head = table.createTHead().insertRow();
  wrap.className = 'numeric-results';
  for (const title of headings) { const th = node('th',title); th.scope='col'; head.append(th); }
  const body = table.createTBody();
  for (const values of rows) {
    const row = body.insertRow();
    for (const v of values) row.insertCell().textContent = v ?? '—';
  }
  wrap.append(table); parent.append(wrap);
}
function measuredRow(panel,id) {
  const observed = panel.shortlisted_measurements?.[id] || {};
  const measured = observed.standard_value == null || observed.standard_value === '' ? '—' :
    [observed.standard_type,observed.standard_relation,observed.standard_value,observed.standard_units]
      .filter(x => x != null && x !== '').join(' ');
  return [id,observed.chembl_id || '—',measured,observed.active ?? '—'];
}
function renderPanel(area,panel,method) {
  const ranking = panel.methods?.[method];
  if (!ranking) return;
  const section = node('section'), totals = node('dl');
  section.className = 'assay-panel'; totals.className = 'benchmark-facts';
  section.append(node('h4',panel.name));
  facts(totals,[['Top K',ranking.k],['Hits in top K',ranking.hits],['Strong binders in dataset',panel.actives],
    ['Dataset size',panel.n],['Unscored in top K',ranking.unscored_in_top]]);
  section.append(totals);
  const fields = ['Blind ID','ChEMBL ID','Measured activity','Strong binder (1 = yes)'];
  const ids = ranking.top_ids || [];
  // Unscored fallback entries appear last; their measured class is not a ranking hit.
  const eligible = Number.isInteger(ranking.unscored_in_top) ? ids.length - ranking.unscored_in_top : null;
  resultTable(section,['Rank',...fields,'Counted hit (1 = yes)'],ids.map((id,i) => {
    const measured = measuredRow(panel,id), active = measured[3];
    const hit = eligible == null || active === '—' ? '—' : Number(i < eligible && Number(active) === 1);
    return [i+1,...measured,hit];
  }));
  const shortlists = node('details');
  shortlists.append(node('summary','Primary and preliminary shortlists'));
  for (const [key,title] of [['primary','Primary shortlist'],['preliminary','Preliminary shortlist']]) {
    const list = panel.native_shortlists?.[key];
    if (!list) continue;
    const counts = node('dl'); counts.className='benchmark-facts'; shortlists.append(node('h5',title),counts);
    facts(counts,[['Shortlisted',list.selected],['Hits on shortlist',list.hits]]);
    if (list.ids?.length) resultTable(shortlists,fields,list.ids.map(id => measuredRow(panel,id)));
  }
  if (shortlists.children.length > 1) section.append(shortlists);
  area.append(section);
}
function renderDecision(evaluation) {
  const area = byId('decision'); area.replaceChildren();
  if (!evaluation) return;
  const summary = evaluation.summary || {}, decision = summary.decision;
  if (decision) {
    if (current.is_replay) area.append(node('p','Published-data replication result.'));
    else if (decision.phase === 'development') area.append(node('p','Development result only.'));
    else if (decision.phase === 'confirmation') area.append(node('p','Held-out confirmation result.'));
    const method = node('dl'); method.className = 'benchmark-facts';
    const panels = (summary.panels || []).map(p => p.name).filter(Boolean).join(' · ');
    facts(method,[['Evaluated method',decision.method],['Assay panels',panels]]); area.append(method);
    for (const [value, positive, negative] of [
      [decision.enrichment_supported,'Enrichment criterion met.','Evidence for enrichment is insufficient.'],
      [decision.increment_over_vina_supported,'Improvement over Vina met the criterion.','Evidence for improvement over Vina is insufficient.']
    ]) if (typeof value === 'boolean') {
      const line = node('p',value ? positive : negative);
      line.className = 'decision-note'; line.dataset.supported = String(value); area.append(line);
    }
    if (decision.phase === 'development' && typeof decision.use_revision_for_confirmation === 'boolean')
      area.append(node('p',decision.use_revision_for_confirmation ? 'The preregistered revision is selected for confirmation.'
        : 'The preregistered primary method is selected for confirmation.'));
  }
  const metrics = Object.entries(summary.macro || {});
  for (const panel of summary.panels || []) renderPanel(area,panel,decision?.method);
  if (!metrics.length) return;
  area.append(node('h4','Method comparison across panels'));
  if (summary.bootstrap?.intervals_available === false) area.append(node('p','Confidence intervals unavailable.'));
  resultTable(area,['Method','EF10','EF10 95% CI','AP','ROC AUC','ΔAP vs Vina','ΔAP 95% CI'],
    metrics.map(([method,v]) => [method,number(v.ef10),interval(v.ef10_ci95),number(v.ap),
      number(v.roc_auc),number(v.delta_ap_vs_vina),interval(v.delta_ap_vs_vina_ci95)]));
}
function renderRun() {
  byId('blindDetail').hidden = !current;
  if (!current) {
    byId('runState').textContent = selected ? 'Loading benchmark run…' : 'Select a run to inspect its progress and results.';
    controls(); return;
  }
  const progress = current.progress || {}, evaluation = current.evaluation, status = current.status;
  byId('runState').textContent = stateLabels[status] || status;
  facts(byId('runFacts'),[['Run ID',current.id],['Dataset ID',current.package_id],['Benchmark group',current.group],['Split',current.split],
    ['Calculation group',current.replay_id || 'Original registration'],
    ['Frozen scoring strategy',current.strategy],['Current operation',stateLabels[progress.phase] || progress.phase],['Molecules',progress.total],
    ['Docked',progress.docked],['Scored',progress.scored]]);
  byId('startBlind').textContent = ['failed','interrupted','cancelled'].includes(status) ? 'Resume benchmark run' : 'Start Vina';
  byId('startBlind').hidden = status === 'completed' || status === 'running';
  byId('cancelBlind').hidden = status !== 'running';
  byId('workerError').textContent = current.error || '';
  byId('startReason').textContent = current.can_start ? '' : (current.start_reason || '');
  byId('runReplayNote').hidden = !current.is_replay;
  const artifacts = Array.isArray(current.artifacts) ? current.artifacts : [];
  downloadLinks(byId('predictionLinks'),current.scores_frozen ? artifacts.filter(x => x.kind === 'predictions') : [],
    'Download frozen predictions (CSV)');
  byId('predictionState').textContent = current.scores_frozen ? 'Prediction file frozen.' : 'Predictions become available after scoring finishes.';
  byId('evaluationState').textContent = current.is_replay ?
    (evaluation ? 'Published labels compared.' : 'Published labels have not yet been compared in this run.') :
    (evaluation ? 'Reference labels opened.' : 'Reference labels sealed.');
  byId('evaluateBlind').textContent = current.is_replay ? 'Evaluate against published labels' : 'Reveal labels and evaluate';
  byId('evaluationReason').textContent = !evaluation && !current.can_evaluate ? (current.evaluation_reason || '') : '';
  byId('evaluateBlind').hidden = !!evaluation;
  renderDecision(evaluation);
  const reports = evaluation ? [...artifacts, ...(evaluation.artifacts || [])].filter(x => x.kind === 'report') : [];
  downloadLinks(byId('reportLinks'),[...new Map(reports.map(x => [x.name,x])).values()],'Download evaluation report (JSON)');
  const receipts = artifacts.filter(x => x.kind === 'receipt');
  const source = current.source || {};
  facts(byId('sourceFacts'),[['Source commit',source.commit],['Worker SHA-256',source.worker_sha256],
    ['Protocol SHA-256',source.protocol_sha256],...artifacts.filter(x => x.sha256 && x.kind !== 'receipt').map(x => [x.name,x.sha256])]);
  byId('benchReceipts').hidden = !receipts.length && !byId('sourceFacts').children.length;
  downloadLinks(byId('receiptLinks'),receipts,null,true);
  controls();
}
function chooseRun(id, updateLocation=true) {
  ++detailRequest; selected = id; current = null; lastDetail = '';
  if (updateLocation) {
    const url = new URL(location.href);
    if (id) url.searchParams.set('run',id); else url.searchParams.delete('run');
    history.replaceState(null,'',url);
  }
  byId('blindRun').value = id; renderRun();
}
async function loadDetail() {
  if (!selected) return;
  const id = selected, epoch = ++detailRequest;
  try {
    const result = await request(runPath(id));
    if (epoch !== detailRequest || id !== selected) return;
    if (result.id !== id) throw Error('Benchmark run identity mismatch.');
    const key = JSON.stringify(result);
    if (lastDetail !== key) { current = result; lastDetail = key; renderRun(); }
  } catch (error) {
    if (epoch !== detailRequest || id !== selected) return;
    current = null; lastDetail = ''; renderRun(); throw error;
  }
}
async function refresh() {
  if (writing) return;
  const epoch = ++catalogRequest;
  try {
    const [inventory,matches] = await Promise.all([request('/api/blind'),versionMatches()]);
    if (epoch !== catalogRequest) return;
    compatible = matches; packages = inventory.packages; jobs = inventory.runs;
    setOptions(byId('blindPackage'),promptPackage,packages.map(p => [p.id,[p.split,p.title || p.id].join(' · ')]));
    setOptions(byId('blindRun'),promptRun,jobs.map(j => [j.id,[j.id,j.package_id,j.replay_id].filter(Boolean).join(' · ')]));
    byId('blindRun').value = selected;
    renderPackage(); controls();
    byId('versionWarning').hidden = compatible;
    await loadDetail();
  } catch (error) {
    if (epoch !== catalogRequest) return;
    compatible = false; controls(); byId('blindError').textContent = errorText(error);
  }
}
async function mutate(action) {
  if (writing) return;
  const id = selected, item = chosenPackage();
  const freeze = action === 'freeze' || action === 'new-replay';
  let createdId;
  if ((freeze && !item) || (!freeze && (!current || current.id !== id))) return;
  if (action === 'evaluate' && !current.is_replay && !window.confirm('Reveal reference labels and evaluate the frozen predictions?')) return;
  writing = true; ++catalogRequest; ++detailRequest; controls(); byId('blindError').textContent = '';
  try {
    if (action !== 'cancel' && !(compatible = await versionMatches()))
      throw Error('Frontend and service versions differ. Reload matching files before writing.');
    const body = freeze ? {package_id:item.id} : {};
    if (action === 'new-replay') body.replay_id = 'new';
    else if (freeze && replayId) body.replay_id = replayId;
    const result = await request(freeze ? '/api/blind/runs' : runPath(id) + '/' + action,body);
    if (!result.id || (!freeze && result.id !== id)) throw Error('Benchmark run identity mismatch.');
    if (freeze) { createdId = result.id; replayId = result.replay_id || ''; }
    chooseRun(result.id);
    current = result; lastDetail = JSON.stringify(result); renderRun();
  } catch (error) { byId('blindError').textContent = errorText(error); }
  finally {
    writing = false; controls(); await refresh();
    if (createdId && selected === createdId) byId('blindRun').focus();
  }
}
byId('blindPackage').onchange = () => { renderPackage(); controls(); };
byId('blindReplay').onchange = e => { replayId = e.target.value; renderPackage(); };
byId('blindRun').onchange = async e => {
  byId('blindError').textContent = ''; chooseRun(e.target.value);
  try { await loadDetail(); } catch (error) { byId('blindError').textContent = errorText(error); }
};
byId('refreshBlind').onclick = () => { byId('blindError').textContent = ''; return refresh(); };
for (const [id,action] of [['freezeBlind','freeze'],['newBlindReplay','new-replay'],['startBlind','start'],['cancelBlind','cancel'],['evaluateBlind','evaluate']])
  byId(id).onclick = () => mutate(action);
async function poll() {
  if (!document.hidden) await refresh();
  setTimeout(poll,3500);
}
renderRun(); poll();
