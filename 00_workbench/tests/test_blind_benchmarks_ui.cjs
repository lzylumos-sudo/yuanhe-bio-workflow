// Browser contract only. All jobs, labels and download bytes below are synthetic.
const assert = require('node:assert/strict');
const fs = require('node:fs'), http = require('node:http'), path = require('node:path');
const {chromium} = require(process.env.PLAYWRIGHT_MODULE || 'playwright');
const staticRoot = path.resolve(__dirname, '../webui/static');
const version = fs.readFileSync(path.resolve(__dirname,'../../VERSION'),'utf8').trim();
const pkgs = ['DEV','HOLDOUT1','HOLDOUT2'].map(split=>({
  id:split+'-fixture',split,title:'Synthetic panel',target:'Synthetic target',group:'fixture',pdb_id:'TEST',count:4
}));
const jobs = new Map(), posts = [], issues = [];
const localCSV = 'id,score\nsynthetic-01,-1.0\n';
const panel={name:'Synthetic assay',n:12,actives:3,methods:{vina:{k:2,hits:1,unscored_in_top:1,top_ids:['bid-1','bid-2']}},
  shortlisted_measurements:{'bid-1':{chembl_id:'CHEMBL-TEST-1',active:'1',standard_type:'Ki',standard_relation:'<',standard_value:'5.0',standard_units:'nM'},
    'bid-2':{chembl_id:'CHEMBL-TEST-2',active:'1',standard_type:'Ki',standard_relation:'=',standard_value:'12',standard_units:'nM'}},
  native_shortlists:{primary:{selected:0,hits:0,ids:[]},preliminary:{selected:1,hits:1,ids:['bid-2']}}};
const report = {panels:[panel],macro:{vina:{ef10:1,ap:.4,roc_auc:.5,ef10_ci95:null}},bootstrap:{intervals_available:false},
  decision:{phase:'development',method:'vina',enrichment_supported:false,increment_over_vina_supported:false}};
const detail = (pkg,id) => ({...pkg,id,package_id:pkg.id,status:'frozen',can_start:true,
  progress:{total:4,docked:0,scored:0,phase:'frozen'},scores_frozen:false,can_evaluate:false,evaluation:null,artifacts:[]});
const asset = (j,kind,name) => ({kind,name,href:'/api/blind/runs/'+j.id+'/artifacts/'+name,sha256:'0'.repeat(64)});
const holdout = detail(pkgs[1],'H1');
Object.assign(holdout,{status:'completed',scores_frozen:true,can_start:false,evaluation_reason:'Waiting for HOLDOUT2'});
holdout.artifacts = [asset(holdout,'predictions','predictions.csv')];
jobs.set(holdout.id,holdout);
let serviceVersion=version, rejectStart=true, heldTask=null, holdNext=false;
const apiJSON = (res,obj,status=200) => {
  res.writeHead(status,{'Content-Type':'application/json'});res.end(JSON.stringify(obj));
};
const server = http.createServer(async(req,res)=>{
  const p = new URL(req.url,'http://127.0.0.1').pathname;
  try {
    if (p === '/api/v1/versions') return apiJSON(res,{software_version:serviceVersion});
    if (p === '/api/project') return apiJSON(res,{version:{software_version:serviceVersion,git:{commit:'fixture'}},runs:[],defaults:{},notice:'',registered_modules:[]});
    if (p === '/api/blind') return apiJSON(res,{packages:pkgs,runs:[...jobs.values()]});
    if (p.startsWith('/api/blind/runs')) {
      if (req.method === 'POST') {
        if (req.headers['x-yuanhe-ui-version'] !== version) return apiJSON(res,{error:'Stale UI'},409);
        posts.push(p);
      }
      if (p === '/api/blind/runs') {
        let body='';for await (const chunk of req) body+=chunk;
        const input = JSON.parse(body), selected = pkgs.find(item=>item.id===input.package_id);
        const replayId=input.replay_id==='new'?'REPLAY-0011223344556677':input.replay_id;
        const job = detail(selected,replayId?selected.split+'-repeat':'DEV1');
        if(replayId)Object.assign(job,{replay_id:replayId,is_replay:true,can_start:selected.split==='DEV'});
        jobs.set(job.id,job); return apiJSON(res,job);
      }
      const [,id,action,name] = p.match(/^\/api\/blind\/runs\/([^/]+)(?:\/(start|cancel|evaluate|artifacts)(?:\/([^/]+))?)?$/) || [];
      const job=jobs.get(id);if(!job)return apiJSON(res,{error:'No such fixture'},404);
      if (!action) {
        if (id==='DEV1' && holdNext) {holdNext=false;heldTask=()=>apiJSON(res,job);return;}
        return apiJSON(res,job);
      }
      if (action==='start') {
        if (rejectStart){rejectStart=false;return apiJSON(res,{error:'Fixture resource busy'},409);}
        job.status='running';job.can_start=false;job.progress.phase='docking';
      } else if (action==='cancel') {
        job.status='cancelled';job.can_start=true;job.progress.phase='cancelled';
      } else if (action==='evaluate') {
        assert.equal(job.can_evaluate,true);job.evaluation={status:'completed',summary:report,artifacts:[asset(job,'report','evaluation.json')]};
        job.can_evaluate=false;
      } else if (action==='artifacts') {
        const valid = name==='predictions.csv' && job.scores_frozen || name==='evaluation.json' && job.evaluation;
        if (!valid)return apiJSON(res,{error:'Sealed'},403);
        res.writeHead(200,{'Content-Type':'application/octet-stream','Content-Disposition':'attachment; filename="'+name+'"'});
        return res.end(name==='predictions.csv'?localCSV:JSON.stringify(report));
      }
      return apiJSON(res,job);
    }
    const file=path.resolve(staticRoot,'.'+(p==='/'?'/index.html':p));
    if(!file.startsWith(staticRoot+path.sep)||!fs.existsSync(file)){res.writeHead(404);return res.end();}
    res.writeHead(200,{'Content-Type':file.endsWith('.js')?'text/javascript':file.endsWith('.css')?'text/css':'text/html; charset=utf-8'});
    res.end(fs.readFileSync(file));
  } catch(error) {issues.push(error.message);apiJSON(res,{error:error.message},500);}
});
const until = async predicate => {
  for(let i=0;i<200;i++){if(await predicate())return;await new Promise(resolve=>setTimeout(resolve,25));}
  throw Error('Expected UI state was never observed');
};
(async()=>{
  await new Promise(resolve=>server.listen(0,'127.0.0.1',resolve));
  const origin='http://127.0.0.1:'+server.address().port;
  const browser=await chromium.launch({headless:true,...(process.env.CHROME_EXECUTABLE?
    {executablePath:process.env.CHROME_EXECUTABLE}:{channel:process.env.CHROME_CHANNEL||'chrome'})});
  const ctx=await browser.newContext({viewport:{width:1280,height:900}}), page=await ctx.newPage();
  page.on('pageerror',e=>issues.push(e.message));
  await ctx.route('**/*',route=>{
    if(new URL(route.request().url()).origin===origin)return route.continue();
    issues.push('Unexpected nonlocal request');return route.abort();
  });
  async function screenshot(name) {
    if(!process.env.BLIND_UI_EVIDENCE_DIR)return;
    fs.mkdirSync(process.env.BLIND_UI_EVIDENCE_DIR,{recursive:true});
    await page.screenshot({path:path.join(process.env.BLIND_UI_EVIDENCE_DIR,name+'.png'),animations:'disabled'});
  }
  const el = id=>page.locator('#'+id);
  const downloaded = async (locator,expected) => {
    const pending=page.waitForEvent('download');await locator.click();const download=await pending;
    assert.equal(download.suggestedFilename(),expected);
    const stream=await download.createReadStream(), buffers=[];for await(const bytes of stream)buffers.push(bytes);
    return Buffer.concat(buffers).toString('utf8');
  };
  try {
    await page.goto(origin);
    await page.getByRole('link',{name:'学术盲测'}).click();
    await page.getByRole('heading',{name:'学术盲测'}).waitFor();
    assert.equal(await el('freezeBlind').isDisabled(),true);
    await el('blindPackage').selectOption('DEV-fixture');
    assert.match(await el('packageState').innerText(),/DEV/);
    await el('freezeBlind').click();await until(()=>el('startBlind').isEnabled());
    assert.equal(await el('blindRun').inputValue(),'DEV1');assert.equal(await el('evaluateBlind').isDisabled(),true);
    assert.equal(await el('predictionLinks').locator('a').count(),0);
    await screenshot('01-frozen-zh');
    await el('startBlind').click();await until(async()=>(await el('blindError').innerText()).includes('Fixture resource busy'));
    assert.equal(jobs.get('DEV1').status,'frozen');await el('startBlind').click();await until(()=>el('cancelBlind').isEnabled());
    await el('cancelBlind').click();await until(()=>el('startBlind').isEnabled());assert.match(await el('startBlind').innerText(),/恢复/);
    await el('startBlind').click();await until(()=>el('cancelBlind').isEnabled());
    const job=jobs.get('DEV1');
    Object.assign(job,{status:'completed',scores_frozen:true,can_start:false,can_evaluate:true,
      progress:{total:4,docked:4,scored:4,phase:'completed'},artifacts:[asset(job,'predictions','predictions.csv')]});
    await el('refreshBlind').click();await until(()=>el('evaluateBlind').isEnabled());
    assert.doesNotMatch(await el('blindDetail').innerText(),/CHEMBL-TEST/);
    assert.equal(await downloaded(el('predictionLinks').locator('a'),'predictions.csv'),localCSV);
    page.once('dialog',dialog=>dialog.dismiss());await el('evaluateBlind').click();assert.equal(job.evaluation,null);
    await el('languageToggle').click();await page.getByRole('heading',{name:'Academic blind benchmarks'}).waitFor();
    page.once('dialog',dialog=>dialog.accept());await el('evaluateBlind').click();await until(()=>el('reportLinks').locator('a').count());
    assert.deepEqual(JSON.parse(await downloaded(el('reportLinks').locator('a'),'evaluation.json')),report);
    assert.match(await el('decision').innerText(),/Development result only/);assert.match(await el('decision').innerText(),/insufficient/);
    const assay=el('decision').locator('.assay-panel');assert.match(await assay.innerText(),/Strong binders in dataset\s+3/);
    const top=assay.locator('table').first().locator('tbody tr');
    assert.deepEqual(await top.first().locator('td').allTextContents(),['1','bid-1','CHEMBL-TEST-1','Ki < 5.0 nM','1','1']);
    assert.deepEqual(await top.last().locator('td').allTextContents(),['2','bid-2','CHEMBL-TEST-2','Ki = 12 nM','1','0']);
    await assay.locator('summary').click();assert.match(await assay.locator('details').innerText(),/Hits on shortlist\s+0/);
    await page.setViewportSize({width:390,height:844});await el('decision').scrollIntoViewIfNeeded();
    assert.equal(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth),true);await screenshot('02-evaluation-en-mobile');
    // A delayed development response cannot reveal an evaluation in the sealed holdout panel.
    holdNext=true;await el('refreshBlind').click();await until(()=>heldTask!==null);
    await el('blindRun').selectOption('H1');await until(async()=>(await el('evaluationReason').innerText()).includes('HOLDOUT2'));
    heldTask();heldTask=null;await page.waitForFunction(()=>document.querySelector('#blindRun').value==='H1');
    assert.equal(await el('evaluateBlind').isDisabled(),true);assert.equal(await el('reportLinks').locator('a').count(),0);
    await page.reload();await until(async()=>(await el('runFacts').innerText()).includes('H1'));assert.equal(await el('blindRun').inputValue(),'H1');
    // Once the original public result exists, a new repeat gets a separate run for every panel.
    job.can_create_replay=true;
    await el('refreshBlind').click();await el('blindPackage').selectOption('DEV-fixture');await el('newBlindReplay').click();
    await until(async()=>(await el('blindReplay').inputValue())==='REPLAY-0011223344556677');
    assert.equal(await el('runReplayNote').isVisible(),true);
    await el('blindPackage').selectOption('HOLDOUT1-fixture');assert.equal(await el('newBlindReplay').isVisible(),false);
    assert.equal(await el('blindReplay').inputValue(),'REPLAY-0011223344556677');await el('freezeBlind').click();
    await until(async()=>(await el('blindRun').inputValue())==='HOLDOUT1-repeat');
    assert.equal(await el('startBlind').isDisabled(),true);assert.match(await el('evaluationState').innerText(),/Published labels/);
    assert.equal(jobs.get('H1').is_replay,undefined);assert.deepEqual(jobs.get('DEV1').evaluation.summary,report);
    serviceVersion='mismatch';await el('refreshBlind').click();await el('versionWarning').waitFor();await el('blindPackage').selectOption('DEV-fixture');
    assert.equal(await el('freezeBlind').isDisabled(),true);assert.deepEqual(issues,[]);
    assert.equal(posts.filter(p=>p.endsWith('/evaluate')).length,1);
    console.log('PASS: freeze, retry, sealed downloads, measured hits, paired holdouts, separate replication groups, stale responses, version checks and bilingual mobile UI');
  } finally {
    heldTask?.();await browser.close();server.closeAllConnections();await new Promise(resolve=>server.close(resolve));
  }
})().catch(err=>{console.error(err);process.exitCode=1;server.closeAllConnections();server.close();});
