"""Exercise the real Tool 4 click handlers without a browser or scientific jobs."""
import shutil
import subprocess
from pathlib import Path

import pytest

SOURCE = Path(__file__).resolve().parents[1] / 'webui/static/js/studio-tools.js'


def test_explicit_pb_optout_payload_and_formal_default():
    node = shutil.which('node')
    if not node:
        pytest.skip('Node.js is required for the actual UI event regression')
    script = r'''
const fs=require('fs'),vm=require('vm'),assert=require('assert/strict');
const nodes=[];
class Element {
 constructor(tag){this.tag=tag;this.children=[];this.textContent='';this.dataset={};nodes.push(this)}
 append(...items){this.children.push(...items)}
 replaceChildren(...items){this.children=items}
 showModal(){} close(){} remove(){}
}
const selected=new Map();
global.document={createElement:tag=>new Element(tag),body:new Element('body'),querySelector:key=>{if(!selected.has(key))selected.set(key,new Element('div'));return selected.get(key)}};
global.Option=function(text,value){return {text,value}};
global.setInterval=()=>0;
const source=fs.readFileSync(process.argv[1],'utf8').replace(/^import .*\n/m,'').replace('export function mountStudio','function mountStudio');
vm.runInThisContext(source);
const builds=[];
const api=async(path,payload)=>{
 if(path.endsWith('/candidates'))return {rows:[
   {compound_id:'PUBLIC_CONTROL',pose_id:'A',sdf:'R1/A.sdf',qualification:'preliminary'},
   {compound_id:'PUBLIC_CONTROL',pose_id:'B',sdf:'R2/B.sdf',qualification:'preliminary'},
   {compound_id:'SECOND',pose_id:'C',sdf:'R1/C.sdf',qualification:'preliminary'}],orientation:{center:[0,0,0],normal:[0,0,1]}};
 if(path.endsWith('/md_build')){builds.push(payload);return {id:'engineering-only'}}
 if(path.endsWith('/operations'))return {operations:[]};
 throw Error('Unexpected endpoint '+path);
};
const button=text=>nodes.filter(n=>n.tag==='button'&&n.textContent===text).at(-1);
const input=label=>nodes.filter(n=>n.tag==='label'&&n.textContent===label).at(-1).children[0];
(async()=>{
 mountStudio({api,getRun:()=>({id:'r',config:{research:{md_production_ns:500}},reviews:{}}),getInventory:()=>({}),reload:async()=>{},showScene:()=>{},message:e=>{throw e}});
 await button('④ Select candidate and build membrane').onclick();
 const enabled=input('Enable MM/PBSA analysis (formal production window)');
 const production=input('Single trajectory production / ns');
 const windowStart=input('PB window start / ns');
 const build=button('Parameterize and build membrane system');
 assert.equal(enabled.checked,true);
 assert.equal(windowStart.disabled,false);
 await build.onclick();
 assert.equal(builds.length,1);
 assert.equal(builds[0].mmpbsa.enabled,true);
 assert.equal(builds[0].mmpbsa.start_ns,400);
 assert.equal(builds[0].mmpbsa.end_ns,500);
 assert.equal(Object.hasOwn(builds[0].mmpbsa,'formal'),false);
 production.value=.01;
 await build.onclick();
 assert.equal(builds.length,1,'Short formal PB must not dispatch');
 assert.ok(nodes.some(n=>n.className==='tool-error'&&n.textContent.includes('at least 500 ns')));
 enabled.checked=false;enabled.onchange();
 assert.equal(windowStart.disabled,true);
 assert.equal(input('I reviewed PB slab geometry and parameters').disabled,true);
 await build.onclick();
 assert.equal(builds.length,2);
 assert.equal(builds[1].production_ns,.01);
 assert.equal(builds[1].mmpbsa.enabled,false);
 assert.equal(Object.hasOwn(builds[1].mmpbsa,'formal'),false);
 assert.ok(nodes.some(n=>n.textContent.includes('short runs cannot provide the formal 400–500 ns statistics')));
 enabled.checked=true;enabled.onchange();
 assert.equal(windowStart.disabled,false);
 await build.onclick();
 assert.equal(builds.length,2,'Re-enabling PB must restore the formal gate');
 enabled.checked=false;enabled.onchange();
 input('Screening candidate').value='1';
 input('Additional screened pose').value='2';
 await button('Add to batch in this order').onclick();
 await build.onclick();
 assert.deepEqual(builds[2].selected_poses,[
    {compound_id:'PUBLIC_CONTROL',pose_id:'B',sdf:'R2/B.sdf'},
    {compound_id:'SECOND',pose_id:'C',sdf:'R1/C.sdf'}]);
 console.log('Default formal PB, explicit short-run opt-out, and re-enable guard passed');
})().catch(error=>{console.error(error);process.exitCode=1});
'''
    result = subprocess.run([node, '-e', script, str(SOURCE)], capture_output=True, text=True, timeout=20)
    assert result.returncode == 0, result.stdout + result.stderr
