// Node and a local Chromium or chrome-headless-shell. CDP runs on anonymous pipes only.
import {spawn} from 'node:child_process';
import {mkdirSync, mkdtempSync, writeFileSync, readFileSync} from 'node:fs';
import {fileURLToPath} from 'node:url';
import {resolve} from 'node:path';
import {strict as assert} from 'node:assert';
const where=fileURLToPath(new URL('../../artifacts/ease-market-granularity/publication/',import.meta.url));
mkdirSync(where,{recursive:true});
const tmp=mkdtempSync(resolve(where,'view-'));
const chrome=spawn(process.argv[2] || 'chromium',['--headless','--remote-debugging-pipe','--disable-background-networking','--disable-gpu','--disable-sync','--no-first-run','--user-data-dir='+tmp,'about:blank'],{stdio:['ignore','ignore','pipe','pipe','pipe']});
let buffer=Buffer.alloc(0),id=0,stderr='',closed=false;
const pending=new Map(),errors=[];
chrome.stderr.on('data',b=>{stderr=(stderr+b.toString()).slice(-1400)});
chrome.on('exit',()=>{
  closed=true;
  for(const [key,p] of pending)p.reject(new Error('Browser exited '+stderr));
});
chrome.stdio[4].on('data',chunk=>{
  buffer=Buffer.concat([buffer,chunk]);
  let split;
  while((split=buffer.indexOf(0))>=0){
    const msg=JSON.parse(buffer.subarray(0,split).toString());
    buffer=buffer.subarray(split+1);
    if(msg.method==='Runtime.exceptionThrown')errors.push(msg.params.exceptionDetails.text);
    if(pending.has(msg.id)){
      const {resolve,reject}=pending.get(msg.id);
      pending.delete(msg.id);
      if(msg.error)reject(new Error(JSON.stringify(msg.error)));else resolve(msg.result);
    }
  }
});
const send=(method,params={},sessionId=undefined)=>new Promise((resolve,reject)=>{
  if(closed)return reject(new Error(stderr));
  const key=++id;
  pending.set(key,{resolve,reject});
  chrome.stdio[3].write(JSON.stringify({id:key,method,params,sessionId})+'\0');
});
const deadline=setTimeout(()=>{console.error(stderr,'Timeout');chrome.kill();},60000);
try{
  const {targetId}=await send('Target.createTarget',{url:'about:blank'});
  const {sessionId}=await send('Target.attachToTarget',{targetId,flatten:true});
  const call=(method,p)=>send(method,p,sessionId);
  for(const k of ['Runtime','Network','Page'])await call(k+'.enable');
  await call('Network.setBlockedURLs',{urls:['http://*','https://*']});
  await call('Page.setDownloadBehavior',{behavior:'allow',downloadPath:tmp});
  const evaluate=async expression=>{
    const r=await call('Runtime.evaluate',{expression,returnByValue:true,awaitPromise:true});
    if(r.exceptionDetails)throw Error(r.exceptionDetails?.exception?.description || r.exceptionDetails.text);
    return r.result.value;
  };
  const resize=async(width,height,mobile)=>call('Emulation.setDeviceMetricsOverride',{width,height,deviceScaleFactor:1,mobile});
  const screenshot=async key=>{
    const r=await call('Page.captureScreenshot',{format:'png'});
    writeFileSync(resolve(where,key+'.png'),Buffer.from(r.data,'base64'));
  };
  await resize(1390,1020,false);
  await call('Page.navigate',{url:new URL('explorer.html',import.meta.url).href});
  for(let n=0;n<80;n++){
    if(await evaluate("!!document.querySelector('#detailScore')"))break;
    await new Promise(done=>setTimeout(done,100));
  }
  assert.equal(await evaluate("el('detailScore').textContent"),'0.374403');
  await screenshot('desktop');
  await evaluate("el('budget').value=4;render()");
  assert.equal(await evaluate("shown.every(r=>r.mb<=4) && shown.length>0"),true);
  await evaluate("el('private').click()");
  assert.equal(await evaluate("shown.every(r=>r.group!=='incidence')"),true);
  await evaluate("el('reset').click();el('time').value='0';render()");
  assert.equal(await evaluate("shown.length"),0);
  await evaluate("el('reset').click();el('frontier').click()");
  assert.equal(await evaluate("shown.length===best.size"),true);
  await evaluate("el('reset').click();el('head').querySelector('[data-sort=mb]').click()");
  assert.equal(await evaluate("shown[0].mb===Math.min(...shown.map(x=>x.mb))"),true);
  await evaluate("el('rows').querySelector('tr').click()");
  assert.equal(await evaluate("picked===shown[0].key"),true);
  await evaluate("el('chart').querySelector('circle.dot').dispatchEvent(new MouseEvent('click',{bubbles:true}))");
  assert.equal(await evaluate("el('id').textContent===picked"),true);
  assert.equal(await evaluate("(()=>{let total=0;for(let d=0;d<data.length;d++)for(let k=0;k<6;k++)for(let ax=0;ax<3;ax++){el('dataset').selectedIndex=d;el('metric').selectedIndex=k;el('axis').selectedIndex=ax;render();if(!shown.length||el('rows').children.length!==shown.length||el('chart').querySelectorAll('.dot').length!==shown.length||el('chart').innerHTML.includes('NaN'))return -1;total++}return total})()"),108);
  await resize(390,1050,true);
  await evaluate("el('dataset').selectedIndex=4;el('reset').click();window.scrollTo(0,0);render()");
  await new Promise(done=>setTimeout(done,150));
  assert.equal(await evaluate("document.documentElement.scrollWidth<=innerWidth"),true);
  await screenshot('mobile');
  await evaluate("el('export').click()");
  await new Promise(done=>setTimeout(done,650));
  const lines=readFileSync(resolve(tmp,'ease-transfer.csv'),'utf8').trim().split(/\r?\n/);
  assert.equal(lines.length,22);
  assert.equal(await evaluate("el('earlier').click();shown.length===18 && !shown.some(r=>r.posthoc)"),true);
  assert.ok(lines[0].includes('NDCG@100'));
  assert.deepEqual(errors,[]);
  console.log('Verified 108 metric/axis/cohort combinations, budget filters, frontier, sorting, selection, CSV export and mobile width.');
} finally {
  clearTimeout(deadline);
  if(!closed)await send('Browser.close').catch(()=>{});
}
