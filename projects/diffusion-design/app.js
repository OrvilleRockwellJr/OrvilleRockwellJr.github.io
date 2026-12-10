/* Platform UI. Generation runs in worker.js; chemistry (validity, drawing, descriptors, fingerprints) runs here in RDKit.js. */
(function(){
"use strict";
const E=window.GDEngine, $=s=>document.querySelector(s), $$=s=>[...document.querySelectorAll(s)];
const sig=E.sigmoid, fmt=(v,d=2)=>Number.isFinite(v)?v.toFixed(d):"–", pct=v=>Number.isFinite(v)?Math.round(v*100)+"%":"–";
const BASE=new URL("./",(document.currentScript&&document.currentScript.src)||(document.querySelector('script[src$="app.js"]')||{}).src||location.href).href;
async function getJSON(rel){ let last=null; for(let k=0;k<3;k++){ const u=BASE+rel+(k?"?r="+Date.now():""); try{ const r=await fetch(u,k?{cache:"reload"}:{}); const t=await r.text(); if(!r.ok||/^\s*</.test(t)) throw new Error("HTTP "+r.status+(/^\s*</.test(t)?" (got a web page instead of data)":"")); return JSON.parse(t); }catch(e){ last=e; await new Promise(r=>setTimeout(r,400*(k+1))); } } throw new Error(rel+": "+(last&&last.message||last)); }
const S={rd:null,worker:null,ready:false,judges:null,ref:null,ptprs:null,job:0,mol:{items:[],cmp:false},dna:{items:[]}};
const esc=s=>String(s).replace(/[&<>"]/g,c=>({"&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;"}[c]));

/* ---------- tabs and sliders ---------- */
const tabs=$$(".tabs button");
function showTab(id){ tabs.forEach(b=>{ const on=b.id===id; b.setAttribute("aria-selected",on); $("#"+b.getAttribute("aria-controls")).hidden=!on; }); if(history.replaceState) history.replaceState(null,"","#"+id.replace("t-","")); }
tabs.forEach(b=>b.addEventListener("click",()=>showTab(b.id)));
const hashTab={go:"t-go",mol:"t-mol",dna:"t-dna",scan:"t-scan",evidence:"t-ev",ev:"t-ev",method:"t-me",me:"t-me"}[location.hash.slice(1)]; if(hashTab) showTab(hashTab);
[["m-n"],["m-g"],["m-wb"],["m-wa"],["m-wt"],["m-tau"],["d-n"],["d-g"],["d-tau"],["d-wl"],["s-k"]].forEach(([id])=>{ const el=$("#"+id), o=$("#"+id+"-o"); const f=()=>o.textContent=(+el.value).toString().replace(/^(\d)$/,(m,a)=>a); el.addEventListener("input",f); f(); });
$("#m-tau-o").textContent=(+$("#m-tau").value).toFixed(1); $("#m-tau").addEventListener("input",e=>$("#m-tau-o").textContent=(+e.target.value).toFixed(1));
$("#d-tau-o").textContent=(+$("#d-tau").value).toFixed(1); $("#d-tau").addEventListener("input",e=>$("#d-tau-o").textContent=(+e.target.value).toFixed(1));
$("#d-lib").addEventListener("change",e=>$("#d-paste").style.display=e.target.value==="paste"?"block":"none");
$("#s-src").addEventListener("change",e=>$("#s-paste").style.display=e.target.value==="paste"?"block":"none");

/* ---------- boot ---------- */
async function boot(){
  try{
    const [rd,judges,ref,ptprs]=await Promise.all([
      initRDKitModule({locateFile:f=>BASE+"vendor/"+f}),
      getJSON("models/judges.json"), getJSON("models/ref.json"), getJSON("models/ptprs.json")]);
    S.rd=rd; S.judges=judges; S.ref=ref.map(([s,bits])=>({s,bits:new Set(bits)})); S.ptprs=ptprs; S.pref=null; getJSON("models/ptprs_ref.json").then(P=>{ S.pref={meta:P,rows:P.smiles.map((s,i)=>{ const m=rd.get_mol(s); if(!m) return null; const fp=m.get_morgan_fp(JSON.stringify({radius:2,nBits:1024})); m.delete(); const on=new Set(); for(let k=0;k<fp.length;k++) if(fp.charCodeAt(k)===49) on.add(k); return {y:P.y[i],bits:on}; }).filter(Boolean)}; }).catch(()=>{});
    S.worker=new Worker(BASE+"worker.js?v=1795020132"); S.worker.onmessage=onWorker; S.worker.onerror=e=>fail("Worker error: "+e.message);
    S.worker.postMessage({cmd:"init"});
  }catch(err){ fail("Could not load the models. "+(err&&err.message||err)+" Reload the page; if it persists, open orvillerockwelljr.com/projects/diffusion-design/ directly."); }
}
function fail(msg){ $("#loadmsg").innerHTML='<div class="err">'+esc(msg)+'</div>'; }
function onWorker(ev){
  const m=ev.data;
  if(m.evt==="prog"){ $("#loadmsg").innerHTML='<span class="ld"><i style="width:'+m.pct+'%"></i></span> Loading models on your device '+m.pct+'%'; return; }
  if(m.evt==="ready"){ S.ready=true; $("#loadmsg").textContent="Models loaded ("+m.info.molHeads+"-head critic ensembles; runs on your device)."; ["m-go","d-go","s-go","g-read"].forEach(i=>$("#"+i).disabled=false); scInit(); if($("#g-prompt").value.trim()) doRead(); setTimeout(()=>{ if(S.ready) $("#loadmsg").style.display="none"; },2500); }
  else if(m.evt==="trace") onTrace(m);
  else if(m.evt==="item") onItem(m);
  else if(m.evt==="pairstep") onPairStep(m);
  else if(m.evt==="done") onDone(m);
  else if(m.evt==="scores"){ if(S.sc&&S.sc.id===m.id) onScScores(m); else onScores(m); }
  else if(m.evt==="report") onReport(m);
  else if(m.evt==="molScores") onMolScores(m);
  else if(m.evt==="seedCheck"){ const r=S.go&&S.go.run, si=r&&r.seedInfo; if(si&&S.cur&&S.cur.job.id===m.id){ const ra=analyse(m.recon); si.recon=m.recon; si.fid=ra?tani(si.a,ra):0; si.exact=ra&&ra.canon===si.smiles; } }
  else if(m.evt==="seedError"){ $("#g-status").textContent="Cannot use that seed molecule: "+m.why+"."; $("#g-make-go").disabled=false; $("#g-stop").hidden=true; if(S.go&&S.go.run) S.go.run.stopped=true; }
  else if(m.evt==="scanprog") $("#s-status").textContent="Scoring "+m.i+" / "+m.n+" sites…";
  else if(m.evt==="error") fail(m.message);
}

/* ---------- chemistry helpers ---------- */
const DESC_KEYS={mw:["exactmw","amw"],logp:["CrippenClogP","crippenClogP"],tpsa:["tpsa","TPSA"],hbd:["NumHBD","lipinskiHBD"],hba:["NumHBA","lipinskiHBA"],rot:["NumRotatableBonds"],qed:["QED","qed"],rings:["NumRings"]};
function pick(d,keys){ for(const k of keys) if(k in d) return d[k]; return NaN; }
function analyse(smi){
  if(!smi) return null; let m=null; try{ m=S.rd.get_mol(smi); }catch(e){ m=null; } if(!m||!m.is_valid()){ if(m) m.delete(); return null; }
  const out={}; try{ const d=JSON.parse(m.get_descriptors()); for(const k in DESC_KEYS) out[k]=pick(d,DESC_KEYS[k]); }catch(e){}
  out.ro5=(out.mw>500?1:0)+(out.logp>5?1:0)+(out.hbd>5?1:0)+(out.hba>10?1:0); out.canon=m.get_smiles(); out.svg=m.get_svg(300,200);
  const fp=m.get_morgan_fp(JSON.stringify({radius:2,nBits:1024})); const on=[]; for(let i=0;i<fp.length;i++) if(fp.charCodeAt(i)===49) on.push(i); out.fp=on; out.fpset=new Set(on);
  m.delete(); return out;
}
function drawSvg(smi,w,h){ try{ const m=S.rd.get_mol(smi); if(!m||!m.is_valid()){ if(m) m.delete(); return null; } const s=m.get_svg(w||132,h||100); m.delete(); return s; }catch(e){ return null; } }
function judgeMol(a){ const o={}; for(const p of ["bbb","act","tox"]){ const J=S.judges.mol[p]; let z=J.b; for(const i of a.fp) z+=J.coef[i]; o[p]=z; } return o; }
function ptpRef(a){ if(!S.pref) return null; let ma=0,mi=0; for(const r of S.pref.rows){ let inter=0; for(const b of a.fp) if(r.bits.has(b)) inter++; const t=inter/(a.fp.length+r.bits.size-inter); if(r.y){ if(t>ma) ma=t; } else if(t>mi) mi=t; } return {act:ma,inact:mi,d:ma-mi}; }
function ptpRefHtml(a){ const r=ptpRef(a); if(!r) return ""; const lean=r.d>0.05?"leans active":r.d<-0.05?"leans inactive":"no clear lean"; return '<div class="small" style="font-size:11.5px" title="Closest PTPσ-tested molecule in ChEMBL (60 molecules). Held out by chemical series this rule scores AUC 0.73 (95% CI 0.59-0.86): weak evidence, not a validated prediction.">PTPσ reference: closest active '+fmt(r.act)+', closest inactive '+fmt(r.inact)+' · '+lean+'</div>'; }
function nearest(a){ let best=0,bs=null; for(const r of S.ref){ let inter=0; for(const b of a.fp) if(r.bits.has(b)) inter++; const t=inter/(a.fp.length+r.bits.size-inter); if(t>best){best=t;bs=r.s;} } return {t:best,s:bs}; }

/* ---------- molecule generation ---------- */
function resetBar(p){ $(p+"-bar").style.width="0"; }
$("#m-go").addEventListener("click",()=>{
  const job={cmd:"genMol",id:++S.job,n:+$("#m-n").value,seed:+$("#m-seed").value||0,steps:+$("#m-steps").value,gamma:+$("#m-g").value,w:[+$("#m-wb").value,+$("#m-wa").value,+$("#m-wt").value],gate:$("#m-gate").checked,tau:+$("#m-tau").value,compare:$("#m-cmp").checked&&+$("#m-g").value>0};
  S.cur={kind:"mol",job,t0:performance.now(),got:0}; S.mol={items:[],cmp:job.compare,job};
  $("#m-cards").innerHTML=""; $("#m-trace").innerHTML=""; $("#m-strip").innerHTML=""; $("#m-leg").hidden=true; $("#m-sort").hidden=true; $("#m-traceh").hidden=false; resetBar("#m"); $("#m-go").disabled=true; $("#m-stop").hidden=false;
  $("#m-status").textContent="Denoising "+job.n+" candidates…"; S.worker.postMessage(job);
});
$("#m-stop").addEventListener("click",()=>{ S.worker.postMessage({cmd:"cancel",id:S.cur.job.id}); });
function onTrace(m){
  if(S.cur&&S.cur.chain&&S.go&&S.go.run&&$("#g-trace")){ const svg=m.kind==="mol"&&m.smiles?drawSvg(m.smiles):null; const pc=Math.round((m.si+1)/m.n*100); let fig;
    if(m.kind==="mol") fig='<figure><div class="tb'+(svg?"":" inv")+'">'+(svg||"not a valid molecule yet")+'</div>step '+(m.si+1)+'/'+m.n+(m.gate<0.999?' \u00b7 gate '+fmt(m.gate):'')+'</figure>';
    else fig='<figure><div class="tb dna">'+seqHtml(m.seq,m.conf)+'</div>step '+(m.si+1)+'/'+m.n+'</figure>';
    S.go.run.tr.push(fig); const box=$("#g-trace"); box.insertAdjacentHTML("beforeend",fig); box.scrollLeft=box.scrollWidth; return; }
  if(m.kind==="mol"){ const box=$("#m-trace"); const fig=document.createElement("figure"); const svg=m.smiles?drawSvg(m.smiles):null; const pc=Math.round((m.si+1)/m.n*100);
    fig.innerHTML='<div class="tb'+(svg?"":" inv")+'">'+(svg||"not a valid molecule yet")+'</div>step '+(m.si+1)+'/'+m.n+(m.gate<0.999?' · gate '+fmt(m.gate):''); box.appendChild(fig); box.scrollLeft=box.scrollWidth; }
  else if(m.kind==="dna"){ renderTraceDna(m); }
}
function onItem(m){
  if(!S.cur||S.cur.job.id!==m.id) return; S.cur.got++; if(S.cur.chain) chainItem(m);
  const bar=m.kind==="mol"?"#m-bar":"#d-bar"; $(bar).style.width=(S.cur.got/S.cur.job.n*100)+"%";
  if(m.kind==="pair"){ const mo=procMol(m.mol), dn=procDna(m.dna); mo.pid=m.i; dn.pid=m.i; S.mol.items.push({i:m.i,g:mo,u:null,anc:m.anc}); S.dna.items.push({i:m.i,g:dn,u:null,anc:m.anc}); return; }
  if(m.kind==="mol"){ S.mol.items.push({i:m.i,g:procMol(m.guided),u:m.unguided?procMol(m.unguided):null}); if(!S.cur.chain) renderMol(); if(!S.cur.chain) $("#m-status").textContent="Generated "+S.cur.got+" / "+S.cur.job.n+"…"; }
  else{ S.dna.items.push({i:m.i,g:procDna(m.guided),u:m.unguided?procDna(m.unguided):null}); if(!S.cur.chain){ renderDna(); $("#d-status").textContent="Generated "+S.cur.got+" / "+S.cur.job.n+"…"; } }
}
function sane(a){ return a.tpsa>=10&&/[0-9]/.test(a.canon)&&!/C{8,}/.test(a.canon); }
function procMol(r){
  let a=analyse(r.smiles), used=r.smiles, repaired=false; if(!a&&r.alts){ for(const alt of r.alts){ const aa=analyse(alt); if(aa){ a=aa; used=alt; repaired=true; break; } } } const o={smiles:used,valid:!!a,crit:r.crit,repaired};
  o.cp={bbb:sig(r.crit.bbb.mean),act:sig(r.crit.act.mean),tox:sig(r.crit.tox.mean)};   // P(brain-penetrant), P(active), P(toxic)
  if(a){ Object.assign(o,{a}); const j=judgeMol(a); o.jz=j; o.jp={bbb:sig(j.bbb),act:sig(j.act),tox:sig(j.tox)}; o.jscore=j.bbb+j.act-j.tox; o.pass=j.bbb>0&&j.act>0&&j.tox<0; o.nn=nearest(a); }
  o.cscore=r.crit.bbb.mean+r.crit.act.mean-r.crit.tox.mean; return o;
}
function pair(label,cp,jp,good){ // good: true if high is good, false if low is good (toxicity)
  const cw=Math.round((good?cp:1-cp)*100), jw=jp==null?null:Math.round((good?jp:1-jp)*100);
  return '<div class="pair c"><span>'+label+'</span><div class="tr"><i style="width:'+cw+'%"></i></div><b>'+cw+'</b></div>'+(jw==null?'':'<div class="pair j"><span></span><div class="tr"><i style="width:'+jw+'%"></i></div><b>'+jw+'</b></div>');
}
function dual(label,cp,jp,good){ const c=Math.round((good?cp:1-cp)*100), j=Math.round((good?jp:1-jp)*100), lo=Math.min(c,j), gap=Math.abs(c-j);
  return '<div class="dm" title="Held-out judge '+j+' (bar) vs steering critic '+c+' (tick). A wide gap means the model was steered toward what the critic likes, not what the judge confirms."><span>'+label+'</span><div class="trk"><i class="gp'+(gap>30?' wide':'')+'" style="left:'+lo+'%;width:'+gap+'%"></i><i class="jf" style="width:'+j+'%"></i><i class="ct" style="left:'+c+'%"></i></div><b>'+j+'</b></div>'; }
function funnel(steps){ const top=steps[0][1]||1; return '<div class="fn">'+steps.map(([l,n],i)=>'<div class="fs"><span>'+l+'</span><div class="fb"><i style="width:'+Math.max(3,Math.round(n/top*100))+'%"></i></div><b>'+n+'</b></div>').join("")+'</div>'; }
function auditDna(o){ if(o.cp>=0.8&&o.jp<0.5) return "hack"; return o.pass&&Math.abs(o.cp-o.jp)<=0.25?"ok":"mid"; }
function auditMol(o){ if(!o.valid) return null; const g=[[o.cp.bbb,o.jp.bbb],[o.cp.act,o.jp.act],[1-o.cp.tox,1-o.jp.tox]]; if(g.some(([c,j])=>c>=0.8&&j<0.5)) return "hack"; return o.pass&&g.every(([c,j])=>Math.abs(c-j)<=0.3)?"ok":"mid"; }
function auditTag(k){ return k==="hack"?'<span class="tag no" title="Rule: the steering critic scores it 0.8 or higher on an objective while the held-out judge scores it below 0.5">audit: likely exploited</span>':k==="ok"?'<span class="tag ok" title="Judge passes and critic and judge agree">audit: trusted</span>':'<span class="tag" title="Critic and judge disagree, or the judge fails it">audit: disputed</span>'; }
function molCard(o,idx,un){
  if(!o.valid) return '<div class="card'+(un?" un":"")+'"><div class="sv small">invalid structure</div><div class="smi">'+esc(o.smiles||"(empty)")+'</div><span class="tag no">not a valid molecule</span></div>';
  const a=o.a, cns=a.tpsa<90&&a.mw<450&&a.hbd<=3;
  return '<div class="card'+(un?" un":"")+'"><div class="sv">'+a.svg+'</div><div class="smi" title="Click to copy" data-smi="'+esc(a.canon)+'">'+esc(a.canon)+'</div><div>'+
   (o.pass?'<span class="tag ok">judge: passes all three</span>':'<span class="tag no">judge: fails ≥1</span>')+auditTag(auditMol(o))+(o.repaired?'<span class="tag" title="The first decode was not a valid molecule; a tiny perturbation of the same latent code decoded to this one.">repaired decode</span>':'')+(cns?'<span class="tag ok">CNS-like physchem</span>':'<span class="tag">outside CNS physchem</span>')+'</div>'+
   '<div class="dms">'+dual("brain",o.cp.bbb,o.jp.bbb,true)+(FZ()?"":dual("family activity",o.cp.act,o.jp.act,true))+dual("low tox",o.cp.tox,o.jp.tox,false)+'</div>'+
   '<div class="small" style="font-size:11.5px">MW '+fmt(a.mw,0)+' · cLogP '+fmt(a.logp,1)+' · TPSA '+fmt(a.tpsa,0)+' · HBD '+fmt(a.hbd,0)+' · Ro5 violations '+a.ro5+'</div>'+
   '<div class="cact"><button type="button" class="chip" data-seedsmi="'+esc(a.canon)+'">Design analogs</button><button type="button" class="chip" data-scoresmi="'+esc(a.canon)+'">Score with critics</button></div>'+'<div class="small" style="font-size:11.5px">Nearest known compound: Tanimoto '+fmt(o.nn.t)+(o.nn.t>=0.99?' (known)':o.nn.t<0.4?' (new scaffold)':'')+'</div>'+ptpRefHtml(o.a)+(o.simSeed!=null?'<div class="small" style="font-size:11.5px">Similarity to your seed: Tanimoto '+fmt(o.simSeed)+(o.simSeed>=0.99?' (same molecule)':'')+'</div>':'')+'</div>';
}
function tani(a,b){ let i=0; for(const x of a.fp) if(b.fpset.has(x)) i++; return i/(a.fp.length+b.fp.length-i||1); }
function stripHtml(items,key,labels){
  const v=items.map(x=>x[key]).filter(Boolean), n=v.length; if(!n) return ""; const valid=v.filter(x=>x.valid);
  const m=f=>valid.length?valid.reduce((s,x)=>s+f(x),0)/valid.length:NaN; const pass=valid.filter(x=>x.pass).length;
  return '<div><span>'+labels+' · valid</span><b>'+pct(valid.length/n)+'</b><small>'+valid.length+' of '+n+' decode to a molecule</small></div>'+
   '<div><span>Judge passes all three</span><b>'+pct(pass/n)+'</b><small>'+pass+' of '+n+' (brain, PTP-family activity, low toxicity)</small></div>'+
   '<div><span>Critic P(brain) / judge</span><b>'+fmt(m(x=>x.cp.bbb),2)+' / '+fmt(m(x=>x.jp.bbb),2)+'</b><small>steering vs held-out</small></div>'+
   '<div><span>Critic P(PTP-family active) / judge</span><b>'+fmt(m(x=>x.cp.act),2)+' / '+fmt(m(x=>x.jp.act),2)+'</b><small>steering vs held-out</small></div>'+
   '<div><span>P(toxic) critic / judge</span><b>'+fmt(m(x=>x.cp.tox),2)+' / '+fmt(m(x=>x.jp.tox),2)+'</b><small>lower is better</small></div>';
}
function renderMol(){
  const it=S.mol.items.slice(); const by=$("#m-sortby").value;
  const key={judge:o=>o.valid?o.jscore:-1e9,critic:o=>o.valid?o.cscore:-1e9,qed:o=>o.valid?-o.a.ro5*100+o.jscore:-1e9}[by];
  const g=it.map(x=>x.g).sort((a,b)=>key(b)-key(a));
  let html=""; if(S.mol.cmp){ html+='<div style="grid-column:1/-1;font-family:var(--sans);font-size:14px;font-weight:600;color:var(--navy)">Guided (&gamma; = '+S.mol.job.gamma+')</div>'; }
  html+=g.map((o,i)=>molCard(o,i,false)).join("");
  if(S.mol.cmp){ const u=it.map(x=>x.u).sort((a,b)=>key(b)-key(a)); html+='<div style="grid-column:1/-1;font-family:var(--sans);font-size:14px;font-weight:600;color:var(--navy);margin-top:10px">Unguided (&gamma; = 0), same starting noise</div>'+u.map((o,i)=>molCard(o,i,true)).join(""); }
  $("#m-cards").innerHTML=html;
  let strip='<div style="grid-column:1/-1;display:none"></div>'+stripHtml(it,"g",S.mol.cmp?"Guided":"Candidates"); 
  if(S.mol.cmp) strip+=stripHtml(it,"u","Unguided");
  const sEl=$("#m-strip"); sEl.innerHTML=strip; $("#m-leg").hidden=false; $("#m-sort").hidden=false;
}
$("#m-sortby").addEventListener("change",()=>{ if(S.mol.items.length) renderMol(); });
document.addEventListener("click",e=>{ const b=e.target.closest("[data-helper-smi]"); if(!b) return; const f=$("#g-smi"); if(f){ f.value=b.dataset.helperSmi; } const st=$("#g-status"); if(st) st.textContent="Helper set as seed. Ask for small molecules (analogs) and send."; });
$("#m-cards").addEventListener("click",e=>{ const t=e.target.closest(".smi"); if(t&&navigator.clipboard){ navigator.clipboard.writeText(t.dataset.smi).then(()=>{ const o=t.textContent; t.textContent="copied"; setTimeout(()=>t.textContent=o,700); }); } });
$("#m-csv").addEventListener("click",()=>{
  const rows=[["set","smiles","valid","critic_p_brain","critic_p_ptp_family_active","critic_p_toxic","judge_p_brain","judge_p_ptp_family_active","judge_p_toxic","judge_pass_all3","mw","clogp","tpsa","hbd","ro5_violations","nearest_tanimoto"]];
  const add=(set,o)=>rows.push([set,o.valid?o.a.canon:o.smiles,o.valid,fmt(o.cp.bbb,3),fmt(o.cp.act,3),fmt(o.cp.tox,3),o.valid?fmt(o.jp.bbb,3):"",o.valid?fmt(o.jp.act,3):"",o.valid?fmt(o.jp.tox,3):"",o.valid?o.pass:"",o.valid?fmt(o.a.mw,1):"",o.valid?fmt(o.a.logp,2):"",o.valid?fmt(o.a.tpsa,1):"",o.valid?o.a.hbd:"",o.valid?o.a.ro5:"",o.valid?fmt(o.nn.t,3):""]);
  S.mol.items.forEach(x=>{ add("guided",x.g); if(x.u) add("unguided",x.u); }); download("ptpsigma_molecules.csv",rows);
});
function download(name,rows){ const csv=rows.map(r=>r.map(v=>/[",\n]/.test(String(v))?'"'+String(v).replace(/"/g,'""')+'"':v).join(",")).join("\n"); const a=document.createElement("a"); a.href=URL.createObjectURL(new Blob([csv],{type:"text/csv"})); a.download=name; a.click(); setTimeout(()=>URL.revokeObjectURL(a.href),1000); }

/* ---------- locus library (target sites the guide generator is steered toward) ---------- */
function buildLib(kind,pasted){
  const rows=[]; let label="";
  if(kind==="ptprs"){ for(const ex of S.ptprs.exons) E.findSites(ex.seq,"PTPRS exon "+ex.exon,30,30+ex.len,rows); label="PTPRS exons"; }
  else if(kind==="paste"){ const raw=(pasted||"").toUpperCase().replace(/[^ACGT]/g,"").slice(0,20000); if(raw.length<40) return null; E.findSites(raw,"your sequence",0,raw.length,rows); label="your sequence"; }
  else return null;
  const map=new Map(); for(const r of rows){ if(!r.cutIn&&kind==="ptprs") continue; if(!map.has(r.win)) map.set(r.win,{label:r.label,strand:r.strand}); }
  if(!map.size) return null; return {kind,label,wins:[...map.keys()],map,key:kind+":"+map.size+":"+[...map.keys()][0]+[...map.keys()].slice(-1)};
}
S.lib=null;
function dnaJob(o,lib){ return Object.assign({cmd:"genDna",id:++S.job,ew:1},o,lib?{lib:lib.wins,libKey:lib.key+":"+o.tilt}:{lib:null,wl:0}); }
/* ---------- DNA ---------- */
const NT="ACGT";
function dnaChecks(s){ const gc=[...s.slice(4,24)].filter(c=>c==="G"||c==="C").length/20; const pam=s.slice(25,27)==="GG"; const t4=s.slice(4,24).includes("TTTT"); return {gc,pam,t4,usable:pam&&gc>=0.4&&gc<=0.7&&!t4}; }
function procDna(r){ const seq=r.seq, ck=dnaChecks(seq), jz=E.dnaJudge(seq,S.judges.dna); const hit=S.lib&&S.lib.map.get(seq); return {seq,ck,cp:sig(r.crit.mean),csd:r.crit.sd,jp:sig(jz),jz,pass:ck.usable&&jz>0,hit:hit||null,onpass:!!hit&&ck.usable&&jz>0}; }
function seqHtml(s,conf){ let h=""; for(let i=0;i<s.length;i++){ const cls=(i<4||i>=27?"ctx ":"")+(i>=24&&i<27?"pam ":"")+s[i]; h+='<span class="'+cls+'"'+(conf?' style="opacity:'+(i<4||i>=27?Math.min(.45,.12+conf[i]*.4):(.18+conf[i]*.82))+'"':"")+'>'+s[i]+'</span>'; } return '<div class="seq">'+h+'</div>'; }
function renderTraceDna(m){ $("#d-tracek").hidden=false; $("#d-trace").innerHTML='<div style="font-family:var(--sans);font-size:12px;color:var(--muted);width:100%">step '+(m.si+1)+' / '+m.n+'</div>'+seqHtml(m.seq,m.conf); }
function siteTag(o){ const F=window.PTPFusion; if(!F||!F.ok||!o.hit||!/PTPRS/.test(o.hit.label||"")) return ""; const m=/exon (\d+)/.exec(o.hit.label), si=F.siteInfo(o.seq,m?+m[1]:0); if(!si||!si.coding) return si?'<span class="tag">'+esc(si.region)+'</span>':""; return '<span class="tag '+(si.catalytic||si.aa<1393?'ok':'')+'" title="'+esc(si.text)+'">aa '+si.aa+' · '+esc(si.domain)+'</span>'; }
function dnaRow(o,label,un){
  const ck=o.ck; return '<div class="row" style="'+(un?"background:#fafbfc":"")+'"><div>'+(label?'<div style="font-weight:600;color:var(--navy);margin-bottom:4px">'+label+'</div>':'')+seqHtml(o.seq)+'<div class="seqkey">'+o.seq.slice(4,24)+' + '+o.seq.slice(24,27)+' (protospacer + PAM)</div></div><div>'+
   (o.pass?'<span class="tag ok">judge: efficient + passes checks</span>':'<span class="tag no">fails judge or checks</span>')+auditTag(auditDna(o))+(ck.pam?'<span class="tag ok">NGG PAM</span>':'<span class="tag no">no NGG PAM</span>')+'<span class="tag '+(ck.gc>=.4&&ck.gc<=.7?'ok':'no')+'">GC '+Math.round(ck.gc*100)+'%</span>'+(ck.t4?'<span class="tag no">TTTT run</span>':'')+(S.lib?(o.hit?'<span class="tag ok">exact site: '+esc(o.hit.label)+', '+(o.hit.strand>0?'+':'−')+' strand</span>'+siteTag(o):'<span class="tag no">not a site in '+esc(S.lib.label)+'</span>'):'')+
   pair("critic",o.cp,null,true).replace('pair c','pair c')+pair("judge",o.jp,null,true).replace('class="pair c"','class="pair j"')+'</div><div style="grid-column:1/-1"><button type="button" class="repbtn" data-seq="'+o.seq+'">Per-base report</button><div class="rep-out"></div></div></div>';
}
$("#d-go").addEventListener("click",()=>{
  const lib=buildLib($("#d-lib").value,$("#d-paste").value); if($("#d-lib").value==="paste"&&!lib){ $("#d-status").textContent="Paste at least 40 letters of A, C, G, T."; return; } S.lib=lib;
  const job=dnaJob({n:+$("#d-n").value,seed:+$("#d-seed").value||0,steps:+$("#d-steps").value,gamma:+$("#d-g").value,gate:$("#d-gate").checked,tau:+$("#d-tau").value,compare:$("#d-cmp").checked&&+$("#d-g").value>0,wl:+$("#d-wl").value,tilt:$("#d-tilt").checked?2:0},lib);
  S.cur={kind:"dna",job,got:0}; S.dna={items:[],job,cmp:job.compare}; $("#d-rows").innerHTML=""; $("#d-strip").innerHTML=""; $("#d-trace").innerHTML=""; resetBar("#d"); $("#d-go").disabled=true; $("#d-status").textContent="Denoising "+job.n+" candidates…"; S.worker.postMessage(job);
});
function renderDna(){
  const it=S.dna.items; const g=it.map(x=>x.g).sort((a,b)=>b.cp-a.cp); const u=it.map(x=>x.u).filter(Boolean);
  const st=(arr,l)=>{ const n=arr.length; const m=f=>arr.reduce((s,x)=>s+f(x),0)/n; return '<div><span>'+l+' · valid PAM</span><b>'+pct(m(x=>x.ck.pam?1:0))+'</b><small>NGG at the PAM position</small></div><div><span>Critic / judge P(efficient)</span><b>'+fmt(m(x=>x.cp))+' / '+fmt(m(x=>x.jp))+'</b><small>steering vs held-out</small></div><div><span>Pass judge + checks</span><b>'+pct(m(x=>x.pass?1:0))+'</b><small>'+arr.filter(x=>x.pass).length+' of '+n+'</small></div>'; };
  $("#d-strip").innerHTML=st(g,S.dna.cmp?"Guided":"Candidates")+(u.length?st(u,"Unguided"):"");
  $("#d-rows").innerHTML=(S.dna.cmp?'<div style="font-family:var(--sans);font-weight:600;color:var(--navy);margin:4px 0 8px">Guided (&gamma; = '+S.dna.job.gamma+')</div>':"")+g.map(o=>dnaRow(o,"",false)).join("")+(u.length?'<div style="font-family:var(--sans);font-weight:600;color:var(--navy);margin:14px 0 8px">Unguided, same starting noise</div>'+u.sort((a,b)=>b.cp-a.cp).map(o=>dnaRow(o,"",true)).join(""):"");
}
function onDone(m){ if(!S.cur||S.cur.job.id!==m.id) return; if(S.cur.chain){ chainDone(m); return; } const k=S.cur.kind; const sec=((performance.now()-(S.cur.t0||performance.now()))/1000);
  if(k==="mol"){ $("#m-go").disabled=false; $("#m-stop").hidden=true; $("#m-status").textContent=(m.cancelled?"Stopped. ":"Done. ")+S.mol.items.length+" candidates"+(S.cur.t0?" in "+sec.toFixed(1)+" s":"")+" on your device."; $("#m-bar").style.width="100%"; }
  else if(k==="dna"){ $("#d-go").disabled=false; $("#d-status").textContent="Done. "+S.dna.items.length+" candidates on your device."; $("#d-bar").style.width="100%"; } }

/* ---------- scan ---------- */
const {findSites,rc}=E;
$("#s-go").addEventListener("click",()=>{
  const rows=[]; let src="PTPRS";
  if($("#s-src").value==="ptprs"){ for(const ex of S.ptprs.exons){ findSites(ex.seq,"exon "+ex.exon,30,30+ex.len,rows); } }
  else{ const raw=$("#s-paste").value.toUpperCase().replace(/[^ACGT]/g,"").slice(0,20000); src="your sequence"; if(raw.length<40){ $("#s-status").textContent="Paste at least 40 letters of A, C, G, T."; return; } findSites(raw,"pasted",0,raw.length,rows); }
  const seen=new Set(); S.scan={rows:rows.filter(r=>{ const k=r.win+r.label; if(seen.has(k)) return false; seen.add(k); return true; }),src};
  $("#s-go").disabled=true; $("#s-status").textContent="Scoring "+S.scan.rows.length+" sites…"; S.worker.postMessage({cmd:"scoreDna",id:++S.job,seqs:S.scan.rows.map(r=>r.win)});
});
function onScores(m){
  const R=S.scan.rows; R.forEach((r,i)=>{ r.cp=sig(m.scores[i][0]); r.jz=E.dnaJudge(r.win,S.judges.dna); r.jp=sig(r.jz); r.ck=dnaChecks(r.win); });
  $("#s-go").disabled=false; const k=+$("#s-k").value, needCut=$("#s-req").checked&&S.scan.src==="PTPRS", needUse=$("#s-use").checked;
  let pool=R.filter(r=>(!needCut||r.cutIn)&&(!needUse||r.ck.usable)); pool.sort((a,b)=>(b.cp+b.jp)-(a.cp+a.jp)); const top=pool.slice(0,k);
  const agree=pool.filter(r=>r.cp>0.5&&r.jp>0.5).length;
  $("#s-status").textContent="Scored "+R.length+" candidate sites in "+S.scan.src+".";
  $("#s-strip").innerHTML='<div><span>Sites found (both strands)</span><b>'+R.length+'</b><small>NGG with full 30-nt context</small></div><div><span>After your filters</span><b>'+pool.length+'</b><small>'+agree+' scored &gt; 0.5 by both critic and judge</small></div><div><span>Best site (avg of both)</span><b>'+(top[0]?fmt((top[0].cp+top[0].jp)/2):"–")+'</b><small>'+(top[0]?top[0].label:"")+'</small></div>';
  const T=$("#s-tab"); T.hidden=false;
  T.innerHTML='<table class="t"><thead><tr><th>#</th><th>Where</th><th>Strand</th><th>Guide (20 nt) + PAM</th><th class="n">Critic P</th><th class="n">Judge P</th><th class="n">GC</th><th>Cut in exon</th></tr></thead><tbody>'+top.map((r,i)=>'<tr><td>'+(i+1)+'</td><td>'+esc(r.label)+'</td><td>'+(r.strand===1?"sense":"antisense")+'</td><td style="font-family:ui-monospace,Menlo,monospace">'+r.win.slice(4,24)+' <b style="color:var(--bio)">'+r.win.slice(24,27)+'</b></td><td class="n">'+fmt(r.cp)+'</td><td class="n">'+fmt(r.jp)+'</td><td class="n">'+Math.round(r.ck.gc*100)+'%</td><td>'+(r.cutIn?"yes":"no")+'</td></tr>').join("")+'</tbody></table>';
}

/* ---------- describe-what-you-want: rule-based request reader + combined run ---------- */
const NUMW={one:1,two:2,three:3,four:4,five:5,six:6,eight:8,ten:10,twelve:12,sixteen:16,twenty:20,"twenty-four":24};
function readPrompt(raw){
  raw=raw.replace(/^>[^\n]*$/gm," ");
  const t=raw.toLowerCase(); const notes=[]; const out={make:"both",n:12,push:"std",lib:"ptprs",w:[1,1,1],pasted:"",use:""};
  const compact=raw.replace(/\s+/g,""); const m=compact.match(/[ACGTacgt]{40,}/); if(m){ out.pasted=m[0].toUpperCase(); out.lib="paste"; notes.push("Found "+out.pasted.length+" letters of DNA in your text; guides will be steered toward cut sites inside it."); }
  const rest=m?raw.replace(/[ACGTacgt\s]{40,}/,"[sequence]"):raw; out.use=rest.trim().replace(/\s+/g," ").slice(0,220);
  const wantDna=/\b(guide|guides|(?:sg)?rnas?|crispr|cas9|cas-9|knock[- ]?out|gene[- ]edit\w*|edit(ing)?|genom\w*|dna|exon|sequence)\b/.test(t), wantMol0=/\b(analog\w*|analogue\w*|molecule|molecules|small[- ]molecule\w*|compound\w*|drug\w*|inhibitor\w*|ligand\w*|chemical\w*|smiles|oral|pill)\b/.test(t);
  const NEG="(?:no|without|skip|exclude|forget|drop|leave out|don'?t want|do not want|not interested in|don'?t need|no need for)\\s+(?:any\\s+|the\\s+|more\\s+)?";
  const noDna=new RegExp("\\b"+NEG+"(?:small[- ]molecule\\w*|molecule\\w*|compound\\w*|drugs?)",'').test(t)?false:new RegExp("\\b"+NEG+"(?:crispr|cas-?9|guides?|(?:sg|g)?rnas?|gene[- ]edit\\w*)\\b").test(t);
  const noMol=new RegExp("\\b"+NEG+"(?:small[- ]molecule\\w*|molecules?|compounds?|drugs?|chemistry)\\b").test(t);
  const wantMol=wantMol0&&!noMol||(!wantDna&&/\b(brain|bbb|blood[- ]brain|cns|penetrat\w*|non[- ]?toxic|low[- ]tox\w*|toxic\w*|safe|safety)\b/.test(t)&&!noMol);
  const wantDna2=wantDna&&!noDna;
  const onlyMol=/\b(molecules?|compounds?) only\b|\bonly (molecules?|compounds?)\b/.test(t)||noDna, onlyDna=/\b(guides?|crispr|(?:sg)?rnas?) only\b|\bonly (guides?|crispr|(?:sg)?rnas?)\b|\bjust (the )?(guides?|(?:sg)?rnas?)\b/.test(t)||noMol;
  if(onlyMol||(wantMol&&!wantDna2)) out.make="mol"; else if(onlyDna||(wantDna2&&!wantMol)) out.make="dna"; else out.make="both";
  notes.push(out.make==="both"?(wantMol||wantDna?"Making both molecules and guides.":"No clear modality in your text, so I will make both molecules and guides."):out.make==="mol"?"Making small molecules only.":"Making gene-editing guides only.");
  const bb=/\b(brain|bbb|blood[- ]brain|cns|central nervous|cross(es)? the|penetrat\w*|neuro\w*)\b/.test(t), ac=/\b(potent|potency|active|activity|inhibit\w*|bind\w*|affinity|phosphatase|ptp\w*|target\w*)\b/.test(t), tx=/\b(safe|safety|non[- ]?toxic|low[- ]tox\w*|toxic\w*|side effects?|clean)\b/.test(t);
  const off=k=>new RegExp("(ignore|skip|forget( about)?|drop|leave out|not interested in|don'?t want|don'?t care( about)?|not (worried|concerned) (about|with)|no need for|without)\\s+(the\\s+)?("+k+")").test(t);
  const hi=(k,flag)=>flag?(new RegExp("(must|need|especially|priority|above all|most important|mainly|top priority|first and foremost)[^.]{0,40}("+k+")|("+k+")[^.]{0,30}((is|are) (the )?(top |main |first |highest )?(priority|key|crucial|essential)|above all( else)?|first and foremost)").test(t)?2:1.5):1;
  const w=[hi("brain|bbb|cns|penetrat\\w*",bb),hi("potent\\w*|activ\\w*|inhibit\\w*|affinity",ac),hi("safe\\w*|toxic\\w*|non-?toxic",tx)];
  if(off("brain|bbb|cns|blood[- ]brain")) w[0]=0; if(off("potency|activity|inhibition|affinity")) w[1]=0; if(off("toxic\\w*|safety|tox")) w[2]=0;
  out.w=w.map(v=>v>=2?2:v>0?1:0); if(out.make!=="dna") [[bb,"brain penetration"],[ac,"PTP-family activity"],[tx,"low toxicity"]].forEach(([f,n],i)=>{ if(w[i]===0) notes.push("Switching off "+n+" because you said to ignore it."); else if(f) notes.push("Weighting "+n+(out.w[i]===2?" high.":" normally (you mentioned it).")); });
  if(out.make!=="dna"&&!bb&&!ac&&!tx) notes.push("No molecule objectives named, so brain penetration, PTP-family activity and low toxicity are all on at normal weight.");
  if(/\b(aggressive\w*|strong(ly)?|maxim\w+|push (it )?hard|hard|as (good|strong) as possible)\b/.test(t)) out.push="hard"; else if(/\b(gentle\w*|diverse|diversity|varied|explor\w*|novel|broad)\b/.test(t)) out.push="gentle";
  if(out.push!=="std") notes.push(out.push==="hard"?"Guidance pushed hard (less diverse, more optimized).":"Guidance gentle (more diverse, less optimized).");
  let n=null; const NW={a:1,an:1,one:1,two:2,three:3,four:4,five:5,six:6,seven:7,eight:8,nine:9,ten:10,eleven:11,twelve:12,sixteen:16,twenty:20,"twenty-four":24,"twenty four":24};
  const NOUN="(?:of each|each|of them|of those|molecules?|compounds?|guides?|(?:sg|g)?rnas?|candidates?|designs?|options?|ideas?|scaffolds?|inhibitors?|drugs?|analogs?|analogues?)";
  if(/half (a )?dozen/.test(t)) n=6; else if(/\b(a |one )?dozen\b/.test(t)) n=12; else if(/\ba couple\b/.test(t)) n=2; else if(/\ba few\b/.test(t)) n=3;
  else { const re=new RegExp("(?:^|[^\\w.])(~?\\d{1,2}|"+Object.keys(NW).filter(k=>k!=="a"&&k!=="an").join("|")+")(?:\\s+[a-z-]+){0,3}?\\s+"+NOUN+"\\b","g"); let mm; while((mm=re.exec(t))){ const pre=t.slice(Math.max(0,mm.index-12),mm.index+(mm[0].length-mm[0].trimStart().length)).toLowerCase(); if(/(exon|aa|residue|step|steps|gamma|tau|seed|position)\s*$/.test(pre)) continue; const v=NUMW[mm[1].replace("~","")]||NW[mm[1]]||+mm[1].replace("~",""); if(v>0){ n=v; break; } } }
  if(n==null){ const tr=t.match(/(?:guides?|molecules?|compounds?|candidates?|(?:sg|g)?rnas?|inhibitors?)\b[^.\d]{0,15}?(\d{1,2})\s*[.!]?\s*$/); if(tr) n=+tr[1]; }
  const nm=n!=null?null:t.match(/\b(\d{1,2})\s*(?:of each|each|candidates?|molecules?|compounds?|guides?|designs?|options|ideas)\b/)||t.match(/\b(?:give|make|generate|design|want|need|show|produce)\s+(?:me\s+)?(?:about\s+)?(\d{1,2}|one|two|three|four|five|six|eight|ten|twelve|sixteen|twenty(?:-four)?)\b/);
  if(nm){ const v=NUMW[nm[1]]||+nm[1]; if(v>0) n=v; } if(n!=null){ const opts=[6,8,12,16,24]; out.n=opts.reduce((b,c)=>Math.abs(c-n)<Math.abs(b-n)?c:b); notes.push("Making "+out.n+(out.make==="both"?" of each":" candidates")+(out.n!==n?" (nearest option to "+n+"; the limit is 24)":"")+"."); }
  const STOP=/^(DNA|RNA|PTP|CAS|HDR|NHEJ|GFP|SMILES|CRISPR|SGRNA|GRNA|NGG|PAM|CNS|BBB|AI|FDA|MIT|HDRS|PTPRS)$/; let geneM=raw.match(/\b(?:gene|knock(?:ing)?[- ]?out|edit|target|disrupt|against)\s+(?:the\s+)?([A-Z][A-Z0-9]{2,8})\b/); if(!geneM){ const g2=raw.match(/\b(?:for|in|at|of|on)\s+(?:the\s+)?(?:gene\s+)?([A-Z][A-Z0-9]{2,7})\b/); if(g2&&!STOP.test(g2[1])&&/[0-9]|^[A-Z]{3,6}$/.test(g2[1])) geneM=g2; } const ptprs=/\bptprs\b|ptp[-\s]?(σ|sigma)|ptpσ/.test(t);
  if(wantDna||out.make!=="mol"){ if(out.lib==="paste"){} else if(geneM&&geneM[1]!=="PTPRS"&&!ptprs){ out.lib="none"; notes.push("You named "+geneM[1]+", but only PTPRS sequence is built in. Paste "+geneM[1]+" DNA into the request, or I will make generic efficient guides with no locus."); } else if(ptprs||!geneM){ out.lib="ptprs"; notes.push("Guides steered toward PTPRS exon cut sites (PTPRS is the built-in target)."); } }
  out.edit=/\b(knock[- ]?in|insert\w*|correct\w*|repair\w*|hdr|homology[- ]directed|donor|precise(ly)? edit\w*|base[- ]edit\w*|prime[- ]edit\w*|tag(ging)?)\b/.test(t)?"hdr":"ko"; if(out.make!=="mol") notes.push(out.edit==="hdr"?(out.make==="both"?"Reads as a precise edit (knock-in or correction). The Cas9 helper for knock-ins cannot be represented by this model, so I make PTP-family inhibitor candidates plus guides, and list HDR helpers from the literature. The activity model is family-level and is not validated on PTP\u03c3 itself.":"Reads as a precise edit (knock-in or correction), so edit-support molecules for HDR are listed."):(out.make==="both"?"Reads as a knockout with both parts, so the Cas9 guide is the design and the molecules are generated as support analogs of the Cas9 inhibitor BRD7586. Activity against PTP\u03c3 is not used for these.":"Reads as a knockout, so edit-support notes cover NHEJ-compatible helpers.")); if(out.make==="both"&&out.edit!=="hdr"){ for(let i=notes.length-1;i>=0;i--) if(/activity/i.test(notes[i])) notes.splice(i,1); }
  out.steps=/\b(careful\w*|precise\w*|thorough\w*|high[- ]quality|slow(ly)?|best possible)\b/.test(t)?100:/\b(quick\w*|fast|rough|rapid\w*|draft)\b/.test(t)?30:null; if(out.steps&&out.make!=="dna") notes.push("Using "+out.steps+" denoising steps ("+(out.steps>60?"slower, finer":"faster, rougher")+").");
  out.tau=/\b(strict\w*|conservative\w*|trust|reliable|cautious\w*|skeptical)\b/.test(t)?0.5:null; if(out.tau&&out.make!=="dna") notes.push("Trust gate set strict (\u03c4 = 0.5): the model backs off where its critics disagree.");
  out.cmp=/\b(compar\w*|unguided|baseline|versus|vs\.?|does (the )?guidance (help|work)|ablat\w*)\b/.test(t); if(out.cmp&&out.make!=="dna") notes.push("Also generating an unguided baseline from the same noise so you can see what the guidance adds (doubles the time).");
  if(out.push!=="std"&&!/\b(aggressive|hard)\b/.test(t)&&/\b(unguided|no guidance)\b/.test(t)){ out.gam=0; notes.push("Guidance off (\u03b3 = 0): plain diffusion."); }
  notes.push("Anything else in your text is kept as the use-case label in the report but does not change the model.");
  return {cfg:out,notes};
}
$("#g-chips").addEventListener("click",e=>{ const b=e.target.closest("button"); if(!b) return; $("#g-prompt").value=b.dataset.p.replace(/&sigma;/g,"σ"); doRead(); });
$("#g-read").addEventListener("click",doRead);
function doRead(){
  const raw=$("#g-prompt").value.trim(); if(!raw){ $("#g-live").textContent=S.go&&S.go.run&&!S.go.run.finished?"Working…":"Waiting for your request."; $("#g-make-go").disabled=true; if(!(S.go&&S.go.run&&!S.go.run.finished)) S.go=null; return; } $("#g-readmsg").textContent="";
  const hd=attachDna(); const {cfg,notes}=readPrompt(raw+(hd?" "+hd:"")); if(intentOf(raw)==="score"){ notes.length=0; notes.push("This looks like one candidate to score, so I will score it instead of generating."); } else if(intentOf(raw)==="say"){ notes.length=0; notes.push("This does not look like a design request, so I will answer instead of generating anything."); } else if(S.files.length) notes.push("Using "+S.files.length+" attached file"+(S.files.length>1?"s":"")+" as context"+(attachSeed()?"; first molecule found is the seed for analogs":"")+(hd?"; DNA found is the guide target":"")+"."); const prevRun=S.go&&S.go.run; S.go={cfg,raw}; if(prevRun&&!prevRun.finished) S.go.run=prevRun; $("#g-make").value=cfg.make; $("#g-n").value=String(cfg.n); $("#g-push").value=cfg.push; $("#g-lib").value=cfg.lib; $("#g-wb").value=String(cfg.w[0]); $("#g-wa").value=String(cfg.w[1]); $("#g-wt").value=String(cfg.w[2]);
  $("#g-notes").innerHTML=notes.map(n=>"<li>"+esc(n)+"</li>").join(""); $("#g-make-go").disabled=!S.ready; liveLine(cfg);
}
/* ---------- intent gate: only design requests run the generator ---------- */
const DESIGN_RE=/\b(molecul\w*|compound\w*|drug\w*|inhibitor\w*|ligand\w*|chemical\w*|smiles|guide\w*|grna|sgrna|crispr|cas-?9|knock[- ]?out|gene[- ]edit\w*|dna|exon\w*|sequence|ptp\w*|stroke|brain|bbb|cns|toxic\w*|analog\w*|candidate\w*|shortlist|design\w*|generat\w*|make me|give me|show me|produce|of each|two[- ]key|pair\w*|potent\w*|scaffold\w*)\b|ptpσ/i;
function intentOf(raw){ const files=S.files&&S.files.length&&(attachSeed()||attachDna()); if(files) return "design"; const t=raw.trim();
  if(t&&!DESIGN_RE.test(t)||/^\s*(score|rate|evaluate|check|scan)\b/i.test(t)){ const body=t.replace(/^\s*(score|rate|evaluate|check|scan)\b[:\s]*/i,""), k=scKind(body); if(k.kind==="dna") return "score"; if(k.kind==="smiles"&&S.ready&&analyse(k.smi)) return "score"; }
  if(/[ACGTacgt]{40,}/.test(raw.replace(/\s+/g,""))) return "design";
  const Q=/^\s*(what|what's|whats|why|how|who|when|where|which|is|are|was|were|does|do|did|can you explain|could you explain|can you tell|tell me (about|why|how)|explain|describe)\b/i, REQ=/\b(design|make|generate|give me|produce|create|show me|find|build|i (need|want)|need (some|a|an|\d)|get me|come up|knock (out|in)|delete)\b/i;
  if((Q.test(t)||/\?\s*$/.test(t))&&!REQ.test(t)) return "say";
  if(DESIGN_RE.test(raw)) return "design"; return "say"; }
function sayReply(raw){
  const t=raw.toLowerCase(); let h;
  const FAQ=[
   [/\b(cure\w*|heal\w*|treat\w*|therap\w*|mechanism|regrow\w*|regenerat\w*|recover\w*|repair\w*)\b|\bg[il]{1,3}a[il]{1,2}\b|\bscar\w*|\bhow (would|does|do|can)\b.*\b(this|it|these)\b.*\b(work|help|fix|cure|treat)/,'<p><b>It would not cure anything on its own, and nothing here is lab-tested.</b> The idea it is built around: after a stroke, the glial scar fills with chondroitin sulfate proteoglycans (CSPGs). Neurons sense them through the receptor PTP&sigma;, which tells growing axons to stop (Shen et al., Science 2009). The designs here try to remove that receptor-side signal, not dissolve the scar.</p><ul><li><b>Cas9 guide (the therapy):</b> cuts <i>PTPRS</i> so neurons lose PTP&sigma;. The supporting evidence is indirect: in Luo et al. (Cell Reports, 2022) a PTP&sigma;-blocking peptide given after stroke in mice increased axonal sprouting and improved recovery, and Ptprs gene deletion increased neurite outgrowth on CSPGs in cultured cells. Nobody has shown this with a Cas9 knockout in the brain.</li><li><b>Support molecules:</b> generated analogs of a Cas9 inhibitor (BRD7586) meant to be used to shut off Cas9 after the cut and limit off-target editing. That use is not tested for these analogs.</li></ul><p class="small">What is missing: delivery of Cas9 to neurons in a human brain, editing efficiency in those cells, safety, and any wet-lab data for these exact guides or analogs. Those are the experiments, not something the models can answer.</p>'],
   [/\b(ptp\u03c3|ptpsigma|ptp sigma|ptprs|glial scar|csp?g|axon)\b|ptp\u03c3/,'<p><b>PTP&sigma;</b> (gene <i>PTPRS</i>) is a receptor tyrosine phosphatase on neurons. After a stroke or spinal injury, the glial scar fills with chondroitin sulfate proteoglycans that bind PTP&sigma; and hold growing axons in place (Shen et al., Science 2009). Blocking it is a published route to letting axons regrow. This studio designs Cas9 guides that cut the gene. For a knockout, each guide is fused with a small molecule built as an analog of a Cas9 helper (BRD7586, which closes the Cas9 window after the cut). For molecule-only requests and knock-ins it designs small molecules aimed at the phosphatase instead.</p><p class="small">The target link comes from the literature. The models here only predict generic properties and a weak PTP-family activity signal.</p>'],
   [/\b(how|what)\b.*\b(guide|grna|sgrna|cas9)\b.*\b(score|scored|rank|ranked|pick|chosen|choose|predict)|\bguide (score|scoring)\b/,'<p><b>How a guide is scored.</b> Each 30-nt site (4 nt context, 20-nt protospacer, NGG, 3 nt) goes through two independent models. The <b>steering critic</b> is a five-head ensemble that guides the diffusion and was trained on the Kim 2019 library. The <b>held-out judge</b> is a logistic model on nucleotide, dinucleotide and GC features, trained on a different lab (Luo 2020). Both agree reasonably on their own data (AUC 0.82 and 0.87) and weaker across labs (about 0.73 to 0.75 on Azimuth).</p><p class="small">For PTPRS, the cut position is then mapped to an exon and protein residue so the pair logic knows where it lands.</p>'],
   [/\b(held[- ]out|judge|audit\w*|second model)\b/,'<p><b>The held-out judge</b> is a second model trained on different data and features that never saw the steering. If the critic loves a candidate and the judge does not, the gap is flagged (shaded on the audit track). That is how a score the generator learned to game gets caught instead of shipped.</p>'],
   [/\b(trust gate|gate|tau|\u03c4|uncertainty|disagree\w*)\b/,'<p><b>Trust gate (&tau;).</b> The critic is five heads. Where they disagree, the gradient that steers the diffusion is scaled down, so the model backs off instead of chasing a number it cannot trust. The live trace shows the gate value at each step. A lower &tau; is stricter.</p>'],
   [/\b(gamma|\u03b3|guidance|classifier[- ]guid\w*)\b/,'<p><b>Guidance strength (&gamma;)</b> scales how hard the critic gradient pushes each denoising step. At 0 you get plain diffusion. Higher values optimize harder and diversify less, and are easier for the critic to exploit, which is what the gate and the judge are there to catch. Say "compare with unguided" and I run both from the same noise.</p>'],
   [/\b(diffusion|denois\w*|latent)\b/,'<p><b>Model.</b> Molecules: a SMILES autoencoder gives a continuous latent, and a diffusion model denoises in that space under critic guidance, then the decoder writes SMILES (invalid ones are dropped and counted). Guides: diffusion directly over one-hot nucleotides of a 30-mer. Both use the same engine, which runs in your browser.</p>'],
   [/\b(fus\w*|helper|brd\d+|azd\d*|protect\w*|boost\w*|one construct|inseparable|molecule\b.*\b(guide|cas9)|(guide|cas9)\b.*\bmolecule)\b/,'<p><b>Cas9 edit with support molecules (knockouts).</b> The Cas9 guide is the therapy: it decides where PTPRS is cut. The small molecules are generated as analogs of <b>BRD7586</b>, a cell-permeable SpCas9 inhibitor that enhanced SpCas9 specificity (Lim et al., Nat Cell Biol 2022), so it supports the Cas9 edit itself: it closes the editing window after the on-target indel is made and limits off-target exposure. Edits are ranked by guide score; the molecules are listed as support, not paired and ranked against the guide.</p><ul><li>The model can encode and decode BRD7586 at 0.49 similarity, so analogs stay only loosely close to it.</li><li>The critics score brain access and low toxicity. Nothing here scores Cas9 inhibition, so each analog is a hypothesis to assay with BRD7586 as the positive control.</li><li><b>Knock-ins are not fused:</b> the HDR helper (AZD7648) cannot be represented by this model (round-trip similarity 0.00), so knock-ins keep a PTP&sigma; inhibitor plus a literature list of HDR helpers.</li></ul>'],
   [/\b(pair|pairs|two[- ]key|co[- ]?design|together|complement\w*)\b/,'<p><b>Pairs.</b> A guide is ranked by where it cuts relative to the catalytic domains of PTP&sigma;. Cutting upstream or inside D1 removes the pocket the molecule is meant to bind, so the molecule-in-knockout arm is a clean control. Cutting downstream could leave a truncated protein that still carries the pocket. This is a ranking rule I defined, not a jointly trained model.</p>'],
   [/\b(dna|acgt|nucleotide|sequence)s?\b.*\b(understand|read|know|train\w*|learn\w*)|\b(train\w*|learn\w*)\b.*\b(dna|acgt|nucleotides?)\b/,'<p><b>Nucleotides.</b> The guide models learn from about 11,000 measured Cas9 sites (Kim 2019, one-hot over A, C, G, T) for the critic and 8,000 from a different lab (Luo 2020) for the judge. Paste any DNA and every NGG site is scored on your device.</p>'],
   [/\b(work|works|working|accurate|accuracy|trust|reliabl\w*|valid\w*|proof|prove\w*|lab|tested|legit|evidence|confiden\w*|mistake|wrong)\b/,'<p><b>Short answer: it is a research prototype, not a validated drug-design tool.</b> Every score is a prediction from small models trained on public data. Nothing here is lab-tested.</p><ul><li>On PTP&sigma; itself, after removing the 9 molecules that sit in both the training data and the test set: the held-out judge ranks the 59 PTP&sigma;-tested ChEMBL molecules at AUC 0.70 (95% CI 0.56&ndash;0.83), and the steering critic shows no transfer at all (0.27, CI 0.16&ndash;0.60). Before that correction these read 0.84 and 0.61.</li><li>The judge agrees with the critics on new chemistry at about 0.73 to 0.85 AUC for brain penetration, PTP-family activity and toxicity, which is family-level, not PTP&sigma;-specific.</li><li>About 8 in 10 decoded molecules are valid; the rest are dropped and counted.</li></ul><p class="small">Details and the failure cases are on the <a href="evidence.html">Evidence page</a>.</p>'],
   [/\b(who|what are you|what is this|what do you do|what can you|help|how do (i|you)|how does|explain|capab\w*)\b/,'<p>I design <b>CRISPR guides</b> against <i>PTPRS</i> and <b>small molecules</b> for PTP-family inhibition, pair them as two-key experiments, and audit every candidate with a second model that never saw the steering. The guides target PTP&sigma; by sequence; the molecule models are family-level and are not validated on PTP&sigma; itself. I am not a general chat model.</p><p class="small">Describe what you want made, attach a photo, PDF or file for context, or paste a molecule or DNA to score it.</p>']
  ];
  let h2=null; for(const [re,html] of FAQ){ if(re.test(t)){ h2=html; break; } }
  h=h2||'<p>That does not look like a design request, so I did not generate anything. I only answer requests about <b>small molecules</b>, <b>Cas9 guides</b> and <b>PTP&sigma;</b>, and I do not hold a conversation.</p><p class="small">Try one of the examples below, or ask how reliable the results are.</p>';
  const ex=["Brain-penetrant, non-toxic PTP inhibitors, 8 candidates","Cas9 guides to knock out PTPRS, 8 guides","Cas9 guides to knock out PTPRS, each fused with a Cas9 helper molecule, 6 of each","How does the molecule work with the guide?","How reliable are these results?"];
  h+='<div class="chips">'+ex.map(x=>'<button type="button" class="chip" data-say="'+esc(x)+'">'+esc(x)+'</button>').join("")+'</div>';
  return '<div class="card sayreply">'+h+'</div>';
}
document.addEventListener("click",e=>{ const b=e.target.closest("button[data-say]"); if(!b) return; const P=$("#g-prompt"); P.value=b.dataset.say; P.dispatchEvent(new Event("input")); P.focus(); });
$("#g-make-go").addEventListener("click",()=>{
  if(!S.go||S.go.raw!==$("#g-prompt").value.trim()) doRead(); const g=S.go; if(!g) return;
  { const rawq=$("#g-prompt").value.trim(); if(intentOf(rawq)==="score"){ $("#sc-in").value=rawq.replace(/^\s*(score|rate|evaluate|check|scan)\b[:\s]*/i,""); scUpdate(); if(!$("#sc-go").disabled){ $("#sc-go").click(); clearComposer(); $("#g-status").textContent="Scoring on your device…"; } return; } if(intentOf(rawq)==="say"){ $("#g-out").innerHTML=sayReply(rawq); document.dispatchEvent(new CustomEvent("ptp:turn",{detail:{kind:"say",prompt:rawq,html:$("#g-out").innerHTML}})); clearComposer(); $("#g-status").textContent="No design generated."; return; } } const make=$("#g-make").value, n=+$("#g-n").value, push=$("#g-push").value, libk=$("#g-lib").value;
  const w=[+$("#g-wb").value,+$("#g-wa").value,+$("#g-wt").value]; const seed=+$("#g-seed").value||0;
  const lib=make!=="mol"?buildLib(libk,g.cfg.pasted):null; if(make!=="mol"&&libk==="paste"&&!lib){ $("#g-status").textContent="No pasted DNA found in your request (need 40+ letters)."; return; }
  if(make!=="dna"&&w.every(v=>v===0)){ $("#g-status").textContent="All three molecule objectives are off; switch one on."; return; }
  S.lib=lib; /* Diversity-aware shortlist (course-6600 case 8): from the top 3K ranked guides, add the one farthest (max-min Hamming) from those already kept, starting with the best. Used when no locus is set. */
function diversePick(list,K){ const pool=list.slice(0,Math.max(K,3*K)); if(pool.length<=K) return pool; const ham=(x,y)=>{let d=0;for(let i=0;i<x.length;i++) if(x[i]!==y[i]) d++; return d;}; const kept=[pool[0]]; while(kept.length<K){ let best=null,bd=-1; for(const c of pool){ if(kept.includes(c)) continue; let m=1e9; for(const q of kept) m=Math.min(m,ham(c.seq,q.seq)); if(m>bd){bd=m;best=c;} } if(!best) break; kept.push(best);} return kept; }
const gam={mol:{gentle:2,std:4,hard:8},dna:{gentle:4,std:8,hard:16}};
  let fused=false; let seedSmi=$("#g-smi").value.trim()||(make!=="dna"?attachSeed():"");
  if(!seedSmi&&make==="both"){ const h=HELPERS[g.cfg.edit==="hdr"?"hdr":"ko"]; if(h.fuseOk&&helperFits(h.smi)){ seedSmi=h.smi; fused=true; } }
  let seedInfo=null;
  if(seedSmi&&make!=="dna"){ const sa=analyse(seedSmi); if(!sa){ $("#g-status").textContent="The seed molecule is not a valid SMILES string."; return; } seedInfo={smiles:sa.canon,a:sa,strength:fused?(window.__ptpFuseStr!=null?window.__ptpFuseStr:0.15):+$("#g-str").value,fused:fused}; }
  const ovv=id=>{ const v=$(id).value; return v==="auto"?null:+v; }; const gm=ovv("#g-gam")!=null?ovv("#g-gam"):(g.cfg.gam!=null?g.cfg.gam:gam.mol[push]), stp=ovv("#g-steps")||g.cfg.steps||60, tau=ovv("#g-tau")||g.cfg.tau||1, cmpv=$("#g-cmp").value==="on"||($("#g-cmp").value==="auto"&&g.cfg.cmp);
  const stages=[]; const useJoint=make==="both"&&!seedInfo&&window.__ptpJoint===true;
  if(useJoint){ const job=dnaJob({n:Math.min(48,n*2),seed,steps:stp,gamma:gam.dna[push],gate:false,tau:1,compare:false,wl:1,tilt:2},lib); Object.assign(job,{cmd:"genPair",id:0,gm,gd:gam.dna[push],w,gate:$("#g-gate").value==="on",tau,cp:cpMap(lib),eta:window.__ptpEta!=null?window.__ptpEta:0.25,kappa:window.__ptpKappa||3,resample:window.__ptpResample!==false}); stages.push({kind:"pair",job}); }
  else{
  if(make!=="dna") stages.push({kind:"mol",job:seedInfo?{cmd:"genAnalog",id:0,n:Math.min(48,n*2),seed,steps:stp,gamma:gm,w,gate:$("#g-gate").value==="on",tau,smiles:seedInfo.smiles,strength:seedInfo.strength}:{cmd:"genMol",id:0,n:Math.min(48,n*2),seed,steps:stp,gamma:gm,w,gate:$("#g-gate").value==="on",tau,compare:!!cmpv&&gm>0}});
  if(make!=="mol") stages.push({kind:"dna",job:dnaJob({n:window.__ptpDnaN||Math.max(n,60),seed:seed+1,steps:50,gamma:gam.dna[push],gate:false,tau:1,compare:false,wl:1,tilt:2},lib)});
  }
  S.go.run={seedInfo,photo:S.photo||null,stages,i:0,make,n,mol:[],molU:[],dna:[],lib,libk,use:g.cfg.use,push,w,t0:performance.now(),stopped:false,tr:[],gm,stp,tau,edit:g.cfg.edit}; $("#g-out").innerHTML='<div class="ltrace"><div class="small">Watching candidate 1 denoise. Grey means the decode is not yet a valid molecule.</div><div class="trace" id="g-trace"></div></div>'; $("#g-make-go").disabled=true; $("#g-stop").hidden=false; $("#g-bar").style.width="0"; startStage(); clearComposer();
});
function clearComposer(){ const P=$("#g-prompt"); P.value=""; $("#g-smi").value=""; S.photo=null; S.files=[]; const att=$("#g-att"); att.hidden=true; att.innerHTML=""; $("#g-img").innerHTML=""; $("#g-notes").innerHTML=""; const pl=$("#g-plan"); if(pl&&!pl.hidden){ $("#g-gear").click(); } $("#g-live").textContent=""; $("#g-make-go").disabled=true; }
$("#g-stop").addEventListener("click",()=>{ const r=S.go&&S.go.run; if(!r) return; r.stopped=true; if(S.cur) S.worker.postMessage({cmd:"cancel",id:S.cur.job.id}); });
function startStage(){
  const r=S.go.run, st=r.stages[r.i]; st.job.id=++S.job; S.cur={kind:st.kind,job:st.job,got:0,t0:performance.now(),chain:true};
  if(st.kind==="mol") S.mol={items:[],cmp:false,job:st.job}; else if(st.kind==="pair"){ S.mol={items:[],cmp:false,job:st.job}; S.dna={items:[],job:st.job,cmp:false}; } else S.dna={items:[],job:st.job,cmp:false};
  $("#g-status").innerHTML='<i class="pulse"></i><b>'+(st.kind==="pair"?"Joint denoising":st.kind==="mol"?"Denoising molecules":"Denoising guides")+'</b> <span>starting\u2026</span>'; S.worker.postMessage(st.job);
}
function mmss(x){ x=Math.max(0,Math.round(x)); return Math.floor(x/60)+":"+String(x%60).padStart(2,"0"); }
function onPairStep(m){ const r=S.go&&S.go.run; if(!r||!S.cur||S.cur.job.id!==m.id) return; $("#g-bar").style.width=((m.si+1)/m.n*100)+"%"; const el=(performance.now()-r.t0)/1000, eta=m.si>0?el*(m.n-m.si-1)/(m.si+1):NaN;
  $("#g-status").innerHTML='<i class="pulse"></i><b>Joint denoising</b> <span>step '+(m.si+1)+' of '+m.n+'</span> <span>'+m.np+' molecule + guide pairs</span>'+(m.res?' <span>resampled '+m.res+'\u00d7</span>':'')+' <span>'+mmss(el)+' elapsed'+(isFinite(eta)&&m.si>2?' \u00b7 about '+mmss(eta)+' left':'')+'</span>'; }
function cpMap(lib){ if(!lib) return null; if(lib.cp) return lib.cp; const F=window.PTPFusion, o={}; for(const [win,h] of lib.map){ if(lib.kind==="ptprs"&&F&&F.ok&&/PTPRS/.test(h.label||"")){ const mm=/exon (\d+)/.exec(h.label), si=F.siteInfo(win,mm?+mm[1]:0); o[win]=coupling(si).c; } else o[win]=1; } return (lib.cp=o); }
function chainItem(m){ const r=S.go&&S.go.run; if(!r) return; let done=S.cur.got, tot=0; r.stages.forEach((s,k)=>{ tot+=s.job.n; if(k<r.i) done+=s.job.n; }); $("#g-bar").style.width=(done/tot*100)+"%"; const st=r.stages[r.i], el=(performance.now()-r.t0)/1000, eta=done>0?el*(tot-done)/done:NaN; $("#g-status").innerHTML='<i class="pulse"></i><b>'+(st.kind==="mol"?"Denoising molecules":"Denoising guides")+'</b> <span>'+done+' of '+tot+' candidates</span> <span>'+mmss(el)+' elapsed'+(done>1&&isFinite(eta)?' \u00b7 about '+mmss(eta)+' left':'')+'</span>'+(r.stages.length>1?' <span>stage '+(r.i+1)+' of '+r.stages.length+'</span>':''); }
function chainDone(m){
  const r=S.go.run, st=r.stages[r.i]; if(st.kind==="pair"){ r.mol=S.mol.items.map(x=>x.g); r.dna=S.dna.items.map(x=>x.g); r.molU=[]; r.joint={np:st.job.n,res:m.nres||0,ess:m.ess}; } else if(st.kind==="mol"){ r.mol=S.mol.items.map(x=>x.g); r.molU=S.mol.items.map(x=>x.u).filter(Boolean); if(r.seedInfo) r.mol.forEach(o=>{ if(o.valid) o.simSeed=tani(o.a,r.seedInfo.a); }); } else r.dna=S.dna.items.map(x=>x.g);
  r.i++; if(r.i<r.stages.length&&!m.cancelled&&!r.stopped){ startStage(); return; }
  $("#g-make-go").disabled=!$("#g-prompt").value.trim(); $("#g-stop").hidden=true; $("#g-bar").style.width="100%"; const sec=(performance.now()-r.t0)/1000; $("#g-status").textContent=(r.stopped?"Stopped. ":"Done. ")+"Took "+sec.toFixed(1)+" s on your device."; r.finished=true; renderShortlist();
}
/* ---------- Two-key pairs: a reversible molecule and a permanent guide designed as one matched experiment ---------- */
function trustW(k){ return k==="ok"?1:k==="mid"?0.7:0.3; }
function ptpLean(o){ const r=o.valid&&o.a?ptpRef(o.a):null; return r?Math.max(0,Math.min(1,0.5+r.d)):null; }
/* Ranking. Fused runs: brain access and low toxicity only (nothing here scores Cas9 support).
   Molecule-only runs: brain access, low toxicity, and an activity term that is half the family-level
   judge and half the PTPsigma similarity rule, which is the only PTPsigma-specific signal with a
   measured held-out number (AUC 0.73 by chemical series, vs 0.70 for the judge and no transfer for
   the steering critic). If the PTPsigma reference set has not loaded, the family judge carries it alone. */
function molScore(o){ if(FZ()) return ((o.jp.bbb+(1-o.jp.tox))/2)*(o.pass?1:0.5)*trustW(auditMol(o));
  const pl=ptpLean(o), act=pl==null?o.jp.act:0.5*o.jp.act+0.5*pl;
  const m=(o.jp.bbb+act+(1-o.jp.tox))/3; return m*(o.pass?1:0.5)*trustW(auditMol(o)); }
/* Coupling: the pair is only a clean two-key experiment if the permanent knockout removes the pocket the molecule binds.
   The molecule's activity critic is trained on PTP inhibitors (catalytic-site binders); D1 = aa 1393-1648 of PTP-sigma. */
function coupling(si){ if(!si) return {c:0.6,text:"Cut site not mapped to a PTP\u03c3 residue, so the guide cannot be tied to the molecule's binding pocket."}; if(!si.coding) return {c:0.2,text:"This cut is in untranslated sequence, so it does not remove the protein the molecule acts on."};
  let c,t; if(si.aa<1393){ c=1; t="Cut at aa "+si.aa+" is upstream of the catalytic domains: the knockout removes the pocket this molecule is designed for, so the molecule-in-knockout arm is a clean control."; }
  else if(si.catalytic==="D1"){ c=0.9; t="Cut at aa "+si.aa+" lands inside catalytic domain D1: the knockout destroys the pocket, so the molecule-in-knockout arm is a clean control."; }
  else { c=0.4; t="Cut at aa "+si.aa+" is downstream of D1 (aa 1393 to 1648): a truncated protein could still carry the molecule's pocket, so the molecule-in-knockout arm is a weaker control."; }
  if(si.lastExon){ c*=0.7; t+=" Last exon: the transcript may escape nonsense-mediated decay."; } return {c,text:t}; }
function hdrText(cp,si){ if(!si||!si.coding) return 'Cut site is not in mapped coding sequence, so the molecule and the edit are not tied to the same part of PTP\u03c3.'; return 'Knock-in near aa '+si.aa+(si.catalytic?' (catalytic domain '+si.catalytic+')':'')+': the edit keeps the protein, so the molecule still acts on the edited gene. Test it as the edit-plus-drug arm against the unedited and edit-only arms.'; }
function guideScore(o){ const F=window.PTPFusion; let site=1, si=null, cp=null; if(o.hit&&F&&F.ok&&/PTPRS/.test(o.hit.label||"")){ const m=/exon (\d+)/.exec(o.hit.label); si=F.siteInfo(o.seq,m?+m[1]:0); cp=coupling(si); site=cp.c; }
  return {s:o.jp*(o.ck.usable?1:0.5)*trustW(auditDna(o))*site*(o.hit?1:0.6), si, cp}; }
var HELPERS={
 hdr:{name:"AZD7648",role:"boosts the edit",fuseOk:false,fid:0,smi:"Cc1cc2ncnn2cc1Nc1ncc2c(n1)n(C1CCOCC1)c(=O)n2C",
   why:"DNA-PK inhibitor: it suppresses end joining so the cut is more often repaired from your donor template, which is what a knock-in needs. Caution, stated because it matters: this compound caused kilobase to megabase deletions and chromosome-arm loss that short-read checks miss (Cullot et al., Nat Biotechnol 2024, doi 10.1038/s41587-024-02488-6). Use long-read sequencing or karyotyping."},
 ko:{name:"BRD7586",role:"protects the genome",fuseOk:true,fid:0.49,smi:"O=C(CCS(=O)(=O)c1ccc(Cl)cc1)Nc1nc(-c2ccncc2)cs1",
   why:"Cell-permeable SpCas9 inhibitor that enhanced SpCas9 specificity, with activity independent of the locus, the repair pathway and how the nuclease was delivered (Lim et al., Nat Cell Biol 2022, doi 10.1038/s41556-022-01005-8). Given after the cut window it closes the Cas9 window, so a knockout keeps its on-target indel and sheds off-target exposure."}};
var SMI_T=/(\[[^\]]+]|Br|Cl|%\d\d|[A-Za-z]|\d|\(|\)|\.|=|#|-|\+|\\|\/|:|~|@|\?|>|\*|\$)/g;
function helperFits(smi){ const t=smi.match(SMI_T)||[]; return t.join("")===smi&&t.length<=47; }
function FZ(){ const r=S.go&&S.go.run; return !!(r&&r.seedInfo&&r.seedInfo.fused); }
function fuseText(edit){ const h=HELPERS[edit==="hdr"?"hdr":"ko"];
  return "The guide is the edit: it decides where Cas9 cuts. The analogs are generated from "+h.name+", which "+h.role+" for that edit ("+(edit==="hdr"?"pushed toward donor-template repair":"Cas9 is closed off once the indel is made")+")."; }
function helperHtml(edit){ const h=HELPERS[edit==="hdr"?"hdr":"ko"], a=analyse(h.smi);
  return '<div class="fuse"><small>PARENT CAS9 HELPER \u00b7 '+esc(h.role)+'</small><div class="fz">'+(a?'<div class="sv">'+a.svg+'</div>':'')+'<div><b>'+esc(h.name)+'</b> <span class="smi" data-smi="'+esc(h.smi)+'">'+esc(h.smi)+'</span><p class="small">'+esc(h.why)+'</p></div></div><p class="small">Every support molecule below was generated as an analog of this compound. They exist to support the Cas9 edit; they are not a separate drug. What the models here can and cannot say: the critics score blood-brain-barrier access and low toxicity, and nothing in this studio scores Cas9 boosting or protection. No analog has been tested for editing activity. The anchoring has a hard ceiling I measured: encoding and decoding '+esc(h.name)+' unchanged through this model returns a molecule only '+h.fid.toFixed(2)+' Tanimoto-similar to it, so no analog here can be closer to the parent than roughly that. Treat each as a loosely related hypothesis to assay, with '+esc(h.name)+' itself as the positive control.</p></div>'; }
function editSupport(edit){
  const L=(n,d)=>'<li><b>'+n+'</b> '+d+'</li>';
  const ko='<p class="small">This is a knockout, which depends on error-prone end joining (NHEJ). That sets which helper molecules make sense:</p><ul class="es">'+
   L("Avoid DNA-PK inhibitors (for example AZD7648).","They suppress NHEJ to favor precise repair, which works against a knockout. The same drug also caused kilobase to megabase deletions and chromosome-arm loss in Cullot et al., Nat Biotechnol 2024 (doi 10.1038/s41587-024-02488-6).")+
   L("Optional: BRD0539, a reversible SpCas9 inhibitor.","Cell-permeable, apparent EC50 about 11 \u00b5M in an eGFP-disruption assay; use it to end the Cas9 window and limit off-target exposure (Maji et al., Cell 2019, doi 10.1016/j.cell.2019.04.009). It acts on SpCas9, which is what NGG guides need.")+'</ul>';
  const hdr='<p class="small">This reads as a precise edit (knock-in or correction), which uses homology-directed repair (HDR). Helpers with published evidence:</p><ul class="es">'+
   L("RS-1, a RAD51 stimulator.","Raised knock-in 2 to 5 fold at different loci (Song et al., Nat Commun 2016, doi 10.1038/ncomms10548).")+
   L("AZD7648, a DNA-PK inhibitor.","Raised HDR up to 50 fold (Nat Biotechnol, doi 10.1038/s41587-023-01888-4), but it also caused kilobase to megabase deletions, chromosome-arm loss and translocations that short-read checks miss (Cullot et al., Nat Biotechnol 2024, doi 10.1038/s41587-024-02488-6). Use long-read sequencing or karyotyping if you test it.")+'</ul>';
  return '<details class="how es-box"'+(edit==="hdr"?' open':'')+'><summary>Edit support: small molecules that act on the Cas9 edit itself</summary>'+(edit==="hdr"?hdr:ko)+'<p class="small">These come from the literature, not from the generative models here, and the critics did not score them. They are matched to the edit type I read from your request ('+(edit==="hdr"?"precise edit":"knockout")+'). Say "knock-in" or "correct" if you want the HDR set.</p></details>'; }

function buildPairs(mols,dnas,K){
  if(mols.length&&mols.every(o=>o.pid!=null)&&dnas.length&&dnas.every(o=>o.pid!=null)){ const dm=new Map(dnas.map(o=>[o.pid,o])), all=[]; mols.forEach(o=>{ const d=dm.get(o.pid); if(!o.valid||!d) return; const mm={o,s:molScore(o)}, gs=guideScore(d), g={o:d,s:gs.s,si:gs.si,cp:gs.cp}; all.push({m:mm,g,score:Math.sqrt(mm.s*g.s),joint:true}); }); all.sort((a,b)=>b.score-a.score);
    const out=[], um=new Set(), ug=new Set(); for(const p of all){ if(um.has(p.m.o.a.canon)||ug.has(p.g.o.seq)) continue; um.add(p.m.o.a.canon); ug.add(p.g.o.seq); out.push(p); if(out.length>=K) break; } return out; }
  const ms=mols.filter(o=>o.valid).map(o=>({o,s:molScore(o)})).sort((a,b)=>b.s-a.s).slice(0,8);
  const seen=new Set(), gs=dnas.filter(o=>{ if(seen.has(o.seq)) return false; seen.add(o.seq); return true; }).map(o=>{ const g=guideScore(o); return {o,s:g.s,si:g.si,cp:g.cp}; }).sort((a,b)=>b.s-a.s).slice(0,8);
  const all=[]; ms.forEach(m=>gs.forEach(g=>all.push({m,g,score:Math.sqrt(m.s*g.s)}))); all.sort((a,b)=>b.score-a.score);
  const out=[], um=new Set(), ug=new Set(); for(const p of all){ if(um.has(p.m.o.a.canon)||ug.has(p.g.o.seq)) continue; um.add(p.m.o.a.canon); ug.add(p.g.o.seq); out.push(p); if(out.length>=K) break; }
  return out;
}
function supportCard(m){ const o=m.o;
  return '<div class="sup"><div class="sv">'+o.a.svg+'</div><div class="supb"><div class="smi" data-smi="'+esc(o.a.canon)+'">'+esc(o.a.canon)+'</div><div>'+(o.pass?'<span class="tag ok">judge passes</span>':'<span class="tag no">judge fails \u22651</span>')+auditTag(auditMol(o))+'</div><div class="dms">'+dual("brain",o.cp.bbb,o.jp.bbb,true)+dual("low tox",o.cp.tox,o.jp.tox,false)+'</div></div></div>'; }
function fusedHtml(pairs,edit){
  const r=S.go.run, h=HELPERS[edit==="hdr"?"hdr":"ko"], seen=new Set();
  const sup=r.mol.filter(o=>o.valid).map(o=>({o,s:molScore(o)})).sort((a,b)=>b.s-a.s).filter(m=>{ if(seen.has(m.o.a.canon)) return false; seen.add(m.o.a.canon); return true; });
  const gs=pairs.map(p=>p.g).sort((a,b)=>b.s-a.s), per=Math.max(1,Math.min(2,Math.floor(sup.length/Math.max(1,gs.length))||1));
  const card=(g,i)=>{ const o=g.o, si=g.si, mine=[]; for(let j=0;j<per;j++){ const m=sup[(i*per+j)%Math.max(1,sup.length)]; if(m&&!mine.includes(m)) mine.push(m); }
    return '<article class="pr"><header><b>Edit '+(i+1)+'</b><span class="ring" style="--p:'+Math.round(g.s*100)+'" title="Guide score: the judge\u2019s efficiency probability, halved if it fails the PAM, GC or run checks, times audit trust and a site factor"><b>'+g.s.toFixed(2)+'</b></span></header>'+
     '<div class="k"><small>CAS9 GUIDE \u00b7 the edit'+(edit==='hdr'?' (knock-in site)':' (PTPRS knockout)')+'</small>'+seqHtml(o.seq)+'<div class="seqkey">'+o.seq.slice(4,24)+' + '+o.seq.slice(24,27)+'</div><div>'+(o.pass?'<span class="tag ok">judge: efficient + passes checks</span>':'<span class="tag no">fails judge or checks</span>')+auditTag(auditDna(o))+'</div><div class="dms">'+dual("efficiency",o.cp,o.jp,true)+'</div><p class="small" style="margin-top:6px">'+(si?esc(si.text)+'.':(o.hit?'Exact PTPRS site.':'Not mapped to PTPRS.'))+'</p></div>'+
     '<div class="k supk"><small>SUPPORT \u00b7 '+esc(h.role)+' \u00b7 generated analogs of '+esc(h.name)+'</small>'+mine.map(supportCard).join("")+'</div>'+
     '<div class="couple"><i class="cdot ok"></i><span><b>How the support fits.</b> '+esc(fuseText(edit))+'</span></div>'+
     '<details class="armsd"><summary>Run it as 4 arms</summary><ol class="arms"><li><b>Vehicle + non-targeting guide</b> baseline</li><li><b>Guide alone</b> the knockout on its own</li><li><b>Guide + support analog</b> does the analog change the editing outcome or off-target edits?</li><li><b>Support analog alone</b> control for effects of the molecule without any cut; '+esc(h.name)+' itself is the positive control</li></ol></details></article>'; };
  return '<section class="twokey"><h3>Cas9 edits with support molecules</h3><p class="small"><b>The Cas9 guide is the therapy; the small molecules support it.</b> Each edit below is a guide that knocks out PTPRS, shown with generated analogs of '+esc(h.name)+' that act on that Cas9 edit. Edits are ranked by the guide score only. The models cannot score what a support molecule does to editing, so the analogs are listed as hypotheses to assay, not ranked as better or worse edits.</p>'+helperHtml(edit)+'<div class="pairs">'+gs.map(card).join("")+'</div>'+
   '<details class="how"><summary>How edits are ranked</summary><p class="small">Edit score = the judge\u2019s efficiency probability for the guide, halved if it fails the PAM, GC or run checks, times an audit-trust weight (trusted 1, disputed 0.7, likely exploited 0.3), times a site factor (1.0 upstream of the catalytic domains, 0.9 inside D1, 0.4 downstream of D1, 0.7 times that in the last exon, 0.2 outside coding sequence) and 0.6 if it is not an exact PTPRS site. Support analogs are shown by molecule score (brain access and low toxicity from the judge, halved if it fails, times audit trust) and are not part of the edit score. This is a ranking rule I defined for choosing what to test first, not a validated predictor.</p></details></section>'; }
function pairsHtml(pairs,edit){
  if(!pairs.length) return "";
  if(FZ()) return fusedHtml(pairs,edit);
  const card=(p,i)=>{ const o=p.m.o, g=p.g.o, si=p.g.si;
    return '<article class="pr"><header><b>Pair '+(i+1)+'</b><span class="ring" style="--p:'+Math.round(p.score*100)+'" title="Pair score: geometric mean of the molecule score and the guide score"><b>'+p.score.toFixed(2)+'</b></span></header>'+
     '<div class="pr2"><div class="k"><small>'+(FZ()?'KEY 1 · CAS9 HELPER ANALOG':'KEY 1 · reversible molecule')+'</small><div class="sv">'+o.a.svg+'</div><div class="smi" data-smi="'+esc(o.a.canon)+'">'+esc(o.a.canon)+'</div><div>'+(o.pass?'<span class="tag ok">judge passes</span>':'<span class="tag no">judge fails ≥1</span>')+auditTag(auditMol(o))+'</div><div class="dms">'+dual("brain",o.cp.bbb,o.jp.bbb,true)+(FZ()?"":dual("family activity",o.cp.act,o.jp.act,true))+dual("low tox",o.cp.tox,o.jp.tox,false)+'</div></div>'+
     '<div class="k"><small>'+(edit==='hdr'?'KEY 2 · permanent guide (PTPRS knock-in site)':'KEY 2 · permanent guide (PTPRS knockout)')+'</small>'+seqHtml(g.seq)+'<div class="seqkey">'+g.seq.slice(4,24)+' + '+g.seq.slice(24,27)+'</div><div>'+(g.pass?'<span class="tag ok">judge: efficient + passes checks</span>':'<span class="tag no">fails judge or checks</span>')+auditTag(auditDna(g))+'</div><div class="dms">'+dual("efficiency",g.cp,g.jp,true)+'</div>'+
     '<p class="small" style="margin-top:6px">'+(si?esc(si.text)+'.':(g.hit?'Exact PTPRS site.':'Not mapped to PTPRS.'))+'</p></div></div>'+
     '<div class="couple"><i class="cdot'+(p.g.cp&&p.g.cp.c>=0.8?' ok':'')+'"></i><span><b>Why these two belong together.</b> '+(FZ()?esc(fuseText(edit))+' ':'')+esc(p.g.cp?(edit==='hdr'?hdrText(p.g.cp,p.g.si):p.g.cp.text):'The guide is not mapped to PTP\u03c3, so the pair has no stated mechanism.')+'</span></div>'+
     '<details class="armsd"><summary>Run it as 4 arms</summary><ol class="arms"><li><b>Vehicle + non-targeting guide</b> baseline</li><li><b>Molecule alone</b> does it do what you want?</li><li><b>Guide alone</b> the genetic answer for PTPσ loss</li><li><b>Molecule in knockout cells</b> if it still acts here, the effect is off-target</li></ol></details></article>'; };
  return '<section class="twokey"><h3>Two-key pairs</h3><p class="small">'+(pairs[0].joint?'<b>Born together.</b> Each pair is one trajectory of the joint sampler: its molecule and guide were denoised side by side in one loop, and pairs were resampled as units, so the shown guide was never matched to the molecule afterwards. ':'')+''+(FZ()?'<b>Fused design.</b> One construct per row: a Cas9 guide plus a generated analog of the helper that acts on that guide\u2019s edit. The pair score still ranks the guide by where it cuts in PTPRS; it does not score the analog\u2019s effect on editing, because no model here can.':'One co-design, not two lists: each guide is judged by where it cuts relative to the molecule&rsquo;s binding pocket. If the molecule works through PTP&sigma;, its effect should match the knockout and vanish in knockout cells; a molecule that still acts there is off-target.')+'</p>'+(FZ()?helperHtml(edit||'ko'):'')+'<div class="pairs">'+pairs.map(card).join("")+'</div>'+
   (FZ()?'':editSupport(edit||"ko"))+'<details class="how"><summary>How pairs are ranked</summary><p class="small">Pair score = square root of (molecule score &times; guide score). Molecule score = mean of the judge&rsquo;s brain, activity and low-toxicity probabilities, halved if the judge fails it, times an audit-trust weight (trusted 1, disputed 0.7, likely exploited 0.3). Guide score = the judge&rsquo;s efficiency probability, halved if it fails the PAM, GC or run checks, times the same trust weight, times a coupling factor for how the cut relates to the molecule&rsquo;s pocket (1.0 upstream of the catalytic domains, 0.9 inside D1, 0.4 downstream of D1, 0.7 times that in the last exon, 0.2 outside coding sequence) and 0.6 if it is not an exact PTPRS site. This is a ranking rule I defined for choosing which pairs to test first. It is not a validated predictor of therapeutic benefit.</p></details></section>';
}

/* ---------- bench pack: controls a wet lab would run alongside these designs ---------- */
function lcg(seed){ let x=seed>>>0||1; return ()=>((x=(1103515245*x+12345)>>>0)/4294967296); }
function hashStr(t){ let h=2166136261; for(let i=0;i<t.length;i++){ h^=t.charCodeAt(i); h=Math.imul(h,16777619); } return h>>>0; }
/* Non-targeting guide control: shuffle the 20-nt protospacer of the best on-target guide, keep an NGG PAM,
   and reject any shuffle whose spacer appears among the NGG sites of the locus loaded here. */
function ntControl(seq){
  if(!seq||seq.length<27) return null;
  const sp=seq.slice(4,24).split(""), pam=seq.slice(24,27), rnd=lcg(hashStr(seq));
  const lib=(S.lib&&S.lib.wins)?S.lib.wins.map(w=>w.slice(4,24)):[];
  for(let t=0;t<200;t++){
    const a=sp.slice();
    for(let i=a.length-1;i>0;i--){ const j=Math.floor(rnd()*(i+1)); const u=a[i]; a[i]=a[j]; a[j]=u; }
    const cand=a.join(""); if(cand===seq.slice(4,24)) continue;
    const gc=(cand.match(/[GC]/g)||[]).length/cand.length;
    if(gc<0.4||gc>0.7||/TTTT/.test(cand)) continue;
    if(lib.indexOf(cand)>=0) continue;
    return {spacer:cand,pam,gc,tries:t+1,checked:lib.length};
  }
  return null;
}
function benchPack(r){
  const bits=[]; const gd=(r.make!=="mol"&&r.dna)?r.dna.slice().sort((a,b)=>(+!!b.hit-+!!a.hit)||(b.cp-a.cp)):[];
  const top=gd.find(o=>o.hit)||gd[0];
  if(top){
    const nt=ntControl(top.seq);
    bits.push('<div class="bx"><b>Guide arm</b><ul class="small">'+
      '<li><b>On-target:</b> <code>'+esc(top.seq.slice(4,24))+'</code> + <code>'+esc(top.seq.slice(24,27))+'</code> (spacer + PAM)'+(top.hit?', exact site in '+esc(top.hit.label):'')+'. This is a design, not a validated guide: no editing data exists for it.</li>'+
      (nt?'<li><b>Non-targeting control:</b> <code>'+esc(nt.spacer)+'</code> + <code>'+esc(nt.pam)+'</code>. The on-target spacer shuffled (GC '+Math.round(nt.gc*100)+'%, no TTTT run), checked against the '+nt.checked+' NGG sites in the locus loaded here and found absent. That check covers this locus only, so run it through a genome-wide specificity tool before ordering.</li>':'')+
      '<li><b>Untreated / Cas9-only arms:</b> cells with no guide and cells with Cas9 plus the non-targeting control separate the cut from delivery and from Cas9 itself.</li>'+
      '<li><b>Readout:</b> indel rate at the cut site (amplicon sequencing) and loss of PTP&sigma; protein, since the whole design rests on removing the receptor.</li></ul></div>');
  }
  const fused=!!(r.seedInfo&&r.seedInfo.fused);
  if(r.make!=="dna"&&!fused&&S.pref&&S.pref.meta){
    const P=S.pref.meta, ai=P.y.indexOf(1), ii=P.y.indexOf(0);
    if(ai>=0&&ii>=0) bits.push('<div class="bx"><b>Molecule arm</b><ul class="small">'+
      '<li><b>Positive control:</b> <span class="smi" data-smi="'+esc(P.smiles[ai])+'">'+esc(P.smiles[ai])+'</span> &mdash; a ChEMBL molecule recorded active against PTP&sigma; ('+esc(P.source)+').</li>'+
      '<li><b>Negative control:</b> <span class="smi" data-smi="'+esc(P.smiles[ii])+'">'+esc(P.smiles[ii])+'</span> &mdash; recorded inactive in the same set.</li>'+
      '<li><b>Vehicle arm:</b> solvent only, at the same final concentration.</li>'+
      '<li><b>Readout:</b> PTP&sigma; phosphatase assay for potency; the generated molecules are steered by a PTP-family model that does not predict PTP&sigma; potency, so treat every one as unranked on target activity until assayed.</li></ul></div>');
  }
  if(fused){ const h=HELPERS[r.edit==="hdr"?"hdr":"ko"];
    bits.push('<div class="bx"><b>Support-molecule arm</b><ul class="small"><li><b>Positive control:</b> '+esc(h.name)+' itself (<span class="smi" data-smi="'+esc(h.smi)+'">'+esc(h.smi)+'</span>), the published compound the analogs were generated from.</li><li><b>Comparison:</b> the same guide with no molecule. Nothing in this studio scores what a support molecule does to editing, so that arm is the only thing that can show an effect.</li></ul></div>'); }
  if(!bits.length) return "";
  return '<section class="bench"><h3>Bench pack</h3><p class="small">Controls to run beside these designs, and what each one rules out. Nothing here is lab-validated; these are the arms that would make a result interpretable.</p>'+bits.join("")+'<p class="small"><button type="button" class="linkbtn" id="dl-bench">Download bench CSV</button> &middot; designs, scores and controls in one file.</p></section>';
}
function benchCsv(){
  const r=S.go&&S.go.run; if(!r) return;
  const rows=[["#","PTPsigma Studio bench pack. In-silico predictions from small public-data models; nothing lab-validated."],
    ["#","activity model is PTP-family-level: leak-free PTPsigma AUC judge 0.70, steering critic 0.27 (no transfer); PTPsigma similarity rule 0.73 held out by chemical series"],
    ["#","run",new Date().toISOString(),"request",r.use||""],[]];
  if(r.make!=="mol"&&r.dna&&r.dna.length){
    rows.push(["guides"],["role","spacer_20nt","pam","window_30nt","site","strand","critic_p","judge_p","gc","pam_ok"]);
    const gd=r.dna.slice().sort((a,b)=>(+!!b.hit-+!!a.hit)||(b.cp-a.cp));
    gd.forEach(o=>rows.push(["design",o.seq.slice(4,24),o.seq.slice(24,27),o.seq,o.hit?o.hit.label:"",o.hit?(o.hit.strand>0?"+":"-"):"",fmt(o.cp,3),fmt(o.jp,3),fmt(o.ck.gc,2),o.ck.pam]));
    const top=gd.find(o=>o.hit)||gd[0], nt=top?ntControl(top.seq):null;
    if(nt) rows.push(["non_targeting_control",nt.spacer,nt.pam,"","shuffled from the top spacer; absent from the "+nt.checked+" NGG sites in this locus","","","",fmt(nt.gc,2),true]);
    rows.push([]);
  }
  if(r.make!=="dna"&&r.mol){
    rows.push(["molecules (drug-like set, ranked as shown in the studio)"],["role","smiles","valid","judge_p_brain","judge_p_ptp_family_active","judge_p_toxic","ptpsigma_ref_closest_active","ptpsigma_ref_closest_inactive","mw","clogp","tpsa","nearest_known_tanimoto"]);
    const vv=r.mol.filter(o=>drugLike(o,r)), lz2=leanZ(vv);
    vv.slice().sort((a,b)=>molRank(b,r.w,lz2)-molRank(a,r.w,lz2)).forEach(o=>{ const pr=ptpRef(o.a);
      rows.push(["design",o.a.canon,true,fmt(o.jp.bbb,3),fmt(o.jp.act,3),fmt(o.jp.tox,3),pr?fmt(pr.act,3):"",pr?fmt(pr.inact,3):"",fmt(o.a.mw,1),fmt(o.a.logp,2),fmt(o.a.tpsa,1),fmt(o.nn.t,3)]); });
    const fz=!!(r.seedInfo&&r.seedInfo.fused);
    if(!fz&&S.pref&&S.pref.meta){ const P=S.pref.meta, ai=P.y.indexOf(1), ii=P.y.indexOf(0);
      if(ai>=0) rows.push(["positive_control_known_PTPsigma_active",P.smiles[ai]]);
      if(ii>=0) rows.push(["negative_control_known_PTPsigma_inactive",P.smiles[ii]]); }
    if(fz){ const h=HELPERS[r.edit==="hdr"?"hdr":"ko"]; rows.push(["positive_control_parent_helper_"+h.name,h.smi]); }
  }
  download("ptpsigma_bench_pack.csv",rows);
}
document.addEventListener("click",e=>{ const b=e.target.closest&&e.target.closest("#dl-bench"); if(b){ e.preventDefault(); benchCsv(); } });

function drugLike(o,r){ return o.valid&&o.a.ro5<=1&&o.a.mw<=600&&o.a.logp<=6&&o.a.mw>=120&&sane(o.a)&&!(r&&r.seedInfo&&o.simSeed>=0.99); }
/* PTPsigma similarity lean, standardised across the molecules of this run so it can sit beside the judge z-scores */
function leanZ(list){ const m=new Map(), v=[]; list.forEach(o=>{ const l=ptpLean(o); if(l!=null){ m.set(o,l); v.push(l); } });
  if(v.length<3) return new Map(); const mu=v.reduce((a,b)=>a+b,0)/v.length, sd=Math.sqrt(v.reduce((a,b)=>a+(b-mu)*(b-mu),0)/v.length)||1;
  const z=new Map(); m.forEach((l,o)=>z.set(o,(l-mu)/sd)); return z; }
function molRank(o,w,z){ const lz=z.get(o); const act=lz==null?o.jz.act:0.5*o.jz.act+0.5*lz; return o.jz.bbb*w[0]+act*w[1]-o.jz.tox*w[2]; }
function renderShortlist(){
  const r=S.go.run, K=6; let html='<h3 class="h3s">Shortlist'+(r.use?' for: <i>'+esc(r.use.length>150?r.use.slice(0,150)+"…":r.use)+'</i>':'')+'</h3>';
  html+='<p class="small runline">Run: '+(r.make!=="dna"?'\u03b3 '+r.gm+' \u00b7 '+r.stp+' denoising steps \u00b7 trust gate \u03c4 '+r.tau+' \u00b7 ':'')+'chosen from your request'+(r.molU&&r.molU.length?' \u00b7 unguided baseline included':'')+'.</p>';
  if(r.molU&&r.molU.length){ const val=r.molU.filter(o=>o.valid), pas=val.filter(o=>o.pass), gv=r.mol.filter(o=>o.valid), gp=gv.filter(o=>o.pass); const pc=(x,n)=>n?Math.round(100*x/n)+"%":"n/a";
    html+='<div class="cmpbox"><b>Does the guidance help?</b><div class="cmprow"><span>Guided (\u03b3 '+r.gm+')</span><i style="--w:'+(gv.length?100*gp.length/gv.length:0)+'%"></i><b>'+pc(gp.length,gv.length)+'</b><small>'+gp.length+' of '+gv.length+' valid pass the judge</small></div><div class="cmprow"><span>Unguided (\u03b3 0)</span><i style="--w:'+(val.length?100*pas.length/val.length:0)+'%"></i><b>'+pc(pas.length,val.length)+'</b><small>'+pas.length+' of '+val.length+' valid pass the judge</small></div></div>'; }
  if(r.tr&&r.tr.length) html+='<details class="how"><summary>Replay: how candidate 1 was denoised</summary><div class="trace">'+r.tr.join("")+'</div></details>';
  const parts=[]; let guideHtml="";
  if(r.make!=="dna"){ const v0=r.mol.filter(o=>o.valid); const v=v0.filter(o=>drugLike(o,r)); const dropped=v0.length-v.length; const pass=v.filter(o=>o.pass); const lz=leanZ(v); const ranked=v.slice().sort((a,b)=>molRank(b,r.w,lz)-molRank(a,r.w,lz)).slice(0,K);
    parts.push('<div><h3>Small molecules</h3><details class="how"><summary>'+v0.length+' of '+r.mol.length+' decoded to valid molecules, '+pass.length+' of '+v.length+' pass the held-out judge</summary><p class="small" style="margin-bottom:8px">'+v0.length+' of '+r.mol.length+' decoded to a valid molecule'+(dropped?'; '+dropped+' removed by a basic drug-likeness filter (MW 120 to 600, cLogP &le; 6, at most one rule-of-five violation, at least one ring and one polar atom, no unbranched chain of 8 or more carbons), because a steered generator can find structures the judge likes but no chemist would make':'')+'. '+pass.length+' of the rest pass the held-out judge on all three objectives. Generated '+r.mol.length+' (fewer than half decode, so the run draws twice the number you asked for). Showing the top '+ranked.length+'. Ranking uses the held-out judge for brain access and low toxicity, plus an activity term that is half the family-level judge and half the PTP\u03c3 similarity rule (the only PTP\u03c3-specific signal here with a measured held-out number, AUC 0.73 by chemical series); the steering critic is not used to rank, because it shows no transfer to PTP\u03c3.</p></details>'+funnel([["generated",r.mol.length],["valid molecule",v0.length],["drug-like",v.length],["judge passes all three",pass.length],["audit: trusted",v.filter(o=>auditMol(o)==="ok").length]])+'<p class="small legend"><i class="lg j"></i>held-out judge <i class="lg ct"></i>steering critic <i class="lg gp"></i>gap (red = likely exploited)</p><div class="cards">'+(ranked.length?ranked.map(o=>molCard(o,0,false)).join(""):'<p class="small">No valid molecules this run. Try a different seed or a gentler push.</p>')+'</div></div>'); }
  if(r.make!=="mol"){ const g=r.dna; const on=g.filter(o=>o.hit), onp=g.filter(o=>o.onpass), pass=g.filter(o=>o.pass);
    const ranked0=g.slice().sort((a,b)=>(+!!b.hit-+!!a.hit)||(b.cp-a.cp)).filter((o,i,arr)=>arr.findIndex(x=>x.seq===o.seq)===i); const ranked=r.lib?ranked0.slice(0,K):diversePick(ranked0,K);
    const head=r.lib?(on.length+' of '+g.length+' are exact cut sites in '+r.lib.label+'; '+onp.length+' of those also pass the judge and the checks ('+new Set(on.map(o=>o.seq)).size+' distinct sites).'):(pass.length+' of '+g.length+' pass the judge and the checks (no locus was set).');
    if(window.PTPReport){ const stx=o=>{ const F=window.PTPFusion; if(!F||!F.ok||!o.hit||!/PTPRS/.test(o.hit.label||"")) return ""; const m=/exon (\d+)/.exec(o.hit.label), si=F.siteInfo(o.seq,m?+m[1]:0); return si?((si.coding&&si.aa)?("aa "+si.aa+", "+si.domain):(si.region||"")):""; }; guideHtml=PTPReport.guide(r,ranked,{audit:auditDna,site:stx}); }
    else     parts.push('<div><h3>Gene-editing guides</h3><p class="small" style="margin-bottom:8px">'+head+' Showing the top '+ranked.length+' distinct, ranked by the steering classifier (the held-out judge only audits, it never ranks).</p><div class="dna">'+ranked.map(o=>dnaRow(o,"",false)).join("")+'</div></div>'); }
  const gdna=r.make!=="mol"?r.dna:[], gmol=r.make!=="dna"?r.mol.filter(o=>o.valid):[]; const gaps=[...gdna.map(o=>Math.abs(o.cp-o.jp)),...gmol.flatMap(o=>[Math.abs(o.cp.bbb-o.jp.bbb),Math.abs(o.cp.act-o.jp.act),Math.abs(o.cp.tox-o.jp.tox)])]; const gapm=gaps.length?gaps.reduce((s,v)=>s+v,0)/gaps.length:NaN; const nflag=gmol.filter(o=>auditMol(o)==="hack").length+gdna.filter(o=>auditDna(o)==="hack").length; const nreq=r.n*(r.make==="both"?2:1), ngen=(r.make!=="dna"?r.mol.length:0)+gdna.length, passN=gmol.filter(o=>o.pass).length+gdna.filter(o=>o.pass).length, onT=gdna.filter(o=>o.hit).length;
  if(r.seedInfo&&r.seedInfo.fused) html+='<p class="small">Fused design: the molecule generator was seeded from the Cas9 helper <span class="smi" data-smi="'+esc(r.seedInfo.smiles)+'">'+esc(r.seedInfo.smiles)+'</span> (BRD7586), noised to '+Math.round(r.seedInfo.strength*100)+'% of the schedule and denoised with critic guidance for brain access and low toxicity only. Round-trip similarity of the parent is '+fmt(r.seedInfo.fid||0)+', which caps how close any analog can be.</p>'; else if(r.seedInfo) html+='<p class="small">Analog design from your seed <span class="smi" data-smi="'+esc(r.seedInfo.smiles)+'">'+esc(r.seedInfo.smiles)+'</span>: the seed was encoded into the model\'s latent space, noised to '+Math.round(r.seedInfo.strength*100)+'% of the schedule, then denoised with the same critic guidance and decoded. Lower distance keeps more of the seed.</p>'+(r.seedInfo.exact?'<p class="small">Round-trip check: the model encodes and decodes your seed back to the same molecule, so analogs are anchored to it.</p>':'<p class="small"><b>Round-trip check failed:</b> the model decodes your seed as '+(r.seedInfo.recon?'<span class="smi" data-smi="'+esc(r.seedInfo.recon)+'">'+esc(r.seedInfo.recon)+'</span> (similarity '+fmt(r.seedInfo.fid||0)+')':'nothing valid')+'. It is outside what this small model represents well, so treat the results as loosely inspired by it, not as close analogs.</p>');
  if(r.photo) html+='<p class="small">'+(r.photo.thumb?'<img class="thumb" alt="" src="'+r.photo.thumb+'"> ':'')+'Used as context: <b>'+esc(r.photo.name)+'</b>. '+esc(r.photo.foundText||'')+'</p>';
  { const nvalid=gmol.length+gdna.length, den=(x,d)=>'<b>'+x+'<i>/'+d+'</i></b>', M=(l,v,c,t)=>'<div'+(t?' title="'+t+'"':'')+'><span>'+l+'</span>'+v+'<small>'+c+'</small></div>';
  html+='<div class="metrics">'+M(r.make==="dna"?"Generated":"Requested",'<b>'+(r.make==="dna"?gdna.length:nreq)+'</b>',r.make==="both"?r.n+" molecules + guides drawn, top 6 guides shown":(r.make==="mol"?r.n+" molecules":"top 6 shown, ranked by the classifier"))+
   M("Valid",den(nvalid,ngen),(r.make!=="dna"?gmol.length+" of "+r.mol.length+" molecule draws decode (the run draws extra)":"")+(r.make==="both"?"; ":"")+(r.make!=="mol"?gdna.length+" guides":""),"Valid candidates out of all draws")+
   (r.make!=="mol"&&r.lib?M("On target",den(onT,gdna.length),"exact cut sites in "+esc(r.lib.label)):"")+
   M("Judge pass",den(passN,nvalid),"pass the held-out judge on every objective","Held-out judge")+
   M("Audit flags",'<b class="'+(nflag?'warn':'')+'">'+nflag+'</b>',"critic confident, judge not (likely exploited)")+
   M("Critic gap",'<b>'+fmt(gapm)+'</b>',"mean |critic \u2212 judge|, lower is better","Mean absolute gap between the steering critic and the held-out judge")+'</div>'; }
  const stg=r.stages.map(s=>s.job), pm=stg.find(j=>j.cmd==="genMol"||j.cmd==="genAnalog"), pd=stg.find(j=>j.cmd==="genDna"); const pj=stg.find(j=>j.cmd==="genPair");
  html+='<details class="how"><summary>How these were made</summary><p class="small"> Each candidate was denoised from pure noise by a trained diffusion model (cosine schedule, T = 200, DDIM sampling), with the gradient of the critic ensemble added at every step. '+(pj?'<b>Joint pair sampler:</b> each of '+pj.n+' pair particles carries one state, a 64-d molecule latent plus a 120-d guide one-hot, advanced together in one loop of '+pj.steps+' steps (guidance &gamma; '+pj.gm+' for the molecule, '+pj.gd+' for the guide). Every few steps all pairs are resampled in proportion to a pair reward (molecule critics, guide critic and site coupling), '+(r.joint?r.joint.res:0)+' resampling event(s) this run, so a trajectory survives only if the pair is promising. The two denoisers are separate trained networks; the molecule and the guide interact through that reward, not through a learned cross-layer. ':'')+(pm?'Molecules: 64-d latent, '+pm.steps+' steps, guidance &gamma; = '+pm.gamma+', uncertainty gate '+(pm.gate?'on':'off')+'. ':'')+(pd?'Guides: 30-nt one-hot, '+pd.steps+' steps, guidance &gamma; = '+pd.gamma+(pd.lib?', pulled toward PTPRS cut sites':'')+'. ':'')+'Seed '+(pm?pm.seed:pd?pd.seed:pj.seed)+'. Not autoregressive: nothing is generated token by token.</p></details>';
  const pairs=r.make==="both"?buildPairs(r.mol,r.dna,Math.min(6,r.n)):[]; html+=pairsHtml(pairs,r.edit); html+=(pairs.length?'<details class="how alld"><summary>All candidates, ranked on their own (not co-designed)</summary>':'')+'<div class="twocol">'+parts.join("")+'</div>'+(pairs.length?'</details>':'')+'<p class="small" style="margin-top:14px">In-silico predictions; the judge is a model, not an experiment. For a known locus, ranking every site on the Scan tab is the strongest baseline for guides. See the <a href="evidence.html">Evidence page</a>.</p>'; html+=benchPack(r);
  if(guideHtml) html=guideHtml+'<details class="how rep-all"><summary>Run details: metrics, method, support molecules, export</summary>'+html+'</details>';
  $("#g-out").innerHTML=html;
  document.dispatchEvent(new CustomEvent("ptp:turn",{detail:{kind:"gen",prompt:S.go.raw||"",use:r.use||"",make:r.make,n:r.n,push:r.push,libk:r.libk,mol:r.make!=="dna"?r.mol:[],dna:r.make!=="mol"?r.dna:[],seed:r.seedInfo?{smiles:r.seedInfo.smiles,strength:r.seedInfo.strength}:null,photo:r.photo?{name:r.photo.name,thumb:r.photo.thumb,kind:r.photo.kindLabel,found:r.photo.foundText}:null,pairs:pairs.map(p=>({smiles:p.m.o.a.canon,guide:p.g.o.seq,score:+p.score.toFixed(3),site:p.g.si?p.g.si.text:""})),html}}));
}

/* ---------- Evo-Designer-style dock: modes, live reader, gear ---------- */
function liveLine(cfg){ const mk={both:"molecules + guides",mol:"molecules",dna:"guides"}[cfg.make], pu={gentle:"gentle",std:"standard",hard:"hard"}[cfg.push];
  const tg=cfg.make==="mol"?"":(cfg.lib==="ptprs"?" · target PTPRS exons":cfg.lib==="paste"?" · target your DNA ("+cfg.pasted.length+" bases)":" · no locus");
  $("#g-live").textContent="Reads as: "+mk+" · "+cfg.n+(cfg.make==="both"?" each":"")+" · "+pu+" push"+tg; }
let liveT=null; $("#g-prompt").addEventListener("input",()=>{ clearTimeout(liveT); liveT=setTimeout(()=>{ if(S.ready) doRead(); else $("#g-live").textContent=$("#g-prompt").value.trim()?"Models still loading…":"Waiting for your request."; },250); });
$("#g-lib").addEventListener("change",()=>{ if(S.go){ S.go.cfg.lib=$("#g-lib").value; } });

/* ---------- + options menu: compact list that drives the real selects ---------- */
const MI={clip:'<path d="M21 11.5l-8.6 8.6a5 5 0 01-7-7l8.6-8.6a3.3 3.3 0 014.7 4.7l-8.6 8.6a1.7 1.7 0 01-2.4-2.4l7.9-7.9"/>',target:'<circle cx="12" cy="12" r="8"/><circle cx="12" cy="12" r="3.5"/>',layers:'<path d="M12 3l9 5-9 5-9-5 9-5zM3 13l9 5 9-5"/>',hash:'<path d="M5 9h14M5 15h14M10 4L8 20M16 4l-2 16"/>',sliders:'<path d="M4 7h9M17 7h3M4 17h3M11 17h9"/><circle cx="15" cy="7" r="2"/><circle cx="9" cy="17" r="2"/>',shield:'<path d="M12 3l8 3v6c0 4.5-3.2 8-8 9-4.8-1-8-4.5-8-9V6l8-3z"/>',split:'<path d="M6 4v6a4 4 0 004 4h4a4 4 0 004-4V4M12 14v6"/>',brain:'<path d="M9 4a3 3 0 00-3 3 3 3 0 00-2 3 3 3 0 001.5 2.6A3 3 0 009 17a3 3 0 003 2V6a2 2 0 00-3-2zM15 4a3 3 0 013 3 3 3 0 012 3 3 3 0 01-1.5 2.6A3 3 0 0115 17a3 3 0 01-3 2"/>',gear:'<circle cx="12" cy="12" r="3"/><path d="M12 3v3M12 18v3M3 12h3M18 12h3M5.6 5.6l2.1 2.1M16.3 16.3l2.1 2.1M18.4 5.6l-2.1 2.1M7.7 16.3l-2.1 2.1"/>'};
const mIc=k=>'<svg viewBox="0 0 24 24" width="18" height="18" fill="none" stroke="currentColor" stroke-width="1.7" stroke-linecap="round" stroke-linejoin="round">'+MI[k]+'</svg>';
const CHK='<svg class="mm-ck" viewBox="0 0 24 24" width="16" height="16" fill="none" stroke="currentColor" stroke-width="2.2" stroke-linecap="round" stroke-linejoin="round"><path d="M5 12.5l4.5 4.5L19 7.5"/></svg>', CHV='<svg class="mm-cv" viewBox="0 0 24 24" width="14" height="14" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round"><path d="M9 6l6 6-6 6"/></svg>';
let mmOpen=null;
function setSel(id,v){ const e=$("#"+id); e.value=v; e.dispatchEvent(new Event("input",{bubbles:true})); e.dispatchEvent(new Event("change",{bubbles:true})); }
function buildMenu(){
  const p=$("#g-plan"); let m=$("#g-menu"); if(!m){ m=document.createElement("div"); m.id="g-menu"; p.prepend(m); p.classList.add("menumode"); const live=$("#g-live"); if(live) m.after(live);
    const adv=document.createElement("div"); adv.id="mm-adv"; ["g-seed","g-smi","g-str"].forEach(id=>{ const l=$("#"+id); if(l&&l.closest("label")) adv.appendChild(l.closest("label")); }); p.appendChild(adv); }
  const adv=$("#mm-adv"); const html=[]; const text=id=>{ const e=$("#"+id); return e.options[e.selectedIndex].text.replace(/ \(.*/,"").replace(/,.*/,"").replace("Molecules and guides","Both").replace(" only",""); };
  const sub=(key,icon,label,val,body)=>{ const o=mmOpen===key; html.push('<button type="button" class="mm-row'+(o?' open':'')+'" data-k="'+key+'">'+mIc(icon)+'<span>'+label+'</span>'+CHV+'</button>'+(o?'<div class="mm-sub">'+body+'</div>':'')); };
  const opts=id=>[...$("#"+id).options].map(o=>'<button type="button" class="mm-opt'+(o.value===$("#"+id).value?' on':'')+'" data-sel="'+id+'" data-v="'+esc(o.value)+'"><span>'+esc(o.text)+'</span>'+(o.value===$("#"+id).value?CHK:'')+'</button>').join("");
  html.push('<button type="button" class="mm-row" data-act="attach">'+mIc("clip")+'<span>Upload or add files</span></button><div class="mm-div"></div>');
  sub("lib","target","Target",text("g-lib"),opts("g-lib")); sub("make","layers","Make",text("g-make"),opts("g-make")); sub("n","hash","Candidates each",$("#g-n").value,opts("g-n"));
  html.push('<div class="mm-div"></div>');
  const tog=(id,on,label,icon)=>html.push('<button type="button" class="mm-row" data-tog="'+id+'">'+mIc(icon)+'<span>'+label+'</span>'+(on?CHK:'<span class="mm-ck"></span>')+'</button>');
  tog("g-gate",$("#g-gate").value==="on","Uncertainty gate","shield"); tog("g-cmp",$("#g-cmp").value==="on","Compare with unguided","split"); html.push('<button type="button" class="mm-row" data-jt="1" title="One loop over a joint molecule+guide state, pairs resampled as units. Measured: not better than the default (see Evidence).">'+mIc("split")+'<span>Joint pair sampler</span>'+(window.__ptpJoint===true?CHK:'<span class="mm-ck"></span>')+'</button>');
  html.push('<div class="mm-div"></div>');
  sub("obj","brain","Objectives","",["g-wb","g-wa","g-wt"].map(id=>'<div class="mm-grp">'+esc($("#"+id).closest("label").childNodes[0].textContent.trim())+'</div>'+opts(id)).join(""));
  sub("steer","gear","Advanced","",["g-push","g-gam","g-tau","g-steps"].map(id=>'<div class="mm-grp">'+esc($("#"+id).closest("label").childNodes[0].textContent.trim().replace("threshold ",""))+'</div>'+opts(id)).join("")+'<div class="mm-grp">Seed and analogs</div><div id="mm-advslot"></div>');
  m.innerHTML=html.join(""); const slot=$("#mm-advslot"); if(slot) slot.appendChild(adv);
}
document.addEventListener("click",e=>{ const m=e.target.closest("#g-menu"); if(!m) return; const b=e.target.closest("button"); if(!b) return; e.stopImmediatePropagation();
  if(b.dataset.act==="attach"){ $("#g-photo").click(); $("#g-plan").hidden=true; $("#g-gear").setAttribute("aria-expanded","false"); return; }
  if(b.dataset.sel){ setSel(b.dataset.sel,b.dataset.v); buildMenu(); return; }
  if(b.dataset.jt){ window.__ptpJoint=!(window.__ptpJoint===true); buildMenu(); return; }
  if(b.dataset.tog){ const id=b.dataset.tog, on=$("#"+id).value==="on"; setSel(id,on?"off":"on"); buildMenu(); return; }
  if(b.dataset.k){ mmOpen=mmOpen===b.dataset.k?null:b.dataset.k; buildMenu(); } });
$("#g-gear").addEventListener("click",e=>{ e.stopPropagation(); const p=$("#g-plan"); p.hidden=!p.hidden; if(!p.hidden){ buildMenu(); const hh=(document.querySelector(".top,header")||{getBoundingClientRect:()=>({bottom:64})}).getBoundingClientRect().bottom, dk=(()=>{ let e=$("#g-prompt"); while(e&&e!==document.body){ const c=getComputedStyle(e); if(parseFloat(c.borderTopWidth)>0&&parseFloat(c.borderTopLeftRadius)>8) return e.getBoundingClientRect(); e=e.parentElement; } return $("#g-prompt").closest(".dock").getBoundingClientRect(); })(), above=dk.top-hh-16, below=innerHeight-dk.bottom-16, need=p.scrollHeight+12; const down=above<need&&below>above; p.classList.toggle("down",down); p.style.removeProperty("max-height"); p.style.removeProperty("top"); p.style.removeProperty("bottom"); { const op=p.offsetParent||document.body, or=op.getBoundingClientRect(); if(down) p.style.setProperty("top",Math.round(dk.bottom-or.top+6)+"px","important"); else { p.style.setProperty("top","auto","important"); p.style.setProperty("bottom",Math.round(or.bottom-dk.top+4)+"px","important"); } } const r=p.getBoundingClientRect(); const room=down?innerHeight-r.top-6:r.bottom-hh-4; p.style.setProperty("max-height",Math.max(140,Math.min(560,room))+"px","important"); const cue=()=>p.classList.toggle("more",p.scrollTop+p.clientHeight<p.scrollHeight-24); p.onscroll=cue; setTimeout(cue,0); } $("#g-gear").setAttribute("aria-expanded",String(!p.hidden)); });
document.addEventListener("click",e=>{ const p=$("#g-plan"); if(!p.hidden&&!p.contains(e.target)&&!e.target.closest("#g-gear")){ p.hidden=true; $("#g-gear").setAttribute("aria-expanded","false"); } });
document.addEventListener("keydown",e=>{ if(e.key==="Escape"){ const p=$("#g-plan"); if(!p.hidden){ p.hidden=true; $("#g-gear").setAttribute("aria-expanded","false"); } } });
document.querySelectorAll("#go-modes .mode").forEach(b=>b.addEventListener("click",()=>{ const m=b.dataset.m; document.querySelectorAll("#go-modes .mode").forEach(x=>x.classList.toggle("on",x===b)); $("#go-gen").hidden=m!=="gen"; $("#go-score").hidden=m!=="score"; }));
/* ---------- per-base report ---------- */
S.rep=new Map(); let _ptLib=null; function ptLib(){ return _ptLib||(_ptLib=buildLib("ptprs")); }
function onReport(m){ const cb=S.rep.get(m.id); if(cb){ S.rep.delete(m.id); cb(m.reports[0]); } }
function reqReport(seq,cb){ const id=++S.job; const lib=S.lib&&S.lib.kind==="ptprs"?S.lib:ptLib(); S.rep.set(id,cb); S.worker.postMessage({cmd:"report",id,seqs:[seq],lib:lib?lib.wins:null,libKey:lib?lib.key:null}); }
function repHtml(r){
  const NT="ACGT", s=r.seq, cw=18, x0=34, H=14, gap=5;
  const jz=E.dnaJudge(s,S.judges.dna); const jism=[]; for(let i=0;i<30;i++){ const row=[]; for(let b=0;b<4;b++) row.push(NT[b]===s[i]?jz:E.dnaJudge(s.slice(0,i)+NT[b]+s.slice(i+1),S.judges.dna)); jism.push(row); }
  const am=row=>row.indexOf(Math.max(...row)); const c0=sig(r.crit.mean), j0=sig(jz); let dis=0, mat=0; const dpos=[]; for(let i=0;i<30;i++){ const gc=sig(Math.max(...r.ism[i]))-c0, gj=sig(Math.max(...jism[i]))-j0; if(gc>=0.03||gj>=0.03){ mat++; if(am(r.ism[i])!==am(jism[i])){ dis++; dpos.push(i); } } }
  const cur=[sig(r.crit.mean),sig(jz)];
  const heat=(rows,base,y0,name)=>{ let g='<text x="0" y="'+(y0+H*2+3)+'" font-size="9" fill="currentColor" transform="rotate(-90 8 '+(y0+H*2)+')" text-anchor="middle">'+name+'</text>';
    for(let b=0;b<4;b++){ g+='<text x="'+(x0-6)+'" y="'+(y0+b*H+H-3)+'" font-size="9" text-anchor="end" fill="currentColor">'+NT[b]+'</text>';
      for(let i=0;i<30;i++){ const d=sig(rows[i][b])-base, isCur=NT[b]===s[i], al=Math.min(1,Math.abs(d)/0.3);
        const fill=isCur?"var(--cellcur)":(d>=0?"rgba(31,111,165,"+(0.08+0.85*al).toFixed(2)+")":"rgba(201,92,30,"+(0.08+0.85*al).toFixed(2)+")");
        g+='<rect x="'+(x0+i*cw)+'" y="'+(y0+b*H)+'" width="'+(cw-1)+'" height="'+(H-1)+'" rx="2" style="fill:'+fill+'"><title>'+name+': position '+(i+1)+' '+s[i]+'→'+NT[b]+' changes P by '+(isCur?"0 (current)":(d>=0?"+":"")+d.toFixed(2))+'</title></rect>'; } }
    return g; };
  let svg='<svg viewBox="0 0 '+(x0+30*cw)+' 196" role="img" aria-label="Per-base report">';
  for(let i=0;i<30;i++){ svg+='<text x="'+(x0+i*cw+cw/2-.5)+'" y="9" font-size="10" text-anchor="middle" font-family="ui-monospace,Menlo,monospace" fill="'+(i>=24&&i<27?"#1F6FA5":"#14305A")+'" font-weight="'+(i>=24&&i<27?700:500)+'">'+s[i]+'</text>'; }
  svg+=heat(r.ism,cur[0],14,"critic")+heat(jism,cur[1],14+4*H+gap+4,"judge");
  const ty=14+8*H+gap*2+14, mx=Math.max(1.6,...r.surp.pos); svg+='<text x="0" y="'+(ty+22)+'" font-size="9" fill="currentColor" transform="rotate(-90 8 '+(ty+22)+')" text-anchor="middle">surprise</text>';
  r.surp.pos.forEach((v,i)=>{ const h=Math.max(1,v/mx*40); svg+='<rect x="'+(x0+i*cw)+'" y="'+(ty+44-h)+'" width="'+(cw-1)+'" height="'+h+'" rx="2" fill="#7A8CA8"><title>prior surprise at position '+(i+1)+': '+v.toFixed(2)+'</title></rect>'; });
  for(const i of dpos) svg+='<rect x="'+(x0+i*cw)+'" y="'+(ty+47)+'" width="'+(cw-1)+'" height="3" fill="#C95C1E"/>';
  svg+='</svg>';
  const ann=(S.lib&&S.lib.map.get(s))||(ptLib()&&ptLib().map.get(s)); const sp=r.pct==null?"":" Lower surprise than "+Math.round((1-r.pct)*100)+"% of PTPRS sites.";
  return '<div class="rep"><h5>Per-base report</h5>'+svg+'<div class="rk"><span><i style="background:rgba(31,111,165,.8)"></i>mutation raises P(efficient)</span><span><i style="background:rgba(201,92,30,.8)"></i>lowers it</span><span><i class="cb" style="background:var(--cellcur)"></i>current base</span><span><i style="background:#C95C1E"></i>critic and judge pick different best bases</span></div>'+
   '<p style="margin:8px 0 0"><b>Critic P '+cur[0].toFixed(2)+' · judge P '+cur[1].toFixed(2)+'.</b> Each cell is the change in predicted efficiency if that one base were swapped (in-silico mutagenesis). At the <b>'+mat+'</b> positions where either model sees a gain of 0.03 or more, they disagree on the best base at <b>'+dis+'</b>.</p>'+
   '<p style="margin:4px 0 0">Prior surprise (denoising error under the coding-sequence prior, our analogue of Evo\'s per-base entropy): mean '+r.surp.mean.toFixed(2)+'; a random sequence is about 1.2.'+sp+'</p>'+
   '<p style="margin:4px 0 0">'+(ann?"Annotation: "+esc(ann.label)+", "+(ann.strand>0?"sense":"antisense")+" strand, PAM at positions 25 to 27, cut between positions 21 and 22 of the 30-mer.":"Annotation: not an exact NGG cut site inside a PTPRS exon.")+'</p></div>'; }
document.addEventListener("click",e=>{ const b=e.target.closest(".repbtn"); if(!b) return; const out=b.parentNode.querySelector(".rep-out"); if(out.dataset.on==="1"){ out.innerHTML=""; out.dataset.on="0"; b.textContent="Per-base report"; return; } b.textContent="Computing…"; reqReport(b.dataset.seq,r=>{ out.innerHTML=repHtml(r); out.dataset.on="1"; b.textContent="Hide per-base report"; }); });
/* ---------- Score a candidate ---------- */
function scKind(raw){ const t=raw.trim(), d=t.replace(/\s+/g,"").toUpperCase(); if(d.length>=20&&/^[ACGT]+$/.test(d)&&new Set(d).size>=3) return {kind:"dna",dna:d}; if(t&&!/\s/.test(t)) return {kind:"smiles",smi:t}; return {kind:"none"}; }
function scUpdate(){ $("#sc-status").textContent=""; const raw=$("#sc-in").value, k=scKind(raw); const n=raw.replace(/\s+/g,"").length;
  $("#sc-live").textContent=!n?"0 letters":k.kind==="dna"?(k.dna.length+" bases"+(k.dna.length===30?" · one guide context":k.dna.length>5000?" · only the first 5,000 are used":" · every NGG site is scored")):k.kind==="smiles"?n+" characters · read as a SMILES":n+" characters · paste DNA (20+ bases, A/C/G/T) or one SMILES with no spaces";
  $("#sc-go").disabled=!S.ready||k.kind==="none"; }
$("#sc-in").addEventListener("input",scUpdate);
function scInit(){ const ex=[]; const L=ptLib(); if(L){ const w=L.wins[Math.floor(L.wins.length/3)]; ex.push(["A PTPRS cut site (30-mer)",w]); } if(S.ptprs&&S.ptprs.exons[4]) ex.push(["PTPRS exon 5 stretch (DNA)",S.ptprs.exons[4].seq.slice(0,160)]); ex.push(["Melatonin (SMILES)","COc1ccc2[nH]cc(CCNC(C)=O)c2c1"]); ex.push(["Aspirin (SMILES)","CC(=O)Oc1ccccc1C(=O)O"]);
  $("#sc-chips").innerHTML=ex.map(([l,v])=>'<button type="button" data-p="'+esc(v)+'">'+esc(l)+'</button>').join(""); scUpdate(); }
$("#sc-chips").addEventListener("click",e=>{ const b=e.target.closest("button"); if(!b) return; $("#sc-in").value=b.dataset.p; scUpdate(); $("#sc-go").click(); });
$("#sc-go").addEventListener("click",()=>{ const k=scKind($("#sc-in").value); if(k.kind==="none") return; $("#sc-out").innerHTML="";
  if(k.kind==="smiles"){ const a=analyse(k.smi); if(!a){ $("#sc-status").textContent="That is not a valid SMILES string."; return; } const j=judgeMol(a), jp={bbb:sig(j.bbb),act:sig(j.act),tox:sig(j.tox)}, nn=nearest(a), pass=j.bbb>0&&j.act>0&&j.tox<0, cns=a.tpsa<90&&a.mw<450&&a.hbd<=3;
    $("#sc-status").textContent="Scored on your device."; $("#sc-out").innerHTML='<div class="card" style="max-width:420px"><div class="sv">'+a.svg+'</div><div class="smi" data-smi="'+esc(a.canon)+'">'+esc(a.canon)+'</div><div>'+(pass?'<span class="tag ok">judge: passes all three</span>':'<span class="tag no">judge: fails at least one</span>')+(cns?'<span class="tag ok">CNS-like physchem</span>':'<span class="tag">outside CNS physchem</span>')+(a.ro5>1||a.mw>600||a.mw<120||a.logp>6?'<span class="tag no">not drug-like</span>':'')+'</div>'+pair("brain",jp.bbb,null,true)+pair("family activity",jp.act,null,true)+pair("low tox",jp.tox,null,false)+'<div class="small" style="font-size:11.5px">MW '+fmt(a.mw,0)+' · cLogP '+fmt(a.logp,1)+' · TPSA '+fmt(a.tpsa,0)+' · HBD '+fmt(a.hbd,0)+' · Ro5 violations '+a.ro5+'</div><div class="small" style="font-size:11.5px">Nearest known compound: Tanimoto '+fmt(nn.t)+(nn.t>=0.99?' (known)':nn.t<0.4?' (new scaffold)':'')+'</div>'+ptpRefHtml(a)+'</div><div id="sc-crit" class="small" style="margin-top:10px">Reading it with the steering critics…</div>'; S.msc={id:++S.job,a,j,jp}; S.worker.postMessage({cmd:"scoreMol",id:S.msc.id,smiles:[a.canon]}); return; }
  let seq=k.dna.slice(0,5000), rows=[]; if(seq.length===30) rows=[{win:seq,label:"your 30-mer",strand:1,pos:0}]; else if(seq.length<30){ $("#sc-status").textContent="Need at least 30 bases for a guide context."; return; } else{ const raw=[]; E.findSites(seq,"your DNA",0,seq.length,raw); const seen=new Set(); rows=raw.filter(r=>{ const kk=r.win; if(seen.has(kk)) return false; seen.add(kk); return true; }); }
  if(!rows.length){ $("#sc-status").textContent="No NGG site with 30 bases of context found in that DNA."; return; }
  S.lib=ptLib(); S.sc={id:++S.job,rows,len:seq.length}; $("#sc-go").disabled=true; $("#sc-status").textContent="Scoring "+rows.length+" site"+(rows.length>1?"s":"")+"…"; S.worker.postMessage({cmd:"scoreDna",id:S.sc.id,seqs:rows.map(r=>r.win)}); });
function onScScores(m){ const R=S.sc.rows; $("#sc-go").disabled=false; const O=R.map((r,i)=>{ const ck=dnaChecks(r.win), jz=E.dnaJudge(r.win,S.judges.dna); return {seq:r.win,ck,cp:sig(m.scores[i][0]),csd:m.scores[i][1],jp:sig(jz),jz,pass:ck.usable&&jz>0,hit:S.lib.map.get(r.win)||null,label:r.label,strand:r.strand}; }); O.sort((a,b)=>(b.cp+b.jp)-(a.cp+a.jp));
  const top=O.slice(0,R.length===1?1:8), gap=O.reduce((s,o)=>s+Math.abs(o.cp-o.jp),0)/O.length;
  $("#sc-status").textContent="Done. Scored "+O.length+" site"+(O.length>1?"s":"")+" on your device.";
  $("#sc-out").innerHTML='<div class="metrics"><div><span>Sites scored</span><b>'+O.length+'</b><small>NGG with 30-nt context, both strands</small></div><div><span>Pass judge and checks</span><b>'+O.filter(o=>o.pass).length+'</b><small>of '+O.length+'</small></div><div><span>Best critic / judge</span><b>'+fmt(top[0].cp)+' / '+fmt(top[0].jp)+'</b><small>top-ranked site</small></div><div><span>Mean critic&ndash;judge gap</span><b>'+fmt(gap)+'</b><small>how far the two models differ</small></div></div>'+(R.length>1?'<p class="small">Top '+top.length+' by average of critic and judge. Open any row for its per-base report.</p>':'')+'<div class="dna">'+top.map((o,i)=>dnaRow(o,R.length>1?"Rank "+(i+1)+" · "+(o.strand>0?"sense":"antisense")+" strand":"",false)).join("")+'</div>'; if(O.length===1||top.length===1){ const b=$("#sc-out .repbtn"); if(b) b.click(); } turn("score",$("#sc-in").value,"#sc-out"); }

document.addEventListener("click",e=>{ const b=e.target.closest("button[data-seedsmi],button[data-scoresmi]"); if(!b) return;
  if(b.dataset.seedsmi){ $("#g-smi").value=b.dataset.seedsmi; const P=$("#g-prompt"); if(!P.value.trim()) P.value="Analogs of this molecule that are brain-penetrant and non-toxic. 12 candidates."; P.dispatchEvent(new Event("input")); doRead(); P.focus(); $("#g-live").textContent="Seed set: "+b.dataset.seedsmi.slice(0,28)+(b.dataset.seedsmi.length>28?"…":"")+". Press Generate."; }
  else { $("#sc-in").value=b.dataset.scoresmi; scUpdate(); $("#sc-go").click(); } });
function onMolScores(m){ const c=S.msc; if(!c||c.id!==m.id) return; const r=m.scores[0], box=$("#sc-crit");
  if(box){ if(r&&r.ok){ const cp={bbb:sig(r.crit.bbb.mean),act:sig(r.crit.act.mean),tox:sig(r.crit.tox.mean)}; const sdv=Math.max(r.crit.bbb.sd,r.crit.act.sd,r.crit.tox.sd);
      box.innerHTML='<div class="card" style="max-width:420px"><b style="font-size:13px">Steering critics (read from the encoded molecule)</b>'+pair("brain",cp.bbb,c.jp.bbb,true)+pair("family activity",cp.act,c.jp.act,true)+pair("low tox",cp.tox,c.jp.tox,false)+'<div class="small" style="font-size:11.5px">Largest disagreement between the five critic heads: '+fmt(sdv,2)+' logits'+(sdv>1?' (high: treat the critic numbers as unreliable)':'')+'. Bars compare the critic with the held-out judge.</div></div><p class="small" style="margin-top:8px">The critics read the molecule through the model\'s own encoder, so a molecule far from the training set is scored less reliably. Per-atom effects are not available.</p>'; }
    else box.innerHTML='<p class="small">Critic scores unavailable: '+esc((r&&r.why)||"no encoder in this build")+'. Judge scores above still apply.</p>'; }
  turn("score",$("#sc-in").value,"#sc-out"); }
/* ---------- photo: what the image reader found, and how to use it ---------- */
/* ---------- attachments (read on device; used silently as context for the model) ---------- */
S.files=[];
function fileFacts(a){ if(a._f) return a._f; const valid=[]; (a.smiles||[]).forEach(c=>{ for(const v of c.variants){ const an=analyse(v); if(an){ if(!valid.some(x=>x===an.canon)) valid.push(an.canon); break; } } }); const f={valid,dna:(a.dna&&a.dna.length>=20)?a.dna:"",ptprs:!!a.ptprs}; const bits=[]; if(valid.length) bits.push(valid.length+" molecule"+(valid.length>1?"s":"")); if(f.dna) bits.push(f.dna.length+" nt DNA"); if(f.ptprs) bits.push("PTPRS"); f.text=bits.length?("found "+bits.join(", ")):"no molecule or DNA strings found"; a._f=f; return f; }
function attachSeed(){ for(const a of S.files){ const f=fileFacts(a); if(f.valid.length) return f.valid[0]; } return ""; }
function attachDna(){ for(const a of S.files){ const f=fileFacts(a); if(f.dna.length>=40) return f.dna; } return ""; }
function syncPhoto(){ if(!S.files.length){ S.photo=null; return; } const first=S.files.find(a=>a.thumb)||S.files[0]; S.photo={name:S.files.map(a=>a.name).join(", "),kind:first.kind,kindLabel:S.files.length>1?S.files.length+" files":first.kindLabel,thumb:first.thumb||"",foundText:S.files.map(a=>a.name+": "+fileFacts(a).text).join("; ")}; }
function renderAtt(){ const att=$("#g-att"); att.querySelectorAll(".chipf").forEach(n=>n.remove()); S.files.forEach((a,i)=>{ const c=document.createElement("span"); c.className="chipf"; c.title=a.kindLabel+" · "+fileFacts(a).text; c.innerHTML=(a.thumb?'<img alt="" src="'+a.thumb+'">':'<svg viewBox="0 0 24 24" width="16" height="16" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linecap="round" stroke-linejoin="round"><path d="M14 3H7a2 2 0 0 0-2 2v14a2 2 0 0 0 2 2h10a2 2 0 0 0 2-2V8z"/><path d="M14 3v5h5"/></svg>')+'<span>'+esc(a.name.length>22?a.name.slice(0,20)+"…":a.name)+'</span><button type="button" class="att-x" data-i="'+i+'" aria-label="Remove '+esc(a.name)+'">×</button>'; att.insertBefore(c,att.firstChild?att.querySelector(".att-s"):null); }); att.hidden=!S.files.length&&!att.querySelector(".att-s"); }
$("#g-att").addEventListener("click",e=>{ const b=e.target.closest(".att-x[data-i]"); if(!b) return; S.files.splice(+b.dataset.i,1); syncPhoto(); renderAtt(); doRead(); });
document.addEventListener("ptp:photo",e=>{ if(S.files.length>=8){ $("#g-status").textContent="Up to 8 files per message."; return; } S.files.push(e.detail); syncPhoto(); renderAtt(); $("#g-status").textContent=e.detail.name+" read on this device ("+fileFacts(e.detail).text+"). It will be used as context."; doRead(); });
document.addEventListener("ptp:attach-error",e=>{ $("#g-status").textContent=e.detail; renderAtt(); });
function turn(kind,prompt,sel){ document.dispatchEvent(new CustomEvent("ptp:turn",{detail:{kind,prompt,html:$(sel).innerHTML}})); }
boot();

/* ---------- UX: Enter sends, click a SMILES in results to copy ---------- */
$("#g-prompt").addEventListener("keydown",e=>{ if(e.key==="Enter"&&!e.shiftKey&&!e.isComposing){ const b=$("#g-make-go"); if(b&&!b.disabled){ e.preventDefault(); b.click(); } } });
document.addEventListener("click",e=>{ const t=e.target.closest(".smi[data-smi]"); if(!t||!t.closest("#thread,#g-out")||!navigator.clipboard) return; navigator.clipboard.writeText(t.dataset.smi).then(()=>{ if(t.dataset.busy) return; t.dataset.busy="1"; const o=t.textContent; t.textContent="Copied"; setTimeout(()=>{ t.textContent=o; delete t.dataset.busy; },900); }).catch(()=>{ const ta=document.createElement("textarea"); ta.value=t.dataset.smi; ta.style.position="fixed"; ta.style.opacity="0"; document.body.appendChild(ta); ta.select(); try{ document.execCommand("copy"); const o=t.textContent; t.textContent="Copied"; setTimeout(()=>{ t.textContent=o; },900); }catch(_){} ta.remove(); }); });

/* follow-up composer: short placeholder and 1-2 rows once a chat has started */
(function(){ const P=$("#g-prompt"), full=P.placeholder; const fit=()=>{ if(P.value||!document.querySelector("#thread .turn")) { P.rows=P.value.split("\n").length>1?Math.min(5,P.value.split("\n").length):2; } };
 document.addEventListener("ptp:turn",()=>{ P.placeholder="Ask a follow-up, or describe something new"; P.rows=2; });
 const nc=$("#newchat"); if(nc) nc.addEventListener("click",()=>{ P.placeholder=full; P.rows=3; });
 P.addEventListener("input",fit); let lw=0; new ResizeObserver(()=>{ const w=P.clientWidth; if(w!==lw){ lw=w; fit(); } }).observe(P); window.addEventListener("resize",fit); document.addEventListener("ptp:turn",()=>setTimeout(fit,50)); })();

/* ---------- home: recent chats as cards (mirrors the sidebar list) ---------- */
(function(){ const ul=$("#chatlist"), box=$("#recents"), grid=$("#rgrid"); if(!ul||!box) return;
 function build(){ const items=[...ul.querySelectorAll("li[data-id]")].slice(0,3); grid.innerHTML=""; items.forEach(li=>{ const ci=li.querySelector(".ci"); if(!ci) return; const sm=ci.querySelector("small"); const title=ci.title||ci.childNodes[0].textContent; const b=document.createElement("button"); b.type="button"; b.className="rcard"; b.innerHTML="<b>"+esc(title)+"</b><small>"+(sm?esc(sm.textContent):"")+"</small>"; b.addEventListener("click",()=>ci.click()); grid.appendChild(b); }); box.hidden=!items.length; }
 new MutationObserver(build).observe(ul,{childList:true}); build(); })();

/* ---------- layout tidy: modes into the composer bar, notice into the sidebar ---------- */
(function(){ const m=$("#go-modes"), bar=document.querySelector("#cmp-gen .dockbar"), live=$("#g-live"); if(m&&bar){ const g=$("#mode-gen b"), s=$("#mode-score b"); if(g) g.textContent="Design"; if(s) s.textContent="Score"; m.hidden=true; }
 const n=document.querySelector(".notice"), f=document.querySelector(".sidefoot"); if(n&&f) f.appendChild(n); })();

/* ---------- chats panel open/close ---------- */
(function(){ const b=$("#sidetoggle"), b2=$("#sidetoggle2"); if(!b) return; let closed=false; try{ closed=localStorage.getItem("ptp-side")==="closed"; }catch(e){}
 function apply(){ document.body.classList.toggle("sideclosed",closed); [b,b2].filter(Boolean).forEach(x=>{ x.setAttribute("aria-expanded",String(!closed)); x.setAttribute("aria-label",closed?"Open chats panel":"Close chats panel"); }); try{ localStorage.setItem("ptp-side",closed?"closed":"open"); }catch(e){} }
 [b,b2].filter(Boolean).forEach(x=>x.addEventListener("click",()=>{ if(innerWidth<=900){ const o=document.body.classList.toggle("sideopen"); const sb=$("#sidebtn"); if(sb) sb.setAttribute("aria-expanded",String(o)); return; } closed=!closed; apply(); })); apply(); })();

(function(){ const P=document.querySelector("#g-prompt"); if(!P) return; const FS=window.CSS&&CSS.supports&&CSS.supports("field-sizing","content"); const fit=()=>{ if(FS){ P.style.height=""; return; } P.style.height="auto"; P.style.height=Math.min(P.scrollHeight,220)+"px"; }; P.addEventListener("input",fit); const d=Object.getOwnPropertyDescriptor(HTMLTextAreaElement.prototype,"value"); Object.defineProperty(P,"value",{get(){return d.get.call(P)},set(v){d.set.call(P,v); fit();}}); fit(); })();
window.__ptpTest={readPrompt:readPrompt,intentOf:intentOf,sayReply:sayReply,run:()=>S.go&&S.go.run,buildPairs:buildPairs,molScore:molScore,guideScore:guideScore};
})();

document.addEventListener("click",e=>{ const b=e.target.closest(".rep-copy"); if(!b||!navigator.clipboard) return; navigator.clipboard.writeText(b.dataset.copy).then(()=>{ const t=b.textContent; b.textContent="Copied"; setTimeout(()=>{ b.textContent=t; },1200); }).catch(()=>{}); });
