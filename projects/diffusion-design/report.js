/* PTPσ Studio: run report + pipeline progress (Dec 2026).
   Pure view layer. app.js passes it finished candidates; it never changes the model, ranking or scores. */
(function(){
"use strict";
const esc=s=>String(s).replace(/[&<>"]/g,c=>({"&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;"}[c]));
const f2=x=>(Math.round(x*100)/100).toFixed(2), pc=x=>Math.round(x*100)+"%";
let EVAL=null;
fetch("course-6600/results/guides_eval.json?v=1796100001").then(r=>r.json()).then(j=>{EVAL=j;}).catch(()=>{});

/* ---------- pipeline progress ---------- */
const STEPS=[["read","Read request"],["denoise","Denoise"],["steer","Steer"],["rank","Rank"],["audit","Audit"],["short","Shortlist"]];
function pipeHtml(active,pct,detail,t,live){
  const idx=STEPS.findIndex(s=>s[0]===active);
  return '<div class="pp-top"><div class="pp-title">'+(active==="done"?"Finished":"Designing")+'</div><div class="pp-time">'+esc(t||"")+'</div></div>'+
   '<ol class="pp-steps">'+STEPS.map((s,i)=>'<li class="'+(active==="done"||i<idx?"done":i===idx?"on":"")+'"><i></i><span>'+s[1]+'</span></li>').join("")+'</ol>'+
   '<div class="pp-bar"><i style="width:'+Math.max(2,Math.min(100,pct))+'%"></i></div>'+
   '<div class="pp-detail">'+esc(detail||"")+'</div>'+(live||"");
}
function parseStatus(txt){
  const m=/step (\d+) of (\d+)/.exec(txt), c=/(\d+) of (\d+) candidates/.exec(txt), el=/(\d+:\d{2}) elapsed/.exec(txt), left=/about (\d+:\d{2}) left/.exec(txt);
  return {step:m?[+m[1],+m[2]]:null,cand:c?[+c[1],+c[2]]:null,el:el?el[1]:"",left:left?left[1]:""};
}
let pipeTimer=null, t0=0;
function ensurePipe(){
  let p=document.getElementById("g-pipe"); if(p) return p;
  const st=document.getElementById("g-status"); if(!st) return null;
  p=document.createElement("div"); p.id="g-pipe"; p.className="pipe"; p.hidden=true; st.parentNode.insertBefore(p,st); return p;
}
function tick(){
  const p=ensurePipe(), st=document.getElementById("g-status"), bar=document.getElementById("g-bar"); if(!p||!st) return;
  const txt=st.textContent||"", w=parseFloat((bar&&bar.style.width)||"0")||0;
  if(/^Done|^Stopped/.test(txt)){ p.innerHTML=pipeHtml("done",100,txt.replace(/^Done\.\s*/,""),""); p.classList.add("fin"); stop(); return; }
  if(!txt){ return; }
  const q=parseStatus(txt); let active="denoise", detail=txt.replace(/\s+/g," ").trim();
  if(w>=96) active="audit"; else if(w>=88) active="rank"; else if(q.step||q.cand) active="denoise";
  if(q.cand){ detail="Candidate "+q.cand[0]+" of "+q.cand[1]+" denoised"+(q.left?" · about "+q.left+" left":""); }
  else if(q.step){ detail="Denoising step "+q.step[0]+" of "+q.step[1]+(q.left?" · about "+q.left+" left":""); }
  const live=liveSeq();
  p.classList.remove("fin"); p.hidden=false; p.innerHTML=pipeHtml(active,w,detail,q.el?q.el+" elapsed":"",live);
}
function liveSeq(){
  const t=document.querySelector("#g-out .ltrace .trace figure .seq, #g-out .ltrace .tb .seq, #g-out .ltrace .seq"); if(!t) return "";
  return '<div class="pp-live"><div class="pp-k">Candidate 1, resolving</div>'+t.outerHTML+'<div class="pp-k pp-k2">Brighter letters = the denoiser has committed to them. Outlined = PAM.</div></div>';
}
function start(){ if(pipeTimer) return; t0=performance.now(); pipeTimer=setInterval(tick,180); const p=ensurePipe(); if(p){ p.hidden=false; p.innerHTML=pipeHtml("read",2,"Reading your request…",""); } document.body.classList.add("has-pipe"); }
function stop(){ if(pipeTimer){ clearInterval(pipeTimer); pipeTimer=null; } }
document.addEventListener("click",e=>{ const b=e.target.closest("#g-make-go"); if(b&&!b.disabled) setTimeout(start,30); },true);
document.addEventListener("keydown",e=>{ if(e.key==="Enter"&&!e.shiftKey&&(e.metaKey||e.ctrlKey)&&e.target&&e.target.id==="g-prompt") setTimeout(start,60); });
window.PTPReportStart=start;

/* ---------- plain-language reasons for a guide ---------- */
function reasons(o,siteTxt){
  const r=[], ck=o.ck, gap=Math.abs(o.cp-o.jp);
  r.push("Steering critic puts it at "+f2(o.cp)+" and the held-out judge at "+f2(o.jp)+(gap<=0.25?", so they agree (gap "+f2(gap)+").":", a gap of "+f2(gap)+", so treat the critic score with caution."));
  r.push("Spacer GC is "+pc(ck.gc)+(ck.gc>=.4&&ck.gc<=.7?", inside the 40 to 70% design window":", outside the 40 to 70% design window")+(ck.t4?"; contains a TTTT run (terminates Pol III transcription)":"; no TTTT run")+(ck.pam?"; NGG PAM present.":"; no NGG PAM."));
  if(o.hit) r.push("Exact site in "+esc(o.hit.label)+" on the "+(o.hit.strand>0?"+":"minus")+" strand"+(siteTxt?": "+esc(siteTxt):"")+".");
  return r;
}
function bar(v,cls){ return '<span class="rb '+cls+'"><i style="width:'+Math.round(Math.max(0,Math.min(1,v))*100)+'%"></i></span>'; }
function seqChips(s){ let h=""; for(let i=0;i<s.length;i++){ const c=i<4||i>=27?"ctx ":"", p=i>=24&&i<27?"pam ":""; h+='<span class="'+c+p+s[i]+'">'+s[i]+'</span>'; } return '<span class="seq rseq">'+h+'</span>'; }

/* ---------- guide report ---------- */
function guideReport(r,ranked,H){
  const g=r.dna, n=g.length, on=g.filter(o=>o.hit), pass=g.filter(o=>o.pass), distinct=new Set(g.map(o=>o.seq)).size;
  const meanCp=g.reduce((s,o)=>s+o.cp,0)/n, meanJp=g.reduce((s,o)=>s+o.jp,0)/n;
  const hack=g.filter(o=>H.audit(o)==="hack").length;
  let h='<div class="rep"><header class="rep-h"><div><div class="rep-k">Guide report</div><h3>'+ranked.length+' guides for '+(r.lib?esc(r.lib.label):"no fixed locus")+'</h3>'+
   '<p class="rep-sub">'+(r.use?esc(r.use.length>140?r.use.slice(0,140)+"…":r.use)+' · ':"")+n+' generated with γ '+r.gm+', '+r.stp+' steps; the top '+ranked.length+' are ranked by the steering critic. The held-out judge audits and never ranks.</p></div></header>';
  h+='<div class="rep-stats">'+
   stat("Generated",n,distinct+" distinct")+
   (r.lib?stat("On target",on.length+"/"+n,"exact cut sites in "+esc(r.lib.label)):stat("No locus","—","generic efficient guides"))+
   stat("Pass judge",pass.length+"/"+n,"efficient and pass design checks")+
   stat("Mean critic / judge",f2(meanCp)+" / "+f2(meanJp),"P(efficient)")+
   stat("Audit flags",hack,"critic confident, judge not")+'</div>';
  h+='<div class="rep-t"><div class="rep-th"><span>#</span><span>Guide (20-nt spacer + PAM, 4 nt context each side)</span><span>Where</span><span>Critic</span><span>Judge</span><span></span></div>';
  ranked.forEach((o,i)=>{
    const si=H.site(o), where=o.hit?esc(o.hit.label)+(si?' <small>'+esc(si)+'</small>':""):'<small>not a PTPRS site</small>';
    const a=H.audit(o);
    h+='<details class="rep-r"><summary><span class="rk">'+(i+1)+'</span><span class="rs">'+seqChips(o.seq)+'</span><span class="rw">'+where+'</span><span class="rv">'+f2(o.cp)+bar(o.cp,"c")+'</span><span class="rv">'+f2(o.jp)+bar(o.jp,"j")+'</span><span class="ra"><b class="bd '+(a==="ok"?"ok":a==="hack"?"no":"")+'">'+(a==="ok"?"trusted":a==="hack"?"exploited?":"check")+'</b></span></summary>'+
     '<div class="rep-d"><ul>'+reasons(o,si).map(x=>'<li>'+x+'</li>').join("")+'</ul>'+
     '<div class="rep-sq"><code>'+esc(o.seq.slice(4,24))+'</code> + <code>'+esc(o.seq.slice(24,27))+'</code> <button type="button" class="linkbtn rep-copy" data-copy="'+o.seq.slice(4,24)+'">Copy spacer</button></div>'+
     '<button type="button" class="repbtn" data-seq="'+o.seq+'">Effect of every single-base change</button><div class="rep-out"></div></div></details>';
  });
  h+='</div>';
  h+=baseline(r);
  h+='<details class="rep-m"><summary>Method, limits and what would count as validation</summary><div class="rep-md"><p>A diffusion denoiser generates 30-mers (4 context, 20 spacer, 3 PAM, 3 context). A 5-head classifier ensemble trained on noised sequences adds its gradient at every step; candidates are then ranked by the critic and a diverse shortlist is taken from its top 30%. A separate logistic judge, trained on a different lab’s library and different features, scores everything and is never used for ranking.</p>'+
   '<p><b>Limit.</b> These are in-silico predictions. No cutting data exists for these guides, so “improved” here means the held-out judge passes more of them than it passes for random or unguided guides, not that they cut better in cells.</p>'+
   '<p><b>Validation that would count.</b> Order the top shortlist plus the unguided and random controls, measure indel rate at the PTPRS locus by amplicon sequencing, and compare rank correlation with the critic. See the <a href="course-6600/">course artifact</a> for the eight pre-written tests, two of which fail.</p></div></details></div>';
  return h;
}
function stat(l,v,s){ return '<div class="st"><span>'+l+'</span><b>'+v+'</b><small>'+s+'</small></div>'; }

/* ---------- baseline panel: what the guidance buys, from the pre-registered evaluation ---------- */
function baseline(r){
  if(!EVAL) return "";
  const W=[["random 30-mers, NGG forced","Random 30-mers"],["unguided (denoiser only)","Denoiser, no guidance"],["guided gamma=4","γ 4"],["guided gamma=8","γ 8"],["guided gamma=16","γ 16"],["guided gamma=8 + rank (top 10%)","γ 8 + critic rank (top 10%)"],["guided gamma=8 + diverse shortlist","γ 8 + diverse shortlist (what you see)"]];
  const rows=W.map(([k,l])=>{ const x=EVAL.rows.find(q=>q.setting===k); return x?{l,v:x.success[0],e:x.success[1],k}:null; }).filter(Boolean);
  const hi=r.gm===4?"guided gamma=4":r.gm===16?"guided gamma=16":"guided gamma=8";
  return '<div class="rep-b"><div class="rep-bh"><b>Does the guidance help?</b><span>Share of '+EVAL.N+' guides × '+EVAL.seeds.length+' seeds that the held-out judge passes and that satisfy the design checks. Fixed evaluation, not this run.</span></div>'+
   rows.map(x=>'<div class="rb-row'+(x.k===hi||/diverse/.test(x.k)?" me":"")+'"><span>'+x.l+'</span><span class="rb-t"><i style="width:'+Math.round(x.v*100)+'%"></i></span><b>'+pc(x.v)+'</b><small>±'+Math.round(x.e*100)+'</small></div>').join("")+
   '<p class="rep-note">Ranking by the critic is doing most of the work: the shortlist step finds candidates the judge likes even when raw samples are weaker. In-silico only; Test 3 and Test 5 of the eight fail and are reported on the artifact page.</p></div>';
}

window.PTPReport={guide:guideReport};
})();
