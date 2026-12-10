// AAI 6600 course artifact: reproducible test of the guide-design model (denoiser + efficiency critic).
// Run from the diffusion-design folder:  node course-6600/reproduce_guides.js [N per seed, default 100]
// Needs only node. Uses the shipped weights (models/dna.*) and the held-out judge (models/judges.json).
const fs=require("fs"),E=require("../engine.js"),R=__dirname+"/../";
const N=+process.argv[2]||100, SEEDS=[0,1,2], STEPS=50;
const J=JSON.parse(fs.readFileSync(R+"models/dna.json")), buf=fs.readFileSync(R+"models/dna.bin");
const W=new E.Weights(J.manifest,buf.buffer.slice(buf.byteOffset,buf.byteOffset+buf.byteLength));
const den=new E.Denoiser(W,"den."), eff=new E.Ensemble(W,"eff."), judge=JSON.parse(fs.readFileSync(R+"models/judges.json")).dna;
const usable=s=>{ let gc=0; for(let i=4;i<24;i++) if(s[i]==="G"||s[i]==="C") gc++; gc/=20; return s[25]==="G"&&s[26]==="G"&&gc>=0.4&&gc<=0.7&&!s.slice(4,24).includes("TTTT"); };
const jz=s=>E.dnaJudge(s,judge), sig=z=>1/(1+Math.exp(-z)), mean=a=>a.reduce((x,y)=>x+y,0)/a.length, sd=a=>{const m=mean(a);return Math.sqrt(mean(a.map(v=>(v-m)**2)));};
const criticP=s=>sig(eff.eval(E.dnaToX(s),0,1,false).mean);
function gen(gamma,gate,seed){ const out=[]; for(let i=0;i<N;i++){ const rnd=E.rng((seed*6151+i*92821)>>>0); const x=new Float32Array(120); for(let k=0;k<120;k++) x[k]=rnd.n();
  const objs=gamma>0?[{ens:eff,want:1,weight:1}]:[]; out.push(E.dnaFromX(E.sample({den,objectives:objs,gamma,tau:1,gate:gate?"ens":"none",eta:0,steps:STEPS,clip:1.5,x,rnd}))); } return out; }
const ok=s=>jz(s)>0&&usable(s);
const rows=[], summ=(name,seqs3)=>{ const f=a=>{const v=seqs3.map(sq=>sq.filter(a).length/sq.length);return [mean(v),sd(v)];}; const all=[].concat(...seqs3);
  const r={setting:name,usable:f(usable),judge_pass:f(s=>jz(s)>0),success:f(ok),critic_p:mean(all.map(criticP)),judge_p:mean(all.map(s=>sig(jz(s)))),unique:new Set(all).size/all.length}; rows.push(r);
  console.log(name.padEnd(30),"usable",r.usable[0].toFixed(3),"judge-pass",r.judge_pass[0].toFixed(3),"success",r.success[0].toFixed(3)+" ±"+r.success[1].toFixed(3),"critic",r.critic_p.toFixed(3),"judge",r.judge_p.toFixed(3)); return r; };
const S={};
for(const [name,g,gate] of [["unguided (denoiser only)",0,false],["guided gamma=4",4,false],["guided gamma=16",16,false],["guided gamma=16 + trust gate",16,true]]){ S[name]=[0,1,2].map(sd=>gen(g,gate,sd)); summ(name,S[name]); }
// baseline 1: random 30-mers with NGG forced (what a naive generator gives)
const NT="ACGT"; const randSeqs=[0,1,2].map(sd=>{ const rnd=E.rng(sd+777); const a=[]; for(let i=0;i<N;i++){ let s=""; for(let k=0;k<30;k++) s+=NT[Math.floor(rnd.u()*4)]; s=s.slice(0,25)+"GG"+s.slice(27); a.push(s);} return a; }); summ("random 30-mers, NGG forced",randSeqs);
// baseline 2 (fair): unguided samples filtered to the critic's top 10%
const filt=S["unguided (denoiser only)"].map(sq=>{ const k=Math.max(1,Math.floor(sq.length*0.1)); return sq.map(s=>[criticP(s),s]).sort((a,b)=>b[0]-a[0]).slice(0,k).map(x=>x[1]); }); summ("unguided, keep critic top 10%",filt);
// Guided generation plus the classifier's ranking (the Studio's real shortlist step), and diversity of what survives
const top10=sq=>{ const k=Math.max(1,Math.floor(sq.length*0.1)); return sq.map(s=>[criticP(s),s]).sort((a,b)=>b[0]-a[0]).slice(0,k).map(x=>x[1]); };
const ham=(x,y)=>{let d=0;for(let i=0;i<30;i++) if(x[i]!==y[i]) d++; return d;};
const div=sq=>{ let t=0,c=0; for(let i=0;i<sq.length;i++) for(let j=i+1;j<sq.length;j++){ t+=ham(sq[i],sq[j]); c++; } return c?t/c:0; };
const divRows={};
for(const [name,key] of [["unguided + rank (top 10%)","unguided (denoiser only)"],["guided gamma=4 + rank (top 10%)","guided gamma=4"],["guided gamma=16 + rank (top 10%)","guided gamma=16"]]){ const kept=S[key].map(top10); summ(name,kept); divRows[name]=mean(kept.map(div)); }
for(const k of ["unguided (denoiser only)","guided gamma=4","guided gamma=16"]) divRows[k+" (all samples)"]=mean(S[k].map(div));
console.log("mean pairwise Hamming distance (of 30):",JSON.stringify(divRows,null,0));
const get=n=>rows.find(r=>r.setting===n);
// Five pre-written test cases, pass rules fixed before running
const un=get("unguided (denoiser only)"), g16=get("guided gamma=16"), g4=get("guided gamma=4"), rb=get("random 30-mers, NGG forced"), fl=get("unguided, keep critic top 10%"), gt=get("guided gamma=16 + trust gate");
const gap=g16.critic_p-g16.judge_p;
const cases=[
 {id:1,test:"Guidance beats the unguided denoiser on the held-out judge (success, gamma=16 vs 0)",pass:g16.success[0]>un.success[0]+0.1,detail:`${g16.success[0].toFixed(3)} vs ${un.success[0].toFixed(3)}`},
 {id:2,test:"Guided denoiser beats naive random guides (success, gamma=16 vs random with NGG)",pass:g16.success[0]>rb.success[0]+0.1,detail:`${g16.success[0].toFixed(3)} vs ${rb.success[0].toFixed(3)}`},
 {id:3,test:"Guidance beats the fair filter baseline (unguided samples, keep critic top 10%)",pass:g16.success[0]>fl.success[0],detail:`${g16.success[0].toFixed(3)} vs ${fl.success[0].toFixed(3)}`},
 {id:4,test:"Critic and judge agree: the critic-minus-judge gap stays under 0.15 at gamma=16",pass:gap<0.15,detail:`gap ${gap.toFixed(3)}`},
 {id:5,test:"Trust gate improves on plain guidance at gamma=16",pass:gt.success[0]>g16.success[0],detail:`${gt.success[0].toFixed(3)} vs ${g16.success[0].toFixed(3)}`},
 {id:6,test:"Guided guides are not copies of each other (unique fraction at gamma=16 above 0.9)",pass:g16.unique>0.9,detail:`unique ${g16.unique.toFixed(3)}`}];
for(const c of cases) console.log((c.pass?"PASS":"FAIL"),"case",c.id,c.test,"->",c.detail);
cases.push({id:7,test:'Guided + rank beats unguided + rank (gamma=16)',pass:get('guided gamma=16 + rank (top 10%)').success[0]>get('unguided + rank (top 10%)').success[0],detail:get('guided gamma=16 + rank (top 10%)').success[0].toFixed(3)+' vs '+get('unguided + rank (top 10%)').success[0].toFixed(3)});
console.log(cases[6].pass?'PASS':'FAIL','case 7',cases[6].test,'->',cases[6].detail);
fs.writeFileSync(__dirname+"/results/guides_eval.json",JSON.stringify({N,seeds:SEEDS,steps:STEPS,rows,diversity:divRows,cases},null,1));
