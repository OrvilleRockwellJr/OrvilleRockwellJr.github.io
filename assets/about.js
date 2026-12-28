/* About page. One lit 3D path that takes a new shape for each section. Plain WebGL, no library.
   Without scripts the sections simply stack; without WebGL the sections still switch. */
(function(){
  var d=document,$=function(s,r){return(r||d).querySelector(s);},$$=function(s,r){return[].slice.call((r||d).querySelectorAll(s));};
  var calm=matchMedia('(prefers-reduced-motion: reduce)').matches,TAU=Math.PI*2,i,j,k,a;
  var N=640,RING=9;
  d.documentElement.classList.add('js');

  /* ---------- shapes: each returns N points inside a unit ball ---------- */
  function even(f,n,K){var F=[],L=[0],o=[],i,j=0;K=K||9000;for(i=0;i<=K;i++){F.push(f(i/K));if(i)L.push(L[i-1]+dist(F[i],F[i-1]));}
    for(i=0;i<n;i++){var s=L[K]*i/(n-1);while(j<K&&L[j]<s)j++;o.push(F[j].slice());}return unit(o);}
  function dist(a,b){return Math.hypot(a[0]-b[0],a[1]-b[1],a[2]-b[2]);}
  function unit(o){var lo=[9,9,9],hi=[-9,-9,-9],r=0;o.forEach(function(p){for(var a=0;a<3;a++){lo[a]=Math.min(lo[a],p[a]);hi[a]=Math.max(hi[a],p[a]);}});
    o.forEach(function(p){for(var a=0;a<3;a++)p[a]-=(lo[a]+hi[a])/2;r=Math.max(r,Math.hypot(p[0],p[1],p[2]));});o.forEach(function(p){for(var a=0;a<3;a++)p[a]/=r;});return o;}
  function foldAt(u){var t=u*TAU;return[Math.cos(2.54*t+4.9)+.33*Math.cos(5.12*t+2.8),Math.cos(2.55*t+3.43)+.33*Math.cos(3.89*t+5.32),Math.cos(2.98*t+.53)+.31*Math.cos(3.33*t+4.63)];}
  function lathe(prof,turns){return function(u){var x=u*(prof.length-1),i=Math.min(prof.length-2,Math.floor(x)),h=x-i,r=prof[i][0]+(prof[i+1][0]-prof[i][0])*h,y=prof[i][1]+(prof[i+1][1]-prof[i][1])*h,t=u*TAU*turns;return[r*Math.cos(t),y,r*Math.sin(t)];};}
  /* a pawn, wound from base to head */
  var pawn=[[.05,-1],[.62,-1],[.64,-.9],[.6,-.8],[.42,-.72],[.33,-.55],[.25,-.3],[.2,-.02],[.19,.12],[.4,.18],[.4,.24],[.2,.3]];
  for(i=0;i<=9;i++){var h=-1.05+i/9*(1.05+Math.PI/2);pawn.push([.34*Math.cos(h)+.001,.6+.34*Math.sin(h)]);}
  var S={
    fold:{p:even(foldAt,N),r:.034},
    shape:{p:even(function(u){var t=u*TAU*2,m=1+.38*Math.cos(1.5*t);return[m*Math.cos(t),m*Math.sin(t),.42*Math.sin(1.5*t)];},N).map(function(p){return[p[0]*.88,p[1]*.88,p[2]*.88];}),r:.1,tex:1},
    gaps:{p:even(foldAt,N),r:.034,gap:1},
    helix:{p:even(function(u){var t=u*TAU*2.5;return[.62*Math.cos(t),1.7*u,.62*Math.sin(t)];},N),r:.034,beads:5,turn:1},
    ball:{p:even(function(u){var y=1-2*u,q=Math.sqrt(Math.max(0,1-y*y)),t=u*TAU*13;return[q*Math.cos(t),y,q*Math.sin(t)];},N),r:.0055},
    wave:{p:even(function(u){var t=u*TAU*2.6,r=1.1-.85*u;return[r*Math.cos(t),.9*u,r*Math.sin(t)];},N),r:.03,beads:6,turn:1},
    pawn:{p:even(lathe(pawn,15),N,16000),r:.024,upright:1}
  };

  /* ---------- the measurement-error lab (same 3D path, 240 samples) ---------- */
  var P=even(foldAt,240),n=240,M=60,Q=P,sl=$('#err'),cm=$('.f2'),ck=$('.f1'),oc=$('.o-c'),ok=$('.o-k');
  var seed=7;function rnd(){seed=(seed*16807)%2147483647;return seed/2147483647;}
  var E=P.map(function(){return[0,0,0].map(function(){return Math.sqrt(-2*Math.log(rnd()))*Math.cos(TAU*rnd());});});
  function smooth(Q){return Q.map(function(_,i){var o=[0,0,0],w=0;for(var k=-9;k<=9;k++){var q=Q[i+k];if(!q)continue;var g=Math.exp(-k*k/18);w+=g;for(var a=0;a<3;a++)o[a]+=g*q[a];}return o.map(function(x){return x/w;});});}
  function curv(Q){var S=smooth(Q),o=[];for(var i=0;i<n;i++){var m=Math.min(n-2,Math.max(1,i)),A=S[m-1],B=S[m],C=S[m+1],v=[],w=[];
    for(var a=0;a<3;a++){v[a]=(C[a]-A[a])/2;w[a]=C[a]-2*B[a]+A[a];}
    o.push(Math.hypot(v[1]*w[2]-v[2]*w[1],v[2]*w[0]-v[0]*w[2],v[0]*w[1]-v[1]*w[0])/Math.pow(Math.hypot(v[0],v[1],v[2]),3));}return o;}
  function dmap(Q){var o=[],s=n/M;for(var i=0;i<M;i++)for(var j=0;j<M;j++)o.push(dist(Q[Math.floor((i+.5)*s)],Q[Math.floor((j+.5)*s)]));return o;}
  var CUT=.42,GAP=6,k0=curv(P),m0=dmap(P),kTop=Math.max.apply(0,k0.slice(12,-12))*1.45;
  var RGB=[[127,176,255],[60,196,203],[240,127,171]];
  function mix(t){var x=t*2,i=Math.min(1,Math.floor(x)),h=x-i;return RGB[i].map(function(c,n){return Math.round(c+(RGB[i+1][n]-c)*h);});}
  function fit(c){var r=c.getBoundingClientRect(),q=Math.min(2,window.devicePixelRatio||1),W=Math.round(r.width*q),H=Math.round(r.height*q);if(c.width!==W||c.height!==H){c.width=W;c.height=H;}var g=c.getContext('2d');g.setTransform(q,0,0,q,0,0);g.clearRect(0,0,r.width,r.height);return{g:g,w:r.width,h:r.height};}
  function measure(){
    var e=sl.value/100*.06;Q=P.map(function(p,i){return p.map(function(x,a){return x+e*E[i][a];});});
    var k1=curv(Q),m1=dmap(Q),both=0,any=0,s=0,t=0,i,j;
    for(i=0;i<M;i++)for(j=i+GAP;j<M;j++){var a=m0[i*M+j]<CUT,b=m1[i*M+j]<CUT;if(a&&b)both++;if(a||b)any++;}
    for(i=12;i<n-12;i++){s+=Math.abs(k1[i]-k0[i]);t+=k0[i];}
    oc.textContent=Math.round(100*both/any)+'%';ok.textContent=Math.round(100*s/t)+'%';
    sl.setAttribute('aria-valuetext','contact map overlap '+oc.textContent+', curvature error '+ok.textContent);
    var c=fit(cm),z=c.w/M;if(!c.w)return;
    for(i=0;i<M;i++)for(j=0;j<M;j++){var v=Math.max(0,1-m1[i*M+j]/.85);if(v>.02){c.g.fillStyle='rgba('+mix((i+j)/2/M).join()+','+(v*v).toFixed(3)+')';c.g.fillRect(j*z,i*z,z+.4,z+.4);}}
    c=fit(ck);var gr=c.g.createLinearGradient(0,0,c.w,0);[0,.5,1].forEach(function(t){gr.addColorStop(t,'rgb('+mix(t).join()+')');});
    [[k1,gr,1.7],[k0,'rgba(255,255,255,.85)',1.2]].forEach(function(l){c.g.beginPath();for(i=0;i<n;i++){var x=i/(n-1)*c.w,y=c.h-2-Math.min(1.04,l[0][i]/kTop)*(c.h-5);i?c.g.lineTo(x,y):c.g.moveTo(x,y);}c.g.strokeStyle=l[1];c.g.lineWidth=l[2];c.g.lineJoin='round';c.g.stroke();});
  }

  /* ---------- sections ---------- */
  var tabs=$$('.tabs [role=tab]'),views=$$('.view'),asks=$$('.ask'),picks=$$('.pick button'),groups=$$('.groups button');
  asks.forEach(function(x,i){x.hidden=i>0;});
  var now='fold',ask='fold',bead=0,group=-1,go=function(){};
  function setShape(s){now=s;go(s);}
  function show(id,push){
    var t=tabs.filter(function(b){return b.getAttribute('aria-controls')===id;})[0];if(!t)return;
    tabs.forEach(function(b){var on=b===t;b.setAttribute('aria-selected',on);b.tabIndex=on?0:-1;});
    views.forEach(function(v){v.hidden=v.id!==id;});
    bead=0;$$('#'+id+' .acc details').forEach(function(x,i){if(x.open)bead=i;});
    setShape(id==='questions'?ask:t.dataset.shape);
    if(id==='questions')measure();
    if(push){history.replaceState(null,'','#'+id);if(scrollY>0)scrollTo({top:0,behavior:calm?'auto':'smooth'});}
  }
  tabs.forEach(function(b,i){b.addEventListener('click',function(){show(b.getAttribute('aria-controls'),true);});
    b.addEventListener('keydown',function(e){var s={ArrowRight:1,ArrowLeft:-1}[e.key];if(!s)return;var x=tabs[(i+s+tabs.length)%tabs.length];x.focus();x.click();e.preventDefault();});});
  picks.forEach(function(b,i){b.addEventListener('click',function(){picks.forEach(function(x){x.setAttribute('aria-pressed',x===b);});asks.forEach(function(x,j){x.hidden=j!==i;});ask=b.dataset.shape;setShape(ask);if(!i)measure();});});
  $$('.acc').forEach(function(g){$$('details',g).forEach(function(x,i){x.addEventListener('toggle',function(){if(x.open)bead=i;});$('summary',x).addEventListener('pointerenter',function(){bead=i;});});
    g.addEventListener('pointerleave',function(){$$('details',g).forEach(function(x,i){if(x.open)bead=i;});});});
  groups.forEach(function(b,i){function on(){group=i;}function off(){group=-1;groups.forEach(function(x,j){if(x.getAttribute('aria-pressed')==='true')group=j;});}
    b.addEventListener('pointerenter',function(e){if(e.pointerType==='mouse')on();});b.addEventListener('pointerleave',off);
    b.addEventListener('click',function(){var p=b.getAttribute('aria-pressed')==='true';groups.forEach(function(x){x.setAttribute('aria-pressed',false);});b.setAttribute('aria-pressed',!p);off();});});
  var auto=true;sl.addEventListener('input',function(){auto=false;measure();});
  addEventListener('hashchange',function(){show(location.hash.slice(1));});

  /* ---------- WebGL ---------- */
  var cv=$('#gl'),gl=cv.getContext('webgl',{antialias:true,alpha:true,premultipliedAlpha:true});
  function first(){show(views.some(function(v){return'#'+v.id===location.hash;})?location.hash.slice(1):'questions');}
  if(!gl){first();return;}
  var HEAD='precision highp float;uniform mat3 R;uniform vec2 sc,sh;vec4 cam(vec3 p){p=R*p;float w=4.-p.z;return vec4(p.xy*sc+sh*w,(w*10.-18.)/8.,w);}';
  function prog(v,f){var p=gl.createProgram();[[gl.VERTEX_SHADER,v],[gl.FRAGMENT_SHADER,f]].forEach(function(x){var s=gl.createShader(x[0]);gl.shaderSource(s,x[1]);gl.compileShader(s);if(!gl.getShaderParameter(s,gl.COMPILE_STATUS))console.error(gl.getShaderInfoLog(s));gl.attachShader(p,s);});gl.linkProgram(p);
    var u={};for(var i=0,m=gl.getProgramParameter(p,gl.ACTIVE_UNIFORMS);i<m;i++){var q=gl.getActiveUniform(p,i).name;u[q]=gl.getUniformLocation(p,q);}return{p:p,u:u,a:function(n){return gl.getAttribLocation(p,n);}};}
  var tube=prog(HEAD+'attribute vec3 p,m;attribute vec2 q;varying vec3 n,e;varying vec2 v;void main(){n=R*m;e=R*p;v=q;gl_Position=cam(p);}',
    'precision highp float;varying vec3 n,e;varying vec2 v;uniform float pulse,tex,glow;void main(){vec3 a=vec3(.42,.66,1.),b=vec3(.16,.74,.77),c=vec3(.95,.44,.64);'+
    'vec3 k=v.x<.5?mix(a,b,v.x*2.):mix(b,c,v.x*2.-1.);float st=smoothstep(.42,.58,abs(fract(v.x*46.+v.y)-.5)*2.);k=mix(k,mix(k*.22,vec3(1.),st),tex*.85);'+
    'vec3 N=normalize(n),L=normalize(vec3(-.45,.7,.75)),V=normalize(vec3(0.,0.,4.)-e);float df=max(dot(N,L),0.),sp=pow(max(dot(N,normalize(L+V)),0.),42.),rm=pow(1.-max(dot(N,V),0.),2.5);'+
    'vec3 o=k*(.3+.85*df)+vec3(1.)*sp*.6+mix(k,vec3(1.),.35)*rm*.4;float d=(v.x-pulse)*26.;o+=(k+.35)*exp(-d*d)*glow;o=mix(vec3(.07,.16,.32),o,smoothstep(-1.25,.35,e.z)*.72+.28);gl_FragColor=vec4(o,1.);}');
  var dots=prog(HEAD+'attribute vec4 p;attribute vec4 c;varying vec4 k;uniform float px;void main(){gl_Position=cam(p.xyz);gl_PointSize=p.w*px/gl_Position.w;k=c;}',
    'precision highp float;varying vec4 k;void main(){vec2 u=gl_PointCoord*2.-1.;float r=dot(u,u);if(r>1.)discard;float s=.72+.28*sqrt(1.-r)+.25*pow(max(0.,1.-length(u-vec2(-.35,-.35))),3.);float a=k.a*smoothstep(1.,.72,r);gl_FragColor=vec4(k.rgb*s*a,a);}');
  var V=new Float32Array(N*RING*8),I=new Uint16Array((N-1)*RING*6),vb=gl.createBuffer(),ib=gl.createBuffer(),pb=gl.createBuffer();
  for(i=0,k=0;i<N-1;i++)for(j=0;j<RING;j++){var x0=i*RING+j,x1=i*RING+(j+1)%RING;I[k++]=x0;I[k++]=x0+RING;I[k++]=x1;I[k++]=x1;I[k++]=x0+RING;I[k++]=x1+RING;}
  gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER,ib);gl.bufferData(gl.ELEMENT_ARRAY_BUFFER,I,gl.STATIC_DRAW);
  var cur=S.helix.p.map(function(p,i){return[(i/N-.5)*3.4,.18*Math.sin(i/N*9),0];}),from=cur,rad=.02,rad0=.02,tex=0,gap=0,prog_=1,to=S.fold;
  var CS=[],SN=[];for(j=0;j<RING;j++){CS.push(Math.cos(j/RING*TAU));SN.push(Math.sin(j/RING*TAU));}
  /* which stretches are missing in the third question */
  function hole(u){return[[.14,.21],[.37,.47],[.63,.69],[.82,.9]].some(function(g){return u>g[0]&&u<g[1];});}
  var H=[];for(i=0;i<N;i++){var c=0;for(k=-5;k<=5;k++)c+=hole((i+k)/N)?1:0;H.push(c/11);}
  var dust=[];seed=99;for(i=0;i<110;i++){var y=2*rnd()-1,t=TAU*rnd(),r=1.35+1.1*rnd(),q=Math.sqrt(1-y*y);dust.push([r*q*Math.cos(t),r*y,r*q*Math.sin(t),.004+.007*rnd()]);}
  go=function(s){from=cur.map(function(p){return p.slice();});rad0=rad;to=S[s];prog_=calm?1:0;if(to.upright||to.turn){rxT=-.16;}else rxT=-.35;idle=0;};
  var ry=.5,rx=-.35,rxT=-.35,vy=0,idle=9,held=false,lx,ly,mx=0,my=0;
  var tagBox=$('.tags'),tags=[];
  $$('.groups li').forEach(function(li,g){li.dataset.items.split('|').forEach(function(t){var s=d.createElement('span');s.textContent=t;s.style.setProperty('--c',getComputedStyle(li).getPropertyValue('--c'));tagBox.appendChild(s);tags.push({el:s,g:g});});});
  tags.forEach(function(t,i){var y=1-2*(i+.5)/tags.length,a=i*2.39996,q=Math.sqrt(1-y*y);t.p=[1.02*q*Math.cos(a),.98*y,1.02*q*Math.sin(a)];t.o=0;t.w=t.el.offsetWidth;});
  function ease(x){x=Math.max(0,Math.min(1,x));return x<.5?4*x*x*x:1-Math.pow(-2*x+2,3)/2;}

  function build(){
    var i,j,a,o=0,up=[0,0,1],T=[],pr=prog_;
    if(pr<1){for(i=0;i<N;i++){var h=ease(pr*1.45-.45*i/N),A=from[i],B=to.p[i];cur[i]=[A[0]+(B[0]-A[0])*h,A[1]+(B[1]-A[1])*h,A[2]+(B[2]-A[2])*h];}}
    else if(cur!==to.p){cur=to.p;}
    for(i=0;i<N;i++){
      var p=cur[i],q=cur[Math.max(0,i-1)],s=cur[Math.min(N-1,i+1)],t=[s[0]-q[0],s[1]-q[1],s[2]-q[2]],l=Math.hypot(t[0],t[1],t[2])||1;t[0]/=l;t[1]/=l;t[2]/=l;
      var dt=up[0]*t[0]+up[1]*t[1]+up[2]*t[2],n=[up[0]-dt*t[0],up[1]-dt*t[1],up[2]-dt*t[2]];l=Math.hypot(n[0],n[1],n[2]);if(l<1e-4){n=[t[1],t[2],t[0]];l=1;}n[0]/=l;n[1]/=l;n[2]/=l;up=n;
      var b=[t[1]*n[2]-t[2]*n[1],t[2]*n[0]-t[0]*n[2],t[0]*n[1]-t[1]*n[0]],end=Math.min(1,Math.min(i,N-1-i)/3+.05),R=rad*Math.sqrt(end)*(1-.86*gap*H[i]);
      for(j=0;j<RING;j++){var x=CS[j]*n[0]+SN[j]*b[0],y=CS[j]*n[1]+SN[j]*b[1],z=CS[j]*n[2]+SN[j]*b[2];
        V[o++]=p[0]+R*x;V[o++]=p[1]+R*y;V[o++]=p[2]+R*z;V[o++]=x;V[o++]=y;V[o++]=z;V[o++]=i/N;V[o++]=j/RING;}
    }
  }
  var W=0,Hh=0,cx=0,cy=0,Rp=1;
  function size(){var r=cv.getBoundingClientRect(),q=Math.min(2,window.devicePixelRatio||1);W=r.width;Hh=r.height;var w=Math.round(W*q),h=Math.round(Hh*q);if(cv.width!==w||cv.height!==h){cv.width=w;cv.height=h;}
    var wide=innerWidth>860;cx=wide?W*.735:W*.5;cy=wide?Hh*.49:Hh*.53;Rp=wide?Math.min(W*.225,Hh*.365):Math.min(W*.42,Hh*.345);tags.forEach(function(t){t.w=t.el.offsetWidth;});}
  function rot(){var a=Math.cos(ry+mx),b=Math.sin(ry+mx),c=Math.cos(rx+my),s=Math.sin(rx+my);return[a,b*s,-b*c,0,c,s,b,-a*s,a*c];}
  function view(p,m){var x=m[0]*p[0]+m[3]*p[1]+m[6]*p[2],y=m[1]*p[0]+m[4]*p[1]+m[7]*p[2],z=m[2]*p[0]+m[5]*p[1]+m[8]*p[2],s=4/(4-z);return[cx+x*s*Rp,cy-y*s*Rp,z];}
  var last=0,time=0,swell=[0,0,0,0,0,0,0],dotMix=0;
  function frame(ts){
    var dt=Math.min(64,ts-last)/1000||0;last=ts;time+=dt;idle+=dt;
    if(prog_<1)prog_=Math.min(1,prog_+dt/1.5);
    var h=calm?1:1-Math.exp(-dt*4);rad+=(to.r-rad)*h;tex+=((to.tex||0)-tex)*h;gap+=((to.gap||0)-gap)*h;dotMix+=((to===S.fold&&prog_===1?1:0)-dotMix)*h;
    if(!held){if(!calm){ry+=dt*(.26+vy);vy*=Math.exp(-dt*2.2);}rx+=(rxT-rx)*(1-Math.exp(-dt*1.5));}
    if(auto&&!calm&&now==='fold'&&prog_===1&&+sl.value<40){sl.value=Math.min(40,+sl.value+Math.max(1,Math.round(dt*34)));measure();}
    build();
    var m=rot(),q=cv.width/W,sc=[Rp*2/W*4,Rp*2/Hh*4],sh=[cx/W*2-1,1-cy/Hh*2];
    gl.viewport(0,0,cv.width,cv.height);gl.clearColor(0,0,0,0);gl.clear(gl.COLOR_BUFFER_BIT|gl.DEPTH_BUFFER_BIT);gl.enable(gl.DEPTH_TEST);gl.disable(gl.BLEND);
    function set(o){gl.useProgram(o.p);gl.uniformMatrix3fv(o.u.R,false,m);gl.uniform2fv(o.u.sc,sc);gl.uniform2fv(o.u.sh,sh);}
    set(tube);gl.uniform1f(tube.u.pulse,calm?-1:(time*.16)%1.3-.15);gl.uniform1f(tube.u.tex,tex);gl.uniform1f(tube.u.glow,.75);
    gl.bindBuffer(gl.ARRAY_BUFFER,vb);gl.bufferData(gl.ARRAY_BUFFER,V,gl.DYNAMIC_DRAW);gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER,ib);
    [['p',3,0],['m',3,12],['q',2,24]].forEach(function(x){var l=tube.a(x[0]);gl.enableVertexAttribArray(l);gl.vertexAttribPointer(l,x[1],gl.FLOAT,false,32,x[2]);});
    gl.drawElements(gl.TRIANGLES,I.length,gl.UNSIGNED_SHORT,0);
    var D=[],i;
    dust.forEach(function(p){D.push(p[0],p[1],p[2],p[3],.62,.76,1,.4);});
    if(dotMix>.03)for(i=0;i<n;i+=2)D.push(Q[i][0],Q[i][1],Q[i][2],.0185,1,1,1,.95*dotMix);
    if(gap>.03)for(i=4;i<N;i+=7)if(H[i]>.6)D.push(cur[i][0],cur[i][1],cur[i][2],.021,1,.72,.84,.9*gap*(.55+.45*Math.sin(time*3+i*.05)));
    if(to.beads)for(i=0;i<to.beads;i++){swell[i]+=((bead===i?1:0)-swell[i])*h;var b=cur[Math.round((N-1)*(1-(i+.35)/(to.beads-.3)))],o=Math.max(0,prog_*3-2),w=swell[i];if(w>.05)D.push(b[0],b[1],b[2],(.17+.025*Math.sin(time*3))*w,1,1,1,.16*o*w);D.push(b[0],b[1],b[2],.062+.03*w,.72+.28*w,.84+.16*w,1,o);}
    set(dots);gl.uniform1f(dots.u.px,Rp*4*2*q);gl.enable(gl.BLEND);gl.blendFunc(gl.ONE,gl.ONE_MINUS_SRC_ALPHA);gl.depthMask(false);
    gl.bindBuffer(gl.ARRAY_BUFFER,pb);gl.bufferData(gl.ARRAY_BUFFER,new Float32Array(D),gl.DYNAMIC_DRAW);
    [['p',0],['c',16]].forEach(function(x){var l=dots.a(x[0]);gl.enableVertexAttribArray(l);gl.vertexAttribPointer(l,4,gl.FLOAT,false,32,x[1]);});
    gl.drawArrays(gl.POINTS,0,D.length/8);gl.depthMask(true);
    var on=to===S.ball?Math.max(0,prog_*2-1):0;
    tags.forEach(function(t){var v=view(t.p,m),z=(v[2]+1)/2,g=group<0?1:group===t.g?1.15:.13;t.o+=(on*g*(.16+.84*z*z)-t.o)*(calm?1:Math.min(1,dt*8));var s=(W>700?.62:.46)+.5*z;
      t.el.style.opacity=t.o<.02?0:Math.min(1,t.o).toFixed(3);if(t.o>.02)t.el.style.transform='translate('+(v[0]-t.w/2).toFixed(1)+'px,'+(v[1]-12).toFixed(1)+'px) scale('+s.toFixed(3)+')';});
    if(!d.hidden)requestAnimationFrame(frame);
  }
  cv.addEventListener('pointerdown',function(e){held=true;lx=e.clientX;ly=e.clientY;cv.setPointerCapture(e.pointerId);});
  cv.addEventListener('pointermove',function(e){if(!held)return;var x=e.clientX-lx,y=e.clientY-ly;ry+=x*.008;vy=calm?0:x*.12;rx=Math.max(-1.3,Math.min(1.3,rx+y*.008));lx=e.clientX;ly=e.clientY;});
  ['pointerup','pointercancel'].forEach(function(x){cv.addEventListener(x,function(){held=false;});});
  if(!calm&&matchMedia('(hover:hover)').matches)addEventListener('pointermove',function(e){mx=(e.clientX/innerWidth-.5)*.22;my=(e.clientY/innerHeight-.5)*.14;});
  addEventListener('resize',function(){size();if(now==='fold')measure();});
  if(window.ResizeObserver)new ResizeObserver(size).observe(cv);
  d.addEventListener('visibilitychange',function(){if(!d.hidden){last=performance.now();requestAnimationFrame(frame);}});
  if(d.fonts&&d.fonts.ready)d.fonts.ready.then(size);
  sl.value=calm?40:0;size();first();last=performance.now();requestAnimationFrame(frame);
})();
