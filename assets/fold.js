/* About page: one folded path, measured with error. Everything is computed here, on a made-up curve. */
(function(){
  var d=document,box=d.querySelector('.fold');if(!box||!box.querySelector('canvas').getContext)return;
  var cv=box.querySelector('.f3'),cm=box.querySelector('.f2'),ck=box.querySelector('.f1'),sl=box.querySelector('input'),
      oc=box.querySelector('.o-c'),ok=box.querySelector('.o-k'),calm=matchMedia('(prefers-reduced-motion: reduce)').matches;
  var N=240,M=60,P=[],i,j;
  /* the true path, spaced evenly along its length */
  function f(t){return[Math.cos(2.54*t+4.9)+.33*Math.cos(5.12*t+2.8),Math.cos(2.55*t+3.43)+.33*Math.cos(3.89*t+5.32),Math.cos(2.98*t+.53)+.31*Math.cos(3.33*t+4.63)];}
  function dist(a,b){return Math.hypot(a[0]-b[0],a[1]-b[1],a[2]-b[2]);}
  (function(){var F=[],L=[0],K=6000;for(i=0;i<=K;i++){F.push(f(i/K*2*Math.PI));if(i)L.push(L[i-1]+dist(F[i],F[i-1]));}
    for(i=0,j=0;i<N;i++){var s=L[K]*i/(N-1);while(j<K&&L[j]<s)j++;P.push(F[j].slice());}
    var c=[0,0,0];P.forEach(function(p){for(var a=0;a<3;a++)c[a]+=p[a]/N;});P.forEach(function(p){for(var a=0;a<3;a++)p[a]-=c[a];});
    var r=Math.max.apply(0,P.map(function(p){return Math.hypot(p[0],p[1],p[2]);}));P.forEach(function(p){for(var a=0;a<3;a++)p[a]/=r;});})();
  /* fixed random draws, so the slider only scales them */
  var seed=7;function u(){seed=(seed*16807)%2147483647;return seed/2147483647;}
  var E=P.map(function(){return[0,0,0].map(function(){return Math.sqrt(-2*Math.log(u()))*Math.cos(6.28318*u());});});
  function smooth(Q){return Q.map(function(_,i){var o=[0,0,0],w=0;for(var k=-9;k<=9;k++){var q=Q[i+k];if(!q)continue;var g=Math.exp(-k*k/18);w+=g;for(var a=0;a<3;a++)o[a]+=g*q[a];}return o.map(function(x){return x/w;});});}
  function curv(Q){var S=smooth(Q),o=[];for(var i=0;i<N;i++){var m=Math.min(N-2,Math.max(1,i)),A=S[m-1],B=S[m],C=S[m+1],v=[],w=[];
    for(var a=0;a<3;a++){v[a]=(C[a]-A[a])/2;w[a]=C[a]-2*B[a]+A[a];}
    var x=v[1]*w[2]-v[2]*w[1],y=v[2]*w[0]-v[0]*w[2],z=v[0]*w[1]-v[1]*w[0];o.push(Math.hypot(x,y,z)/Math.pow(Math.hypot(v[0],v[1],v[2]),3));}return o;}
  function dmap(Q){var o=[],s=N/M;for(var i=0;i<M;i++)for(var j=0;j<M;j++)o.push(dist(Q[Math.floor((i+.5)*s)],Q[Math.floor((j+.5)*s)]));return o;}
  var CUT=.42,GAP=6,k0=curv(P),m0=dmap(P),kTop=Math.max.apply(0,k0.slice(12,-12))*1.45,Q=P,k1=k0,m1=m0;
  function col(t,a){var s=[[127,176,255],[60,196,203],[240,127,171]],x=t*2,i=Math.min(1,Math.floor(x)),h=x-i;return'rgba('+s[i].map(function(c,n){return Math.round(c+(s[i+1][n]-c)*h);}).join()+','+a+')';}
  function fit(c){var r=c.getBoundingClientRect(),q=Math.min(2,window.devicePixelRatio||1),W=Math.round(r.width*q),H=Math.round(r.height*q);if(c.width!==W||c.height!==H){c.width=W;c.height=H;}var g=c.getContext('2d');g.setTransform(q,0,0,q,0,0);g.clearRect(0,0,r.width,r.height);return{g:g,w:r.width,h:r.height};}
  function measure(){
    var e=sl.value/100*.06;Q=P.map(function(p,i){return p.map(function(x,a){return x+e*E[i][a];});});k1=curv(Q);m1=dmap(Q);
    var both=0,any=0;for(i=0;i<M;i++)for(j=i+GAP;j<M;j++){var a=m0[i*M+j]<CUT,b=m1[i*M+j]<CUT;if(a&&b)both++;if(a||b)any++;}
    var s=0,t=0;for(i=12;i<N-12;i++){s+=Math.abs(k1[i]-k0[i]);t+=k0[i];}
    oc.textContent=Math.round(100*both/any)+'%';ok.textContent=Math.round(100*s/t)+'%';
    sl.setAttribute('aria-valuetext','contact map overlap '+oc.textContent+', curvature error '+ok.textContent);
    var c=fit(cm),z=c.w/M;for(i=0;i<M;i++)for(j=0;j<M;j++){var v=Math.max(0,1-m1[i*M+j]/.85);if(v>.02){c.g.fillStyle=col((i+j)/2/M,(v*v).toFixed(3));c.g.fillRect(j*z,i*z,z+.4,z+.4);}}
    c=fit(ck);function line(k,st,w){c.g.beginPath();for(i=0;i<N;i++){var x=i/(N-1)*c.w,y=c.h-3-Math.min(1.04,k[i]/kTop)*(c.h-8);i?c.g.lineTo(x,y):c.g.moveTo(x,y);}c.g.strokeStyle=st;c.g.lineWidth=w;c.g.lineJoin='round';c.g.stroke();}
    var gr=c.g.createLinearGradient(0,0,c.w,0);[0,.5,1].forEach(function(t){gr.addColorStop(t,col(t,1));});
    line(k1,gr,1.8);line(k0,'rgba(255,255,255,.85)',1.4);
  }
  var ry=.5,rx=-.35;
  function draw(){
    var c=fit(cv),R=Math.min(c.w,c.h)*.455,cy=Math.cos(ry),sy=Math.sin(ry),cx=Math.cos(rx),sx=Math.sin(rx);
    function pr(p){var x=p[0]*cy+p[2]*sy,z=-p[0]*sy+p[2]*cy,y=p[1]*cx-z*sx;z=p[1]*sx+z*cx;var s=2.6/(2.6-z);return[c.w/2+x*s*R,c.h/2+y*s*R,z];}
    var A=P.map(pr),B=Q.map(pr),o=[];for(i=1;i<N;i++)o.push(i);o.sort(function(a,b){return A[a][2]-A[b][2];});c.g.lineCap='round';
    o.forEach(function(i){var z=(A[i][2]+1)/2;c.g.beginPath();c.g.moveTo(A[i-1][0],A[i-1][1]);c.g.lineTo(A[i][0],A[i][1]);c.g.strokeStyle=col(i/N,(.3+.7*z).toFixed(2));c.g.lineWidth=R*(.016+.034*z);c.g.stroke();});
    if(+sl.value)for(i=0;i<N;i+=2){c.g.beginPath();c.g.arc(B[i][0],B[i][1],1.3+1.2*(B[i][2]+1)/2,0,7);c.g.fillStyle='rgba(255,255,255,'+(.4+.27*(B[i][2]+1)).toFixed(2)+')';c.g.fill();}
  }
  var on=false,held=false,last=0,lx,ly,touched=false,grow=null;
  function tick(t){if(!on)return;var dt=Math.min(50,t-last);last=t;
    if(grow!==null&&!touched){grow=Math.min(1,grow+dt/1800);sl.value=Math.round(40*grow*(2-grow));measure();if(grow===1)grow=null;}
    if(!held)ry+=dt*.00022;draw();requestAnimationFrame(tick);}
  sl.addEventListener('input',function(){touched=true;measure();draw();});
  cv.addEventListener('pointerdown',function(e){held=true;lx=e.clientX;ly=e.clientY;cv.setPointerCapture(e.pointerId);});
  cv.addEventListener('pointermove',function(e){if(!held)return;ry+=(e.clientX-lx)*.009;rx=Math.max(-1.4,Math.min(1.4,rx-(e.clientY-ly)*.009));lx=e.clientX;ly=e.clientY;draw();});
  ['pointerup','pointercancel'].forEach(function(n){cv.addEventListener(n,function(){held=false;});});
  addEventListener('resize',function(){measure();draw();});
  box.classList.add('live');
  if(calm||!('IntersectionObserver' in window)){sl.value=40;measure();draw();return;}
  sl.value=0;measure();draw();var first=true;
  new IntersectionObserver(function(es){var v=es[0].isIntersecting;if(v&&!on){on=true;last=performance.now();if(first){first=false;grow=0;}requestAnimationFrame(tick);}else if(!v)on=false;},{threshold:.25}).observe(box);
})();
