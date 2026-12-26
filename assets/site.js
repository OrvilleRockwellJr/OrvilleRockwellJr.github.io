/* Home, About and Projects list. Everything on the pages works without this file. */
(function(){
  var d=document,root=d.documentElement,calm=matchMedia('(prefers-reduced-motion: reduce)').matches,io='IntersectionObserver' in window;
  root.classList.add('js');
  /* drawings: hold, then play once in view */
  if(io&&!calm){
    var seen=new IntersectionObserver(function(es){es.forEach(function(e){if(e.isIntersecting){e.target.classList.remove('wait');seen.unobserve(e.target);}});},{threshold:.35});
    d.querySelectorAll('.art').forEach(function(a){a.classList.add('wait');seen.observe(a);});
  }
  /* nav: mark the section on screen */
  var links=[].slice.call(d.querySelectorAll('.top a[href^="#"]')),secs=links.map(function(a){return d.querySelector(a.getAttribute('href'));});
  if(links.length&&io){
    var now=new IntersectionObserver(function(es){es.forEach(function(e){var l=links[secs.indexOf(e.target)];if(l)l.classList.toggle('on',e.isIntersecting);});},{rootMargin:'-45% 0px -54% 0px'});
    secs.forEach(function(s){if(s)now.observe(s);});
  }
  /* hero: slight parallax with a mouse */
  var h=d.querySelector('.hero');
  if(h&&!calm&&matchMedia('(hover:hover) and (min-width:861px)').matches){
    h.addEventListener('mousemove',function(e){var r=h.getBoundingClientRect();
      h.style.setProperty('--px',((e.clientX-r.left)/r.width-.5).toFixed(3));h.style.setProperty('--py',((e.clientY-r.top)/r.height-.5).toFixed(3));});
    h.addEventListener('mouseleave',function(){h.style.setProperty('--px',0);h.style.setProperty('--py',0);});
  }
  /* controls under the drawings */
  function pick(name,fn){d.querySelectorAll('input[name="'+name+'"]').forEach(function(r){r.addEventListener('change',function(){fn(+r.value,d.querySelector('fieldset[data-for="'+name+'"] + .cap'));});});}
  /* two cameras out of step: distance = 20 m/s x offset (the shift drawn is not to scale) */
  var gh=d.querySelector('.ghost');
  if(gh)pick('drone',function(i,cap){
    gh.style.opacity=i?1:0;gh.style.transform='translate('+[0,9,38][i]+'px,'+[0,-1,-4][i]+'px)';
    cap.textContent=['Illustration. At 20 m/s a drone moves 0.5 mm in 24 µs, the offset measured on the rig.','At 20 m/s, 1 ms apart puts the second camera 2 cm further along. Drawing not to scale.','At 20 m/s, 10 ms apart is 20 cm of travel, and that error goes into the position. Drawing not to scale.'][i];
  });
  /* guide sequences at four guidance strengths */
  var sq=d.querySelector('.a-seq');
  if(sq){var S=JSON.parse(sq.getAttribute('data-seqs')),T=[].map.call(sq.querySelectorAll('.seq'),function(t){return t.querySelectorAll('tspan');});
    pick('seq',function(i,cap){var n=0;
      T.forEach(function(row,r){for(var c=0;c<30;c++){var x=S[i][r][c]!==S[0][r][c];if(x)n++;row[c].textContent=S[i][r][c];row[c].setAttribute('class',x?'x':'n');}});
      cap.textContent=i?n+' of these 330 bases changed. At strength '+[0,4,8,16][i]+', '+['',72,79,86][i]+'% of guides pass.':'With guidance off, 38% of guides pass. The box marks the PAM, the motif Cas9 needs to cut.';});}
  /* hits against raw scores, three ways to rank */
  var lp=d.querySelector('.a-loop');
  if(lp)pick('loop',function(i,cap){
    lp.classList.toggle('tb',i===2);
    lp.querySelectorAll('.bar').forEach(function(b){b.style.setProperty('--s',i===0?0:i===1?1:b.getAttribute('data-tb'));});
    lp.querySelectorAll('[data-y]').forEach(function(t){t.setAttribute('y',t.getAttribute('data-y').split('|')[i]);var v=t.getAttribute('data-v');if(v)t.textContent=v.split('|')[i];});
    cap.textContent=['Raw scores are the baseline: average hits found in 400 tests on each target.','Change in hits found, out of 400 tests on each drug target. * p < 0.01.','Breaking ties with the raw score brings every target back to within 2 hits of the baseline.'][i];
  });
  /* forecast: walk through the 61 days */
  var fa=d.querySelector('.a-fan'),day=d.getElementById('day');
  if(fa&&day){var D=JSON.parse(fa.getAttribute('data-days')),pin=fa.querySelector('.pin'),out=d.getElementById('dayout'),dots=fa.querySelectorAll('.obs'),
      f=function(v){return (v<0?'−':v>0?'+':'')+Math.abs(v).toFixed(2)+'%';};
    day.addEventListener('input',function(){var i=+day.value,r=D[i],m=new Date(r[0]+'T12:00:00'),o=dots[i],lab=m.toLocaleDateString('en-US',{month:'short',day:'numeric'});
      pin.setAttribute('class','pin on');pin.firstChild.setAttribute('x1',o.getAttribute('cx'));pin.firstChild.setAttribute('x2',o.getAttribute('cx'));
      pin.lastChild.setAttribute('cx',o.getAttribute('cx'));pin.lastChild.setAttribute('cy',o.getAttribute('cy'));
      var t=lab+': 80% range '+f(r[1])+' to '+f(r[2])+'. Actual '+f(r[3])+(r[3]>=r[1]&&r[3]<=r[2]?', inside.':', outside.');
      out.textContent=t;day.setAttribute('aria-valuetext',t);});}
})();
